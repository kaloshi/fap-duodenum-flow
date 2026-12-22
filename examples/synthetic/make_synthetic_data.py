#!/usr/bin/env python3
"""Synthetic test data for the pipeline from the unmixed, gated files onwards (NK/T and MAC panel).

Everything is RANDOM and INVENTED: donor codes 9901-9918, cell types with arbitrary frequencies, expression drawn from two normal distributions
(negative / positive), clinical values drawn at random and independent of the cells. The data do not imitate any real distribution and have no meaning;
they only show the expected file formats and allow a technical test (run_smoke_test.sh).

Usage: python make_synthetic_data.py <output folder>
Creates  data/  (FCS files of the versions read by the pipeline), work/ (tables that normally come from the manual FlowJo gates: GS_01, MK_01, MH_02, MP1_01/02),
         ref/   (spectra, thresholds, clinical tables) and env.sh (environment variables for this data set).
"""
import os
import re
import sys

import flowio
import numpy as np
import pandas as pd
import xlsxwriter
import yaml

OUT = os.path.abspath(sys.argv[1])
if os.path.exists(OUT) and os.listdir(OUT):
    raise SystemExit(f"{OUT} is not empty")
rng = np.random.default_rng(1)
RUNS, DONORS_PER_RUN = [1, 2, 3], 6                       # MAC: runs 1, 2 = reference, run 3 = projected
N_NKT, N_MAC_CD45, N_MAC_REST = 3000, 2200, 500           # events per sample
SCATTER = ["FSC-A", "FSC-H", "FSC-W", "SSC-A", "SSC-H", "SSC-W", "TIME"]
NKT = ["Viability", "CD45", "CD45RA", "CD25", "CD4", "CD69", "NKp80", "TCRgd", "HLA-DR", "CD56", "c-kit", "CD278", "CD8a", "Lineage", "CXCR5", "NKp44", "GranzymeB", "FOXP3",
       "CD49a", "TIM-3", "CD45RO", "AndrogenR", "CD127", "TIGIT", "EstrogenR", "CRTH2", "CD94", "PD-1", "CD39", "CD223", "CD38", "CD103", "CD3"]
MAC = ["Viability", "CD45", "BDCA2", "IgM", "CD16", "CD64", "CD206", "CXCR3", "CD1c", "CD14", "HLA-DR", "CD24", "CD33", "CD138", "IgA", "CD123", "Lineage", "CD27", "CD163",
       "IgD", "CD11b", "CD39", "AR", "CD11c", "ER", "CD1a", "CD19", "VSIG4", "PD-L1", "CD68", "CD86", "CD38", "CD141"]
# invented cell types: markers that are positive with probability 0.9 (all others 0.08; "~" markers 0.5)
TYPES_NKT = {"T4": "CD45 CD3 CD4 ~CD45RO ~CD69 ~CD103 ~CD45RA ~CD25 ~FOXP3", "T8": "CD45 CD3 CD8a CD45RO CD69 CD103 ~CD94 ~CD39 ~CD56 ~GranzymeB", "T8b": "CD45 CD3 CD8a ~CD45RA ~CD69",
             "gd": "CD45 CD3 TCRgd ~CD8a ~CD69", "NK": "CD45 CD56 CD94 ~CD69 ~CD103 ~CD49a ~GranzymeB", "ILC": "CD45 CD127 ~NKp44 ~c-kit ~CRTH2", "Blike": "CD45 Lineage HLA-DR ~CXCR5 ~PD-1"}
TYPES_MAC = {"T": "CD45 Lineage ~CD27", "B": "CD45 CD19 HLA-DR CD24 ~IgD ~IgM ~CD27 ~CXCR3", "PC": "CD45 CD38 CD138 CD27 ~IgA ~IgM ~HLA-DR",
             "Mac": "CD45 HLA-DR CD14 CD64 CD68 ~CD163 ~CD206 ~CD11b ~CD11c ~VSIG4 ~CD86 CD33", "DC": "CD45 HLA-DR CD1c CD11c ~CD141 ~CD33", "Gr": "CD45 CD16 CD11b CD33 ~CD24", "Epi": "CD24 CD138"}


def p_matrix(types, markers):
    P = np.full((len(types), len(markers)), 0.08)
    for i, s in enumerate(types.values()):
        for m in s.split():
            P[i, markers.index(m.lstrip("~"))] = 0.5 if m[0] == "~" else 0.9
    P[:, markers.index("Viability")] = 0.0
    return P


def cells(types, markers, freq, n):
    """Random cells in asinh(x/6000) units: negative N(0, 0.12), positive N(2.5, 0.4)."""
    t = rng.choice(len(freq), n, p=freq)
    pos = rng.random((n, len(markers))) < p_matrix(types, markers)[t]
    a = np.where(pos, rng.normal(2.5, 0.4, pos.shape), rng.normal(0, 0.12, pos.shape))
    return t, 6000 * np.sinh(a)


def scatter(n, small):
    """small: cells in the lymphocyte-like SSC range, others higher."""
    f = rng.normal(120000, 15000, n).clip(2e4); s = 10 ** np.where(small, rng.normal(4.8, 0.08, n), rng.normal(5.7, 0.12, n))
    return np.column_stack([f, f * 0.9, np.full(n, 70000.0), s, s * 0.9, np.full(n, 70000.0), np.sort(rng.random(n)) * 1000])


def write_fcs(path, matrix, names):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as fh:
        flowio.create_fcs(fh, matrix.astype(np.float32).flatten().tolist(), names)


def k_matrix(json_file, markers):
    import json
    K = np.zeros((len(markers), len(markers)))
    for e in json.load(open(json_file, encoding="utf-8"))["eintraege"]:
        if e["quelle"] in markers and e["ziel"] in markers:
            K[markers.index(e["quelle"]), markers.index(e["ziel"])] = e["k"]
    return K


REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
D, W, F = (os.path.join(OUT, x) for x in ("data", "work", "ref"))
for p in (D, W, F, os.path.join(D, "FlowJo")):
    os.makedirs(p, exist_ok=True)
donors = [str(9901 + i) for i in range(len(RUNS) * DONORS_PER_RUN)]
samples = [(r, i * 2 + j + 1, donors[k * DONORS_PER_RUN + i], f"Ad{j}") for k, r in enumerate(RUNS) for i in range(DONORS_PER_RUN) for j in (0, 1)]

# ---------------- NK/T: FCS (FINAL = before, FINAL_K = after residual-spillover correction) and gate tables as written by GS_01
gate_dir = os.path.join(W, "01a_nkt_gating", "GS_01_mitglied"); os.makedirs(gate_dir); cyto_dir = gate_dir.replace("GS_01", "GS_R01"); os.makedirs(cyto_dir)
rows = []
for r, col, donor, tissue in samples:
    f = rng.dirichlet([6, 8, 3, 3, 6, 4]); b = 0.15 if rng.random() < 0.15 else 0.015      # some samples with many B-like cells ("follicle-suspect")
    t, X = cells(TYPES_NKT, NKT, np.append(f * (1 - b), b), N_NKT)
    af = rng.lognormal(7, 0.4, (N_NKT, 1)); M = np.column_stack([scatter(N_NKT, np.ones(N_NKT, bool)), X, af, np.ones(N_NKT)])
    name = f"E{col:02d} ID{donor}_{tissue}_stained_SYN.fcs"; names = SCATTER + NKT + ["AF", "AF Index"]
    write_fcs(os.path.join(D, f"NK_Run_{r}_entmischt", "FCS", "FINAL", name), M, names)
    Mk = M.copy(); Mk[:, 7:40] = X @ np.linalg.inv(np.eye(33) + k_matrix(os.path.join(REPO, "config", "nkt_residual_spillover_K.json"), NKT))
    write_fcs(os.path.join(D, f"NK_Run_{r}_entmischt", "FCS", "FINAL_K", name), Mk, names)
    nu = 600; Mu = np.column_stack([scatter(nu, np.ones(nu, bool)), 6000 * np.sinh(rng.normal(0, 0.15, (nu, 33))), rng.lognormal(7, 0.4, nu), np.ones(nu)])   # unstained half B
    name_u = f"F{col:02d} ID{donor}_{tissue}_unstained_SYN.fcs"
    for version in ("FINAL_K", "G2P2_187_DT", "V7_187_DT3", "V7MIX", "FINAL"):
        write_fcs(os.path.join(D, f"NK_Run_{r}_entmischt", "FCS_ungefaerbt_B", version, name_u), Mu, names)
        if version not in ("FINAL_K", "FINAL"):
            write_fcs(os.path.join(D, f"NK_Run_{r}_entmischt", "FCS", version, name), M, names)
    in_gate = rng.random(N_NKT) < 0.9; group = f"Run {r} gefärbt"    # group name pattern expected by the scripts ("gefärbt" = stained)
    np.save(os.path.join(gate_dir, re.sub(r"[^\w.-]+", "_", group) + "__" + name + ".npy"), in_gate)
    with open(os.path.join(cyto_dir, f"Run{r}_E{col:02d}.txt"), "w") as fh:                 # same gate as read by the second program (GS_R01, CytoML)
        fh.write("\n".join(map(str, np.flatnonzero(in_gate))) + "\n")
    rows.append(dict(gruppe=group, datei=name, gesamt=N_NKT, CD45_SSC=N_NKT, Singlets1=N_NKT, Singlets2=N_NKT, Lebend=N_NKT, Lymph=int(in_gate.sum())))
pd.DataFrame(rows).to_csv(os.path.join(W, "01a_nkt_gating", "GS_01_zahlen.csv"), index=False)

# ---------------- MAC: FCS (WS_F1, WS_F1_K1220V) and event tables as written by MK_01 / MH_02 (reference runs) and MP1_01 / MK_01 --projected / MP1_02 (projected run)
for proj in (False, True):
    s1 = os.path.join(W, "04h_mac_projected_run", "stage1") if proj else os.path.join(W, "04d_mac_stage1_reference"); os.makedirs(s1)
    ev_all, thr, dead = [], [], []
    for r, col, donor, tissue in [s for s in samples if (s[0] == RUNS[-1]) == proj]:
        n = N_MAC_CD45 + N_MAC_REST; t, X = cells(TYPES_MAC, MAC, rng.dirichlet([9, 5, 4, 6, 3, 3, 3]), n); af = rng.lognormal(7, 0.4, n)
        kinds = list(TYPES_MAC); small = np.isin(t, [kinds.index(k) for k in ("T", "B", "PC")]); S = scatter(n, small)
        name = f"D{col:02d} ID{donor}_{tissue}_stained_SYN.fcs"; probe = f"R{r}_D{col:02d}"; M = np.column_stack([S, X, af, np.ones(n)]); names = SCATTER + MAC + ["AF", "AF Index"]
        for version in ("WS_F1", "WS_F1_K1220V"):
            write_fcs(os.path.join(D, f"MAC_Run_{r}_entmischt", "FCS", version, name), M, names)
        write_fcs(os.path.join(D, f"MAC_Run_{r}", name.replace(".fcs", " Raw.fcs")), M[:2, :7], SCATTER)   # placeholder: only the file name (donor, tissue) is used
        cd45 = X[:, MAC.index("CD45")] > 3000; ld = rng.random(n) < 0.05
        E = pd.DataFrame(X, columns=MAC); E["AF"], E["FSC-A"], E["SSC-A"] = af, S[:, 0], S[:, 3]
        E["probe"], E["run"], E["ev"], E["cd45_flowjo"], E["gewicht"], E["ld"] = probe, r, np.arange(n), cd45, np.where(cd45, 1.0, 1.5), ld
        E = pd.concat([E[E.cd45_flowjo], E[~E.cd45_flowjo]], ignore_index=True); ev_all.append(E)
        thr.append({**{m: 2500.0 for m in MAC}, "probe": probe, "run": r, "n_ungef_B_singlets": 1000, "ssc_grenze": 5.2, "via_klein": 2500.0, "via_gross": 2500.0,
                    "n_ungef_klein": 500, "n_ungef_gross": 500})
        dead.append(dict(probe=probe, run=r, single_cells=n, cd45=int(cd45.sum()), ld_in_cd45=int((cd45 & ld).sum()), ld_in_single_cells=int(ld.sum()),
                         pct_ld_in_cd45=100 * (cd45 & ld).sum() / cd45.sum(), pct_ld_in_rest=100 * (~cd45 & ld).sum() / (~cd45).sum()))
    E = pd.concat(ev_all, ignore_index=True)
    E.drop(columns="ld").to_parquet(os.path.join(s1, "MK_01_ereignisse.parquet"), index=False); E[["probe", "ev", "ld"]].to_parquet(os.path.join(s1, "MH_02_ld_ereignisse.parquet"), index=False)
    pd.DataFrame(thr).to_csv(os.path.join(s1, "MK_01_schwellen.csv"), index=False)
    if proj:
        os.makedirs(os.path.join(W, "04h_mac_projected_run", "events")); pd.DataFrame(dead).to_csv(os.path.join(W, "04h_mac_projected_run", "events", "MP1_01_dead_per_sample.csv"), index=False)
    else:
        pd.DataFrame(dead).to_csv(os.path.join(s1, "MH_02_ld_je_probe.csv"), index=False)

# ---------------- reference tables
det = [f"DET{i:02d}" for i in range(1, 61)]
for f, mk in (("G2P2.csv", NKT), ("V7.csv", NKT), ("V3.csv", MAC), ("SL.csv", MAC)):
    s = rng.random((33, 60)) ** 4; pd.DataFrame(s / s.max(1, keepdims=True), index=mk, columns=det).to_csv(os.path.join(F, f))
pd.DataFrame({"marker": NKT, "schwelle": 1.2}).to_csv(os.path.join(F, "thresholds.csv"), index=False)
pd.DataFrame({"marker": MAC, "fluorochrom": [f"dye {i}" for i in range(1, 34)]}).to_csv(os.path.join(F, "marker_fluorochrome.csv"), index=False)

n = len(donors); total = rng.integers(3, 12, n); total[[2, 9]] = 0   # two donors with sum 0
stage = np.select([total == 0, total <= 4, total <= 6, total <= 8], ["0", "I", "II", "III"], "IV"); pap = rng.integers(0, 2, n)
hist = rng.choice(["tubulär", "tubulovillös"], n); size = rng.integers(2, 30, n)
wb = xlsxwriter.Workbook(os.path.join(F, "spigelman.xlsx")); ws = wb.add_worksheet("Spigelman")   # (tidyxl, used by two R checks, cannot read files written by openpyxl)
ws.write_row(0, 0, ["synthetic data"])
ws.write_row(1, 0, ["ID", "Summe (ohne Papille)", "Stadium (ohne Papille)", "Summe inkl. Papille", "Max.-Score (berechnet o. Brief)", "Anzahl Duodenalpolypen", "Größe max. (mm)", "Papille: Größe (mm)",
           "Papille: Pkt. Histologie", "Papille: Pkt. Dysplasie", "Histologie", "Dysplasie"])
for i, d in enumerate(donors):
    ws.write_row(i + 2, 0, [d, int(total[i]), str(stage[i]), int(total[i] + pap[i]), int(total[i] + rng.integers(0, 2)), int(rng.integers(1, 40)), int(size[i]), int(5 * pap[i]) if pap[i] else None,
               1 if pap[i] else None, 1 if pap[i] else None, str(hist[i]), "low grade"])
wb.close()
with pd.ExcelWriter(os.path.join(F, "age.xlsx")) as xw:
    pd.DataFrame({"Pseudonym_ID": donors, "Alter_bei_Entnahme_Jahre": rng.integers(20, 80, n)}).to_excel(xw, sheet_name="Alter", index=False)
pd.DataFrame({"Patient_ID": donors, "Sex": rng.integers(0, 2, n)}).to_excel(os.path.join(F, "sex.xlsx"), index=False)

yaml.safe_dump({"runs": {"nkt": RUNS, "mac_reference": RUNS[:-1], "mac_projected": RUNS[-1:], "mac_af_learning": 1}, "excluded_donors": [donors[-1]], "donor_corrections": {}, "sex_overrides": {},
                "tissue_corrections": {}, "foxp3_artefact_samples": [f"R{RUNS[2]}_E{7:02d}"], "mac_not_evaluable_samples": [], "expected": {}}, open(os.path.join(F, "cohort.yml"), "w"))
yaml.safe_dump({"sex_sources": [{"path": os.path.join(F, "sex.xlsx"), "sheet": None, "columns": ["Patient_ID", "Sex"]}]}, open(os.path.join(F, "clinical_sources.yml"), "w"))
with open(os.path.join(OUT, "env.sh"), "w") as fh:
    for k, v in dict(FAP_DATA_ROOT=D, FAP_WORK_ROOT=W, FAP_COHORT=f"{F}/cohort.yml", FAP_CLINICAL_SOURCES=f"{F}/clinical_sources.yml", FAP_DECISIONS=f"{F}/decisions", FAP_REF_NKT_SPECTRA_DIR=F,
                     FAP_REF_NKT_THRESHOLDS=f"{F}/thresholds.csv", FAP_REF_CLINICAL_XLSX=f"{F}/spigelman.xlsx", FAP_REF_AGE_TABLE=f"{F}/age.xlsx", FAP_REF_MAC_SPECTRA_V3=f"{F}/V3.csv",
                     FAP_REF_MAC_SPECTRA_SL=f"{F}/SL.csv", FAP_REF_MAC_MARKER_FLUOROCHROME=f"{F}/marker_fluorochrome.csv", PYTHONHASHSEED="0", MPLBACKEND="Agg").items():
        fh.write(f'export {k}="{v}"\n')
print("synthetic data written to", OUT)
