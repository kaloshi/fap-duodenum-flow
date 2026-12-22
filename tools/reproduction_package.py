#!/usr/bin/env python3
"""Reproduction package: everything that is needed besides the original raw FCS files to repeat the original analysis, plus the expected result tables.

The package contains data derived from individual samples. It is made locally by the working group, handed over together with the raw FCS files, and NEVER put into the repository.

  build   <package> <nkt_workspace.wsp> [...]   collect the inputs named by the FAP_* variables (config/paths.example.env) and the results below FAP_WORK_ROOT
  check   <package> <raw data folder>           are all raw FCS files and all files of the package present and unchanged (SHA-256)?
  compare <package> <work folder> [prefix ...]  compare the recalculated tables with the expected ones (relative tolerance 1e-9, missing values must be missing in both); prefix = stage folder

Content: env.sh (sets all variables), RAW_FCS.csv (raw files with checksum), PACKAGE_FILES.csv, inputs/ (spectra, thresholds, template files, FlowJo workspaces with the manual gates),
local/ (cohort, decisions, settings), clinical/ (only the columns that are read), stored/ (MAC clusters, UMAP coordinates), expected/ (result tables per stage).
Exit code 0 = complete or equal.
"""
import copy
import glob
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import numpy as np
import pandas as pd

STORED = ["mac_stage1_reference", "mac_stage2_reference", "mac_projection"]   # clusters calculated on two platforms, see docs/REPRODUCE.md
EXPECTED = ["nkt_gating", "nkt_artefacts", "nkt_analysis", "nkt_bcells", "nkt_final", "nkt_spigelman", "mac_unmixing", "mac_cd45", "mac_stage1", "mac_stage2", "mac_spigelman", "mac_adenoma",
            "spigelman_groups", "additional"]
CODE = re.compile(r"[A-Z][A-Z0-9]*_R?\d+[a-z]?(?![a-z0-9])")   # script code at the start of a file name
ORDER = "equal, rows in another order"
TABLES = (".csv", ".csv.gz", ".parquet")
FILES = {"NKT_THRESHOLDS": "inputs/nkt_thresholds.csv", "NKT_TEMPLATE_FCS": "inputs/template_nkt.fcs", "MAC_TEMPLATE_FCS": "inputs/template_mac.fcs", "MAC_SPECTRA_V3": "inputs/mac_spectra_V3.csv",
         "MAC_SPECTRA_SL": "inputs/mac_spectra_SL.csv", "MAC_MARKER_FLUOROCHROME": "inputs/mac_marker_fluorochrome.csv", "MAC_WSP_CD45": "inputs/workspaces/mac_cd45_gate.wsp",
         "MAC_WSP_LD": "inputs/workspaces/mac_dead_cell_gate.wsp", "MAC_WSP_PROJECTED": "inputs/workspaces/mac_live_gate_projected.wsp"}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def tree(d):
    return sorted(os.path.relpath(os.path.join(a, f), d) for a, _, fs in os.walk(d, followlinks=True) for f in fs)


def raw_files(cfg):
    """Raw FCS files of all runs of the cohort file and the instrument export of the MAC runs, relative to the data folder."""
    out = [f for p, k in (("NK", "nkt"), ("MAC", "mac")) for r in cfg.runs(k) for f in glob.glob(os.path.join(cfg.data(), f"{p}_Run_{r}", "*.fcs"))]
    g = os.environ.get("FAP_MAC_WLSM_RUN_GLOB", "*_{r}[ _]MAC*")
    for r in cfg.runs("mac"):
        out += glob.glob(os.path.join(cfg.data(), "MAC_WLSM_Sony", g.format(r=r), "**", "*WLSM.fcs"), recursive=True)
    return sorted({os.path.relpath(f, cfg.data()) for f in out})


# ---------------------------------------------------------------- clinical tables: only the columns that the scripts read
def clinical(cfg, P):
    import openpyxl
    import yaml
    C = os.path.join(P, "clinical"); os.makedirs(C)
    need = [z.strip() for z in ("ID;Summe (ohne Papille);Stadium (ohne Papille);Summe inkl. Papille;Max.-Score (berechnet o. Brief);Anzahl Duodenalpolypen;Größe max. (mm);Papille: Größe (mm);"
                                "Papille: Pkt. Histologie;Papille: Pkt. Dysplasie;Histologie;Dysplasie").split(";")]
    src = openpyxl.load_workbook(cfg.ref("CLINICAL_XLSX"), data_only=True)["Spigelman"]; head = {src.cell(2, c).value: c for c in range(1, src.max_column + 1)}
    wb = openpyxl.Workbook(); ws = wb.active; ws.title = "Spigelman"; ws.cell(1, 1, "Spigelman table, reduced to the columns that are read")
    for j, n in enumerate(need, 1):
        ws.cell(2, j, n)
    z = 2
    for r in range(3, src.max_row + 1):
        if src.cell(r, 1).value is None:
            continue
        z += 1; yellow = [src.cell(r, c) for c in range(1, src.max_column + 1)]; yellow = [c for c in yellow if c.fill is not None and c.fill.fill_type and c.fill.fgColor.rgb == "FFFFFF00"]
        for j, n in enumerate(need, 1):
            v = src.cell(r, head[n]).value; ws.cell(z, j, str(v).strip().zfill(4) if n == "ID" else v)
        if yellow:   # a mark in any column marks the record as imputed
            ws.cell(z, 1).fill = copy.copy(yellow[0].fill)
    with tempfile.TemporaryDirectory() as t:   # tidyxl cannot read files written by openpyxl, therefore saved again with LibreOffice
        wb.save(os.path.join(t, "spigelman.xlsx")); so = shutil.which("soffice") or shutil.which("libreoffice")
        if not so:
            raise SystemExit("LibreOffice (soffice) is needed to write the reduced clinical table")
        subprocess.run([so, f"-env:UserInstallation=file://{t}/profile", "--headless", "--convert-to", "xlsx", "--outdir", C, os.path.join(t, "spigelman.xlsx")], check=True, stdout=subprocess.DEVNULL)
    a = pd.read_excel(cfg.ref("AGE_TABLE"), sheet_name="Alter", dtype=str, usecols=["Pseudonym_ID", "Alter_bei_Entnahme_Jahre"]); a.to_excel(os.path.join(C, "age.xlsx"), sheet_name="Alter", index=False)
    S = []
    for i, q in enumerate(cfg.clinical_sources()["sex_sources"], 1):
        c = list(q["columns"]); x = pd.read_excel(q["path"], sheet_name=q.get("sheet") or 0, usecols=c, dtype=str); x = x[c] if isinstance(c[0], str) else x
        x.columns = ["Patient_ID", "Sex"]; x.to_excel(os.path.join(C, f"sex_{i}.xlsx"), index=False); S.append(dict(path=f"sex_{i}.xlsx", sheet=None, columns=["Patient_ID", "Sex"]))
    with open(os.path.join(C, "clinical_sources.yml"), "w") as fh:
        yaml.safe_dump(dict(sex_sources=S), fh)


def build(P, wsps):
    import fapcfg as cfg
    if os.path.exists(P):
        raise SystemExit("the package folder exists already; give a new one")
    repo = os.path.realpath(cfg.REPO)
    if os.path.realpath(P).startswith(repo + os.sep):
        raise SystemExit("the package must not be inside the repository")
    if not wsps:
        raise SystemExit("give the FlowJo workspace(s) with the manual NK/T gates")
    miss = [w for w in wsps if not os.path.isfile(w)] + [k for k in FILES if not os.path.isfile(cfg.ref(k))]
    if miss:
        raise SystemExit(f"missing inputs: {miss}")
    put = lambda a, b: (os.makedirs(os.path.dirname(os.path.join(P, b)), exist_ok=True), shutil.copyfile(a, os.path.join(P, b)))
    for k, v in FILES.items():
        put(cfg.ref(k), v)
    for s in ("V7", "G2P2"):
        put(os.path.join(cfg.ref("NKT_SPECTRA_DIR"), s + ".csv"), f"inputs/nkt_spectra/{s}.csv")
    for i, w in enumerate(wsps, 1):
        put(w, f"inputs/workspaces/nkt/nkt_gates_{i}.wsp")
    put(os.environ.get("FAP_COHORT") or os.path.join(repo, "config", "cohort.yml"), "local/cohort.yml")
    put(os.environ.get("FAP_SETTINGS") or os.path.join(repo, "config", "settings.yml"), "local/settings.yml")
    D = os.environ.get("FAP_DECISIONS") or os.path.join(repo, "config", "decisions")
    for f in glob.glob(os.path.join(D, "*.yml")):
        put(f, "local/decisions/" + os.path.basename(f))
    clinical(cfg, P)
    for k in STORED:
        d = cfg.stage(k, create=False)
        for f in tree(d):
            if not f.endswith(".log"):   # with the figures: MP1_06 takes them over
                put(os.path.join(d, f), f"stored/{cfg.STAGES[k]}/{f}")
    for f in ("AN_08_umap_punkte.csv.gz", "AN_12_lin_cd3neg_zellen.csv.gz"):
        put(os.path.join(cfg.stage("nkt_analysis"), f), f"stored/{cfg.STAGES['nkt_analysis']}/{f}")
    codes = {m.group(0) for d in os.walk(repo) for f in d[2] if (m := CODE.match(f)) and f.endswith((".py", ".R"))}   # e.g. AN_08; tables of other origin are not expected
    for k in EXPECTED:
        d = cfg.stage(k, create=False)
        if not os.path.isdir(d) or not tree(d):
            print(f"note: no tables of stage {cfg.STAGES[k]}, it cannot be compared"); continue
        for f in tree(d):
            m = CODE.match(os.path.basename(f))
            if f.endswith(TABLES) and ".bak" not in f and (m is None or m.group(0) in codes) and os.path.exists(os.path.join(d, f)) and not f.startswith("gating_example"):   # ADD_10 is started by hand
                put(os.path.join(d, f), f"expected/{cfg.STAGES[k]}/{f}")
    env = ['# Variables for the original analysis. Usage: set FAP_DATA_ROOT, FAP_WORK_ROOT and FAP_PYTHON first, then  . <package>/env.sh', 'P="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"',
           'export FAP_COHORT="$P/local/cohort.yml" FAP_SETTINGS="$P/local/settings.yml" FAP_DECISIONS="$P/local/decisions" FAP_CLINICAL_SOURCES="$P/clinical/clinical_sources.yml"',
           'export FAP_REF_CLINICAL_XLSX="$P/clinical/spigelman.xlsx" FAP_REF_AGE_TABLE="$P/clinical/age.xlsx" FAP_REF_NKT_SPECTRA_DIR="$P/inputs/nkt_spectra"']
    env += [f'export FAP_REF_{k}="$P/{v}"' for k, v in FILES.items()] + [f"export FAP_MAC_WLSM_RUN_GLOB='{os.environ.get('FAP_MAC_WLSM_RUN_GLOB', '*_{r}[ _]MAC*')}'", "export PYTHONHASHSEED=0"]
    with open(os.path.join(P, "env.sh"), "w") as fh:
        fh.write("\n".join(env) + "\n")
    R = raw_files(cfg); print(f"checksums of {len(R)} raw files ...", flush=True)
    pd.DataFrame([dict(file=f, bytes=os.path.getsize(os.path.join(cfg.data(), f)), sha256=sha(os.path.join(cfg.data(), f))) for f in R]).to_csv(os.path.join(P, "RAW_FCS.csv"), index=False)
    pd.DataFrame([dict(file=f, bytes=os.path.getsize(os.path.join(P, f)), sha256=sha(os.path.join(P, f))) for f in tree(P)]).to_csv(os.path.join(P, "PACKAGE_FILES.csv"), index=False)
    print("package written. It contains data of individual samples: hand it over on a secured way only, never publish it.")
    return 0


def check(P, raw):
    bad = 0
    for lst, base in (("PACKAGE_FILES.csv", P), ("RAW_FCS.csv", raw)):
        L = pd.read_csv(os.path.join(P, lst)); st = []
        for r in L.itertuples():
            f = os.path.join(base, r.file); st.append("missing" if not os.path.isfile(f) else "size differs" if os.path.getsize(f) != r.bytes else "checksum differs" if sha(f) != r.sha256 else "ok")
        L["status"] = st; print(f"{lst}: {(L.status == 'ok').sum()} of {len(L)} files ok"); w = L[L.status != "ok"]; bad += len(w)
        if len(w):
            print(w[["file", "status"]].to_string(index=False))
    print("CHECK PASSED" if not bad else f"CHECK FAILED: {bad} files"); return int(bad > 0)


def equal(a, b):
    """'' if two tables are equal, otherwise the reason. Row order counts, except that both tables are sorted if only the order differs."""
    if list(a.columns) != list(b.columns):
        return "columns differ: " + ", ".join(map(str, set(a.columns) ^ set(b.columns)))[:150]
    if len(a) != len(b):
        return f"number of rows: expected {len(a)}, found {len(b)}"
    num = [c for c in a if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]) and a[c].dtype != bool]; txt = [c for c in a if c not in num]
    a, b = a.copy(), b.copy()
    for x in (a, b):   # folders of the computer do not count
        for c in txt:
            x[c] = x[c].astype(str).str.replace(r"^.*/(?=(?:NK|MAC)_Run_\d)", "", regex=True)
    note = ""
    same = lambda: all((a[c].astype(str).values == b[c].astype(str).values).all() for c in txt)
    if not same():
        a, b = (x.sort_values(txt, key=lambda s: s.astype(str), kind="stable").reset_index(drop=True) for x in (a, b))
        if not same():
            return "text differs"
        note = ORDER
    for c in num:
        u, v = a[c].values.astype(float), b[c].values.astype(float)
        if (np.isnan(u) != np.isnan(v)).any():
            return f"missing values differ: {c}"
        k = np.isfinite(u) & np.isfinite(v)
        if (u[~k & ~np.isnan(u)] != v[~k & ~np.isnan(u)]).any() or (k.any() and (np.abs(u[k] - v[k]) > 1e-9 * np.maximum(np.abs(u[k]), 1)).any()):
            return f"values differ: {c}, largest difference {np.abs(u[k] - v[k]).max():.3g}"
    return note


def compare(P, W, prefix):
    import fapcfg  # noqa: F401 (pandas.read_csv with the current names)
    E = os.path.join(P, "expected"); rd = lambda f: pd.read_parquet(f) if f.endswith("parquet") else pd.read_csv(f, low_memory=False); out = []
    for f in tree(E):
        if prefix and not any(f.startswith(p) for p in prefix):
            continue
        n = os.path.join(W, f)
        try:
            r = "not calculated" if not os.path.isfile(n) else "same file, no comparison" if os.path.samefile(os.path.join(E, f), n) else equal(rd(os.path.join(E, f)), rd(n))
        except pd.errors.EmptyDataError:
            r = "" if os.path.getsize(os.path.join(E, f)) == os.path.getsize(n) else "empty table"
        out.append(dict(stage=f.split("/")[0], table=f, result=r or "equal"))
    D = pd.DataFrame(out)
    if D.empty:
        raise SystemExit("no expected tables found for this selection")
    D.to_csv(os.path.join(W, "comparison_with_expected.csv"), index=False)
    print(D.assign(equal=D.result.str.startswith("equal")).groupby("stage")["equal"].agg(["sum", "size"]).rename(columns={"sum": "equal", "size": "tables"}).to_string()); w = D[D.result != "equal"]
    if len(w):
        print(w[["table", "result"]].to_string(index=False))
    n = int((~D.result.str.startswith("equal")).sum())
    print(f"ALL {len(D)} TABLES EQUAL" if not n else f"{n} of {len(D)} tables differ or are missing"); return int(n > 0)


if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) < 3 or a[0] not in ("build", "check", "compare"):
        raise SystemExit(__doc__)
    sys.exit(build(a[1], a[2:]) if a[0] == "build" else check(a[1], a[2]) if a[0] == "check" else compare(a[1], a[2], a[3:]))
