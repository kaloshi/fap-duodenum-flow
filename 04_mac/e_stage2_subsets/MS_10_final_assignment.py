# MS_10 - final assignment of the fine clusters (analyst decision file mac_fine_clusters.yml).
# It replaces the rule-based labels of MS_06 after comparison of the marker profiles with the literature.
# Outputs: MS_10_zuordnung_feincluster.csv, MS_10_zellen.csv.gz, MS_10_je_probe.csv, MS_10_gepoolt.csv, MS_10_haeufigkeiten.xlsx, Abbildungen/MS_10_*.png
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("mac_stage2_reference"))
for _d in ['Abbildungen']: _os.makedirs(_d, exist_ok=True)
import os, numpy as np, pandas as pd
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from stage2_tables import abbildungen, haeufigkeiten
os.chdir(cfg.stage("mac_stage2_reference")); os.makedirs("Abbildungen", exist_ok=True)

# ---------- 1. Fine cluster -> (lineage, subset, level, note): analyst decision file
ZU = {f: (d["lineage"], d["subset"], d["level"], d["note"] or "") for f, d in cfg.decision("mac_fine_clusters.yml")["fine_clusters"].items()}
L6 = pd.read_csv("MS_06_feincluster_labels.csv")
assert set(L6.fein) == set(ZU), (set(L6.fein) ^ set(ZU))
Z = pd.DataFrame([dict(fein=f, hauptlinie=h, subset=s, ebene=e, hinweis=k) for f, (h, s, e, k) in ZU.items()]).merge(
    L6[["fein", "komp", "n", "subset", "top_probe_pct", "gross_pct"]].rename(columns={"subset": "subset_MS06"}), on="fein")
Z.to_csv("MS_10_zuordnung_feincluster.csv", index=False)

# ---------- 2. cells
C = pd.read_csv("MS_06_zellen.csv.gz")
D = pd.read_parquet("MS_00c_eingang.parquet"); assert (D.probe.values == C.probe.values).all() and (D.ev.values == C.ev.values).all()
C["n_cd45_probe"] = D.n_cd45_probe.values
C = C.rename(columns={"subset": "subset_MS06", "hauptlinie": "hauptlinie_MS06"})
C["hauptlinie"] = C.hauptlinie_MS06; C["subset"] = C.subset_MS06; C["ebene"] = "Nenner/unveraendert"
m = C.fein.notna(); C.loc[m, "hauptlinie"] = C.loc[m, "fein"].map(lambda f: ZU[f][0]); C.loc[m, "subset"] = C.loc[m, "fein"].map(lambda f: ZU[f][1]); C.loc[m, "ebene"] = C.loc[m, "fein"].map(lambda f: ZU[f][2])
C.loc[C.komp == "Granulozyten", "subset"] = "Granulozyten (CD16+ CD11b+; Gating-Herkunft offen)"
assert (C.fein.notna() == C.komp.isin(["B", "Myeloid"])).all()
C[["probe", "ev", "run", "gewicht", "komp", "meta20", "fein", "hauptlinie", "subset", "ebene"]].to_csv("MS_10_zellen.csv.gz", index=False)

# ---------- 3. Frequencies per sample (weighted)
H, klein, alle_p = haeufigkeiten(C)
H.to_csv("MS_10_je_probe.csv", index=False)
# pooled values and distribution over samples (only samples >= 500 CD45+)
gs = H[~H.kleine_probe]
P = gs.groupby(["ebene_tabelle", "komp", "hauptlinie", "subset"]).agg(
    proben=("probe", "nunique"), median_pct_leuko=("pct_leukozyten", "median"), q25_pct_leuko=("pct_leukozyten", lambda x: x.quantile(.25)),
    q75_pct_leuko=("pct_leukozyten", lambda x: x.quantile(.75)), median_pct_komp=("pct_kompartiment", "median"), median_pct_mac=("pct_makrophagen", "median"),
    proben_mit_null=("n_roh", lambda x: int((x == 0).sum()))).reset_index()
pool = pd.concat([C.groupby(["komp", "hauptlinie", "subset"]).gewicht.sum().rename("n_gew_gepoolt").reset_index(),
                  C.groupby(["komp", "hauptlinie"]).gewicht.sum().rename("n_gew_gepoolt").reset_index().assign(subset="")], ignore_index=True)
pool["pct_leuko_gepoolt"] = 100 * pool.n_gew_gepoolt / C.gewicht.sum()
P = P.merge(pool, on=["komp", "hauptlinie", "subset"], how="left")
eb = Z.groupby("subset").ebene.first(); P["ebene"] = P.subset.map(eb).fillna("")
P.to_csv("MS_10_gepoolt.csv", index=False)
with pd.ExcelWriter("MS_10_haeufigkeiten.xlsx") as xw:
    pd.DataFrame({"Hinweis": ["MAC panel, version WS_F1_K1220V. Final assignment of the fine clusters (post hoc, after comparison with the literature).",
                              "Weighted. Denominator leukocytes = all cells of the stage-2 input incl. T/NK. Samples < 500 CD45+ descriptive only (kleine_probe).",
                              "ebene: robust = lineage/subset reliable; beschreibend = descriptive, no biological interpretation. The suspected-eosinophil group is not a macrophage category.",
                              "Sample identifiers are internal codes."]}).to_excel(xw, sheet_name="README", index=False)
    Z.to_excel(xw, sheet_name="Zuordnung", index=False); P.to_excel(xw, sheet_name="Zusammenfassung", index=False)
    H[H.ebene_tabelle == "hauptlinie"].to_excel(xw, sheet_name="je_Probe_Hauptlinie", index=False); H[H.ebene_tabelle == "subset"].to_excel(xw, sheet_name="je_Probe_Subset", index=False)

# ---------- 4. Figures (UMAP coordinates from MS_06)
abbildungen(C, D, H, Z, "reference runs")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
print("samples:", len(alle_p), "of these small:", int(klein.sum()))
print(P[P.ebene_tabelle == "subset"][["komp", "hauptlinie", "subset", "ebene", "proben", "median_pct_leuko", "q25_pct_leuko", "q75_pct_leuko", "median_pct_komp", "median_pct_mac", "proben_mit_null", "pct_leuko_gepoolt"]].round(2).to_string(index=False))
print(P[P.ebene_tabelle == "hauptlinie"][["komp", "hauptlinie", "proben", "median_pct_leuko", "q25_pct_leuko", "q75_pct_leuko", "pct_leuko_gepoolt"]].round(2).to_string(index=False))
