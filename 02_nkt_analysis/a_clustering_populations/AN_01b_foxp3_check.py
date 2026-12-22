# AN_01b - find samples with the FOXP3 staining artefact: share of FOXP3+ among CD3+ analysis cells per sample,
# robust z over all samples; artefact = FOXP3+ > 50 % of T cells AND CXCR5+ or CD223+ > 5 x median ("all-positive" pattern;
# a high FOXP3 share alone with normal CXCR5/CD223 is not an artefact). Transfer the result to foxp3_artefact_samples in the local cohort file.
# Output: AN_01b_foxp3_je_probe.csv, AN_01b_foxp3_proben.txt (list for AN_24, SP_09, SP_11). R check: AN_R01b_foxp3.R
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("nkt_analysis"))
for _d in ['AN_01_zuordnung']: _os.makedirs(_d, exist_ok=True)
import glob, os
import numpy as np, pandas as pd, flowio
H = cfg.stage("nkt_analysis"); V = cfg.DATA
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
GRENZE, NMIN = 50.0, 300
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)
P = pd.read_csv(os.path.join(H, "AN_01_proben.csv")); rows = []
for p in P.itertuples():
    z = np.load(os.path.join(H, "AN_01_zuordnung", p.probe + ".npy")); F = lese(glob.glob(os.path.join(V, f"NK_Run_{p.run}_entmischt", "FCS", "FINAL_K", p.well + " *.fcs"))[0]).iloc[z[:, 0]]
    A = np.arcsinh(F / 6000); T = A.CD3 > CY["CD3"]
    rows.append(dict(probe=p.probe, ad=p.ad, spender=p.spender, n=len(F), n_T=int(T.sum()),
                     **{f"{m}_T%": 100 * (A[m][T] > CY[m]).mean() for m in ["FOXP3", "GranzymeB", "CXCR5", "CD223", "CD69", "CD103"]}))
R = pd.DataFrame(rows).set_index("probe"); X = R.filter(like="_T%")
z = (X - X.median()) / (1.4826 * (X - X.median()).abs().median()); R["max_robust_z"] = z.abs().max(1)
R["foxp3_artefakt"] = (R["FOXP3_T%"] > GRENZE) & ((R["CXCR5_T%"] > 5 * X["CXCR5_T%"].median()) | (R["CD223_T%"] > 5 * X["CD223_T%"].median()))
R.to_csv(os.path.join(H, "AN_01b_foxp3_je_probe.csv"))
liste = sorted(R.index[R.foxp3_artefakt & (R.n >= NMIN)])
open(os.path.join(H, "AN_01b_foxp3_proben.txt"), "w").write("\n".join(liste) + "\n")
pd.set_option("display.width", 220)
print(R.sort_values("FOXP3_T%", ascending=False).head(10).round(1).to_string())
print("median FOXP3_T%%: %.1f | artefact samples (>= %d cells): %s" % (R["FOXP3_T%"].median(), NMIN, ", ".join(liste)))
