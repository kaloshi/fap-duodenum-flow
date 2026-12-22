# SP_00 - inputs of the Spigelman stage without excluded patients (excluded_donors in the local cohort file). Files of stage nkt_analysis stay unchanged.
# Rows of excluded samples are removed; AN_04_paare: pairs with an excluded sample are removed; other files are linked.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("nkt_spigelman"))
import os
import pandas as pd

H = cfg.stage("nkt_spigelman")
A = cfg.stage("nkt_analysis")
O = cfg.stage("nkt_spigelman_input")
EXCLUDED = cfg.excluded_samples(pd.read_csv(os.path.join(A, "AN_02_proben.csv"), dtype=str, keep_default_na=False))
pd.DataFrame({"probe": sorted(EXCLUDED), "grund": "patient excluded (local cohort file)"}).to_csv(os.path.join(H, "SP_00_excluded_samples.csv"), index=False)
FILTER = ["AN_02_proben.csv", "AN_03_anzahl_je_probe.csv", "AN_04_anteile_je_probe.csv", "AN_05_populationen_je_probe.csv", "AN_11_ilc_je_probe.csv",
          "AN_14_abundanz_je_probe.csv", "AN_15_kennwerte_je_probe.csv", "AN_24_je_probe.csv"]
VERWEIS = ["AN_01b_foxp3_proben.txt", "AN_04_ad0_ad1_cluster.csv", "AN_05_ad0_ad1_populationen.csv", "AN_08_zellen_sublinie.csv.gz",
           "AN_24_geschlecht_je_spender.csv", "AN_24_gmm_schwellen.csv"]
for f in FILTER:
    d = pd.read_csv(os.path.join(A, f), dtype=str, keep_default_na=False)
    e = d[~d.probe.isin(EXCLUDED)]
    open(os.path.join(O, f), "w").write(open(os.path.join(A, f)).readline() + "".join(open(os.path.join(A, f)).readlines()[1:][i] for i in range(len(d)) if d.probe.iloc[i] not in EXCLUDED))
    print(f"{f}: {len(d)} → {len(e)} rows (removed {len(d) - len(e)})")
d = pd.read_csv(os.path.join(A, "AN_04_paare.csv"), dtype=str, keep_default_na=False)
z = open(os.path.join(A, "AN_04_paare.csv")).readlines()
open(os.path.join(O, "AN_04_paare.csv"), "w").write(z[0] + "".join(z[1:][i] for i in range(len(d)) if not ({d.ad0.iloc[i], d.ad1.iloc[i]} & EXCLUDED)))
print(f"AN_04_paare.csv: {len(d)} → {int((~d.ad0.isin(EXCLUDED) & ~d.ad1.isin(EXCLUDED)).sum())} Paare")
for f in VERWEIS:
    ziel = os.path.join(O, f)
    if not os.path.lexists(ziel):
        os.symlink(os.path.join(A, f), ziel)
print("Verweise:", len(VERWEIS))
