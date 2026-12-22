# MSP_01 - Spigelman parameters x MAC readouts (exploratory; final assignment MS_10).
# Method as for the NK/T panel (SP_01).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("mac_spigelman"))
import os
import re
import glob
import numpy as np
import pandas as pd
import openpyxl
from scipy.stats import spearmanr, mannwhitneyu, kruskal

H = cfg.stage("mac_spigelman")
DATA = cfg.DATA
S2 = cfg.stage("mac_stage2")
KLINIK = cfg.ref("CLINICAL_XLSX")
MIN_CD45 = 500
MIN_NENNER = 20

# 1) sample -> donor/tissue from the names of the raw MAC files, compared with the NK/T sample list
zeilen = []
for r in cfg.runs("mac"):
    for f in sorted(glob.glob(os.path.join(DATA, f"MAC_Run_{r}", "D* Raw.fcs"))):
        b = os.path.basename(f)
        well = b.split(" ")[0]
        sp = re.search(r"ID(\d{4})", b).group(1)
        sp = cfg.donor(sp)
        ad = re.search(r"_(Ad[01])_", b).group(1)
        zeilen.append(dict(probe=f"R{r}_{well}", run=r, well=well, spender=sp, ad=ad))
PR = pd.DataFrame(zeilen).set_index("probe")
assert PR.index.is_unique
EXCLUDED = sorted(PR.index[PR.spender.isin(cfg.excluded_donors())])
PR.loc[EXCLUDED, ["run", "well", "ad"]].assign(gewebe=lambda d: d.ad.map({"Ad0": "normal", "Ad1": "Adenom"}), grund="patient excluded (local cohort file)").to_csv(os.path.join(H, "MSP_01_excluded_samples.csv"))
PR = PR.drop(index=EXCLUDED)
NK = pd.read_csv(os.path.join(cfg.stage("nkt_analysis"), "AN_02_proben.csv"), dtype={"spender": str})
NK["key"] = "R" + NK.run.astype(str) + "_D" + NK.well.str[1:]
NK["spender"] = NK.spender.str.zfill(4)
gem = NK[NK.key.isin(PR.index)]
abw = gem[(gem.spender.values != PR.loc[gem.key, "spender"].values) | (gem.ad.values != PR.loc[gem.key, "ad"].values)]
assert len(abw) == 0, abw
print(f"Zuordnung: {len(PR)} MAC-Wells, {len(gem)} wells shared with NK/T, deviations 0")
PR["gewebe"] = PR.ad.map({"Ad0": "normal", "Ad1": "Adenom"})

# 2) MS_10 per sample
D = pd.read_csv(os.path.join(S2, "MS_10_je_probe.csv"), keep_default_na=False, na_values=[""])
D["subset"] = D.subset.fillna("")
D = D[~D.probe.isin(EXCLUDED)].reset_index(drop=True)
assert set(D.probe) <= set(PR.index)
klein = D.groupby("probe").kleine_probe.first()
PR["kleine_probe"] = klein.reindex(PR.index)
PR["in_ms10"] = PR.index.isin(klein.index)
PR["einschluss"] = PR.in_ms10 & (PR.kleine_probe == False)
PR["grund"] = np.select([~PR.in_ms10, PR.kleine_probe == True],
                        ["nicht in MS_10", f"< {MIN_CD45} CD45+ (nur beschreibend)"], "")
PR.to_csv(os.path.join(H, "MSP_01_proben.csv"))
assert not PR[PR.einschluss].duplicated(["spender", "gewebe"]).any()

hl = D[D.ebene_tabelle == "hauptlinie"]
komp_n = hl.groupby(["probe", "komp"]).n_roh.sum().unstack(fill_value=0)
mak_n = hl[hl.hauptlinie == "Macrophages"].set_index("probe").n_roh
ZU = pd.read_csv(os.path.join(S2, "MS_10_zuordnung_feincluster.csv"))
ebene = ZU.groupby("subset").ebene.first()

W = {}
def add(bereich, metrik, name, s):
    W[(bereich, metrik, name)] = s

HL_TEST = ["B cells", "Plasma cells", "Macrophages", "Dendritic cells", "CD11b+CD24+ HLA-DR-lo, SSC hoch (Eos-Verdacht)", "Granulocytes", "NK/T"]
for h in HL_TEST:
    add("H", "L", h, hl[hl.hauptlinie == h].set_index("probe").pct_leukozyten)
for h in ["myeloid, nicht zuordenbar", "unassigned"]:
    add("H_beschreibend", "L", h, hl[hl.hauptlinie == h].set_index("probe").pct_leukozyten)
su = D[(D.ebene_tabelle == "subset") & D.subset.isin(ebene.index)]
for (k, h, s), g in su.groupby(["komp", "hauptlinie", "subset"]):
    g = g.set_index("probe")
    b = "S" if ebene[s].startswith("robust") else "S*"
    name = f"{h} | {s}"
    add(b, "L", name, g.pct_leukozyten)
    nk = komp_n[k].reindex(g.index)
    add(b, "K", name, g.pct_kompartiment.where(nk >= MIN_NENNER))
    if h == "Macrophages":
        add(b, "M", name, g.pct_makrophagen.where(mak_n.reindex(g.index) >= MIN_NENNER))
for h, k in [("Plasma cells", "B"), ("Macrophages", "Myeloid")]:
    g = hl[hl.hauptlinie == h].set_index("probe")
    add("V", "K", f"{h} / Kompartiment {k}", g.pct_kompartiment.where(komp_n[k].reindex(g.index) >= MIN_NENNER))
# sensitivity: plasma cells including the suspected CD45-negative category (MS_11)
M11 = pd.read_csv(os.path.join(S2, "MS_11_je_probe.csv")).set_index("probe")
PC_PLUS = 100 * (M11.pc_final_MS10 + M11.pc_cd45neg_verdacht) / M11.leukozyten_MS10

# 3) clinical data (identical to SP_01)
ws = openpyxl.load_workbook(KLINIK, read_only=True, data_only=True)["Spigelman"]
zz = list(ws.iter_rows(min_row=2, values_only=True))
K = pd.DataFrame([r for r in zz[1:] if r[0] is not None], columns=list(zz[0]))
K["ID"] = K["ID"].astype(str).str.strip().str.zfill(4)
assert K["ID"].str.fullmatch(r"\d{4}").all() and K["ID"].is_unique
zahl = lambda s: pd.to_numeric(s, errors="coerce")
pap = K[["Papille: Größe (mm)", "Papille: Pkt. Histologie", "Papille: Pkt. Dysplasie"]].notna().any(axis=1)
KP = pd.DataFrame({"spender": K["ID"], "P1_summe": zahl(K["Summe (ohne Papille)"]),
                   "P2_stadium_III_IV": K["Stadium (ohne Papille)"].isin(["III", "IV"]).astype(int),
                   "P3_summe_papille": zahl(K["Summe inkl. Papille"]), "P4_max_score": zahl(K["Max.-Score (berechnet o. Brief)"]),
                   "P5_anzahl_polypen": zahl(K["Anzahl Duodenalpolypen"]), "P6_groesse_mm": zahl(K["Größe max. (mm)"]),
                   "P7_papillenadenom": pap.astype(int)}).set_index("spender")
wsf = openpyxl.load_workbook(KLINIK, data_only=True)["Spigelman"]
gelb = set()
for r in range(3, wsf.max_row + 1):
    v = wsf.cell(r, 1).value
    if v is None:
        continue
    for c in range(1, wsf.max_column + 1):
        f = wsf.cell(r, c).fill
        if f is not None and f.fill_type and f.fgColor.rgb == "FFFFFF00":
            gelb.add(str(v).strip().zfill(4))
KP["annahme_gelb"] = KP.index.isin(gelb).astype(int)
sp_flow = sorted(PR[PR.einschluss].spender.unique())
KP.loc[KP.index.isin(sp_flow)].to_csv(os.path.join(H, "MSP_01_klinik_je_spender.csv"))
print(f"donors with flow data (included) {len(sp_flow)}, of these with Spigelman {int(KP.index.isin(sp_flow).sum())}; yellow {sorted(gelb & set(sp_flow))}")
PARAM = {"P1_summe": "spearman", "P2_stadium_III_IV": "mw", "P3_summe_papille": "spearman", "P4_max_score": "spearman",
         "P5_anzahl_polypen": "spearman", "P6_groesse_mm": "spearman", "P7_papillenadenom": "mw"}

def test(y, x, art):
    ok = np.isfinite(y) & np.isfinite(x); y, x = y[ok], x[ok]
    if art == "spearman":
        if len(y) < 10 or np.ptp(y) == 0 or np.ptp(x) == 0:
            return None
        r, p = spearmanr(x, y)
        return dict(n=len(y), n_a=np.nan, n_b=np.nan, effekt=float(r), median_a=np.nan, median_b=np.nan, p=float(p))
    a, b = y[x == 0], y[x == 1]
    if len(a) < 5 or len(b) < 5:
        return None
    p = mannwhitneyu(b, a, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue
    return dict(n=len(y), n_a=len(a), n_b=len(b), effekt=float(np.median(b) - np.median(a)), median_a=float(np.median(a)), median_b=float(np.median(b)), p=float(p))

E = PR[PR.einschluss]
def je_spender(s, gew):
    s = s.reindex(E.index)
    if gew == "Δ Adenom − normal":
        t = pd.DataFrame({"v": s, "sp": E.spender, "g": E.gewebe}).pivot(index="sp", columns="g", values="v").dropna()
        return t.Adenom - t.normal
    m = E.gewebe == gew
    return pd.Series(s[m].values, index=E.spender[m].values).dropna()

GEWEBE = ["Adenom", "normal", "Δ Adenom − normal"]
rows, werte, sens, runh = [], [], [], []
for (b, met, name), s in W.items():
    for gew in GEWEBE:
        v = je_spender(s, gew)
        for sp, x in v.items():
            werte.append(dict(bereich=b, metrik=met, endpunkt=name, gewebe=gew, spender=sp, wert=x))
        if gew != "Δ Adenom − normal":
            m = E.gewebe == gew; sv = s.reindex(E.index)[m]; rr = E.run[m]; ok = sv.notna()
            grp = [sv[ok & (rr == r)].values for r in sorted(rr[ok].unique())]
            grp = [g for g in grp if len(g) >= 2]
            pk = kruskal(*grp).pvalue if len(grp) >= 2 and np.ptp(np.concatenate(grp)) > 0 else np.nan
            runh.append(dict(bereich=b, metrik=met, endpunkt=name, gewebe=gew, n_proben=int(ok.sum()), kruskal_run_p=pk))
        if b == "H_beschreibend":
            continue
        kk = KP.reindex(v.index)
        for par, art in PARAM.items():
            t = test(v.values.astype(float), kk[par].values.astype(float), art)
            if t:
                rows.append(dict(bereich=b, metrik=met, endpunkt=name, gewebe=gew, parameter=par, test=art, **t))
            if par in ("P1_summe", "P5_anzahl_polypen"):
                for sname, maske in [("S3 ohne Annahme (gelb)", kk.annahme_gelb.values == 0), ("S4 ohne Spigelman 0", kk.P1_summe.values > 0)]:
                    t2 = test(v.values[maske].astype(float), kk[par].values[maske].astype(float), art)
                    if t2:
                        sens.append(dict(bereich=b, metrik=met, endpunkt=name, gewebe=gew, parameter=par, sensitivitaet=sname, n=t2["n"], effekt=t2["effekt"], p=t2["p"]))
                if (b, met, name) == ("H", "L", "Plasma cells"):
                    v2 = je_spender(PC_PLUS, gew)
                    t3 = test(v2.values.astype(float), KP.reindex(v2.index)[par].values.astype(float), art)
                    if t3:
                        sens.append(dict(bereich=b, metrik=met, endpunkt=name, gewebe=gew, parameter=par, sensitivitaet="PC inkl. CD45-neg. Verdacht (MS_11)", n=t3["n"], effekt=t3["effekt"], p=t3["p"]))
T = pd.DataFrame(rows)
T["familie"] = T.bereich + " | " + T.metrik + " | " + T.gewebe + " | " + T.parameter
T["q"] = T.groupby("familie").p.transform(lambda p: bh(p.values))
T["hauptfamilie"] = np.where((T.bereich == "H") & (T.metrik == "L") & (T.parameter == "P1_summe") & (T.gewebe == "Adenom"), "Hauptfamilie Adenom",
                    np.where((T.bereich == "H") & (T.metrik == "L") & (T.parameter == "P1_summe") & (T.gewebe == "normal"), "zweite Familie normal", ""))
RH = pd.DataFrame(runh)
T = T.merge(RH[["bereich", "metrik", "endpunkt", "gewebe", "kruskal_run_p"]], on=["bereich", "metrik", "endpunkt", "gewebe"], how="left")
T = T.sort_values(["p"]).reset_index(drop=True)
T.to_csv(os.path.join(H, "MSP_01_alle_tests.csv"), index=False)
pd.DataFrame(werte).to_csv(os.path.join(H, "MSP_01_werte_je_spender.csv"), index=False)
pd.DataFrame(sens).to_csv(os.path.join(H, "MSP_01_sensitivitaet.csv"), index=False)
RH.to_csv(os.path.join(H, "MSP_01_run_hinweis.csv"), index=False)
# descriptive: endpoints per tissue (values per donor) and Spigelman by run
WV = pd.DataFrame(werte)
BS = WV.groupby(["bereich", "metrik", "endpunkt", "gewebe"]).wert.agg(n="size", median="median", q25=lambda x: x.quantile(.25), q75=lambda x: x.quantile(.75), anteil_null=lambda x: (x == 0).mean()).reset_index()
BS.to_csv(os.path.join(H, "MSP_01_beschreibend.csv"), index=False)
SR = E.drop_duplicates("spender").assign(P1=lambda d: KP.reindex(d.spender).P1_summe.values).groupby("run").P1.agg(["size", "median", "min", "max"])
g = [KP.reindex(E[E.run == r].spender.unique()).P1_summe.dropna().values for r in sorted(E.run.unique())]
SR.to_csv(os.path.join(H, "MSP_01_spigelman_nach_run.csv"))
print("Spigelman (P1) by run:"); print(SR.to_string()); print(f"Kruskal P1 ~ Run: p = {kruskal(*g).pvalue:.3f}")
print(f"samples included {int(PR.einschluss.sum())} (adenoma {int((E.gewebe == 'Adenom').sum())}, normal {int((E.gewebe == 'normal').sum())}); donors with both {int((E.groupby('spender').size() == 2).sum())}")
print(f"tests {len(T)}, families {T.familie.nunique()}, sensitivity rows {len(sens)}")
pd.set_option("display.width", 250)
print("\nHauptfamilie / zweite Familie:")
print(T[T.hauptfamilie != ""][["hauptfamilie", "endpunkt", "n", "effekt", "p", "q", "kruskal_run_p"]].sort_values(["hauptfamilie", "p"]).round(4).to_string(index=False))
print("\nq < 0.10 (all families):")
print(T[T.q < 0.10][["bereich", "metrik", "gewebe", "parameter", "endpunkt", "n", "effekt", "p", "q"]].round(4).to_string(index=False))
print(f"\np < 0.05: {int((T.p < .05).sum())} of {len(T)} (expected under H0 ≈ {0.05 * len(T):.0f})")
