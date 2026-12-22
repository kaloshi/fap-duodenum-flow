# ADD_06 - MAC panel: fraction of dead events per acquisition run (descriptive). Dead = flag of MH_02 (reference runs: gate "LD"; projected run: outside "viable").
# Per run: pooled fraction (unweighted) and median of the sample fractions, for (a) all events of the event set and (b) events inside the manual CD45 gate.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import os
import pandas as pd
S1 = cfg.stage("mac_stage1"); OUT = os.path.join(cfg.stage("additional"), "mac_dead_fraction"); os.makedirs(OUT, exist_ok=True)
E = pd.read_parquet(os.path.join(S1, "MK_01_ereignisse.parquet"), columns=["probe", "run", "cd45_flowjo"])
D = pd.read_parquet(os.path.join(S1, "MH_02_ld_ereignisse.parquet")); assert len(D) == len(E) and (D.probe.values == E.probe.values).all()
E["ld"] = D.ld.values.astype(bool)
keep = set(pd.read_csv(os.path.join(cfg.stage("mac_stage2"), "MS_10_je_probe.csv"), usecols=["probe"]).probe) - set(pd.read_csv(os.path.join(cfg.stage("mac_spigelman"), "MSP_01_excluded_samples.csv")).probe)
E = E[E.probe.isin(keep)]
R = []
for basis, e in (("alle Ereignisse", E), ("CD45-Gate", E[E.cd45_flowjo.astype(bool)])):
    jp = e.groupby(["run", "probe"]).ld.mean() * 100
    for r, g in e.groupby("run"):
        R.append(dict(basis=basis, run=int(r), proben=int(jp.loc[r].size), gepoolt_pct=100 * g.ld.mean(), median_je_probe_pct=float(jp.loc[r].median())))
R = pd.DataFrame(R); R.to_csv(os.path.join(OUT, "ADD_06_dead_fraction.csv"), index=False); print(R.round(2).to_string(index=False))
