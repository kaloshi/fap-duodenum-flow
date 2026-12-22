#!/usr/bin/env python3
"""Rule-based stand-in for the analyst decisions, for the synthetic test data only (with real data these decisions are made by a person, see docs/PIPELINE.md).

Usage: python auto_decisions.py start | metaclusters | fine
  start         copies config/decisions_example/ to $FAP_DECISIONS
  metaclusters  after MS_02: group of each metacluster = marker rule on the share of positive cells
  fine          after MS_06: fine cluster -> proposal of MS_06 (lineage, subset)
"""
import os
import shutil
import sys

import pandas as pd
import yaml

REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
sys.path.insert(0, os.path.join(REPO, "common"))
import fapcfg as cfg  # noqa: E402

DEC = os.environ["FAP_DECISIONS"]; step = sys.argv[1]
if step == "start":
    shutil.copytree(os.path.join(REPO, "config", "decisions_example"), DEC, dirs_exist_ok=True)
elif step == "metaclusters":
    S2 = cfg.stage("mac_stage2_reference"); D = pd.read_parquet(os.path.join(S2, "MS_00_eingang.parquet")); D["m"] = pd.read_csv(os.path.join(S2, "MS_02_cluster.csv.gz")).meta20.values
    P = D.groupby("m")[[c for c in D if c.startswith("pos_")]].mean()
    g = {int(m): "T/NK" if p["pos_Lineage"] >= .5 else "B" if p["pos_CD19"] >= .5 else "Plasma" if p["pos_CD138"] >= .5 else "Makrophagen" if p["pos_CD14"] >= .5
         else "Myeloid" if p["pos_HLA-DR"] >= .5 else "Granulozyten" if p["pos_CD16"] >= .5 else "unklar" for m, p in P.iterrows()}
    yaml.safe_dump({"groups": g}, open(os.path.join(DEC, "mac_metaclusters.yml"), "w"), allow_unicode=True); print(g)
else:
    print("fine clusters: labels of config/decisions_example/mac_fine_clusters.yml (assigned in rotation, without meaning)")
