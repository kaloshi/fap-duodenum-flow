# MH_01 - files for the manual live/dead gate:
# FlowJo copies of WS_F1_K1220V (names/channels as FlowJo_GATE2) with the extra channel CD45_Ihr_Gate (manual CD45 gate per event), and a workspace. Option --projected: run that is projected.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("mac_stage1_reference"))
import os, re, sys, glob, copy, datetime, urllib.parse, numpy as np, pandas as pd, flowio
from lxml import etree
V = cfg.DATA; A = cfg.stage("mac_base")
sys.path.insert(0, os.path.join(cfg.REPO, "04_mac", "a_unmixing")); from mac_functions import MK, FLUO
F = "WS_F1_K1220V"; FJ = "FlowJo_" + F; FLAG = "CD45_Ihr_Gate"
SNAP = cfg.ref("MAC_WSP_CD45")
GML = "http://www.isac-net.org/std/Gating-ML/v2.0/"; G = lambda t: "{%sgating}%s" % (GML, t); DT = lambda t: "{%sdatatypes}%s" % (GML, t); TR = lambda t: "{%stransformations}%s" % (GML, t)
E = pd.read_parquet(os.path.join(cfg.stage("mac_cd45"), "MC_01_ereignisse.parquet"), columns=["probe", "ev", "cd45_flowjo", "run"]); S1, RUNS, PROJECTED = cfg.mac_stage1(); E = E[E.cd45_flowjo & E.run.isin(RUNS)]
NAME = dict(zip(FLUO, MK)); NAME.update({"AF-A": "AF"})
def lies(f):
    fc = flowio.FlowData(f, ignore_offset_error=True); n = int(fc.text["par"])
    return fc, [fc.text[f"p{i}n"] for i in range(1, n + 1)], np.reshape(np.asarray(fc.events, dtype=np.float64), (-1, n))
# ---------- 1. copies
zeilen = []
for r in RUNS:
    for art, quelle, praef in (("gefaerbt", "FCS", "D"), ("ungefaerbt_haelfteB", "FCS_ungefaerbt_B", "F")):
        for g2 in sorted(glob.glob(os.path.join(V, f"MAC_Run_{r}_entmischt/FlowJo_GATE2/{art}/*.fcs"))):
            nm = os.path.basename(g2); w = nm[:3]
            neu = glob.glob(os.path.join(V, f"MAC_Run_{r}_entmischt/{quelle}/{F}/{w} *.fcs"))
            if len(neu) != 1: print("skipped (version missing):", r, nm); continue
            fg, ng, Dg = lies(g2); fk, nk, Dk = lies(neu[0])
            assert len(Dg) == len(Dk) and np.array_equal(Dg[:, ng.index("SSC-A")].astype(np.float32), Dk[:, nk.index("SSC-A")].astype(np.float32)), (r, nm)
            M = np.column_stack([Dk[:, nk.index(NAME.get(c, c))] for c in ng])
            flag = np.zeros(len(M))
            if art == "gefaerbt":
                ev = E[E.probe == f"R{r}_{w}"].ev.values; flag[ev] = 1.0
            M = np.column_stack([M, flag]); kn = ng + [FLAG]; ks = [fg.text.get(f"p{i}s", "") for i in range(1, len(ng) + 1)] + ["Ihr CD45-Gate (GATE2, je Ereignis)"]
            md = {k: v for k, v in fg.text.items() if k in ("cells", "cyt", "cytsn", "date", "btim", "exp", "op", "smno", "wellid", "src", "sys")}
            md.update({"autospectral_fassung": F, "autospectral_quelle": os.path.basename(neu[0]), "fil": nm})
            ziel = os.path.join(V, f"MAC_Run_{r}_entmischt/{FJ}/{art}/{nm}")
            if os.path.exists(ziel): raise SystemExit("already exists: " + ziel)
            os.makedirs(os.path.dirname(ziel), exist_ok=True)
            with open(ziel, "wb") as fh: flowio.create_fcs(fh, M.astype(np.float32).flatten().tolist(), kn, opt_channel_names=ks, metadata_dict=md)
            zeilen.append(dict(run=r, art=art, datei=nm, n=len(M), cd45_flag=int(flag.sum())))
Z = pd.DataFrame(zeilen); print(Z.groupby(["run", "art"]).agg(dateien=("datei", "size"), cd45=("cd45_flag", "sum")).to_string())
# ---------- 2. Workspace
t = etree.parse(SNAP); root = t.getroot()
def ns_el(tag, **att): e = etree.Element(tag); [e.set(k, v) for k, v in att.items()]; return e
for s in list(t.iter("Sample")):
    ds = s.find("DataSet"); f = urllib.parse.unquote(ds.get("uri").replace("file:", "")); r = int(re.search(r"MAC_Run_(\d)_entmischt", f).group(1))
    art = "gefaerbt" if "/gefaerbt/" in f else "ungefaerbt_haelfteB"; nm = os.path.basename(f); ziel = os.path.join(V, f"MAC_Run_{r}_entmischt/{FJ}/{art}/{nm}")
    if r not in RUNS or not os.path.exists(ziel): s.getparent().remove(s); continue
    ds.set("uri", "file:" + urllib.parse.quote(ziel))
    # keywords: number of parameters and new parameter
    kws = s.find("Keywords"); npar = None
    for k in kws:
        if k.get("name") == "$PAR": npar = int(k.get("value")); k.set("value", str(npar + 1))
    i = npar + 1
    for kn_, kv in ((f"$P{i}N", FLAG), (f"$P{i}S", "Ihr CD45-Gate (GATE2, je Ereignis)"), (f"$P{i}R", "2"), (f"$P{i}B", "32"), (f"$P{i}E", "0,0")):
        kws.append(ns_el("Keyword", name=kn_, value=kv))
    tr = s.find("Transformations"); lin = copy.deepcopy([x for x in tr if x.tag == TR("linear")][0]); lin.set(TR("minRange"), "0"); lin.set(TR("maxRange"), "2")
    lin.find(DT("parameter")).set(DT("name"), FLAG); tr.append(lin)
    # gates: remove the CD45 polygon (other scale), attach singlets to the root, CD45 gate -> rectangle on the flag channel
    sn = s.find("SampleNode"); sub = sn.find("Subpopulations"); top = sub.find("Population")
    sing = top.find("Subpopulations/Population"); assert sing.get("name") == "Singlets"
    gs = sing.find("Gate"); gs.attrib.pop(G("parent_id"), None); sub.remove(top); sub.append(sing)
    sc = sing.find("Subpopulations/Population"); assert sc.get("name") == "Single Cells"
    leu = sc.find("Subpopulations/Population")
    if art == "gefaerbt":
        assert leu.get("name") == "Leukozyten CD45+"; leu.set("name", "CD45+ Ihr Gate"); leu.set("count", "0")
        rg = leu.find("Gate")[0]
        for d in rg.findall(G("dimension")): rg.remove(d)
        d = etree.SubElement(rg, G("dimension")); d.set(G("min"), "0.5"); d.set(G("max"), "1.5"); fd = etree.SubElement(d, DT("fcs-dimension")); fd.set(DT("name"), FLAG)
        ax = {a.get("dimension"): a for a in sc.find("Graph").findall("Axis")}; ax["x"].set("name", FLAG); ax["y"].set("name", "SSC-A")
        ax2 = {a.get("dimension"): a for a in leu.find("Graph").findall("Axis")}; ax2["x"].set("name", "[LD UV455 ]-A"); ax2["y"].set("name", "SSC-A")
    else:
        if leu is not None: leu.getparent().remove(leu)
        ax = {a.get("dimension"): a for a in sc.find("Graph").findall("Axis")}; ax["x"].set("name", "[LD UV455 ]-A"); ax["y"].set("name", "SSC-A")
ids = {s.find("DataSet").get("sampleID") for s in t.iter("Sample")}
for sr in list(root.iter("SampleRef")):
    if sr.get("sampleID") not in ids: sr.getparent().remove(sr)
for gn in list(root.iter("GroupNode")):
    m_ = re.match(r"MAC Run (\d) ", gn.get("name", ""))
    if m_ and int(m_.group(1)) not in RUNS: gn.getparent().remove(gn)
ts = datetime.datetime.now().strftime("%Y%m%d_%H%M"); out = os.path.join(V, f"FlowJo/MAC_runs_{'-'.join(map(str, RUNS))}_{F}_live_gate_{ts}.wsp")
os.makedirs(os.path.dirname(out), exist_ok=True)
if os.path.exists(out): raise SystemExit("already exists")
root.set("nonAutoSaveFileName", "file:" + out); t.write(out, xml_declaration=True, encoding="UTF-8")
Z.to_csv(out.replace(".wsp", "_kopien.csv"), index=False); print("WSP:", out, "| samples:", len(ids))
