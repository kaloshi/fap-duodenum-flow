# AV_76 - independent check (Python/flowio) of the FlowJo copies written by AV_75.
# For each copy: same number of events and same values as the AutoSpectral source (column by column), channel names/descriptions/ranges = template file,
#   keywords $DATE/$BTIM/$CYT/$SMNO/$WELLID = raw file. Usage: python AV_76_check_flowjo_copies.py <AutoSpectral FCS folder> <raw folder> <copy folder>
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import glob, os, sys
import numpy as np, flowio
ein, raw, aus = sys.argv[1:4]
V7 = flowio.FlowData(cfg.ref("NKT_TEMPLATE_FCS"), only_text=True).text
v7n = {V7[f"p{i}n"]: (V7[f"p{i}s"], V7[f"p{i}r"]) for i in range(1, int(V7["par"]) + 1)}
def lese(f):
    fc = flowio.FlowData(f, ignore_offset_error=True); n = int(fc.text["par"])
    return fc.text, [fc.text[f"p{i}n"] for i in range(1, n + 1)], np.reshape(np.asarray(fc.events, float), (-1, n))
fehler = 0
for f in sorted(glob.glob(os.path.join(ein, "*.fcs"))):
    k = os.path.join(aus, os.path.basename(f)[:-4] + " AS.fcs"); r = glob.glob(os.path.join(raw, os.path.basename(f)[:3] + " * Raw.fcs"))
    tq, nq, Q = lese(f); tk, nk, Kd = lese(k); tr = flowio.FlowData(r[0], only_text=True).text
    # mapping by description: template "CD45 : BUV395 - Area" <-> source name "CD45" (exceptions: spelling variants)
    ok = Q.shape == Kd.shape
    for j, n in enumerate(nk):
        s = tk[f"p{j+1}s"]
        if n in v7n:
            ok &= (s == v7n[n][0]) and (tk[f"p{j+1}r"] == v7n[n][1])
        q = n if n in nq else ("AF" if n == "AF-A" else None)
        if q is None:
            m = s.split(" : ")[0].replace(" ", "").replace("Granzme", "Granzyme").replace("Nkp", "NKp").replace("AndrogenR", "AndrogenR")
            m = {"CD294(CRTH2)": "CRTH2", "EstrogenRezeptor": "EstrogenR", "CD278": "CD278", "GranzymeB": "GranzymeB"}.get(m, m)
            q = m if m in nq else None
        ok &= q is not None and np.array_equal(Kd[:, j], Q[:, nq.index(q)].astype(np.float32).astype(float))
    for kw in ("date", "btim", "cyt", "smno", "wellid"):
        ok &= tk.get(kw) == tr.get(kw)
    print("OK    " if ok else "ERROR", os.path.basename(k), Kd.shape[0], "Ereignisse", tk.get("date"), tk.get("btim"), tk.get("wellid"))
    fehler += not ok
print(f"\n{fehler} ERRORS" if fehler else "\nall checks passed")
if fehler:
    raise SystemExit(1)
