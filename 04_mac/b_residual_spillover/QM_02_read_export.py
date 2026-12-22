# QM_02 - text export of the page -> K as JSON (eintraege quelle/ziel/k = entries source/target/k) and drawn regions (polygons).
# Text format of the page: "<run> | <target> - <source> | k = <k> | vorher <k0>" (with en dash); K[source, target] = k.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import json, re, sys
txt, aus = sys.argv[1], sys.argv[2]
E, A, NULL = [], [], []
for z in open(txt, encoding="utf-8"):
    m = re.search(r"\| (\S+) – (\S+) \| k = (\S+) \| vorher (\S+)", z)
    if m: E.append(dict(ziel=m[1], quelle=m[2], k=float(m[3]), k_ausgang=float(m[4]))); continue
    m = re.search(r"\| Artefakt (A\d+) \|(?: Farbe (\S+) \|)? x = (\S+), y = (\S+) \| Population ([^|]+?) \| Proben ([^|]+?) \| n = (\d+) \(([^)]*)\) \| asinh/6000 Polygon: ([^|]+)\|", z)
    if m:
        P = [[float(a), float(b)] for a, b in re.findall(r"\(([-\d.]+);([-\d.]+)\)", m[9])]
        kz = re.search(r"Korrektur beim Zeichnen: (.*)$", z.strip())
        korr = [dict(ziel=a, quelle=b, k=float(c)) for a, b, c in re.findall(r"(\S+?)–(\S+?) (-?[\d.]+)", kz[1])] if kz else []
        A.append(dict(id=m[1], farbe=m[2], x=m[3], y=m[4], population=m[5].strip(), proben=m[6].strip(), n=int(m[7]), n_je_run=m[8], polygon_asinh=P, korrektur_beim_zeichnen=korr)); continue
    m = re.search(r"Spektrum (\S+) unter der Nulllinie in (\d+) Detektor\(en\), min (\S+) %", z)
    if m: NULL.append(dict(marker=m[1], detektoren=int(m[2]), min_pct=float(m[3])))
json.dump(dict(quelle=txt, eintraege=E, artefakte=A, nulllinie_seite=NULL), open(aus, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print(f"{len(E)} entries, {len(A)} artefacts ({[len(a['polygon_asinh']) for a in A]} corners), {len(NULL)} spectra below zero → {aus}")
