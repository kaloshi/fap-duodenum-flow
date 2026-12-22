"""Names of readouts and populations in figures and tables (display layer; no calculation).

Stage tables keep their original German keys. Figure and table scripts call `activate()`: it renames the keys while tables are read
(label_keys.yml) and rewrites the visible text of matplotlib figures (`display`). `relabel_workbook` does the same for text cells of a workbook.
"""
import os
import re

import yaml

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "label_keys.yml"), encoding="utf-8") as _fh:
    KEYS = yaml.safe_load(_fh)["keys"]
_RX = re.compile("|".join(re.escape(k) for k in sorted(KEYS, key=len, reverse=True)))


def rename_keys(s):
    """Replace readout keys inside a string (longest first; idempotent)."""
    return _RX.sub(lambda m: KEYS[m.group(0)], s) if isinstance(s, str) and s else s


# visible text: (pattern, replacement), applied in this order
_ANZ = [
    (re.compile(r"IE-TRM(\s+)\(%(\s+)der(\s+)Population\)"), r"(% of\1IE-TRM)"),
    (re.compile(r"\[((?:gated|state|cluster)[^\]]*)\]", re.S), r"(\1)"),
    (re.compile(r"CD8(\s+)TRM(\s+)\(gated(\s+)CD69\+CD103\+\)"), r"CD8\1TRM\2(gated, not\3lineage-restricted)"),
    (re.compile(r"CD4(\s+)TRM(\s+)\(gated(\s+)CD69\+CD103\+\)"), r"CD4\1TRM\2(gated, not\3lineage-restricted)"),
    (re.compile(r"CD8(\s+)TRM(\s+)\(cluster-defined\)"), r"CD8\1Trm\2(cluster)"),
    (re.compile(r"(CD[48]\s+CD45RA)(?:\+|⁺)\s*RO(?:−|-|⁻)(?!\))(?!,\s*non)"), r"\1+ (CD45RO−), non-resident"),
    (re.compile(r"CD8(\s+)TRM,(\s+)gated"), r"CD8\1TRM\2(gated, not lineage-restricted)"),
    (re.compile(r"CD8(\s+)TRM(?!\s*\(gated)"), r"CD8\1Trm"),
    (re.compile(r"CD4(\s+)TRM(\s+)CD103"), r"CD4\1Trm\2CD103"),
    (re.compile(r"CD4(\s+)TRM(?!\s*\(gated)(?!\s+CD103)"), r"CD4\1Trm (cluster)"),
    (re.compile(r"F1 Gating-Populationen"), "F1 gated populations (not lineage-restricted)"),
    (re.compile(r"Q1:?(\s+)%(\s+)CD94\+(\s+)among(\s+)CD39\+(\s+)CD103high(?!\s+CD8)"), r"CD94+\1among\2CD39+\3CD103high\4CD8 Trm\5(%)"),
    (re.compile(r"Q1:?(\s+)%(\s+)CD94\+(\s+)unter(\s+)CD39\+(\s+)CD103high(?!\s+CD8)"), r"Q1: CD94+\1unter\2CD39+\3CD103high\4CD8 Trm\5(%)"),
]


def display(s):
    """Visible form of a label."""
    if not isinstance(s, str) or not s:
        return s
    for rx, rep in _ANZ:
        s = rx.sub(rep, s)
    return s


def activate():
    """Rename keys in every table read with pandas and rewrite matplotlib text of the running script."""
    import matplotlib.text as mt
    import pandas as pd
    read_csv, read_excel, set_text = pd.read_csv, pd.read_excel, mt.Text.set_text

    def rename(d):
        if isinstance(d, dict):
            return {k: rename(v) for k, v in d.items()}
        if isinstance(d, pd.DataFrame):
            d = d.rename(columns=rename_keys)
            for c in d.columns:
                if d[c].dtype == object:
                    d[c] = d[c].map(rename_keys)
        return d
    pd.read_csv = lambda *a, **k: rename(read_csv(*a, **k))
    pd.read_excel = lambda *a, **k: rename(read_excel(*a, **k))
    mt.Text.set_text = lambda self, s: set_text(self, display(s) if isinstance(s, str) else s)


NAMING_RULES = [
    "Naming rules",
    "(cluster) = cluster-defined lineage/sublineage; lineages and sublineages form a complete partition of each sample (100 %).",
    "CD8 Trm (cluster) = CD69+CD103+ cells of the CD8 lineage (assigned first); 'CD8 TRM (gated)' = threshold gate CD8α+ CD4− CD69+ CD103+ among all T cells.",
    "CD8 CD45RA+ (CD45RO−), non-resident = CD45RA+CD45RO− cells of the CD8 lineage that are not CD69+CD103+; CD4 analogous (after Treg).",
    "(gated, not lineage-restricted) = threshold-gated population (family F1) that can contain cells of several cluster sublineages; supplementary only.",
    "(state ...) = functional state across lineages (family F1); no NK/ILC statement.",
    "SUPPL_ sheets: family F1 (gated populations and states)."]


def relabel_workbook(src, dst, rules=True):
    """Copy a workbook with display names in all text cells and sheet names; numeric cells are unchanged."""
    import openpyxl
    wb = openpyxl.load_workbook(src)
    for ws in wb.worksheets:
        for row in ws.iter_rows():
            for c in row:
                if isinstance(c.value, str):
                    c.value = display(rename_keys(c.value))
        t = display(rename_keys(ws.title))
        if "F1 Gating" in ws.title:
            t = ("SUPPL_" + ws.title.split("_")[0] + "_F1_gated_states") if "_" in ws.title.split(" ")[0] else "SUPPL_F1_gated_states"
        ws.title = t[:31]
    if rules:
        ws = wb.create_sheet("00_names", 0)
        for r in NAMING_RULES:
            ws.append([r])
    wb.save(dst)


# ---------------- English names of readouts (key with unit -> name, unit) ----------------
UEB = [("ILC streng CD3−: ", "ILC (alternative CD3− criterion): "), ("CD11b+CD24+ HLA-DR-lo, SSC hoch (Eos-Verdacht)", "CD11b+CD24+ HLA-DRlo SSChi (eosinophil suspect)"),
       ("Makrophage reif, AF-hoch (Mf3/Mf4 nicht trennbar)", "mature macrophage, AF-high (Mf3/Mf4)"), ("Makrophage Mf3-artig (Vorbehalt)", "Mf3-like macrophage (caveat)"),
       ("(Vorbehalt)", "(caveat)"), ("Gedaechtnis", "memory"), ("geswitcht", "switched"),
       ("doppelt negativ", "double negative"), ("IgG nicht im Panel", "IgG not in panel"), ("naiv", "naive"), ("Plasmazelle", "plasma cell"),
       ("monozytennah", "monocyte-like"), ("nicht aufgeloest", "unresolved"), ("nicht zuordenbar", "unassigned"), ("Granulozyten", "granulocytes"),
       ("Gating-Herkunft offen", "gating origin open"), ("Kompartiment", "compartment"), ("Nicht-IE", "non-IE"), ("B-ähnlich", "B-like"), ("Linie: ", ""),
       ("IEL-artige", "IEL-like"), ("Anteil NKp44− CRTH2− an ILC", "NKp44− CRTH2− share of ILC"), ("gesamt", "total"), (" auf ", " on "), (" unter ", " among "),
       ("oder", "or"), ("AF hoch", "AF high"), ("AF niedrig", "AF low"), ("MZ-artig", "MZ-like")]
EINH = {"% T": "% of T cells", "% L3": "% of lymphocytes", "% CD3−": "% of CD3− cells", "% CD8 TRM": "% of CD8 TRM", "% CD8 Trm": "% of CD8 Trm (cluster)", "% Leukozyten": "% of leukocytes",
        "% Kompartiment": "% of compartment", "% Makrophagen": "% of macrophages", "%": "%"}


def en(t):
    for a, b in UEB:
        t = t.replace(a, b)
    return t


def name_einheit(k):
    if k.endswith(")") and " (" in k:
        n, u = k.rsplit(" (", 1)
        u = u[:-1]
        if u in EINH:
            n = {"CD8 TRM": "CD8 TRM (cluster-defined)", "CD8 Trm": "CD8 TRM (cluster-defined)", "CD8 TRM CD69+CD103+": "CD8 TRM (gated CD69+CD103+)",
                 "CD4 TRM CD69+CD103+": "CD4 TRM (gated CD69+CD103+)"}.get(n, n)
            return en(n), EINH[u]
    return en(k), ""
