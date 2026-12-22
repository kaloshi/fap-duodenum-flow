#!/usr/bin/env python3
"""Pre-publication check: the repository may contain code, configuration templates and documentation only.

Scans every file below the repository folder (file names and contents, including HTML) for
  1. data files (FCS, workspaces, tables, images, Parquet/NumPy, archives, ...), system files, unknown file types,
     CSV files with data rows, HTML files with embedded data;
  2. sample codes (run + well) and donor-code patterns;
  3. absolute paths with user or drive names;
  4. e-mail addresses;
  5. numbers and words that look like results (a reader must still look through texts and figures; the patterns find typical cases only): directions, fixed counts, p/q values other than significance levels, correlation coefficients, sample sizes, percentages with decimals
     in documentation;
  6. calendar dates and time stamps (history belongs to the version control system);
  7. private terms (names, real codes) from a LOCAL list: file given by CHECK_PUBLIC_TERMS (keep it outside the repository), one term per line.

Usage:  CHECK_PUBLIC_TERMS=/local/private_terms.txt python tools/check_public.py [repository folder]      exit code 0 = no findings
Justified exceptions are listed in EXCEPTIONS (file, category, pattern, reason).
"""
import os
import re
import sys

ROOT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), ".."))
SELF = os.path.abspath(__file__)

TEXT = {".py", ".r", ".sh", ".md", ".txt", ".yml", ".yaml", ".json", ".cff", ".env", ".html", ".csv", ".bib", ".gitignore", ""}
DOC = {".md", ".txt", ".cff", ".bib", ".html", ".yml", ".json"}

PATTERNS = {
    "sample code (run + well)": re.compile(r"\bR\d_?[A-H]\d{2}\b|\bR\d [A-H]\d{2}\b|\bRun ?\d+[ _][A-H]\d{2}\b"),
    "donor code in context": re.compile(r"(?i)(?:\bID|spender|donor|patient(?:_id)?|pseudonym)[\W_]{0,3}[01]\d{3}\b"),
    "four-digit string": re.compile(r"[\"'][01]\d{3}[\"']"),
    "user or drive path": re.compile(r"/Users/[A-Za-z]|/home/[a-z]|[A-Za-z]:\\\\?Users|/Volumes/|/run/media|/media/[a-z]|/mnt/[a-z]|(?<![\w$])~/[A-Za-z]"),
    "e-mail address": re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(?:\.[A-Za-z0-9-]+)*\.[A-Za-z]{2,}\b"),
    "AI tool name": re.compile(r"(?i)\b(claude|anthropic|chatgpt|openai|gemini|copilot)\b"),
    "result: p or q value": re.compile(r"(?<![\w.])[pqP](?:_?(?:adj|value))?\s*(?:[=<>≤≥~]\s*|\s)(?:0[.,]\d+|\d[.,]?\d*[eE]-\d+)"),
    "result: correlation/effect": re.compile(r"(?i)(?<![\w.])(?:rho|ρ|r_rb|r_s|cliff[^=\n]{0,8})\s*[=≈]\s*[-−+]?\d[.,]\d+"),
    "result: sample size": re.compile(r"(?i)(?<![\w.])n\s=\s\d+(?!\d*\s*\+)|\b\d{2,}\s+(?:donors|patients|pairs|samples|spender|patienten|paare|proben)\b|\b\d{2,3}/\d{2,3} (?:tests|rows|zeilen)"),
    "result: fixed count in a comparison": re.compile(r"\b(?:n|N|n_\w+|anzahl\w*|nrow\([^)]*\)|len\([^)]*\)|length\([^)]*\)|uniqueN\([^)]*\))\s*(?:!=|==)\s*[1-9]\d+\b"),
    "result: direction or interpretation": re.compile(r"(?i)\b(?:deplet\w+|preserved|enriched|diminish\w*|outgrowth|hypothes[ie]s\w*|deficit|(?:is|are|was|were) (?:reduced|increased|decreased|elevated)"
                                                       r"|(?:loss|lack|expansion|accumulation|increase|decrease|reduction) of [A-Z][\w+-]*|(?:fewer|more|less|higher|lower|increased|decreased|reduced) "
                                                       r"(?:CD\d\w*|IE-TRM|TRM|Trm|NK|ILC\d?|Treg|macrophages?|plasma cells?|B cells?|T cells?)|mostly B cells|(?:vermindert|erhöht|reduziert|angereichert|Verlust von)\w*)\b"),
    "result: finding in a file name or title": re.compile(r"(?i)alle_signifikant|robuste_|PD-?1_je|_technisch\b|not robust"),
    "date or time stamp": re.compile(r"\b20[2-4]\d-[01]\d-[0-3]\d\b|\b[0-3]?\d\.[01]?\d\.(?:20)?[2-4]\d\b|\b[0-3]\d\.(?:0[1-9]|1[0-2])\.(?!\d)"),
}
# (path relative to the repository or "*", category, regex on the matching line, reason)
EXCEPTIONS = [
    ("README.md", "AI tool name", r"was used to draft and correct code and to assist with running and monitoring it", "statement on the use of AI"),
    ("*", "result: fixed count in a comparison", r"(?:MARKER|MARKERS|MK|DET|nm|pv|NAM|FLUO|KW)\)?\)?\s*(?:==|!=)\s*(?:33|40)\b|nrow\(pv\) == 40|length\(MK\) == 33|len\(KW\) == 45|len\(NAM\) == 34|nrow\(U\d?\) == 2000|nrow\(mm\) == 11 \* nrow\(P\)", "number of markers, channels, readouts, gates or bootstrap resamples (method)"),
    ("*", "four-digit string", r"[\"']1800[\"']", "FlowJo axis range of the TIME channel"),
    ("*", "result: p or q value", r"[pqP]\S*\s*(?:[=<>≤≥]\s*|\s)0[.,](?:05|10|1|01|001)(?!\d)", "significance level"),
    ("*", "result: sample size", r"\(>= \d+ donors\)|^\s*(?:[^#\"']*;\s*)?n = 0\b|\bn = \d+(?:L)?\s*[;,)]|; n = 0\b|^\s*n = \d+$", "counter or function argument"),
    ("docs/SCRIPTS.md", "result: percentage", r"(?i)criterion|tolerance", "tolerance of a check"),
    ("docs/REFERENCES.md", "date or time stamp", r"doi", "publication data"),
    ("04_mac/a_unmixing/autospectral_joint.py", "date or time stamp", r"Modified", "date of modification required by the AGPL, section 5"),
    ("environment/R_packages_tested.txt", "date or time stamp", r"^[A-Za-z][A-Za-z0-9.]* [0-9.-]+$", "package version"),
    ("references.bib", "date or time stamp", r".", "publication data"),
]


def excepted(rel, cat, line):
    return any(d in ("*", rel) and k == cat and re.search(m, line) for d, k, m, _ in EXCEPTIONS)


def private_terms():
    p = os.environ.get("CHECK_PUBLIC_TERMS")
    if not p:
        return None
    with open(p, encoding="utf-8") as fh:
        return [z.strip() for z in fh if z.strip() and not z.startswith("#")]


def term_regex(terms):
    """Numeric terms (codes) count only in quotes, next to '_' or after ID/donor; bare numeric constants in code are not findings. Text: whole word."""
    num = sorted((re.escape(t) for t in terms if t.isdigit()), key=len, reverse=True)
    txt = sorted((re.escape(t) for t in terms if not t.isdigit()), key=len, reverse=True)
    rx = []
    if num:
        z = "(?:" + "|".join(num) + ")"
        rx.append(re.compile(rf"[\"'_]{z}(?![\d.])|(?<![\d.]){z}[\"'_]|(?i:id|spender|donor|patient)\W{{0,3}}{z}(?!\d)"))
    if txt:
        rx.append(re.compile(r"(?<![A-Za-z0-9])(?:" + "|".join(txt) + r")(?![A-Za-z0-9])", re.I))
    return rx


def main():
    found, terms, nfiles = [], private_terms(), 0
    rx_private = term_regex(terms or [])
    for dp, dn, fs in os.walk(ROOT):
        dn[:] = [d for d in dn if d not in (".git", "__pycache__")]
        for f in fs:
            path = os.path.join(dp, f)
            rel = os.path.relpath(path, ROOT)
            nfiles += 1
            for cat in ("sample code (run + well)", "donor code in context", "date or time stamp"):
                if PATTERNS[cat].search(rel):
                    found.append((rel, 0, "file name: " + cat, f))
            if any(r.search(rel) for r in rx_private):
                found.append((rel, 0, "file name: private term", "<from the local list>"))
            end = os.path.splitext(f)[1].lower()
            if f != "LICENSE" and end not in TEXT:
                found.append((rel, 0, "data file or unknown file type", f))
                continue
            try:
                with open(path, encoding="utf-8") as fh:
                    txt = fh.read()
            except UnicodeDecodeError:
                found.append((rel, 0, "binary file", f))
                continue
            if end == ".csv" and len([z for z in txt.splitlines() if z.strip()]) > 1:
                found.append((rel, 0, "CSV with data rows", f))
            if end == ".html" and (txt.count("/*__DATEN__*/null") != 1 or re.search(r"[A-Za-z0-9+/]{400,}", txt) or len(txt) > 500_000):
                found.append((rel, 0, "HTML with embedded data", f))
            for nr, line in enumerate(txt.splitlines(), 1):
                if os.path.abspath(path) != SELF:
                    for cat, rx in PATTERNS.items():
                        m = rx.search(line)
                        if m and not excepted(rel, cat, line):
                            found.append((rel, nr, cat, m.group(0)))
                    if end in DOC and re.search(r"\b\d{1,3}[.,]\d+\s?%", line) and not re.search(r"99[.,]5|99[.,]95|0[.,]05", line) and not excepted(rel, "result: percentage", line):
                        found.append((rel, nr, "result: percentage", re.search(r"\b\d{1,3}[.,]\d+\s?%", line).group(0)))
                if any(r.search(line) for r in rx_private):
                    found.append((rel, nr, "private term", "<from the local list>"))
    for rel, nr, cat, t in found:
        print(f"{rel}:{nr}: {cat}: {t}")
    print(f"\n{len(found)} findings in {nfiles} files" + ("" if terms else "  (note: no local list of private terms given - names and real codes NOT checked)")
          + (f"; {len(terms)} private terms checked" if terms else ""))
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
