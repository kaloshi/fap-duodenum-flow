"""Central configuration: paths, stage folders, reference files, method settings and the local cohort file.

No path, sample code or donor code appears in the analysis scripts. Everything comes from environment variables or from files:

  FAP_DATA_ROOT         folder with the measured data (NK_Run_<r>/, NK_Run_<r>_entmischt/, MAC_Run_<r>/, MAC_Run_<r>_entmischt/, MAC_WLSM_Sony/)
  FAP_WORK_ROOT         root of all intermediate and final results (default: $FAP_DATA_ROOT/analysis)
  FAP_STAGE_<KEY>       optional: redirect a single stage folder (e.g. FAP_STAGE_NKT_FINAL)
  FAP_REF_<KEY>         reference files (spectra, thresholds, template FCS, FlowJo workspaces, clinical table)
  FAP_COHORT            local YAML describing the cohort (default config/cohort.yml, not in the repository; template config/cohort.example.yml)
  FAP_CLINICAL_SOURCES  local YAML with the sources for sex (default config/clinical_sources.yml, not in the repository)
  FAP_DECISIONS         local folder with the analyst decisions (default config/decisions/, not in the repository; templates config/decisions_example/)
  FAP_SETTINGS          method settings (default config/settings.yml, part of the repository)

common/fapcfg.R implements the same interface for R.
"""
import functools
import os
import re

import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _need(name):
    v = os.environ.get(name)
    if not v:
        raise SystemExit(f"environment variable {name} is not set (see config/paths.example.env)")
    return os.path.expanduser(v)


DATA = os.path.expanduser(os.environ.get("FAP_DATA_ROOT", ""))
WORK = os.path.expanduser(os.environ.get("FAP_WORK_ROOT", "") or (os.path.join(DATA, "analysis") if DATA else ""))

# stage -> default sub-folder of FAP_WORK_ROOT
STAGES = {
    "nkt_gating": "01a_nkt_gating",                       # GS_01: gates read from FlowJo, event masks
    "nkt_artefacts": "01b_nkt_artefacts",                 # CL_01/02: artefact clusters
    "nkt_analysis": "02a_nkt_analysis",                   # AN_*
    "nkt_bcells": "02b_nkt_bcells",                       # NB_*
    "nkt_final": "02c_nkt_final",                         # NF_*
    "nkt_spigelman": "03_nkt_spigelman",                  # SP_*
    "nkt_spigelman_input": "03_nkt_spigelman/input_filtered",   # SP_00: inputs without excluded patients
    "mac_base": "04_mac",                                 # MB_*
    "mac_unmixing": "04a_mac_unmixing",                   # ME_*
    "mac_qc": "04b_mac_residual_spillover",               # QM_*
    "mac_cd45": "04c_mac_cd45_events",                    # MC_01
    "mac_stage1_reference": "04d_mac_stage1_reference",   # MH_*, MK_*: runs of the reference solution
    "mac_stage2_reference": "04e_mac_stage2_reference",   # MS_*: stage 2 fitted on the reference runs
    "mac_projection": "04h_mac_projected_run",            # MP1_*: run projected onto the reference solution
    "mac_stage1": "04d_mac_stage1",                       # merged stage 1 (MP1_06), input of everything downstream
    "mac_stage2": "04e_mac_stage2",                       # merged stage 2 (MP1_06), input of everything downstream
    "mac_spigelman": "04f_mac_spigelman",                 # MSP_*
    "mac_adenoma": "04g_mac_adenoma_normal",              # MAN_*
    "spigelman_groups": "05_spigelman_groups",            # SG_*
    "figures": "06_figures_tables",                       # ES_*, HM_*
    "additional": "07_additional_analyses",               # ADD_*
}


# ---- names in stored tables
# Tables written by earlier versions of the pipeline carry an addition in brackets after the sublineage name "CD4 Gedaechtnis". It is removed while a table is read,
# so that these tables can still be used. This applies to pandas.read_csv in all scripts that import this module (R: fread in fapcfg.R).
_OLD_NAME = re.compile(r"(CD4 (?:Gedaechtnis|memory)) \([^()%]*CD69\+\)")


def current_names(d):
    """Replace the old sublineage name in column names and text cells."""
    if not isinstance(d, pd.DataFrame):
        return d
    d = d.rename(columns=lambda c: _OLD_NAME.sub(r"\1", c) if isinstance(c, str) else c)
    for i, c in enumerate(d.columns):
        x = d.iloc[:, i]
        if not (pd.api.types.is_object_dtype(x) or pd.api.types.is_string_dtype(x)):
            continue
        m = {v: _OLD_NAME.sub(r"\1", v) for v in x.dropna().unique() if isinstance(v, str) and _OLD_NAME.search(v)}
        if m:
            d[c] = x.map(lambda v: m.get(v, v) if isinstance(v, str) else v)
    return d


_read_csv = pd.read_csv
pd.read_csv = functools.wraps(_read_csv)(lambda *a, **k: current_names(_read_csv(*a, **k)))


def stage(key, create=True):
    """Folder of an analysis stage (environment variable FAP_STAGE_<KEY> takes precedence)."""
    p = os.environ.get("FAP_STAGE_" + key.upper())
    if not p:
        if not WORK:
            raise SystemExit("FAP_WORK_ROOT or FAP_DATA_ROOT is not set (see config/paths.example.env)")
        p = os.path.join(WORK, STAGES[key])
    p = os.path.expanduser(p)
    if create:
        os.makedirs(p, exist_ok=True)
    return p


def ref(key):
    """Reference file or folder from FAP_REF_<KEY> (see config/paths.example.env)."""
    return _need("FAP_REF_" + key.upper())


def fcs_path(uri):
    """Local path of an FCS file named in a FlowJo workspace. Workspaces store absolute paths of the computer on which they were saved.
    The part from NK_Run_<r>.../MAC_Run_<r>... onwards is looked up below FAP_DATA_ROOT first; the stored path is used only if that file does not exist."""
    import re
    import urllib.parse
    p = urllib.parse.unquote(uri)
    p = (p[5:] if p.startswith("file:") else p).replace("\\", "/")
    m = re.search(r"(?:^|/)((?:NK|MAC)_Run_\d[^/]*/.*)$", p)
    q = os.path.join(data(), m.group(1)) if m else ""
    if not (q and os.path.exists(q)):
        if os.path.exists(p):
            return p
        raise SystemExit(f"FCS file of the workspace not found below FAP_DATA_ROOT: .../{'/'.join(p.split('/')[-4:-1])}/")
    return q


def data():
    return _need("FAP_DATA_ROOT")


def _yaml(path, template):
    import yaml
    path = os.path.expanduser(path)
    if not os.path.exists(path):
        raise SystemExit(f"{path} not found - copy {template} and fill it in locally")
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh) or {}


@functools.lru_cache(maxsize=None)
def cohort():
    """Local cohort description (runs, excluded patients, corrections); never part of the repository."""
    return _yaml(os.environ.get("FAP_COHORT") or os.path.join(REPO, "config", "cohort.yml"), "config/cohort.example.yml")


@functools.lru_cache(maxsize=None)
def settings():
    """Method settings (part of the repository)."""
    return _yaml(os.environ.get("FAP_SETTINGS") or os.path.join(REPO, "config", "settings.yml"), "config/settings.yml")


def clinical_sources():
    """Sources of the sex per donor; relative paths count from the folder of the YAML file."""
    f = os.path.expanduser(os.environ.get("FAP_CLINICAL_SOURCES") or os.path.join(REPO, "config", "clinical_sources.yml"))
    c = _yaml(f, "config/clinical_sources.example.yml")
    for q in c.get("sex_sources") or []:
        q["path"] = os.path.join(os.path.dirname(os.path.abspath(f)), os.path.expanduser(q["path"]))
    return c


def decision(name):
    """Analyst decision file (cluster labels, cluster exclusions, ...) from the local folder FAP_DECISIONS."""
    d = os.path.expanduser(os.environ.get("FAP_DECISIONS") or os.path.join(REPO, "config", "decisions"))
    return _yaml(os.path.join(d, name), f"config/decisions_example/{name}")


# ---------------------------------------------------------------- cohort helpers
def runs(panel):
    """Acquisition runs: 'nkt', 'mac' (all MAC runs), 'mac_reference' (stage-2 reference solution), 'mac_projected' (projected onto it)."""
    c = cohort()["runs"]
    if panel == "mac":
        extra = [] if os.environ.get("FAP_MAC_WITHOUT_PROJECTED") else list(c.get("mac_projected") or [])  # set by run_mac_run_sensitivity.sh
        return sorted(list(c["mac_reference"]) + extra)
    return list(c.get(panel) or [])


def mac_stage1():
    """(folder, runs, projected) of the stage-1 scripts: reference runs, or with --projected the run projected onto the reference solution."""
    import sys
    if "--projected" in sys.argv:
        p = os.path.join(stage("mac_projection"), "stage1"); os.makedirs(p, exist_ok=True)
        return p, runs("mac_projected"), True
    return stage("mac_stage1_reference"), runs("mac_reference"), False


def donor(code):
    """Donor code as parsed from a file name -> code used in the analysis (assignments in the cohort file)."""
    m = {str(k).zfill(4): str(v).zfill(4) for k, v in (cohort().get("donor_corrections") or {}).items()}
    code = str(code).zfill(4)
    return m.get(code, code)


def tissue(sample, parsed):
    """Tissue code (Ad0 = normal mucosa, Ad1 = adenoma); assignments in the cohort file take precedence over the file name."""
    return (cohort().get("tissue_corrections") or {}).get(sample, parsed)


def excluded_donors():
    """Patients excluded from all sample-level results (both tissues, both panels)."""
    return {str(x).zfill(4) for x in (cohort().get("excluded_donors") or [])}


def excluded_samples(samples):
    """Codes of all samples of excluded patients; `samples` needs the columns probe (sample) and spender (donor)."""
    return set(samples.probe[samples.spender.astype(str).str.zfill(4).isin(excluded_donors())])


def drop_excluded(samples):
    """Rows of `samples` without the excluded patients (columns probe, spender); index is reset."""
    return samples[~samples.probe.isin(excluded_samples(samples))].reset_index(drop=True)


def artefact_samples():
    """Samples with the FOXP3 staining artefact (criterion: AN_01b)."""
    return list(cohort().get("foxp3_artefact_samples") or [])


def expect(key, value):
    """Optional consistency check against `expected:` in the local cohort file; no check if the key is absent."""
    e = (cohort().get("expected") or {}).get(key)
    if e is not None and e != value:
        raise AssertionError(f"{key}: found {value}, expected {e} (local cohort file)")
    return value
