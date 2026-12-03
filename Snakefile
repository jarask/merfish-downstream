"""merfish-downstream: MERFISH downstream analysis as a snakemake workflow.

One rule per step (see workflow/rules/*.smk). Snakemake only re-runs a rule when
its inputs, params or the rule's own script changed, so editing e.g. the analysis
script does not re-run segmentation.

Run:
    pixi install
    pixi run snake --cores 8                      # uses config/config.yaml
    pixi run snake --cores 8 --config exp_name=20261116-MELA-R-C-1
    pixi run snake results/<exp_name>/adata.h5ad  # run up to a single step
"""

import os

configfile: "config/config.yaml"

EXP = config["exp_name"]
EXP_PATH = os.path.join(config["base_path"], EXP)
RESULTS = os.path.join(config.get("results_dir", "results"), EXP)
PLOTS = os.path.join(RESULTS, "plots")
SEG_DIR = os.path.join(RESULTS, "segmentation")
PROSEG_DIR = os.path.join(RESULTS, "proseg")
TM_DIR = os.path.join(RESULTS, "tissuumaps")
FICTURE_DIR = os.path.join(RESULTS, "ficture")
SFUMATO_DIR = os.path.join(RESULTS, "sfumato")

SEG = config.get("segmentation", {})
FILTER = config.get("filter_barcodes", {})
PROSEG = config.get("proseg", {})
ANALYSIS = config.get("analysis", {})
TISSUUMAPS = config.get("tissuumaps", {})
FICTURE = config.get("ficture", {})
SFUMATO = config.get("sfumato", {})

SCRIPTS = os.path.join(workflow.basedir, "workflow", "scripts")


BARCODES_CSV = os.path.join(EXP_PATH, "ExportBarcodes", "barcodes.csv")


def adata_source(wildcards=None):
    """Canonical cell x gene table that feeds the analysis rule."""
    if PROSEG.get("enabled", False):
        return f"{PROSEG_DIR}/adata_proseg.h5ad"
    return f"{RESULTS}/adata_assigned.h5ad"


# analysis output (or its fallback when the analysis step is skipped)
TM_ADATA = f"{RESULTS}/adata.h5ad" if not ANALYSIS.get("skip", False) else adata_source()


def _proseg_zarr(wildcards):
    if PROSEG.get("enabled", False):
        return [f"{PROSEG_DIR}/{EXP}.zarr"]
    return []


def _ficture_transcripts(wildcards=None):
    # per-transcript FICTURE factor annotation, added to the TissUUmaps barcodes.csv
    if FICTURE.get("enabled", False):
        return [f"{FICTURE_DIR}/transcripts_ficture.csv"]
    return []


def _sfumato_transcripts(wildcards=None):
    # per-transcript SFUMATO cluster annotation, added to the TissUUmaps barcodes.csv
    if SFUMATO.get("enabled", False):
        return [f"{SFUMATO_DIR}/transcripts_sfumato.csv"]
    return []


def _all_inputs(wildcards=None):
    inputs = []
    if not TISSUUMAPS.get("skip", False):
        inputs += [f"{TM_DIR}/{EXP}.tm4", f"{TM_DIR}.zip"]
    elif not ANALYSIS.get("skip", False):
        inputs += [f"{RESULTS}/adata.h5ad"]
    else:
        inputs += [adata_source()]
    # segmentation-free branches run straight off the barcodes, in parallel to
    # the segmentation-based pipeline
    if FICTURE.get("enabled", False):
        inputs.append(FICTURE_DIR)
    if SFUMATO.get("enabled", False):
        inputs.append(f"{SFUMATO_DIR}/results")
    return inputs


rule all:
    input:
        _all_inputs()


include: "workflow/rules/01_segmentation.smk"
include: "workflow/rules/02_assignment.smk"
include: "workflow/rules/03_proseg.smk"
include: "workflow/rules/04_analysis.smk"
include: "workflow/rules/05_tissuumaps.smk"
include: "workflow/rules/06_ficture.smk"
include: "workflow/rules/07_sfumato.smk"
