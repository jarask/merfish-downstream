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

SEG = config.get("segmentation", {})
FILTER = config.get("filter_barcodes", {})
PROSEG = config.get("proseg", {})
ANALYSIS = config.get("analysis", {})
TISSUUMAPS = config.get("tissuumaps", {})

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


def _all_inputs(wildcards=None):
    if not TISSUUMAPS.get("skip", False):
        return [f"{TM_DIR}/{EXP}.tm4", f"{TM_DIR}.zip"]
    if not ANALYSIS.get("skip", False):
        return [f"{RESULTS}/adata.h5ad"]
    return [adata_source()]


rule all:
    input:
        _all_inputs()


include: "workflow/rules/01_segmentation.smk"
include: "workflow/rules/02_assignment.smk"
include: "workflow/rules/03_proseg.smk"
include: "workflow/rules/04_analysis.smk"
include: "workflow/rules/05_tissuumaps.smk"
