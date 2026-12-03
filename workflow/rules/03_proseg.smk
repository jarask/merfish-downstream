# Step 3 (optional, proseg.enabled=true): proseg refinement of the segmentation.
# Produces a SpatialData zarr plus a cell x gene table used by the analysis step.
# Only in the DAG when proseg.enabled is true (see the tissuumaps/analysis inputs).
rule proseg:
    input:
        assigned=f"{RESULTS}/assigned_transcripts.parquet",
        boundaries=f"{SEG_DIR}/cellpose_masks.parquet",
        barcodes=BARCODES_CSV,
    output:
        zarr=directory(f"{PROSEG_DIR}/{EXP}.zarr"),
        adata=f"{PROSEG_DIR}/adata_proseg.h5ad",
        transcripts_csv=f"{PROSEG_DIR}/proseg_transcripts.csv",
        plots=directory(f"{PLOTS}/proseg"),
    script:
        os.path.join(SCRIPTS, "proseg.py")
