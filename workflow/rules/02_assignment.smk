# Step 2: assign transcripts (ExportBarcodes/barcodes.csv) to the segmented cells
# and build the cell x gene AnnData. Re-runs when the boundaries or barcodes change.
rule assign_transcripts:
    input:
        boundaries=f"{SEG_DIR}/cellpose_masks.parquet",
        barcodes=BARCODES_CSV,
    output:
        assigned=f"{RESULTS}/assigned_transcripts.parquet",
        adata=f"{RESULTS}/adata_assigned.h5ad",
        plots=directory(f"{PLOTS}/assignment"),
    script:
        os.path.join(SCRIPTS, "assign.py")
