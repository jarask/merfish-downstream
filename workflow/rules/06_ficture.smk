# Step 6 (optional, ficture.enabled=true): FICTURE segmentation-free analysis.
# Runs directly on the raw barcodes (no segmentation): exports a FICTURE-format
# transcript TSV + coordinate minmax + gene list, then `ficture run_together --all`.
rule ficture:
    input:
        barcodes=BARCODES_CSV,
    output:
        outdir=directory(f"{FICTURE_DIR}"),
        # consumed by the tissuumaps rule (barcodes.csv annotation columns)
        ann=f"{FICTURE_DIR}/transcripts_ficture.csv",
        plots=directory(f"{PLOTS}/ficture"),
    script:
        os.path.join(SCRIPTS, "ficture.py")
