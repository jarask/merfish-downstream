# Step 6 (optional, ficture.enabled=true): FICTURE segmentation-free analysis.
# Runs directly on the raw barcodes (no segmentation): exports a FICTURE-format
# transcript TSV + coordinate minmax + gene list, then `ficture run_together --all`.
rule ficture:
    input:
        barcodes=BARCODES_CSV,
    output:
        outdir=directory(f"{FICTURE_DIR}"),
        plots=directory(f"{PLOTS}/ficture"),
    script:
        os.path.join(SCRIPTS, "ficture.py")
