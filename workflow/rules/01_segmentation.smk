# Step 1: Cellpose-SAM segmentation of the MERlin mosaic.
# Re-runs only when the mosaic/config/segmentation script changes.
rule segmentation:
    output:
        boundaries=f"{SEG_DIR}/cellpose_masks.parquet",
        masks=f"{SEG_DIR}/cellpose_masks.npy",
        # preprocessed mosaic as OME Zarr, consumed by the tissuumaps step
        # (written into TM_DIR so the .tm4 project and its zip stay self-contained)
        ome=directory(f"{TM_DIR}/mosaic.ome.zarr"),
        plots=directory(f"{PLOTS}/segmentation"),
    script:
        os.path.join(SCRIPTS, "segment.py")
