# Step 5: TissUUmaps v4 project (.tm4 + zip) with the mosaic as multi-channel
# OME Zarr, transcripts as points and segmentation polygons colored by Leiden.
rule tissuumaps:
    input:
        boundaries=f"{SEG_DIR}/cellpose_masks.parquet",
        barcodes=BARCODES_CSV,
        ome=f"{TM_DIR}/mosaic.ome.zarr",  # written by the segmentation rule
        adata=TM_ADATA,
        proseg=_proseg_zarr,
        # segmentation-free annotations (ficture_factor / sfumato_cluster_K*) are
        # merged into the exported barcodes.csv when those steps are enabled
        ficture=_ficture_transcripts,
        sfumato=_sfumato_transcripts,
    output:
        tm4=f"{TM_DIR}/{EXP}.tm4",
        zip=f"{TM_DIR}.zip",
        barcodes_out=f"{TM_DIR}/barcodes.csv",
        seg=f"{TM_DIR}/cells.geojson",
        cells_csv=f"{TM_DIR}/cells.csv",
    script:
        os.path.join(SCRIPTS, "tissuumaps.py")
