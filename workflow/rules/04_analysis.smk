# Step 4: scanpy/squidpy analysis (UMAP, Leiden, spatial stats) of the
# proseg table when proseg is enabled, otherwise of the assigned AnnData.
rule analysis:
    input:
        adata=adata_source,
    output:
        h5ad=f"{RESULTS}/adata.h5ad",
        transcripts_csv=f"{RESULTS}/transcripts_per_cell.csv",
        morans_csv=f"{RESULTS}/morans_I.csv",
        plots=directory(f"{PLOTS}/analysis"),
    script:
        os.path.join(SCRIPTS, "analyze.py")
