"""Rule: analysis - scanpy/squidpy preprocessing, UMAP, Leiden, spatial stats.

Input AnnData is the proseg table when proseg is enabled, otherwise the assigned
one (see adata_source() in the Snakefile). See workflow/rules/04_analysis.smk.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns

import common

cfg = snakemake.config
ana = cfg["analysis"]
dpi = cfg.get("plot_dpi", 200)

plots = snakemake.output.plots
os.makedirs(plots, exist_ok=True)

adata = sc.read_h5ad(snakemake.input.adata)

transcript_counts = np.asarray(adata.X.sum(axis=1)).ravel()
pd.DataFrame({"cell_id": adata.obs_names.astype(str), "n_transcripts": transcript_counts}).to_csv(
    snakemake.output.transcripts_csv, index=False)
mean_v = float(np.mean(transcript_counts))
median_v = float(np.median(transcript_counts))
fig, ax = plt.subplots(figsize=(8, 5))
sns.histplot(transcript_counts, kde=True, ax=ax)
ax.axvline(mean_v, color="red", linestyle="dashed", label=f"mean = {mean_v:.1f}")
ax.axvline(median_v, color="black", linestyle="dotted", label=f"median = {median_v:.0f}")
ax.legend()
ax.set_title("Distribution of transcript counts per cell")
common.save_current_fig(os.path.join(plots, "06_transcript_counts_per_cell.png"), dpi)
print(f"  transcripts per cell: mean {mean_v:.1f}, median {median_v:.0f} "
      f"-> {snakemake.output.transcripts_csv}")

normalization = ana.get("normalization", "scanpy")
if normalization == "spanorm":
    # SpaNorm (via spanormpy, the Python port of the R package): spatially-aware
    # library-size normalisation. Raw counts stay in layers["counts"], the
    # log-normalised adjusted counts in layers["logcounts"] replace X, and the
    # scanpy neighbors/UMAP/Leiden below run on them as usual.
    import spanormpy as sn

    adata.layers["counts"] = adata.X.copy()
    sp = ana.get("spanorm", {})
    prop = sp.get("filter_genes_prop")
    if prop:
        sn.filter_genes(adata, prop=float(prop))
        print(f"SpaNorm: kept genes expressed in >= {float(prop):.0%} of cells "
              f"({adata.n_vars} genes remain)")
    kwargs = {k: v for k, v in sp.items()
              if k in ("sample_p", "df_tps", "adj_method", "backend", "n_jobs",
                       "random_state", "lambda_a", "scale_factor", "tol", "maxit_nb")
              and v is not None}
    print(f"SpaNorm: spanorm(backend={kwargs.get('backend', 'auto')}, "
          f"df_tps={kwargs.get('df_tps', 6)}, adj_method={kwargs.get('adj_method', 'auto')})")
    sn.spanorm(adata, **kwargs)
    adata.X = adata.layers["logcounts"]
    sf = adata.obs.get("spanorm_size_factors")
    if sf is not None:
        print(f"SpaNorm size factors: min {sf.min():.3f}, median {sf.median():.3f}, "
              f"max {sf.max():.3f}")
    print(f"SpaNorm done: {adata.n_obs} cells x {adata.n_vars} genes, "
          f"log-normalised counts in layers['logcounts']")
else:
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
sc.pp.neighbors(adata)
sc.tl.umap(adata)

for res in ana.get("leiden_resolutions", [0.5, 0.7, 0.8, 1.0]):
    key = f"leiden_res_{res:4.2f}"
    sc.tl.leiden(adata, key_added=key, resolution=res, flavor="igraph")

# plots and the TissUUmaps coloring use the lowest resolution by default
primary_key = f"leiden_res_{min(ana.get('leiden_resolutions', [0.5])):4.2f}"
adata.obs["leiden"] = adata.obs[primary_key]

sc.pl.umap(adata, color="leiden", show=False)
common.save_current_fig(os.path.join(plots, "08_umap_leiden.png"), dpi)

sc.tl.rank_genes_groups(adata, groupby="leiden")
sc.pl.rank_genes_groups(adata, groupby="leiden", ncols=3, n_genes=10, show=False)
common.save_current_fig(os.path.join(plots, "09_rank_genes_groups.png"), dpi)

marker_file = common.marker_genes_file(cfg)
if marker_file:
    marker_genes = common.load_marker_genes(marker_file)
    sc.pl.dotplot(adata, marker_genes, groupby="leiden", standard_scale=None, figsize=(20, 3), show=False)
    common.save_current_fig(os.path.join(plots, "10_marker_genes_dotplot.png"), dpi)

    # per-Leiden-cluster cell-type QC: annotate each cell with its dominant marker
    # cell type (from marker-gene counts), then QC each cluster's distribution of
    # those cell types (clean vs mixed)
    import scipy.sparse as sp

    g2c = common.load_gene_celltype_map(marker_file)
    celltype_of_gene = pd.Series(adata.var_names.astype(str).map(g2c)).fillna("unassigned")
    marker_mask = (celltype_of_gene != "unassigned").to_numpy()
    if marker_mask.any():
        X = adata.X if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
        dummies = pd.get_dummies(celltype_of_gene[marker_mask].reset_index(drop=True))
        cell_ct = sp.csr_matrix(X[:, marker_mask]) @ sp.csr_matrix(dummies.to_numpy(dtype=float))
        cell_ct_df = pd.DataFrame(cell_ct.toarray(), columns=dummies.columns)
        dominant_cell = cell_ct_df.idxmax(axis=1).where(cell_ct_df.sum(axis=1) > 0, "unassigned")
        qc_cfg = cfg.get("qc", {})
        summary = common.celltype_qc_summary(adata.obs["leiden"].to_numpy(),
                                             dominant_cell.to_numpy(), qc_cfg)
        summary = summary.rename(columns={"group": "leiden"})
        qc_path = os.path.join(common.results_dir(cfg), "leiden_cluster_celltypes.csv")
        summary.to_csv(qc_path, index=False)
        n_clean = int((summary["qc_label"] == "clean").sum())
        print(f"Wrote Leiden cluster cell-type QC to {qc_path} ({n_clean}/{len(summary)} clusters clean)")
        common.plot_qc_label_barplot(summary, "leiden", "dominant_fraction",
                                     "Leiden cluster cell-type purity (clean vs mixed)",
                                     os.path.join(plots, "13_leiden_celltype_qc.png"), dpi, qc_cfg)

import squidpy as sq

sq.gr.spatial_neighbors(adata, radius=ana.get("spatial_radius", 70.0))
sq.pl.spatial_scatter(adata, color="leiden", connectivity_key="spatial_connectivities",
                      edges_color="black", shape=None, edges_width=1, size=6)
common.save_current_fig(os.path.join(plots, "11_spatial_scatter_leiden.png"), dpi)

if adata.obs["leiden"].nunique() >= 2:
    sq.gr.nhood_enrichment(adata, cluster_key="leiden")
    sq.pl.nhood_enrichment(adata, cluster_key="leiden")
    common.save_current_fig(os.path.join(plots, "12_nhood_enrichment.png"), dpi)
else:
    print("  skipping nhood_enrichment: fewer than 2 leiden clusters")
    common.save_placeholder_fig(os.path.join(plots, "12_nhood_enrichment.png"), dpi,
                                "skipped: fewer than 2 leiden clusters")

sq.gr.spatial_autocorr(adata, mode="moran", n_perms=100, n_jobs=1)
adata.uns["moranI"].to_csv(snakemake.output.morans_csv)

adata.write_h5ad(snakemake.output.h5ad)
print(f"Saved AnnData to {snakemake.output.h5ad}")
