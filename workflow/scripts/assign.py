"""Rule: assign_transcripts - assign barcodes to segmented cells, build AnnData.

Reads snakemake.config + snakemake.input/output; see workflow/rules/02_assignment.smk.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import pandas as pd
import geopandas as gpd

import common

cfg = snakemake.config
dpi = cfg.get("plot_dpi", 200)
filt = cfg.get("filter_barcodes", {})

exp = common.exp_path(cfg)
plots = snakemake.output.plots
os.makedirs(plots, exist_ok=True)

gdf = gpd.read_parquet(snakemake.input.boundaries)
df = common.load_barcodes(exp, cfg)

if filt.get("enabled", False):
    df_raw = pd.read_csv(common.barcodes_csv(exp))
    common.plot_barcode_filtering(df_raw, df, filt, os.path.join(plots, "00_barcode_filtering.png"), dpi)

assigned = common.assign_transcripts(
    gdf, df, snakemake.output.assigned, os.path.join(plots, "04_transcripts_on_cells.png"), dpi
)
adata = common.build_adata(assigned, cfg.get("assignment", {}).get("min_transcripts", 10))
adata.write_h5ad(snakemake.output.adata)
print(f"Saved AnnData to {snakemake.output.adata}")
