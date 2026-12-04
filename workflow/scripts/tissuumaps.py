"""Rule: tissuumaps - build the TissUUmaps v4 project (.tm4 + zip).

Mosaic channels as one multi-channel OME Zarr, transcripts as points,
segmentation polygons (proseg when enabled, otherwise Cellpose) colored by the
lowest-resolution Leiden clusters. See workflow/rules/05_tissuumaps.smk.
"""

import glob
import json
import os
import sys
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd

import common
import tissuumaps_builder as tm4


def _segmentation_gdf(sdata, boundaries_path):
    # prefer the proseg segmentation when proseg ran; fall back to the cellpose parquet
    import geopandas as gpd

    if sdata is not None:
        shapes = getattr(sdata, "shapes", {})
        for key in ("cell_boundaries", "proseg_boundaries"):
            if key in shapes:
                src = shapes[key]
                idx_name = src.index.name or "index"
                gdf = src.copy().reset_index()
                if idx_name in gdf.columns and idx_name != "src_id":
                    gdf = gdf.rename(columns={idx_name: "src_id"})
                return gdf, True
    if boundaries_path and os.path.isfile(boundaries_path):
        return gpd.read_parquet(boundaries_path).reset_index(drop=True), False
    return None, False


def _leiden_labels(gdf, adata, proseg):
    if adata is None or "leiden" not in adata.obs:
        return pd.Series(-1, index=gdf.index)
    obs = adata.obs["leiden"]
    if proseg:
        # proseg cell ids label both the shapes and the table obs
        str_map = {str(k): int(v) for k, v in obs.items()}
        if set(str_map) & set(gdf["id"].astype(str)):
            return gdf["id"].astype(str).map(lambda s: str_map.get(s, -1))
        if len(obs) == len(gdf):
            return pd.Series([int(v) for v in obs.to_numpy()], index=gdf.index)
        return pd.Series(-1, index=gdf.index)
    num_map = {}
    for cid, cl in obs.items():
        try:
            num_map[int(cid)] = int(cl)
        except (ValueError, TypeError):
            pass
    return gdf["id"].map(lambda i: num_map.get(i, -1))


cfg = snakemake.config
proseg_enabled = cfg.get("proseg", {}).get("enabled", False)

exp = common.exp_path(cfg)
tm_dir = os.path.dirname(snakemake.output.tm4)
os.makedirs(tm_dir, exist_ok=True)

# the preprocessed mosaic OME Zarr was already written by the segmentation rule
zarr_name = os.path.basename(snakemake.input.ome)

df = common.load_barcodes(exp, cfg)
barcodes_name = "barcodes.csv"

# segmentation-free cluster labels as extra barcode columns, so they can be
# chosen as the point coloring in TissUUmaps (both tables are row-aligned with
# this df because they were exported from the same load_barcodes call)
segfree_cols = []
for key, fname in (("ficture", "transcripts_ficture.csv"), ("sfumato", "transcripts_sfumato.csv")):
    ann_path = os.path.join(common.results_dir(cfg), key, fname)
    if not os.path.isfile(ann_path):
        continue
    ann = pd.read_csv(ann_path)
    if len(ann) != len(df):
        raise ValueError(f"{key} annotations in {ann_path} have {len(ann)} rows, "
                         f"but the barcodes table has {len(df)}")
    for col in ann.columns:
        if col in ("x", "y", "gene"):
            continue
        df[col] = ann[col].to_numpy()
        segfree_cols.append(col)
if segfree_cols:
    print(f"Adding segmentation-free annotations to barcodes.csv: {segfree_cols}")

# marker-file cell type per transcript (gene -> cellType), selectable as point
# coloring in TissUUmaps; skipped when a segmentation-free step already added it
marker_file = common.marker_genes_file(cfg)
if marker_file and os.path.isfile(marker_file) and "cell_type" not in df.columns:
    g2c = common.load_gene_celltype_map(marker_file)
    df["cell_type"] = df["gene"].map(g2c).fillna("unassigned")
    n_annotated = int((df["cell_type"] != "unassigned").sum())
    print(f"Adding cell_type from {marker_file} to barcodes.csv "
          f"({n_annotated}/{len(df)} transcripts are marker genes)")
    segfree_cols.append("cell_type")
df[["x", "y", "gene"] + segfree_cols].to_csv(snakemake.output.barcodes_out, index=False)

sdata = None
if proseg_enabled:
    import spatialdata

    zarr_path = os.path.join(common.results_dir(cfg), "proseg", f"{cfg['exp_name']}.zarr")
    sdata = spatialdata.read_zarr(zarr_path)

import scanpy as sc

adata = sc.read_h5ad(snakemake.input.adata)

seg_name = None
color_map = None
gdf, proseg = _segmentation_gdf(sdata, snakemake.input.boundaries)
if gdf is not None:
    if proseg and "src_id" in gdf.columns:
        try:
            gdf["id"] = gdf["src_id"].astype(int)
        except (ValueError, TypeError):
            gdf["id"] = np.arange(1, len(gdf) + 1)
    else:
        gdf["id"] = np.arange(1, len(gdf) + 1)  # cell_id is 1-based polygon index
    gdf["leiden"] = _leiden_labels(gdf, adata, proseg)
    seg_name = "cells.geojson"
    gdf = gdf.set_geometry("geometry")
    gdf[["id", "leiden", "geometry"]].to_file(snakemake.output.seg, driver="GeoJSON")
    pd.DataFrame({"id": gdf["id"], "leiden": gdf["leiden"]}).to_csv(snakemake.output.cells_csv, index=False)
    color_map = tm4.build_leiden_color_map(gdf["leiden"].tolist())

project = tm4.build_project(cfg["exp_name"], barcodes_name, zarr_name, "x", "y", "gene",
                            segmentation_name=seg_name, color_map=color_map)
for img in project["images"]:
    img["dataSource"]["type"] = "ome-zarr"  # source is a .ome.zarr store, not a plain image

# color maps matching the segmentation-free barcode columns (FICTURE factor colors,
# SFUMATO per-K cluster colors), so the annotations can be displayed with the
# methods' own colors in TissUUmaps
segfree_maps = []
res_dir = common.results_dir(cfg)
ficture_colors = os.path.join(res_dir, "ficture", "ficture_colors.csv")
if os.path.isfile(ficture_colors):
    c = pd.read_csv(ficture_colors)
    segfree_maps.append({
        "id": "ficture-colors",
        "name": "FICTURE factors",
        "values": {str(int(r.factor)): tm4.hex_to_rgb(r.color) for r in c.itertuples()},
        "default": tm4.UNCLUSTERED_COLOR,
    })
for cpath in sorted(glob.glob(os.path.join(res_dir, "sfumato", "sfumato_colors_K*.csv"))):
    k = os.path.basename(cpath).replace("sfumato_colors_K", "").replace(".csv", "")
    c = pd.read_csv(cpath)
    segfree_maps.append({
        "id": f"sfumato-colors-K{k}",
        "name": f"SFUMATO clusters (K={k})",
        "values": {str(int(r.cluster)): tm4.hex_to_rgb(r.color_hard) for r in c.itertuples()},
        "default": tm4.UNCLUSTERED_COLOR,
    })
if segfree_maps:
    project["colorMaps"] = list(project.get("colorMaps") or []) + segfree_maps
with open(snakemake.output.tm4, "w", encoding="utf-8") as f:
    json.dump(project, f, indent=2)

with zipfile.ZipFile(snakemake.output.zip, "w", zipfile.ZIP_DEFLATED) as zipf:
    for root, _dirs, files in os.walk(tm_dir):
        for name in sorted(files):
            full = os.path.join(root, name)
            zipf.write(full, os.path.relpath(full, os.path.dirname(tm_dir)))
print(f"TissUUmaps v4 project: {snakemake.output.tm4}")
print(f"Shared archive: {snakemake.output.zip}")
