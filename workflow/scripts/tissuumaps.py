"""Rule: tissuumaps - build the TissUUmaps v4 project (.tm4 + zip).

Mosaic channels as one multi-channel OME Zarr, transcripts as points,
segmentation polygons (proseg when enabled, otherwise Cellpose) colored by the
lowest-resolution Leiden clusters. See workflow/rules/05_tissuumaps.smk.
"""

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
df[["x", "y", "gene"]].to_csv(snakemake.output.barcodes_out, index=False)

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
with open(snakemake.output.tm4, "w", encoding="utf-8") as f:
    json.dump(project, f, indent=2)

with zipfile.ZipFile(snakemake.output.zip, "w", zipfile.ZIP_DEFLATED) as zipf:
    for root, _dirs, files in os.walk(tm_dir):
        for name in sorted(files):
            full = os.path.join(root, name)
            zipf.write(full, os.path.relpath(full, os.path.dirname(tm_dir)))
print(f"TissUUmaps v4 project: {snakemake.output.tm4}")
print(f"Shared archive: {snakemake.output.zip}")
