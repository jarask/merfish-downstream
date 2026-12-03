"""Rule: segmentation - Cellpose-SAM v2 on the MERlin mosaic.

Reads snakemake.config + snakemake.output; see workflow/rules/01_segmentation.smk.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import matplotlib.pyplot as plt
import numpy as np

import common

cfg = snakemake.config
seg = cfg["segmentation"]
dpi = cfg.get("plot_dpi", 200)

exp = common.exp_path(cfg)
mosaic_folder = common.resolve_mosaic_folder(exp, cfg.get("mosaic_folder", "GenerateMosaic"))
image = common.load_and_preprocess_mosaic(
    mosaic_folder,
    seg["stainings"],
    seg.get("tophat_radius", 0),
    seg.get("rescale_max", 20000.0),
    z_plane=seg.get("z_plane"),
)
print(f"Mosaic shape: {image.shape}")

common.write_ome_zarr(image, snakemake.output.ome)
print(f"Wrote OME Zarr mosaic {image.shape} to {snakemake.output.ome}")

plots = snakemake.output.plots
os.makedirs(plots, exist_ok=True)

cols = ["Greens_r", "Blues_r", "Reds_r"]
fig, ax = plt.subplots(figsize=(20, 20))
ax.imshow(image[0], cmap=cols[0], vmin=1000, vmax=20000)
for i in range(1, len(image)):
    ax.imshow(image[i], cmap=cols[i % len(cols)], alpha=0.5, vmin=1000, vmax=20000)
ax.set_title(" + ".join(seg["stainings"]))
common.save_current_fig(os.path.join(plots, "01_mosaic_channels.png"), dpi)

from cellpose import io as cp_io
from cellpose import models

cp_io.logger_setup()
channel_idx = seg["stainings"].index(seg["segmentation_channel"]) if seg.get("segmentation_channel") else 0
gpu = seg.get("gpu", True)
print(f"Loading Cellpose model '{seg['cellpose_model']}' (gpu={gpu})")
model = models.CellposeModel(gpu=gpu, pretrained_model=seg["cellpose_model"])
masks, _, _ = model.eval(image[channel_idx], diameter=seg.get("cellpose_diameter"), channels=[0, 0])

fig, ax = plt.subplots(figsize=(15, 15))
ax.imshow(image[channel_idx], cmap="gray")
ax.imshow(masks, cmap="nipy_spectral", alpha=0.5)
ax.set_title(f"Cellpose-SAM masks on mosaic ({seg['cellpose_model']})")
common.save_current_fig(os.path.join(plots, "02_cellpose_mask_overlay.png"), dpi)

np.save(snakemake.output.masks, masks.astype(np.uint32))
print(f"Saved raw masks to {snakemake.output.masks}")

import geopandas as gpd

workers = seg.get("polygon_workers") or (os.cpu_count() or 1)
polygons = common.extract_polygons(masks, workers)
print(f"Extracted polygons for {len(polygons)} cells using {workers} worker(s)")
gdf = gpd.GeoDataFrame(geometry=polygons)
gdf.to_parquet(snakemake.output.boundaries)
print(f"Saved {len(gdf)} cell polygons to {snakemake.output.boundaries}")

fig, ax = plt.subplots(figsize=(15, 15))
gdf.plot(ax=ax, edgecolor="black")
ax.set_title("Cellpose-SAM cell polygons")
common.save_current_fig(os.path.join(plots, "03_cell_polygons.png"), dpi)
