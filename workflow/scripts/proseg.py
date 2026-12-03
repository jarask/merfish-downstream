"""Rule: proseg - optional proseg refinement of the Cellpose segmentation.

Runs the proseg CLI binary, which writes a SpatialData zarr.
See workflow/rules/03_proseg.smk.
"""

import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd

import common

cfg = snakemake.config
pro = cfg["proseg"]
dpi = cfg.get("plot_dpi", 200)
min_transcripts = cfg.get("assignment", {}).get("min_transcripts", 10)

exp = common.exp_path(cfg)
zarr_path = snakemake.output.zarr
plots = snakemake.output.plots
os.makedirs(plots, exist_ok=True)
plot_path = os.path.join(plots, "05_proseg_boundaries.png")

import matplotlib.pyplot as plt

assigned = pd.read_parquet(snakemake.input.assigned)
df = common.load_barcodes(exp, cfg)

proseg_df = df.copy()
prior = assigned.set_index(["x", "y"])["cell_id"]
proseg_df["cell_id"] = proseg_df.set_index(["x", "y"]).index.map(prior).fillna(0).astype(int)
proseg_df["transcript_id"] = np.arange(1, len(proseg_df) + 1)
proseg_df["z"] = 0.0  # 2D data: proseg requires a z column even with --ignore-z-coord
proseg_df = proseg_df[["transcript_id", "gene", "x", "y", "z", "cell_id"]]
proseg_df.to_csv(snakemake.output.transcripts_csv, index=False)
print(f"Wrote proseg input table ({len(proseg_df):,} transcripts) to {snakemake.output.transcripts_csv}")

cmd = [
    pro.get("executable", "proseg"),
    "--gene-column", "gene",
    "--x-column", "x",
    "--y-column", "y",
    "--z-column", "z",
    "--ignore-z-coord",
    "--transcript-id-column", "transcript_id",
    "--cell-id-column", "cell_id",
    "--cell-id-unassigned", "0",
    "--output-spatialdata", zarr_path,
    "--overwrite",
    "--prior-seg-reassignment-prob", "0.2",
]
if pro.get("nthreads"):
    cmd += ["--nthreads", str(pro["nthreads"])]
if pro.get("voxel_size"):
    cmd += ["--voxel-size", str(pro["voxel_size"])]
if pro.get("samples"):
    cmd += ["--samples", str(pro["samples"])]
cmd.append(snakemake.output.transcripts_csv)
print("Running:", " ".join(cmd))
subprocess.run(cmd, check=True)

import spatialdata

sdata = spatialdata.read_zarr(zarr_path)
print(f"Wrote SpatialData zarr to {zarr_path}")

try:
    fig, ax = plt.subplots(figsize=(20, 20))
    sdata.shapes["cell_boundaries"].plot(ax=ax, facecolor="#eeeeee", edgecolor="black", linewidth=0.2)
    ax.set_title("Proseg cell boundaries")
    common.save_current_fig(plot_path, dpi)
except Exception as exc:
    print(f"Could not save proseg overview plot: {exc}")
    common.save_placeholder_fig(plot_path, dpi, f"proseg boundaries plot failed: {exc}")

adata = sdata.tables["table"]
counts = np.asarray(adata.X.sum(axis=1)).ravel()
adata = adata[counts >= min_transcripts].copy()
print(f"Proseg table: {adata.n_obs} cells x {adata.n_vars} genes (min_transcripts={min_transcripts})")
adata.write_h5ad(snakemake.output.adata)
print(f"Saved AnnData to {snakemake.output.adata}")
