"""Rule: ficture - segmentation-free factor analysis (seqscope/ficture).

Exports the raw barcodes to the FICTURE input format (TSV with X/Y/gene/Count
sorted by the major axis, coordinate minmax, gene list) and runs
`ficture run_together --all`. See workflow/rules/06_ficture.smk.
"""

import glob
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import pandas as pd

import common

cfg = snakemake.config
fic = cfg["ficture"]
dpi = cfg.get("plot_dpi", 200)

exp = common.exp_path(cfg)
outdir = os.path.abspath(snakemake.output.outdir)
plots = snakemake.output.plots
os.makedirs(outdir, exist_ok=True)
os.makedirs(plots, exist_ok=True)
inputs_dir = os.path.join(outdir, "inputs")
os.makedirs(inputs_dir, exist_ok=True)

df = common.load_barcodes(exp, cfg)
print(f"Exporting {len(df):,} transcripts for FICTURE")

major = fic.get("major_axis", "Y")
if major not in ("X", "Y"):
    raise ValueError(f"ficture.major_axis must be X or Y, got {major!r}")

tsv = pd.DataFrame({"X": df["x"].values, "Y": df["y"].values,
                    "gene": df["gene"].values, "Count": 1})
tsv = tsv.sort_values(major, kind="mergesort")
tsv_path = os.path.join(inputs_dir, "transcripts.tsv.gz")
tsv.to_csv(tsv_path, sep="\t", index=False, compression="gzip")
print(f"Wrote {tsv_path} (sorted by {major})")

mu_scale = fic.get("mu_scale")
scale = float(mu_scale) if mu_scale else 1.0  # mu_scale = coordinate units per um
minmax_path = os.path.join(inputs_dir, "coordinate_minmax.tsv")
with open(minmax_path, "w") as fh:
    fh.write(f"xmin\t{tsv['X'].min() / scale:.6f}\n")
    fh.write(f"xmax\t{tsv['X'].max() / scale:.6f}\n")
    fh.write(f"ymin\t{tsv['Y'].min() / scale:.6f}\n")
    fh.write(f"ymax\t{tsv['Y'].max() / scale:.6f}\n")
print(f"Wrote {minmax_path} (scale={scale} units/um)")

feature_path = os.path.join(inputs_dir, "feature.tsv.gz")
pd.DataFrame({"gene": sorted(df["gene"].unique())}).to_csv(
    feature_path, sep="\t", index=False, compression="gzip")
print(f"Wrote {feature_path} ({tsv['gene'].nunique()} genes)")

cmd = [
    fic.get("executable", "ficture"),
    "run_together",
    "--in-tsv", tsv_path,
    "--in-minmax", minmax_path,
    "--in-feature", feature_path,
    "--major-axis", major,
    "--out-dir", outdir,
    "--train-width", str(fic.get("train_width", 12)),
    "--n-factor", str(fic.get("n_factor", 12)),
    "--anchor-res", str(fic.get("anchor_res", 4)),
    "--min-ct-feature", str(fic.get("min_ct_feature", 20)),
    "--seed", str(fic.get("seed", 1)),
    "--threads", str(fic.get("threads", 4)),
    "--n-jobs", str(fic.get("n_jobs", 4)),
    "--all",
]
if fic.get("fit_width"):
    cmd += ["--fit-width", str(fic["fit_width"])]
if mu_scale:
    cmd += ["--mu-scale", str(mu_scale)]
if fic.get("plot_each_factor", False):
    cmd.append("--plot-each-factor")
print("Running:", " ".join(cmd))
subprocess.run(cmd, check=True)

pngs = sorted(glob.glob(os.path.join(outdir, "analysis", "**", "figure", "*.pixel.png"),
                        recursive=True))
for png in pngs:
    shutil.copy(png, os.path.join(plots, os.path.basename(png)))
    print(f"  saved {os.path.join(plots, os.path.basename(png))}")
htmls = sorted(glob.glob(os.path.join(outdir, "analysis", "**", "*.factor.info.html"),
                         recursive=True))
for html in htmls:
    print(f"  factor report: {html}")
if not pngs:
    common.save_placeholder_fig(os.path.join(plots, "00_ficture_pixel_decode.png"), dpi,
                                "no pixel decode PNG produced by ficture")
