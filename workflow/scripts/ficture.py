"""Rule: ficture - segmentation-free factor analysis (seqscope/ficture).

Exports the raw barcodes to the FICTURE input format (TSV with X/Y/gene/Count
sorted by the major axis, coordinate minmax, gene list) and runs
`ficture run_together --all`. See workflow/rules/06_ficture.smk.
"""

import glob
import gzip
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import matplotlib.pyplot as plt
import numpy as np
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
]
if fic.get("fit_width"):
    cmd += ["--fit-width", str(fic["fit_width"])]
if mu_scale:
    cmd += ["--mu-scale", str(mu_scale)]
if fic.get("external_model"):
    # projection mode: decode with a user-provided model instead of unsupervised LDA
    cmd += ["--decode-from-external-model",
            "--external-model", str(fic["external_model"]),
            "--fit-width", str(fic.get("fit_width") or fic.get("train_width", 12))]
    if fic.get("external_cmap"):
        cmd += ["--external-cmap", str(fic["external_cmap"])]
else:
    cmd.append("--all")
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


def annotate_transcripts(df, outdir, scale):
    """Assign each transcript the dominant FICTURE factor of its nearest decoded pixel.

    The raw `<decode>.pixel.tsv.gz` holds pixel X/Y in um with top-k factor columns
    (K1.., P1.. when lite top-k output is on, otherwise one column per factor).
    Returns (factor, p1, decode_path) or None when no decode output exists.
    """
    from scipy.spatial import cKDTree

    decodes = sorted(glob.glob(os.path.join(outdir, "analysis", "*", "*.decode.*.pixel.tsv.gz")))
    if not decodes:
        return None
    decode = decodes[0]
    if len(decodes) > 1:
        print(f"  multiple FICTURE models found ({len(decodes)}); annotating transcripts with {decode}")
    with gzip.open(decode, "rt") as fh:
        header = fh.readline().strip().split("\t")
    if "K1" in header:
        use = ["X", "Y", "K1"] + (["P1"] if "P1" in header else [])
    else:
        factor_cols = [c for c in header if c not in ("X", "Y")]
        use = ["X", "Y"] + factor_cols
    pix = pd.read_csv(decode, sep="\t", usecols=use)
    if "K1" in header:
        factor = pix["K1"].to_numpy()
        p1 = pix["P1"].to_numpy() if "P1" in use else np.ones(len(pix))
    else:
        proba = pix[use[2:]].to_numpy(dtype=float)
        factor = proba.argmax(axis=1)
        p1 = proba.max(axis=1)
    tree = cKDTree(pix[["X", "Y"]].to_numpy(dtype=float))
    pts = np.column_stack([df["x"].to_numpy(dtype=float) / scale,
                           df["y"].to_numpy(dtype=float) / scale])
    _, idx = tree.query(pts)
    return factor[idx], p1[idx], decode


ann = annotate_transcripts(df, outdir, scale)
ann_path = os.path.join(outdir, "transcripts_ficture.csv")
if ann is None:
    # no decode output: still write the declared annotation file (no factor columns)
    df[["x", "y", "gene"]].to_csv(ann_path, index=False)
    print(f"  no FICTURE decode found; wrote {ann_path} without factor columns")
else:
    factor, p1, decode = ann
    annotated = df[["x", "y", "gene"]].copy()
    annotated["ficture_factor"] = factor.astype(int)
    annotated["ficture_p1"] = np.asarray(p1, dtype=float)
    marker_file = common.marker_genes_file(cfg)
    if marker_file and os.path.isfile(marker_file):
        g2c = common.load_gene_celltype_map(marker_file)
        annotated["cell_type"] = annotated["gene"].map(g2c).fillna("unassigned")
    annotated.to_csv(ann_path, index=False)
    print(f"Wrote per-transcript FICTURE factors to {ann_path}")

    pseudobulk = pd.crosstab(annotated["ficture_factor"], annotated["gene"])
    pb_path = os.path.join(outdir, "pseudobulk_ficture.csv")
    pseudobulk.to_csv(pb_path)
    print(f"Wrote pseudobulk factor x gene counts to {pb_path}")

    # model-level QC: assignment confidence (p1) of the per-transcript factors
    model_id = os.path.basename(decode).split(".decode.")[0]
    p1 = annotated["ficture_p1"].to_numpy(dtype=float)
    ficture_qc = pd.DataFrame([{
        "model": model_id,
        "n_transcripts": int(len(annotated)),
        "n_genes": int(annotated["gene"].nunique()),
        "n_factors": int(annotated["ficture_factor"].nunique()),
        "mean_p1": float(p1.mean()),
        "frac_p1_ge_0.5": float((p1 >= 0.5).mean()),
    }])
    fqc_path = os.path.join(outdir, "ficture_qc.csv")
    ficture_qc.to_csv(fqc_path, index=False)
    print(f"Wrote FICTURE model QC to {fqc_path} "
          f"(mean p1 {p1.mean():.3f}, {(p1 >= 0.5).mean():.0%} of transcripts with p1 >= 0.5)")
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist(p1, bins=50, color="#1f77b4")
    ax.axvline(0.5, color="black", linestyle="dashed", label="p1 = 0.5")
    ax.set_xlabel("ficture_p1 (dominant factor probability)")
    ax.set_ylabel("transcripts")
    ax.set_title("FICTURE per-transcript assignment confidence")
    ax.legend()
    common.save_current_fig(os.path.join(plots, "07_ficture_p1_hist.png"), dpi)

    if marker_file and os.path.isfile(marker_file) and "cell_type" in annotated:
        qc_cfg = cfg.get("qc", {})
        summary = common.celltype_qc_summary(annotated["ficture_factor"], annotated["cell_type"], qc_cfg)
        summary = summary.rename(columns={"group": "factor"})
        summary["factor"] = summary["factor"].astype(int)
        ct_path = os.path.join(outdir, "ficture_factor_celltypes.csv")
        summary.to_csv(ct_path, index=False)
        for row in summary.itertuples():
            print(f"  factor {row.factor}: {row.qc_label} - dominant {row.dominant_celltype} "
                  f"({row.dominant_fraction:.0%} of {row.n_marker_transcripts} marker transcripts, "
                  f"entropy {row.entropy:.2f})")
        n_clean = int((summary["qc_label"] == "clean").sum())
        print(f"Wrote per-factor cell-type QC to {ct_path} ({n_clean}/{len(summary)} factors clean)")
        common.plot_qc_label_barplot(summary, "factor", "dominant_fraction",
                                     "FICTURE factor cell-type purity (clean vs mixed)",
                                     os.path.join(plots, "08_ficture_factor_celltype_qc.png"),
                                     dpi, qc_cfg)

    de_src = decode.replace(".pixel.tsv.gz", ".bulk_chisq.tsv")
    if os.path.isfile(de_src):
        de_dst = os.path.join(outdir, "ficture_de_bulk.tsv")
        shutil.copy(de_src, de_dst)
        de = pd.read_csv(de_src, sep="\t")
        print(f"FICTURE pseudo-bulk DE per factor copied to {de_dst}")
        for fac, grp in de.groupby("factor"):
            top = grp.sort_values("Chi2", ascending=False).head(5)["gene"].astype(str)
            print(f"  factor {fac}: top DE genes {', '.join(top)}")
    else:
        print(f"  no pseudo-bulk DE table found at {de_src}")

    rgb_tsv = os.path.join(os.path.dirname(decode), "figure", f"{model_id}.rgb.tsv")
    if os.path.isfile(rgb_tsv):
        rgb = pd.read_csv(rgb_tsv, sep="\t")
        vals = rgb[["R", "G", "B"]].to_numpy(dtype=float)
        if vals.max() <= 1.0:
            vals = vals * 255
        hexes = ["#%02x%02x%02x" % tuple(int(round(v)) for v in row) for row in vals]
        colors = pd.DataFrame({"factor": rgb["Name"].astype(int), "color": hexes})
        colors_path = os.path.join(outdir, "ficture_colors.csv")
        colors.to_csv(colors_path, index=False)
        print(f"Wrote FICTURE factor colors to {colors_path}")

        import matplotlib.colors as mcolors

        cmap_hex = dict(zip(colors["factor"], colors["color"]))
        factors = sorted(annotated["ficture_factor"].unique())
        lut = mcolors.ListedColormap([cmap_hex.get(f, "#cccccc") for f in factors])
        pos = annotated["ficture_factor"].map({f: i for i, f in enumerate(factors)})
        fig, ax = plt.subplots(figsize=(16, 16))
        ax.scatter(annotated["x"], annotated["y"], s=0.5, c=pos, cmap=lut,
                   vmin=0, vmax=max(len(factors) - 1, 1))
        ax.set_aspect("equal")
        ax.set_title("Transcripts colored by FICTURE factor")
        common.save_current_fig(os.path.join(plots, "05_transcripts_by_ficture_factor.png"), dpi)

    counts = annotated["ficture_factor"].value_counts().sort_index()
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.bar(counts.index.astype(str), counts.values)
    ax.set_xlabel("FICTURE factor")
    ax.set_ylabel("transcripts")
    ax.set_title("Transcripts per FICTURE factor")
    common.save_current_fig(os.path.join(plots, "06_transcripts_per_ficture_factor.png"), dpi)
