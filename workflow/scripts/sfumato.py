"""Rule: sfumato - segmentation-free Bayesian clustering (ale2sia-g/SFUMATO).

Exports the raw barcodes to a transcript CSV, writes a SFUMATO JSON config from
the snakemake config and runs the upstream pipeline (`run_sfumato.py` = preprocess
+ GPU BGM) from a local clone of the SFUMATO repo. See workflow/rules/07_sfumato.smk.
"""

import glob
import json
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import matplotlib.pyplot as plt
import pandas as pd

import common

cfg = snakemake.config
sfu = cfg["sfumato"]
dpi = cfg.get("plot_dpi", 200)

exp = common.exp_path(cfg)
workdir = os.path.dirname(os.path.abspath(snakemake.output.results))  # results/<exp>/sfumato
os.makedirs(workdir, exist_ok=True)
plots = snakemake.output.plots
os.makedirs(plots, exist_ok=True)

repo = snakemake.params.repo
if not os.path.isabs(repo):
    repo = os.path.abspath(repo)
runner = os.path.join(repo, "run_sfumato.py")
if not os.path.isfile(runner):
    raise FileNotFoundError(
        f"SFUMATO repo not found at {repo} (run the sfumato_setup rule or set sfumato.repo_path)")

df = common.load_barcodes(exp, cfg)
cols = sfu.get("columns", {})
x_col, y_col, gene_col = cols.get("x", "x"), cols.get("y", "y"), cols.get("gene", "gene")
csv_path = os.path.join(workdir, "transcripts.csv")
pd.DataFrame({x_col: df["x"].values, y_col: df["y"].values,
              gene_col: df["gene"].values}).to_csv(csv_path, index=False)
print(f"Wrote {len(df):,} transcripts to {csv_path}")

run_name = cfg["exp_name"]
comp = int(sfu.get("comp", 10))
cache_dir = os.path.join(workdir, f"preprocess_cache_{run_name}")
outroot = os.path.abspath(snakemake.output.results)

sf_config = {
    "run_name": run_name,
    "input_csv": csv_path,
    "columns": {"x": x_col, "y": y_col, "gene": gene_col},
    "preprocess": {
        "k_list": list(sfu.get("k_list", [15, 20, 25, 30])),
        "bgm_oversample": float(sfu.get("bgm_oversample", 1.5)),
        "min_genes_per_bin": int(sfu.get("min_genes_per_bin", 120)),
        "bin_width": float(sfu.get("bin_width", 40)),
        "factor": int(sfu.get("factor", 8)),
        "seed": int(sfu.get("seed", 8)),
        "comp": comp,
        "save_p2r": bool(sfu.get("save_p2r", False)),
        "alpha": float(sfu.get("alpha", 1.0)),
        "cache_dir": cache_dir,
    },
    "bgm": {
        "outroot": outroot,
        "save_transcript_proba": bool(sfu.get("save_transcript_proba", False)),
        "merge_method": sfu.get("merge_method", "complete"),
        "merge_metric": sfu.get("merge_metric", "cosine"),
        "bgm_weight_prior": int(sfu.get("bgm_weight_prior", 1)),
    },
    "color": sfu.get("color", {"colormap": "gist_ncar", "colormap_start": 0.08,
                               "colormap_end": 0.92, "dendrogram_branch_linewidth": 3.0}),
    "umap": {"run": bool(sfu.get("umap", False)), "max_points": 200000, "umap_components": 3,
             "n_neighbors": 30, "min_dist": 0.15, "point_size": 0.35},
}
config_path = os.path.join(workdir, "sfumato_config.json")
with open(config_path, "w") as fh:
    json.dump(sf_config, fh, indent=2)
print(f"Wrote SFUMATO config to {config_path}")

cmd = [sys.executable, runner, "--config", config_path]
print("Running:", " ".join(cmd), f"(cwd={repo})")
subprocess.run(cmd, check=True, cwd=repo)

plotted = 0
qc_rows = []
for k in sfu.get("k_list", [15, 20, 25, 30]):
    bins = sorted(glob.glob(os.path.join(outroot, f"K{int(k)}", f"SVD{comp}",
                                         "*_binlevel_FULL.csv")))
    if not bins:
        print(f"  no bin-level output found for K={k}")
        continue
    bl = pd.read_csv(bins[0])
    cluster_sizes = bl["cluster"].value_counts()
    qc_rows.append({
        "K": int(k),
        "n_bins": int(len(bl)),
        "n_clusters": int(bl["cluster"].nunique()),
        "mean_uncertainty": float(bl["compl_p1"].mean()),
        "frac_bins_uncertain": float((bl["compl_p1"] > 0.5).mean()),
        "min_cluster_bins": int(cluster_sizes.min()),
        "median_cluster_bins": float(cluster_sizes.median()),
    })
    fig, ax = plt.subplots(figsize=(16, 16))
    ax.scatter(bl["x"], bl["y"], s=2, c=bl["color_hard"])
    ax.set_aspect("equal")
    ax.set_title(f"SFUMATO clusters (K={k})")
    common.save_current_fig(os.path.join(plots, f"sfumato_K{int(k)}_clusters.png"), dpi)
    fig, ax = plt.subplots(figsize=(16, 16))
    sc = ax.scatter(bl["x"], bl["y"], s=2, c=bl["compl_p1"], cmap="magma", vmin=0, vmax=1)
    ax.set_aspect("equal")
    ax.set_title(f"SFUMATO assignment uncertainty 1-p1 (K={k})")
    fig.colorbar(sc, ax=ax, shrink=0.6)
    common.save_current_fig(os.path.join(plots, f"sfumato_K{int(k)}_uncertainty.png"), dpi)
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist(bl["compl_p1"], bins=50, color="#9467bd")
    ax.axvline(0.5, color="black", linestyle="dashed", label="uncertain (>0.5)")
    ax.set_xlabel("compl_p1 (1 - p1)")
    ax.set_ylabel("bins")
    ax.set_title(f"SFUMATO bin uncertainty distribution (K={k})")
    ax.legend()
    common.save_current_fig(os.path.join(plots, f"sfumato_K{int(k)}_uncertainty_hist.png"), dpi)
    plotted += 1
    h5ads = glob.glob(os.path.join(os.path.dirname(bins[0]), "*_FULL.h5ad"))
    for h5ad in h5ads:
        print(f"  K={k} bin-level AnnData: {h5ad}")
if qc_rows:
    sfumato_qc = pd.DataFrame(qc_rows)
    sfumato_qc.to_csv(os.path.join(workdir, "sfumato_qc.csv"), index=False)
    print(f"Wrote SFUMATO per-K QC to {os.path.join(workdir, 'sfumato_qc.csv')}")
    for row in sfumato_qc.itertuples():
        print(f"  K={row.K}: {row.n_bins} bins, {row.n_clusters} clusters, "
              f"mean uncertainty {row.mean_uncertainty:.3f}, "
              f"{row.frac_bins_uncertain:.0%} bins uncertain")
if plotted == 0:
    common.save_placeholder_fig(os.path.join(plots, "00_sfumato_clusters.png"), dpi,
                                "no SFUMATO bin-level output found")

# per-transcript cluster annotation (one column pair per requested K) for TissUUmaps
ann = pd.read_csv(csv_path)
for k in sfu.get("k_list", [15, 20, 25, 30]):
    k = int(k)
    proba_files = sorted(glob.glob(os.path.join(outroot, f"K{k}", f"SVD{comp}",
                                                "*_transcripts_proba_FULL.csv")))
    if not proba_files:
        print(f"  no transcript-level posteriors for K={k} "
              "(set sfumato.save_transcript_proba: true)")
        continue
    proba = pd.read_csv(proba_files[0])
    if len(proba) != len(ann):
        raise ValueError(f"SFUMATO K={k} transcript posteriors have {len(proba)} rows, "
                         f"but the exported transcript CSV has {len(ann)}")
    pcols = [c for c in proba.columns if re.fullmatch(r"p\d+", c)]
    P = proba[pcols].to_numpy(dtype=float)
    ann[f"sfumato_cluster_K{k}"] = P.argmax(axis=1)
    ann[f"sfumato_p1_K{k}"] = P.max(axis=1)
    bin_files = sorted(glob.glob(os.path.join(os.path.dirname(proba_files[0]),
                                              "*_binlevel_FULL.csv")))
    if bin_files:
        bl = pd.read_csv(bin_files[0])
        cc = bl[["cluster", "color_hard"]].drop_duplicates().sort_values("cluster")
        cc.to_csv(os.path.join(workdir, f"sfumato_colors_K{k}.csv"), index=False)
ann_path = os.path.join(workdir, "transcripts_sfumato.csv")

marker_file = common.marker_genes_file(cfg)
if marker_file and os.path.isfile(marker_file):
    g2c = common.load_gene_celltype_map(marker_file)
    ann["cell_type"] = ann["gene"].map(g2c).fillna("unassigned")
    qc_cfg = cfg.get("qc", {})
    for k in sfu.get("k_list", [15, 20, 25, 30]):
        k = int(k)
        col = f"sfumato_cluster_K{k}"
        if col not in ann.columns:
            continue
        summary = common.celltype_qc_summary(ann[col], ann["cell_type"], qc_cfg)
        summary = summary.rename(columns={"group": "cluster"})
        summary["cluster"] = summary["cluster"].astype(int)
        ct_path = os.path.join(workdir, f"sfumato_cluster_celltypes_K{k}.csv")
        summary.to_csv(ct_path, index=False)
        for row in summary.itertuples():
            print(f"  K={k} cluster {row.cluster}: {row.qc_label} - dominant "
                  f"{row.dominant_celltype} ({row.dominant_fraction:.0%} of "
                  f"{row.n_marker_transcripts} marker transcripts, entropy {row.entropy:.2f})")
        n_clean = int((summary["qc_label"] == "clean").sum())
        print(f"  K={k}: {n_clean}/{len(summary)} clusters clean -> {ct_path}")
        common.plot_qc_label_barplot(summary, "cluster", "dominant_fraction",
                                     f"SFUMATO K={k} cluster cell-type purity (clean vs mixed)",
                                     os.path.join(plots, f"sfumato_K{k}_celltype_qc.png"), dpi, qc_cfg)

ann.to_csv(ann_path, index=False)
print(f"Wrote per-transcript SFUMATO clusters to {ann_path}")
