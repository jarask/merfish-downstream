"""Shared helpers for the merfish-downstream snakemake workflow scripts.

Ported from scripts/downstream-analysis/downstream_analysis.py (MerfishAnalysis repo).
All functions take the workflow config dict (snakemake.config) instead of argparse args.
"""

import glob
import os
from concurrent.futures import ProcessPoolExecutor

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DEFAULT_BASE = "/work/merfish_drive/MerfishWorkDir/Analysis_MERlin/analysis"


def exp_path(cfg):
    p = os.path.join(cfg["base_path"], cfg["exp_name"])
    if not os.path.isdir(p):
        raise FileNotFoundError(f"Experiment folder not found: {p}")
    return p


def results_dir(cfg):
    return os.path.join(cfg.get("results_dir", "results"), cfg["exp_name"])


def resolve_mosaic_folder(exp, mosaic_folder):
    candidate = os.path.join(exp, mosaic_folder)
    if os.path.isdir(candidate):
        return candidate
    fallback = os.path.join(exp, "GenerateMosaic_old")
    if os.path.isdir(fallback):
        return fallback
    raise FileNotFoundError(f"Mosaic folder not found: {candidate} (nor GenerateMosaic_old)")


def barcodes_csv(exp):
    return os.path.join(exp, "ExportBarcodes", "barcodes.csv")


def save_current_fig(path, dpi):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    plt.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close("all")
    print(f"  saved {path}")


def save_placeholder_fig(path, dpi, message):
    """Write a small PNG so a declared plot output always exists (e.g. a step that
    was skipped at runtime, or a plotting backend that failed)."""
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.axis("off")
    ax.set_title(message)
    save_current_fig(path, dpi)


def load_and_preprocess_mosaic(mosaic_folder, stainings, tophat_radius, rescale_max, z_plane=None):
    from skimage import exposure, morphology

    channels = []
    for staining in stainings:
        img = np.squeeze(np.load(os.path.join(mosaic_folder, f"mosaic_{staining}.npy")))
        if img.ndim > 2:
            # z-stack mosaic (z, y, x): collapse the leading axes to one 2D plane,
            # max projection by default (as in 02-cellpose-mosaic-segmentation*.ipynb)
            stack = img.reshape(-1, *img.shape[-2:])
            img = stack.max(axis=0) if z_plane is None else stack[z_plane]
            print(f"  {staining}: z-stack {stack.shape} -> 2D {img.shape} "
                  f"({'max projection' if z_plane is None else f'z-plane {z_plane}'})")
        if tophat_radius > 0:
            img = morphology.white_tophat(img, morphology.disk(tophat_radius))
        if rescale_max > 0:
            img = exposure.rescale_intensity(img, in_range=(0, rescale_max))
        channels.append(img)
    return np.stack(channels, axis=0)


def write_ome_zarr(image, path):
    """Write a (channels, y, x) image stack as a multi-channel OME Zarr (uint16)."""
    from ome_zarr.format import CurrentFormat
    from ome_zarr.writer import write_image

    arr = np.stack([np.clip(ch, 0, 65535).astype(np.uint16) for ch in image])
    axes = [{"name": "c", "type": "channel"},
            {"name": "y", "type": "space", "unit": "pixel"},
            {"name": "x", "type": "space", "unit": "pixel"}]
    write_image(arr, path, axes=axes, storage_options={"chunks": (1, 2048, 2048)},
                format=CurrentFormat())


_POLYGON_MASKS = None


def _init_polygon_worker(masks):
    global _POLYGON_MASKS
    _POLYGON_MASKS = masks


def _mask_id_to_polygon(task):
    from shapely.geometry import Polygon
    from skimage.measure import find_contours

    mask_id, slices = task
    if slices is None:
        return None
    r, c = slices
    shape = _POLYGON_MASKS.shape
    if r.start == 0 or c.start == 0 or r.stop == shape[0] or c.stop == shape[1]:
        # label touches the image border: keep the original full-array behaviour
        contours = find_contours(_POLYGON_MASKS == mask_id, 0.5)
        if not contours:
            return None
        coords = contours[0][:, [1, 0]]
    else:
        # crop to the label bounding box (plus a 1-px False ring) so find_contours
        # only scans the cell instead of the whole mosaic
        sub = np.zeros((r.stop - r.start + 2, c.stop - c.start + 2), dtype=bool)
        sub[1:-1, 1:-1] = _POLYGON_MASKS[r, c] == mask_id
        contours = find_contours(sub, 0.5)
        if not contours:
            return None
        coords = contours[0][:, [1, 0]]
        coords[:, 0] += c.start - 1
        coords[:, 1] += r.start - 1
    poly = Polygon(coords)
    if poly.is_valid and not poly.is_empty:
        return poly
    return None


def extract_polygons(masks, workers):
    from scipy.ndimage import find_objects

    mask_ids = np.unique(masks)
    mask_ids = mask_ids[mask_ids != 0]
    label_slices = find_objects(masks)
    tasks = [(int(m), label_slices[int(m) - 1]) for m in mask_ids]
    if workers > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_polygon_worker,
                                 initargs=(masks,)) as pool:
            results = pool.map(_mask_id_to_polygon, tasks,
                               chunksize=max(1, len(tasks) // (workers * 4)))
        return [p for p in results if p is not None]
    _init_polygon_worker(masks)
    return [p for p in map(_mask_id_to_polygon, tasks) if p is not None]


def load_codebook(exp):
    paths = sorted(glob.glob(os.path.join(exp, "codebook_*.csv")))
    if not paths:
        raise FileNotFoundError(f"No codebook_*.csv found in {exp}")
    codebook = pd.read_csv(paths[0])
    first = codebook.columns[0].lower()
    if first in ("unnamed: 0", "", "id", "barcode_id", "barcode"):
        codebook = codebook.set_index(codebook.columns[0])
    return codebook


def load_barcodes(exp, cfg):
    filt = cfg.get("filter_barcodes", {})
    asg = cfg.get("assignment", {})
    path = barcodes_csv(exp)
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Barcodes file not found: {path}")
    df = pd.read_csv(path)
    codebook = load_codebook(exp)
    df["gene"] = df["barcode_id"].map(codebook["name"])
    df = df[df["gene"].notna()].copy()

    if not filt.get("keep_controls", False):
        df = df[~df["gene"].str.contains("Blank", case=False)]
        df = df[~df["gene"].str.contains("NEGCTRL", case=False)]

    if filt.get("enabled", False):
        before = len(df)
        df = df[
            (df.mean_intensity > filt.get("mean_intensity_threshold", 0.0))
            & (df.max_intensity > filt.get("max_intensity_threshold", 0.0))
            & (df.area > filt.get("area_threshold", 0.0))
            & (df.mean_distance < filt.get("mean_distance_threshold", np.inf))
            & (df.min_distance < filt.get("min_distance_threshold", np.inf))
        ].copy()
        print(f"Barcode filtering: {before:,} -> {len(df):,} transcripts")

    if asg.get("no_swap_axes", False):
        df["x"] = df["x_pixel"]
        df["y"] = df["y_pixel"]
    else:
        # match the mosaic the segmentation was run on (polygons are x=mosaic column,
        # y=mosaic row): transcript x = y_pixel, y = x_pixel
        df["x"] = df["y_pixel"]
        df["y"] = df["x_pixel"]
    return df


def plot_barcode_filtering(df_raw, df_filtered, filt, path, dpi):
    specs = [
        ("mean_intensity", filt.get("mean_intensity_threshold", 0.0), "Mean Intensity", "green"),
        ("max_intensity", filt.get("max_intensity_threshold", 0.0), "Max Intensity", "teal"),
        ("area", filt.get("area_threshold", 0.0), "Area", "blue"),
        ("mean_distance", filt.get("mean_distance_threshold", np.inf), "Mean Distance", "purple"),
        ("min_distance", filt.get("min_distance_threshold", np.inf), "Min Distance", "orange"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(24, 10))
    for ax, (col, thresh, title, color) in zip(axes.flat, specs):
        cap = np.percentile(df_raw[col], 99)
        ax.hist(df_raw[col], bins=100, alpha=0.5, label="All", color="gray", range=(0, cap))
        ax.hist(df_filtered[col], bins=100, alpha=0.5, label="Filtered", color=color, range=(0, cap))
        if np.isfinite(thresh):
            ax.axvline(thresh, color="black", linestyle="dashed", label="Threshold")
        ax.set_title(title)
        ax.legend()
    axes[1, 2].axis("off")
    fig.tight_layout()
    save_current_fig(path, dpi)


def assign_transcripts(gdf, df, assigned_out, plot_path, dpi):
    from shapely import STRtree
    from shapely.geometry import Point

    tree = STRtree(gdf.geometry.values)
    points = np.array([Point(xy) for xy in zip(df["x"], df["y"])], dtype=object)
    pt_idx, cell_idx = tree.query(points, predicate="within")

    assigned = df.iloc[pt_idx].copy()
    assigned["cell_id"] = cell_idx + 1
    print(f"Assigned {len(assigned):,}/{len(df):,} transcripts to {assigned['cell_id'].nunique()} cells "
          f"({len(df) - len(assigned):,} unassigned)")

    assigned.to_parquet(assigned_out)

    fig, ax = plt.subplots(figsize=(20, 20))
    gdf.plot(ax=ax, facecolor="#eeeeee", edgecolor="black", linewidth=0.2)
    ax.scatter(assigned["x"], assigned["y"], c=assigned["cell_id"], s=1.0, cmap="nipy_spectral")
    ax.set_aspect("equal")
    ax.set_title("Transcripts assigned to segmented cells")
    save_current_fig(plot_path, dpi)
    return assigned


def build_adata(assigned, min_transcripts):
    import scipy.sparse as sp
    from anndata import AnnData

    counts = pd.crosstab(assigned["cell_id"], assigned["gene"])
    counts = counts[counts.sum(axis=1) >= min_transcripts]
    centroids = (
        assigned[assigned["cell_id"].isin(counts.index)]
        .groupby("cell_id")[["x", "y"]]
        .mean()
        .loc[counts.index]
    )
    adata = AnnData(
        X=sp.csr_matrix(counts.values),
        obs=pd.DataFrame(index=counts.index.astype(str)),
        var=pd.DataFrame(index=counts.columns.astype(str)),
    )
    if adata.n_obs == 0:
        raise RuntimeError(
            "No cells passed the min_transcripts filter and no transcripts were assigned. "
            "Check that the transcript coordinates match the segmentation coordinate system "
            "(set assignment.no_swap_axes: true) and lower assignment.min_transcripts."
        )
    adata.obsm["spatial"] = centroids.values
    print(f"AnnData: {adata.n_obs} cells x {adata.n_vars} genes (min_transcripts={min_transcripts})")
    return adata


def load_marker_genes(marker_genes_file):
    marker_df = pd.read_table(marker_genes_file)
    symbol_col = "geneNames" if "geneNames" in marker_df.columns else "symbol"
    return marker_df.groupby("cellType")[symbol_col].apply(list).to_dict()


def marker_genes_file(cfg):
    """Marker table path: top-level marker_genes_file, falling back to analysis.marker_genes_file."""
    return cfg.get("marker_genes_file") or cfg.get("analysis", {}).get("marker_genes_file")


def load_gene_celltype_map(marker_file):
    """gene -> cellType map from a marker table (cellType + geneNames/symbol columns).

    A gene listed for several cell types keeps its first occurrence (file order).
    """
    marker_df = pd.read_table(marker_file)
    symbol_col = "geneNames" if "geneNames" in marker_df.columns else "symbol"
    m = marker_df.dropna(subset=[symbol_col, "cellType"])
    m = m[~m[symbol_col].duplicated(keep="first")]
    return dict(zip(m[symbol_col], m["cellType"]))


QC_LABEL_COLORS = {
    "clean": "#2ca02c",
    "mixed": "#d62728",
    "low_marker_coverage": "#ff7f0e",
    "small": "#7f7f7f",
}


def celltype_qc_summary(labels, cell_types, qc_cfg):
    """Per-group QC of the marker cell-type annotation (clean vs mixed).

    labels / cell_types are aligned Series (e.g. a ficture_factor / sfumato_cluster /
    leiden column and the cell_type column). Returns one row per group with
    n_transcripts, n_marker_transcripts, marker_fraction, dominant_celltype,
    dominant_fraction, n_cell_types, entropy (normalized to [0, 1]) and qc_label:
      small                 - fewer than qc.min_group_transcripts transcripts
      low_marker_coverage   - marker_fraction below qc.min_marker_fraction
      clean                 - dominant_fraction >= qc.min_dominant_fraction and entropy <= qc.max_entropy
      mixed                 - everything else
    """
    qc_cfg = qc_cfg or {}
    min_marker_fraction = float(qc_cfg.get("min_marker_fraction", 0.2))
    min_dominant_fraction = float(qc_cfg.get("min_dominant_fraction", 0.6))
    max_entropy = float(qc_cfg.get("max_entropy", 0.7))
    min_group = int(qc_cfg.get("min_group_transcripts", 20))

    frame = pd.DataFrame({"label": np.asarray(labels), "cell_type": np.asarray(cell_types)})
    ct = pd.crosstab(frame["label"], frame["cell_type"])
    marker = ct.drop(columns=["unassigned"], errors="ignore")
    n_total = ct.sum(axis=1)
    n_marker = marker.sum(axis=1)
    marker_fraction = (n_marker / n_total).fillna(0.0)
    dominant = marker.idxmax(axis=1).where(n_marker > 0, "unassigned")
    dominant_fraction = (marker.max(axis=1) / n_marker.where(n_marker > 0)).fillna(0.0)
    n_cell_types = (marker > 0).sum(axis=1)
    p = marker.div(n_marker.where(n_marker > 0), axis=0).fillna(0.0)
    h = -(p * np.log2(p.where(p > 0, 1.0))).sum(axis=1)
    # normalize by the number of cell types observed in the group itself, so
    # entropy 1.0 = perfectly mixed among the types present in that group
    entropy = h / np.log2(n_cell_types.where(n_cell_types > 1, 2.0))
    entropy = entropy.where(n_cell_types > 1, 0.0)

    out = pd.DataFrame({
        "group": ct.index,
        "n_transcripts": n_total.to_numpy(),
        "n_marker_transcripts": n_marker.to_numpy(),
        "marker_fraction": marker_fraction.to_numpy(),
        "dominant_celltype": dominant.to_numpy(),
        "dominant_fraction": dominant_fraction.to_numpy(),
        "n_cell_types": n_cell_types.to_numpy(),
        "entropy": entropy.to_numpy(),
    })

    def _label(row):
        if row["n_transcripts"] < min_group:
            return "small"
        if row["marker_fraction"] < min_marker_fraction:
            return "low_marker_coverage"
        if row["dominant_fraction"] >= min_dominant_fraction and row["entropy"] <= max_entropy:
            return "clean"
        return "mixed"

    out["qc_label"] = [_label(row) for _, row in out.iterrows()]
    return out


def plot_qc_label_barplot(summary, group_col, value_col, title, path, dpi, qc_cfg):
    """Barplot of a per-group QC value (e.g. dominant_fraction), colored by qc_label."""
    qc_cfg = qc_cfg or {}
    fig, ax = plt.subplots(figsize=(max(8, len(summary) * 0.5), 5))
    colors = [QC_LABEL_COLORS.get(label, "#cccccc") for label in summary["qc_label"]]
    ax.bar(summary[group_col].astype(str), summary[value_col], color=colors)
    thresh = float(qc_cfg.get("min_dominant_fraction", 0.6))
    ax.axhline(thresh, color="black", linestyle="dashed",
               label=f"clean threshold ({thresh})")
    ax.set_xlabel(group_col)
    ax.set_ylabel(value_col)
    ax.set_title(title)
    ax.tick_params(axis="x", rotation=90)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in QC_LABEL_COLORS.values()]
    ax.legend(handles, QC_LABEL_COLORS.keys(), title="qc_label", loc="upper right")
    fig.tight_layout()
    save_current_fig(path, dpi)
