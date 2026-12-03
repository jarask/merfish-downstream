# merfish-downstream

Downstream MERFISH analysis (MERlin -> scanpy/squidpy -> TissUUmaps) as a
[snakemake](https://snakemake.github.io/) workflow, ported from
`scripts/downstream-analysis/downstream_analysis.py` in the MerfishAnalysis repo.

Each step is its own snakemake rule with file outputs, so changing one step (or
its script) only re-runs that rule and the rules downstream of it — you no longer
re-run segmentation just to tweak the analysis.

## Pipeline

```mermaid
flowchart LR
    subgraph inputs["Inputs (per experiment folder)"]
        BAR["ExportBarcodes/barcodes.csv"]
        MOS["GenerateMosaic/mosaic_*.npy"]
        CB["codebook_*.csv"]
    end

    MOS --> SEG["1. segmentation<br/>Cellpose-SAM v2"]
    SEG --> SEGB["segmentation/cellpose_masks.parquet<br/>+ tissuumaps/mosaic.ome.zarr"]

    BAR --> ASSIGN["2. assign_transcripts<br/>barcodes -> cells"]
    CB --> ASSIGN
    SEGB --> ASSIGN
    ASSIGN --> ADA["adata_assigned.h5ad"]

    ADA --> PROSEG{"proseg.enabled?"}
    PROSEG -->|yes| PR["3. proseg<br/>refinement"] --> ADP["proseg/adata_proseg.h5ad"]
    PROSEG -->|no| ANA
    ADP --> ANA
    ANA["4. analysis<br/>scanpy/squidpy<br/>normalization: scanpy | spanorm"] --> AD["adata.h5ad<br/>Leiden, UMAP, spatial stats, QC"]

    SEGB --> TM["5. tissuumaps<br/>.tm4 + zip"]
    BAR --> TM
    CB --> TM
    AD --> TM
    FANN --> TM
    SANN --> TM
    TM --> TMOUT["tissuumaps/&lt;exp&gt;.tm4, barcodes.csv with<br/>cell_type / ficture_factor / sfumato_cluster_K*"]

    BAR --> FIC{"ficture.enabled?"}
    FIC -->|yes| FI["6. ficture<br/>FICTURE LDA + pixel decode<br/>+ pseudobulk/DE/QC"]
    FI --> FANN["ficture/transcripts_ficture.csv<br/>+ pseudobulk, DE, QC tables"]

    BAR --> SFU{"sfumato.enabled?"}
    SFU -->|yes| SU["7a. sfumato_setup<br/>clone ale2sia-g/SFUMATO -> tools/"]
    SU --> SF["7b. sfumato<br/>bin + SVD + GPU BGM per K<br/>+ QC"]
    SF --> SANN["sfumato/transcripts_sfumato.csv<br/>+ per-K celltype QC tables"]
```

1. **segmentation** — Cellpose-SAM v2 (`cpsam_v2`, cellpose 4 API, GPU recommended)
   on the MERlin mosaic -> cell polygon parquet + raw masks + the preprocessed
   mosaic as OME Zarr (written once here, reused by tissuumaps)
2. **assign_transcripts** — assign `ExportBarcodes/barcodes.csv` transcripts to the
   segmented cells, optional QC filtering, build the cell x gene AnnData
3. **proseg** (optional, `proseg.enabled: true`) — proseg refinement via the
   proseg CLI binary; writes a SpatialData zarr + cell x gene table
4. **analysis** — scanpy/squidpy: preprocessing, UMAP, Leiden at several
   resolutions, spatial neighbors / neighborhood enrichment / Moran's I.
   Normalization is switchable via `analysis.normalization`: `scanpy`
   (`normalize_total` + `log1p`, default) or `spanorm` — [SpaNorm](https://github.com/BhuvaLab/SpaNorm)
   spatially-aware normalization through its Python port
   [spanormpy](https://github.com/BhuvaLab/spanormpy) (`pip install spanormpy`),
   which replaces the library-size normalization with a spatial regression fit
   (raw counts + `obsm["spatial"]`) and writes log-normalised counts to
   `layers["logcounts"]`; UMAP/Leiden/spatial stats then continue in scanpy.
   Tune it with the `analysis.spanorm:` params (`sample_p`, `df_tps`,
   `adj_method`, `backend`, `filter_genes_prop`, ...).
5. **tissuumaps** — TissUUmaps v4 project (`.tm4` + zip): mosaic channels as a
   multi-channel OME Zarr, transcripts as points, segmentation polygons (proseg if
   it ran, otherwise Cellpose) colored by the lowest-resolution Leiden clusters
6. **ficture** (optional, `ficture.enabled: true`) — [FICTURE](https://github.com/seqscope/ficture)
   segmentation-free analysis: exports the barcodes as a FICTURE transcript TSV and runs
   `ficture run_together --all` (hexagon LDA + pixel-level decoding). Also assigns each
   transcript its dominant factor (`transcripts_ficture.csv` with `ficture_factor`),
   writes a factor x gene pseudobulk (`pseudobulk_ficture.csv`) and copies FICTURE's
   pseudo-bulk DE table (`ficture_de_bulk.tsv`, top DE genes per factor)
7. **sfumato** (optional, `sfumato.enabled: true`) — [SFUMATO](https://github.com/ale2sia-g/SFUMATO)
   segmentation-free analysis: transcript binning + sparse SVD + GPU Bayesian Gaussian
   mixture cut at each `sfumato.k_list`; the repo is cloned once into `tools/SFUMATO`
   by the `sfumato_setup` rule. The BGM step needs the CUDA torch build from pixi.
   With `sfumato.save_transcript_proba: true` (default) each transcript gets a
   `sfumato_cluster_K<k>` column (`transcripts_sfumato.csv`)

## Setup

```bash
pixi install                 # default env (linux-64 / win-64, cuda 13.0)
```

## Run

Edit `config/config.yaml` (experiment name, paths, toggles, thresholds), then:

```bash
pixi run snake --cores 8                          # full workflow, current config
pixi run snake --cores 8 --config exp_name=20261116-MELA-R-C-1
pixi run snake --cores 8 --configfile config/config.local.yaml
```

Run only up to a single step by naming its output, e.g.:

```bash
pixi run snake results/<exp_name>/adata.h5ad --cores 8
pixi run snake results/<exp_name>/segmentation/cellpose_masks.parquet --cores 8
```

Force re-run of everything: add `--rerun-incomplete --forceall` (or delete
`results/`). Snakemake tracks each rule's script, so editing
`workflow/scripts/analyze.py` re-runs only `analysis` and `tissuumaps`.

## Outputs

All outputs go to `results/<exp_name>/` (change with `results_dir` in the config):

```
results/<exp_name>/
├── segmentation/          cellpose_masks.parquet, cellpose_masks.npy
├── assigned_transcripts.parquet
├── adata_assigned.h5ad
├── proseg/                <exp_name>.zarr, adata_proseg.h5ad   (if enabled)
├── adata.h5ad             analyzed AnnData (Leiden, UMAP, spatial)
├── transcripts_per_cell.csv, morans_I.csv
├── tissuumaps/            <exp_name>.tm4, mosaic.ome.zarr, barcodes.csv, cells.geojson/csv
├── tissuumaps.zip         shareable archive
├── ficture/               inputs/, Makefile, analysis/, transcripts_ficture.csv,
│                          pseudobulk_ficture.csv, ficture_de_bulk.tsv, ficture_colors.csv  (if enabled)
├── sfumato/               transcripts.csv, transcripts_sfumato.csv, sfumato_config.json,
│                          sfumato_colors_K*.csv, preprocess_cache_*, results/  (if enabled)
└── plots/                 one subfolder per rule (segmentation, assignment, ficture, sfumato, ...)
```

## Notes

- Transcript coordinates are transposed to match the mosaic (x = y_pixel,
  y = x_pixel); set `assignment.no_swap_axes: true` if your export is already
  transposed. The segmentation-free steps (ficture, sfumato) use the same
  orientation.
- FICTURE expects micrometer coordinates: set `ficture.mu_scale` to the number of
  coordinate units per µm (e.g. `1 / pixel_size_um` for MERlin pixel coordinates).
  SFUMATO's `bin_width` is in the same units as the x/y columns.
- When `ficture.enabled` / `sfumato.enabled` are true, the TissUUmaps `barcodes.csv`
  carries the segmentation-free labels as extra columns (`ficture_factor`,
  `sfumato_cluster_K<k>`), with matching color maps (`ficture-colors`,
  `sfumato-colors-K<k>`) — pick them as the point coloring in the TissUUmaps viewer.
- Set the top-level `marker_genes_file` (cellType + geneNames/symbol columns) to add a
  `cell_type` column to the TissUUmaps `barcodes.csv` (gene → cellType; genes listed for
  several cell types keep the first one). The same file annotates each FICTURE factor
  (`ficture_factor_celltypes.csv`) and each SFUMATO cluster
  (`sfumato_cluster_celltypes_K<k>.csv`) with its dominant cell type. For reference-based
  factors instead of unsupervised ones, FICTURE supports projection mode
  (`ficture.external_model` + `ficture.external_cmap`, FICTURE-format files — prepare them
  manually from your reference/marker file); SFUMATO has no reference mode, so annotating
  its clusters with the marker file afterwards is the way to go.

## QC

With `marker_genes_file` set, every group (FICTURE factor, SFUMATO cluster per K, Leiden
cluster) gets a cell-type QC label in the `*_celltypes*.csv` tables, driven by the `qc:`
config section:

- `clean` — one dominant cell type (`dominant_fraction >= qc.min_dominant_fraction`,
  `entropy <= qc.max_entropy`)
- `mixed` — marker transcripts spread over several cell types
- `low_marker_coverage` — too few marker-gene transcripts (`marker_fraction` below
  `qc.min_marker_fraction`)
- `small` — fewer than `qc.min_group_transcripts` transcripts

Each table carries `n_transcripts`, `n_marker_transcripts`, `marker_fraction`,
`dominant_celltype`, `dominant_fraction`, `n_cell_types`, `entropy`, `qc_label`, and a
colored barplot per method lands in `plots/` (`08_ficture_factor_celltype_qc.png`,
`sfumato_K<k>_celltype_qc.png`, `13_leiden_celltype_qc.png`).

Method-level QC without a marker file: `ficture_qc.csv` (mean `p1`, fraction of transcripts
with `p1 >= 0.5`) + p1 histogram, and `sfumato_qc.csv` per K (bins, clusters, mean
uncertainty, fraction of uncertain bins, cluster sizes) + uncertainty histograms. The
segmentation-based pipeline already plots barcode QC filters (`plots/assignment`) and
transcripts per cell (`plots/analysis`).
- The `.tm4` project builder is vendored at
  `workflow/scripts/tissuumaps_builder.py` (from `make_tissuumaps_v4.py`), so
  this repo is self-contained.
