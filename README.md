# merfish-downstream

Downstream MERFISH analysis (MERlin -> scanpy/squidpy -> TissUUmaps) as a
[snakemake](https://snakemake.github.io/) workflow, ported from
`scripts/downstream-analysis/downstream_analysis.py` in the MerfishAnalysis repo.

Each step is its own snakemake rule with file outputs, so changing one step (or
its script) only re-runs that rule and the rules downstream of it — you no longer
re-run segmentation just to tweak the analysis.

## Pipeline

```
segmentation ──► assign_transcripts ──► proseg (optional) ──► analysis ──► tissuumaps
(cellpose)        (barcodes -> cells)     (refinement)         (scanpy)     (.tm4 viewer)
```

1. **segmentation** — Cellpose-SAM v2 (`cpsam_v2`, cellpose 4 API, GPU recommended)
   on the MERlin mosaic -> cell polygon parquet + raw masks + the preprocessed
   mosaic as OME Zarr (written once here, reused by tissuumaps)
2. **assign_transcripts** — assign `ExportBarcodes/barcodes.csv` transcripts to the
   segmented cells, optional QC filtering, build the cell x gene AnnData
3. **proseg** (optional, `proseg.enabled: true`) — proseg refinement via the
   proseg CLI binary; writes a SpatialData zarr + cell x gene table
4. **analysis** — scanpy/squidpy: preprocessing, UMAP, Leiden at several
   resolutions, spatial neighbors / neighborhood enrichment / Moran's I
5. **tissuumaps** — TissUUmaps v4 project (`.tm4` + zip): mosaic channels as a
   multi-channel OME Zarr, transcripts as points, segmentation polygons (proseg if
   it ran, otherwise Cellpose) colored by the lowest-resolution Leiden clusters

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
└── plots/                 one subfolder per rule (segmentation, assignment, ...)
```

## Notes

- Transcript coordinates are transposed to match the mosaic (x = y_pixel,
  y = x_pixel); set `assignment.no_swap_axes: true` if your export is already
  transposed.
- The `.tm4` project builder is vendored at
  `workflow/scripts/tissuumaps_builder.py` (from `make_tissuumaps_v4.py`), so
  this repo is self-contained.
