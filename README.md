# MM_T_S_3D

A Python scientific analysis toolkit for quantitatively characterizing the morphology of cylindrical features from 3D mesh data. Developed for the analysis of the ancient wooden spikes and tenons recovered from the excavation of the Ma'agan Michael B Shipwreck.

---

## Overview

MM_T_S_3D processes triangulated 3D mesh files (`.ply`) representing cylindrical wooden elements — tenon tunnels and wooden nails/spikes — and extracts quantitative morphological metrics: **straightness**, **radius**, **taper**, and **circularity**. These measurements enable rigorous, reproducible characterisation of ancient woodworking techniques.

The toolkit provides two analysis pipelines:

| Script | Target Feature | Input directory |
|---|---|---|
| `tenon_analysis.py` | Tenon tunnel (hollow bore) | `inputs/t/` |
| `wood_nail_analysis.py` | Wooden nail / spike (external geometry) | `inputs/s/` |

---

## Features

- **Automatic PCA-based alignment** — orients each mesh to a canonical coordinate system regardless of original scan orientation
- **Slice-based cross-sectional analysis** — samples the object perpendicular to its main axis at configurable intervals
- **2D least-squares circle fitting** — measures radius and circularity at each cross-section
- **3D regression line fitting** — quantifies the straightness of the object's centreline
- **Batch processing** — processes all files in the input directory in one run
- **Structured outputs** — saves aligned meshes, centroid point clouds, regression lines, per-slice CSVs, a summary metrics CSV, and 300 DPI plots

---

## Requirements

```
Python >= 3.8
numpy
trimesh
matplotlib
scikit-learn
```

Install dependencies:

```bash
pip install numpy trimesh matplotlib scikit-learn
```

---

## Quick Start

1. Run the desired analysis script (from Spyder or from a terminal).

```bash
# For tenon/tunnel analysis
python tenon_analysis.py

# For nail/spike analysis
python wood_nail_analysis.py
```

2. The script will prompt you to select:
   - an input directory containing your mesh files
   - an output directory where results should be written

3. Results are written into a new per-run subfolder inside the chosen output directory:

``
<output_dir>/run_YYYYmmdd_HHMMSS_mmm/
``

Previous runs are preserved (nothing is deleted).


---

## Output Files

For each input file named `{sample}`:

| File | Description |
|---|---|
| `<run_dir>/{sample}_tunnel_y.ply` | Cropped, aligned tunnel mesh *(tenon only)* |
| `<run_dir>/{sample}_aligned.ply` | Aligned mesh *(nail only)* |
| `<run_dir>/{sample}_center_xyz.ply` | Slice centroid point cloud |
| `<run_dir>/{sample}_regression_line.ply` | Best-fit 3D centreline segment |
| `<run_dir>/{sample}_slices.csv` | Per-slice metrics (position, centre, radius, circle-fit error, and per-slice distance from the fitted 3D centreline) |
| `<run_dir>/{sample}_slices_viz.ply` | Diagnostic slice geometry (points colored by per-point circle-fit residuals + fitted-circle polylines + slice centers) |
| `<run_dir>/{sample}.png` | Three-axis analysis plot (300 DPI) |
| `<run_dir>/metrics.csv` | Summary table — one row per sample |

### Summary Metrics (`metrics.csv`)

| Column | Meaning |
|---|---|
| `RMSE` | RMS distance of slice centres from the regression line — measures **straightness** |
| `Mean Radius` | Mean cross-sectional radius (mm) |
| `Radius Std` | Standard deviation of radius — measures **taper / variation** |
| `Mean RMS` | Mean per-slice circle-fit error — measures **circularity quality** |
| `Line Angle vs Y (deg)` | Unsigned angle between the fitted 3D centreline and the Y axis; for tenons this is reported in the tenon-aligned frame (not the tunnel-rotated frame) |

---

## Project Structure

```
Version 0/
├── README.md
├── tenon_analysis.py          # Entry point: tenon tunnel analysis
├── wood_nail_analysis.py      # Entry point: nail/spike analysis
└── mesh_analysis/             # Core analysis package
    ├── __init__.py            # Public API exports
    ├── fitting.py             # PCA alignment, line fitting, mesh cropping
    ├── slicing.py             # Slice extraction and circle fitting
    ├── io.py                  # File I/O (PLY, CSV)
    └── plotting.py            # Visualisation
```

---

## Documentation

Detailed documentation is available in the [`docs/`](docs/) directory:

| Document | Contents |
|---|---|
| [`docs/getting_started.md`](docs/getting_started.md) | Installation, directory setup, step-by-step usage |
| [`docs/algorithms.md`](docs/algorithms.md) | Explanation of all algorithms and processing steps |
| [`docs/api_reference.md`](docs/api_reference.md) | Full API reference for the `mesh_analysis` package |
| [`docs/output_formats.md`](docs/output_formats.md) | Specification of all output file formats |

---

## Archaeological Context

This toolkit was developed for the **Ma'agan Michael B Shipwreck** project at the University of Haifa. The shipwreck, a Bronze Age vessel, preserves a remarkable collection of wooden joinery elements. MM_T_S_3D enables systematic geometric quantification of these elements from 3D photogrammetric or structured-light scans, supporting the study of ancient shipbuilding and carpentry traditions.
