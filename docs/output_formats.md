# Output Formats

This document describes every file written to the `<run_dir>/` directory by the two analysis scripts.

---

## Overview

For each input mesh named `{sample}` (filename without extension), the following files are generated:

| File | Written by | Description |
|---|---|---|
| `{sample}_tunnel_y.ply` | `tenon_analysis.py` | Cropped, aligned tunnel mesh |
| `{sample}_aligned.ply` | `wood_nail_analysis.py` | Aligned full mesh |
| `{sample}_center_xyz.ply` | Both | Slice centroid point cloud |
| `{sample}_regression_line.ply` | Both | Best-fit centreline segment |
| `{sample}_slices.csv` | Both | Per-slice metrics table |
| `{sample}.png` | Both | Three-axis analysis plot |
| `metrics.csv` | Both (once, after all samples) | Cross-sample summary table |

> **Note:** Results are written into a new per-run subfolder (e.g., `run_YYYYmmdd_HHMMSS_mmm`) inside the chosen output directory. Previous runs are preserved.

---

## PLY Files

All PLY files use the standard [PLY format](http://paulbourke.net/dataformats/ply/) and can be opened in [MeshLab](https://www.meshlab.net/), [CloudCompare](https://www.danielgm.net/cc/), Blender, or any PLY-compatible viewer.

### `{sample}_tunnel_y.ply` *(tenon only)*

A triangulated mesh representing the isolated tenon bore (tunnel) surface after:
1. PCA alignment (`method='Vertex'`)
2. Y-Z face filtering (threshold 0.5)
3. Radius-based crop (1.2× tunnel radius)
4. 90° rotation around Z

All coordinates are in the same units as the input mesh (millimetres assumed).

### `{sample}_aligned.ply` *(nail only)*

The full nail/spike mesh after:
1. PCA alignment (`method='Normal'`)
2. 90° rotation around Z

### `{sample}_center_xyz.ply`

A **point cloud** (no faces) where each point is the centre of the fitted circle for one accepted slice. Points are ordered by increasing Y position.

When loaded alongside `{sample}_tunnel_y.ply` or `{sample}_aligned.ply` in a 3D viewer, these points trace the object's centreline.

### `{sample}_regression_line.ply`

A two-point **line path** representing the best-fit 3D line through the slice centres. The segment is centred at the centroid of the slice centres and extends 1.2× the total spread of the centres along the line direction — slightly longer than the data range for visibility.

---


### `{sample}_slices_viz.ply`

A diagnostic PLY containing:

1. The raw slice vertices used for circle fitting, with per-vertex RGB color encoding the per-point absolute residual to the fitted circle.
2. The fitted circle at each accepted slice, represented as a polyline (approximated by 64 vertices and an `edge` list).
3. The fitted circle center point for each slice.

This file is written in the same aligned coordinate system as `{sample}_aligned.ply` (spikes) or `{sample}_tunnel_y.ply` (tenons). Load them together to visually inspect slice placement and circle-fit quality.

## CSV Files

### `{sample}_slices.csv` — Per-Slice Metrics

One row per accepted cross-sectional slice. Slices with fewer than 6 vertices or with too many Y-facing face normals are not included.

| Column | Unit | Description |
|---|---|---|
| `y_mid` | mm | Y coordinate of the slab midpoint (the geometric centre of the slice band along the Y-axis) |
| `center_x` | mm | X coordinate of the fitted circle's centre |
| `center_y` | mm | Y coordinate of the fitted circle's centre (equal to `y_mid`) |
| `center_z` | mm | Z coordinate of the fitted circle's centre |
| `radius` | mm | Radius of the best-fit circle for this slice |
| `error` | mm | RMS residual of the circle fit: `√( mean( (dᵢ − r)² ) )` where `dᵢ` is the distance of each vertex to the circle centre |

**Optional additional columns (support gating diagnostics):**

When the slice-support safety mechanism is enabled (default), the CSV may include extra columns that quantify slice completeness and circumferential support. These help diagnose why some edge slices are skipped.

| Column | Unit | Description |
|---|---|---|
| `n_points` | — | Number of slice vertices used for fitting (after basic orientation filtering) |
| `coverage` | — | Fraction of occupied angular bins around the fitted centre (0–1) |
| `entropy` | — | Normalized Shannon entropy of angular-bin counts (0–1). High when points are spread across bins, low when clustered |
| `dist_score` | — | Circumferential distribution score: `coverage * entropy` (0–1) |
| `comp_score` | — | Completeness score: `1 − exp(−n_points / N0)` (0–1) |
| `support_score` | — | Joint support score: `(dist_score^α) * (comp_score^β)` (0–1). Slices below a threshold are skipped |
| `max_gap_frac` | — | Maximum angular gap around the circumference as a fraction of 2π (0–1) |
| `weighted_error` | mm | Weighted RMS residual from the angular-equalized circle fit |
| `support_cost` | mm | Combined cost: `error / (support_score + ε)`; higher values indicate unreliable fits |

**Notes:**
- Y coordinates are in the analysis frame (after PCA alignment and rotation). For nails, they are additionally normalised so Y = 0 corresponds to the larger-radius end.
- `error` is an absolute value in mm, not a ratio. For typical archaeological wood scans at millimetre scale, values below ~0.05 mm indicate a good fit.
- Gaps in `y_mid` values (non-consecutive) indicate skipped slices.

**Example excerpt:**

```
y_mid,center_x,center_y,center_z,radius,error
0.050,0.012,0.050,-0.003,3.841,0.021
0.150,0.011,0.150,-0.002,3.843,0.019
0.250,0.014,0.250,-0.005,3.839,0.023
...
```

---

### `metrics.csv` — Cross-Sample Summary

One row per input sample. Written once after all samples in the batch have been processed.

| Column | Unit | Description |
|---|---|---|
| `name` | — | Sample identifier (input filename without extension) |
| `RMSE` | mm | Root mean square of perpendicular distances from each slice centre to the regression line. **Measures straightness** — lower = straighter. |
| `Mean Radius` | mm | Arithmetic mean of the per-slice radii. **Measures average cross-sectional size.** |
| `Radius Std` | mm | Standard deviation of the per-slice radii. **Measures taper or radius variation** — higher = more tapered or irregular. |
| `Mean RMS` | mm | Arithmetic mean of the per-slice `error` values. **Measures average circularity quality** — lower = rounder cross-sections. |

All values are formatted to 3 decimal places.

**Example:**

```
name,RMSE,Mean Radius,Radius Std,Mean RMS
MGB_T01,0.124,3.841,0.018,0.022
MGB_T02,0.087,3.956,0.031,0.019
MGB_T03,0.201,3.712,0.044,0.035
```

---

## PNG Plot — `{sample}.png`

A 300 DPI three-axis plot saved to `<run_dir>/{sample}.png`.

### Axes

| Axis position | Colour | Marker | Line style | Data |
|---|---|---|---|---|
| Left Y-axis | Green | Circle (○) | Solid | Perpendicular distance of each slice centre to the regression line (mm) |
| Right Y-axis (inner) | Blue | Square (□) | Dashed | Fitted circle radius at each slice (mm) |
| Right Y-axis (outer, offset 60 pt) | Red | Cross (×) | Dotted | RMS circle-fitting error at each slice (mm) |

### X-axis

Position along the object's main (Y) axis in mm, normalised so the first accepted slice is at 0.

### Interpreting the Plot

**Distance to regression line (green):**
- Flat near zero → very straight object
- Systematic curve → the object bends along its length
- Random scatter → local surface irregularity

**Radius (blue):**
- Flat → uniform cylindrical cross-section
- Monotone increase or decrease → taper
- Oscillation → diameter variation (knots, tool marks, swelling)

**Fit RMS error (red):**
- Low values → nearly circular cross-sections
- High values at specific positions → local deformation, damage, or non-circular features at that position
- Persistently high → object cross-sections are not well-described by circles (consider whether the geometry is truly cylindrical)

### Y-axis Limits

The limits are set by the `y_max` argument passed to `plot_slice_analysis`. Default values used in the scripts:

| Script | `y_max` tuple | Axis 1 (green) | Axis 2 (blue) | Axis 3 (red) |
|---|---|---|---|---|
| `tenon_analysis.py` | `(0, 0.6, 3.5, 5.5, 0, 0.6)` | 0 – 0.6 mm | 3.5 – 5.5 mm | 0 – 0.6 mm |
| `wood_nail_analysis.py` | `(0, 1.3, 0, 6, 0, 0.8)` | 0 – 1.3 mm | 0 – 6.0 mm | 0 – 0.8 mm |

To change these limits, edit the `y_max` argument in the respective script.

---

## Using Outputs in a 3D Viewer

To perform a visual quality check for a single sample in MeshLab or CloudCompare:

1. Open `{sample}_tunnel_y.ply` (or `{sample}_aligned.ply`).
2. Import `{sample}_center_xyz.ply` as a second layer — the points should trace the interior centreline of the object.
3. Import `{sample}_regression_line.ply` as a third layer — the line should pass through the cloud of centroid points; significant deviations indicate curvature.

If the centroid points deviate substantially from the object's visual axis, the PCA alignment may need adjustment (try a different `method` parameter in `prin_dir`).
