# API Reference — `mesh_analysis` Package

All public functions are importable directly from the `mesh_analysis` package:

```python
from mesh_analysis import <function_name>
```

The complete public API is defined in `mesh_analysis/__init__.py`.

---

## Table of Contents

| Module | Function |
|---|---|
| `fitting` | [`prin_dir`](#prin_dir) |
| `fitting` | [`extract_faces_yz`](#extract_faces_yz) |
| `fitting` | [`crop_mesh_by_radius`](#crop_mesh_by_radius) |
| `fitting` | [`regression_line_from_xyz`](#regression_line_from_xyz) |
| `slicing` | [`analyze_cylinder_slices`](#analyze_cylinder_slices) |
| `slicing` | [`tunnel_cross_section_analysis`](#tunnel_cross_section_analysis) |
| `io` | [`get_files_full_path`](#get_files_full_path) |
| `io` | [`create_output_dir`](#create_output_dir) |
| `io` | [`save_xyz_as_ply`](#save_xyz_as_ply) |
| `io` | [`save_line_as_ply`](#save_line_as_ply) |
| `io` | [`save_slices_info_csv`](#save_slices_info_csv) |
| `io` | [`save_multi_metrics_to_csv`](#save_multi_metrics_to_csv) |
| `plotting` | [`plot_slice_analysis`](#plot_slice_analysis) |

---

## `fitting` module

---

### `prin_dir`

```python
prin_dir(vertices, faces, method='Normal') -> (VerT, RotMat)
```

Aligns a 3D mesh to its principal directions using a weighted structure tensor (PCA). Returns the centred and rotated vertices together with the rotation matrix.

**Axis mapping after alignment:**
- Longest principal axis → **Y**
- Second-longest → **Z**
- Shortest → **X**

The returned rotation matrix has a positive determinant (right-handed coordinate system). Each column's sign is chosen so that the largest-magnitude component is positive (deterministic orientation).

#### Parameters

| Name | Type | Default | Description |
|---|---|---|---|
| `vertices` | array-like (N, 3) | — | Vertex coordinates of the mesh |
| `faces` | array-like (M, 3), int | — | Triangle vertex indices. Both 0-based and 1-based indexing are accepted; 1-based is auto-converted. |
| `method` | `str` | `'Normal'` | Weighting strategy. One of `'Normal'`, `'Vertex'`, or `'VertexDir'`. See table below. |

**Method options:**

| Value | Sample vectors | Weights | Recommended for |
|---|---|---|---|
| `'Normal'` | Unit face normals | Triangle area | Surfaces where the orientation of faces dominates (nails, spikes) |
| `'Vertex'` | Centred vertex positions | Per-vertex surface area | Volumetric / filled objects (tenon bore) |
| `'VertexDir'` | Normalised vertex directions | Per-vertex surface area | Directional emphasis, similar to `'Vertex'` but scale-invariant |

#### Returns

| Name | Type | Description |
|---|---|---|
| `VerT` | ndarray (N, 3) | Centred and rotated vertex coordinates |
| `RotMat` | ndarray (3, 3) | Rotation matrix. Columns are the new X, Y, Z axes expressed in the original coordinate frame. `VerT = (V − centroid) @ RotMat` |

#### Raises

- `ValueError` — if `vertices` is not (N, 3), `faces` is not (M, 3), `method` is unrecognised, or inputs are degenerate (zero weights or empty faces for `method='Normal'`).

#### Example

```python
import trimesh
from mesh_analysis import prin_dir

mesh = trimesh.load("inputs/t/sample01.ply")
VerT, RotMat = prin_dir(mesh.vertices, mesh.faces, method='Vertex')
aligned_mesh = trimesh.Trimesh(vertices=VerT, faces=mesh.faces)
```

---

### `extract_faces_yz`

```python
extract_faces_yz(mesh, threshold=0.7) -> trimesh.Trimesh
```

Returns a new mesh containing only faces whose normals are predominantly in the Y-Z plane. Used to isolate cylindrical bore surfaces by discarding end-cap faces.

**Retention criterion:**

```
|nₓ| < (1 − threshold)   AND   ( |nᵧ| > threshold  OR  |n_z| > threshold )
```

#### Parameters

| Name | Type | Default | Description |
|---|---|---|---|
| `mesh` | `trimesh.Trimesh` | — | Input mesh (should be PCA-aligned first) |
| `threshold` | `float` | `0.7` | Normal-component threshold. Higher values are stricter (fewer faces kept). In `tenon_analysis.py` this is called with `0.5`. |

#### Returns

A new `trimesh.Trimesh` with remapped vertex indices, containing only the selected faces.

#### Raises

- `ValueError` — if no faces satisfy the criterion (try lowering `threshold`).

#### Example

```python
from mesh_analysis import extract_faces_yz

yz_mesh = extract_faces_yz(aligned_mesh, threshold=0.5)
```

---

### `crop_mesh_by_radius`

```python
crop_mesh_by_radius(mesh, centroid, radius) -> trimesh.Trimesh
```

Extracts the submesh containing only faces where **all three vertices** lie within `radius` of `centroid`. Returns the largest connected component of the result.

#### Parameters

| Name | Type | Description |
|---|---|---|
| `mesh` | `trimesh.Trimesh` | Full input mesh |
| `centroid` | array-like (3,) | 3D centre point to crop around |
| `radius` | `float` | Maximum Euclidean distance from centroid (same units as mesh) |

#### Returns

`trimesh.Trimesh` — the largest connected component inside the sphere.

#### Raises

- `ValueError` — if cropping removes all geometry (increase `radius`).

#### Example

```python
from mesh_analysis import crop_mesh_by_radius

cropped = crop_mesh_by_radius(aligned_mesh, centroid, max_dist * 1.2)
```

---

### `regression_line_from_xyz`

```python
regression_line_from_xyz(xyz_points) -> (line_point, line_dir, distances, centroid)
```

Fits a best-fit 3D line through a set of points using SVD (equivalent to PCA on the point cloud). Also returns the perpendicular distance from each input point to the fitted line.

#### Parameters

| Name | Type | Description |
|---|---|---|
| `xyz_points` | ndarray (N, 3) | 3D point coordinates (typically the slice centres) |

#### Returns

| Name | Type | Description |
|---|---|---|
| `line_point` | ndarray (3,) | A point on the fitted line (the centroid of the input points) |
| `line_dir` | ndarray (3,) | Unit direction vector of the fitted line |
| `distances` | ndarray (N,) | Perpendicular distance of each input point from the line (mm) |
| `centroid` | ndarray (3,) | Mean of the input points (same as `line_point` in this implementation) |

#### Raises

- `ValueError` — if fewer than 2 points are provided.

#### Example

```python
import numpy as np
from mesh_analysis import regression_line_from_xyz

xyz = np.array([s['center_3d'] for s in slices_info])
line_pt, line_dir, dists, centroid = regression_line_from_xyz(xyz)
rmse = np.sqrt(np.mean(dists**2))
```

---

## `slicing` module

---

### `analyze_cylinder_slices`

```python
analyze_cylinder_slices(
    mesh,
    thickness=0.5,
    max_error_ratio=0.2,
    max_y_fraction=0.05,
    store_slice_points=False,
    support_enabled=True,
    support_n_bins=24,
    support_n0=80.0,
    support_alpha=2.0,
    support_beta=1.0,
    support_min_points=6,
    support_min_score=0.15,
)
    -> list[dict]
```

Slices a mesh perpendicular to the Y-axis at regular intervals, fits a 2D circle to each slice's cross-section in the X-Z plane, and returns per-slice metrics.

Slices are skipped if they contain fewer than 6 vertices or if more than `max_y_fraction` of the associated face normals are Y-dominant (see [`check_slice_orientation`](#check_slice_orientation-internal) below).

#### Parameters

| Name | Type | Default | Description |
|---|---|---|---|
| `mesh` | `trimesh.Trimesh` | — | Mesh aligned so the main axis is Y |
| `thickness` | `float` | `0.5` | Slab thickness in mesh units (mm). Use `0.1` for tenons, `0.5` for nails. |
| `max_error_ratio` | `float` | `0.2` | Diagnostic threshold: `error/radius` above this flags `is_circle=False`. Does **not** filter out slices. |
| `max_y_fraction` | `float` | `0.05` | Maximum permitted fraction of Y-dominant normals in a slice before it is discarded. |
| `store_slice_points` | `bool` | `False` | If `True`, each slice dict also includes `slice_points` (Nx3) and `point_errors` (N). |
| `support_enabled` | `bool` | `True` | Enable the slice-support safety mechanism (completeness + circumferential distribution). |
| `support_n_bins` | `int` | `24` | Number of angular bins used to evaluate circumferential distribution. |
| `support_n0` | `float` | `80.0` | Completeness saturation constant `N0` in `1 - exp(-N/N0)`. |
| `support_alpha` | `float` | `2.0` | Exponent on the distribution term in the joint support score. |
| `support_beta` | `float` | `1.0` | Exponent on the completeness term in the joint support score. |
| `support_min_points` | `int` | `6` | Hard minimum number of slice vertices required when support gating is enabled. |
| `support_min_score` | `float` | `0.15` | Minimum joint support score required to attempt circle fitting. |

#### Returns

A list of dictionaries, one per accepted slice:

```python
{
    'y_mid':    float,           # Y coordinate of the slab midpoint (mm)
    'center_3d': np.ndarray,    # Shape (3,): [circle_cx, y_mid, circle_cz]
    'radius':   float,           # Fitted circle radius (mm)
    'error':    float,           # RMS residual of the circle fit (mm)
    'is_circle': bool            # True if error/radius <= max_error_ratio
}

If `support_enabled=True`, additional diagnostics are included (e.g., `support_score`, `coverage`, `entropy`, `n_points`, `max_gap_frac`, `weighted_error`, `support_cost`).
```

#### Example

```python
from mesh_analysis import analyze_cylinder_slices

slices = analyze_cylinder_slices(aligned_mesh, thickness=0.1, max_error_ratio=0.18)
print(f"{len(slices)} slices accepted")
for s in slices:
    print(f"y={s['y_mid']:.2f}  r={s['radius']:.3f}  err={s['error']:.4f}")
```

---

### `tunnel_cross_section_analysis`

```python
tunnel_cross_section_analysis(mesh) -> (centroid_3d, max_dist)
```

Analyses the cross-section of a tunnel mesh by projecting all vertices onto the Y-Z plane, computing the 2D centroid, and finding the maximum distance from the centroid to any projected vertex.

Used in the tenon pipeline to determine the tunnel's lateral extent before radius-based cropping.

#### Parameters

| Name | Type | Description |
|---|---|---|
| `mesh` | `trimesh.Trimesh` | Tunnel mesh, aligned so tunnel axis is approximately X |

#### Returns

| Name | Type | Description |
|---|---|---|
| `centroid_3d` | ndarray (3,) | `[mean_x, centroid_y, centroid_z]` — the tunnel centre in 3D |
| `max_dist` | `float` | Maximum 2D distance from Y-Z centroid to any vertex (mm) |

#### Example

```python
from mesh_analysis import tunnel_cross_section_analysis, crop_mesh_by_radius

centroid, max_dist = tunnel_cross_section_analysis(tunnel_mesh)
cropped = crop_mesh_by_radius(aligned_mesh, centroid, max_dist * 1.2)
```

---

#### `check_slice_orientation` (internal)

```python
check_slice_orientation(mesh, mask, max_y_fraction=0.05) -> bool
```

Called internally by `analyze_cylinder_slices`. Returns `True` if the slice is valid (mostly X/Z-facing faces) and `False` if it should be skipped (too many Y-facing faces).

Not exported from the package but available as `mesh_analysis.slicing.check_slice_orientation`.

---

## `io` module

---

### `get_files_full_path`

```python
get_files_full_path(directory_path) -> list[str]
```

Returns the full absolute path of every **file** (not subdirectory) in `directory_path`. Non-recursive — only immediate children are returned.

#### Parameters

| Name | Type | Description |
|---|---|---|
| `directory_path` | `str` | Path to the directory to scan |

#### Returns

`list[str]` — full paths to all files found.

#### Example

```python
from mesh_analysis import get_files_full_path

files = get_files_full_path("inputs/t")
# ['inputs/t/sample01.ply', 'inputs/t/sample02.ply', ...]
```

---

### `create_output_dir`

```python
create_output_dir(directory_path) -> None
```

Creates `directory_path` as an empty directory. If the path already exists (as a directory or file), it is **deleted first** (including all contents), then recreated.

> **Warning:** This is a destructive operation. Any files already in `directory_path` will be permanently removed. Back up outputs before re-running scripts.

#### Parameters

| Name | Type | Description |
|---|---|---|
| `directory_path` | `str` | Path to create |

---

### `save_xyz_as_ply`

```python
save_xyz_as_ply(points, filename) -> None
```

Saves a point cloud as a PLY file using `trimesh.PointCloud`.

#### Parameters

| Name | Type | Description |
|---|---|---|
| `points` | ndarray (N, 3) | Point coordinates |
| `filename` | `str` | Output file path (should end in `.ply`) |

#### Example

```python
from mesh_analysis import save_xyz_as_ply
import numpy as np

centers = np.array([s['center_3d'] for s in slices_info])
save_xyz_as_ply(centers, "outputs/sample01_centers.ply")
```

---

### `save_line_as_ply`

```python
save_line_as_ply(line_point, line_dir, length, filename) -> None
```

Saves a 3D line segment as a PLY path file. The segment is centred on `line_point` and extends ±`length/2` along `line_dir`.

#### Parameters

| Name | Type | Description |
|---|---|---|
| `line_point` | array-like (3,) | A point on the line (typically the centroid) |
| `line_dir` | array-like (3,) | Unit direction vector of the line |
| `length` | `float` | Total length of the exported segment (mm) |
| `filename` | `str` | Output file path (should end in `.ply`) |

#### Example

```python
import numpy as np
from mesh_analysis import save_line_as_ply, regression_line_from_xyz

xyz = np.array([s['center_3d'] for s in slices_info])
line_pt, line_dir, dists, centroid = regression_line_from_xyz(xyz)
length = np.ptp(xyz @ line_dir) * 1.2
save_line_as_ply(centroid, line_dir, length, "outputs/sample01_line.ply")
```

---

### `save_slices_info_csv`

```python
save_slices_info_csv(slices_info, filename) -> None
```

Writes the full per-slice analysis results to a CSV file.

#### Parameters

| Name | Type | Description |
|---|---|---|
| `slices_info` | `list[dict]` | Output of `analyze_cylinder_slices` |
| `filename` | `str` | Output CSV path |

**Output columns:** `y_mid`, `center_x`, `center_y`, `center_z`, `radius`, `error`

See [`output_formats.md`](output_formats.md) for column descriptions.

---

### `save_multi_metrics_to_csv`

```python
save_multi_metrics_to_csv(filename, *datasets) -> None
```

Writes a summary metrics table to CSV with one row per sample and one column per metric.

#### Parameters

| Name | Type | Description |
|---|---|---|
| `filename` | `str` | Output CSV path |
| `*datasets` | `tuple(str, list[dict])` | Variable number of `(column_header, data_list)` pairs. Each `data_list` is a list of single-key dicts `{sample_name: value}`. All lists must have the same length and the same sample names in the same order. |

#### Example

```python
from mesh_analysis import save_multi_metrics_to_csv

save_multi_metrics_to_csv(
    "outputs/metrics.csv",
    ("RMSE",        rmse_values),
    ("Mean Radius", mean_radius),
    ("Radius Std",  radius_std),
    ("Mean RMS",    mean_rms),
)
```

Where `rmse_values` is, for example, `[{"sample01": "0.123"}, {"sample02": "0.089"}]`.

---

## `plotting` module

---

### `plot_slice_analysis`

```python
plot_slice_analysis(slices_info, distances, title_name="", save=False, y_max=None) -> None
```

Generates a combined three-axis analysis plot:

- **Left axis (green, solid line with circles):** Perpendicular distance of each slice centre to the regression line.
- **Right axis (blue, dashed line with squares):** Circle radius at each slice.
- **Second right axis (red, dotted line with crosses):** RMS circle-fitting error at each slice.

The X-axis shows position along the object's Y-axis in mm, normalised to start at 0.

#### Parameters

| Name | Type | Default | Description |
|---|---|---|---|
| `slices_info` | `list[dict]` | — | Output of `analyze_cylinder_slices` |
| `distances` | array-like (N,) | — | Perpendicular distances from `regression_line_from_xyz` |
| `title_name` | `str` | `""` | Sample identifier, used in the plot title and (if saving) the filename |
| `save` | `bool` | `False` | If `True`, saves to `outputs/{title_name}.png` at 300 DPI. If `False`, displays interactively. |
| `y_max` | `float` or `tuple` | `None` | Y-axis limits. See table below. |

**`y_max` format:**

| Type | Behaviour |
|---|---|
| `None` | Matplotlib auto-scaling on all three axes |
| `float` | Applies `(−y_max, +y_max)` to all three axes |
| `tuple` of 6 values `(a1, b1, a2, b2, a3, b3)` | Sets axis 1 to `(a1, b1)`, axis 2 to `(a2, b2)`, axis 3 to `(a3, b3)` |

**Recommended `y_max` values from the scripts:**

| Analysis | `y_max` |
|---|---|
| Tenon | `(0, 0.6, 3.5, 5.5, 0, 0.6)` |
| Nail / Spike | `(0, 1.3, 0, 6, 0, 0.8)` |

#### Example

```python
from mesh_analysis import plot_slice_analysis

# Save to outputs/sample01.png
plot_slice_analysis(slices_info, distances, title_name="sample01", save=True,
                    y_max=(0, 0.6, 3.5, 5.5, 0, 0.6))

# Or display interactively
plot_slice_analysis(slices_info, distances, y_max=1.0)
```
