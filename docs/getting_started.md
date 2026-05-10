# Getting Started

This guide walks you through installing dependencies, setting up the required directory layout, and running both analysis pipelines from scratch.

---

## 1. Requirements

MM_T_S_3D is a pure-Python toolkit. You need:

- **Python 3.8 or later**
- The following third-party packages:

| Package | Tested purpose |
|---|---|
| `numpy` | All numerical computation (matrices, SVD, eigendecomposition) |
| `trimesh` | 3D mesh loading, manipulation, connected-component splitting, PLY export |
| `matplotlib` | Plot generation |
| `scikit-learn` | Imported (available for future clustering steps) |

Install everything at once:

```bash
pip install numpy trimesh matplotlib scikit-learn
```

Or, if you use a conda environment:

```bash
conda install numpy matplotlib scikit-learn
pip install trimesh
```

---

## 2. Input File Format

Both scripts expect **triangulated 3D meshes** in **PLY format** (`.ply`).

Meshes should:
- Be **triangulated** — all faces must be triangles (not quads or n-gons).
- Use **millimetres** as the unit of measurement (the slice thickness defaults and all output metrics are in mm).
- Be a reasonably clean scan — the PCA alignment and circle-fitting steps are tolerant of noise but will degrade with large holes or disconnected fragments.

If your meshes are in another format (OBJ, STL, etc.) you can convert them using [MeshLab](https://www.meshlab.net/) or [Blender](https://www.blender.org/) before running the toolkit.

---

## 3. Directory Layout

The scripts expect this folder structure relative to wherever you run them from:

```
Version 0/              ← Run scripts from here (project root)
├── tenon_analysis.py
├── wood_nail_analysis.py
├── mesh_analysis/
├── inputs/
│   ├── t/              ← Put tenon/tunnel mesh files here (.ply)
│   └── s/              ← Put nail/spike mesh files here (.ply)
└── outputs/            ← Optional; you will choose an output folder at runtime
```

Create the input directories before your first run:

```bash
mkdir -p inputs/t inputs/s
```

Then place your `.ply` files in the appropriate subdirectory. File names (without the extension) are used as sample identifiers in all outputs, so give them descriptive, unique names (e.g., `MGB_T01.ply`, `MGB_S12.ply`).

---

## 4. Running the Tenon Analysis

The tenon script analyses the **internal bore (tunnel)** of tenon joints.

```bash
python tenon_analysis.py
```

### What it does, step by step

1. Scans `inputs/t/` and loads each `.ply` file with trimesh.
2. **PCA alignment** using vertex positions (`method='Vertex'`): centres and rotates the mesh so the longest axis maps to Y, the second-longest to Z, and the shortest to X.
3. **Face filtering**: keeps only faces whose normals are predominantly in the Y-Z plane (threshold 0.5), discarding end-cap faces.
4. **Component extraction**: splits the filtered mesh into connected components and selects the **second-largest** as the tunnel geometry.
5. **Tunnel cross-section analysis**: projects tunnel vertices onto the Y-Z plane, finds the centroid and maximum radius.
6. **Radius-based crop**: retains only the portion of the original aligned mesh within 1.2× the tunnel radius of the tunnel centroid.
7. **Rotation**: applies a 90° rotation around the Z-axis to produce the canonical orientation.
8. **Slice analysis**: slices the tunnel mesh at 0.1 mm intervals perpendicular to Y, fits a 2D circle to each slice, records centre, radius, and RMS error.
9. **Regression line**: fits a 3D line through all slice centres via PCA/SVD; computes perpendicular distances.
10. **Output**: saves all result files to a per-run folder inside your chosen output directory.

### Key parameters (edit directly in the script)

| Parameter | Default | Effect |
|---|---|---|
| `input_dir` | `"inputs/t"` | Source directory |
| `output_dir` | `"outputs"` | Destination directory |
| `threshold` in `extract_faces_yz` | `0.5` | How aggressively end caps are removed |
| `thickness` in `analyze_cylinder_slices` | `0.1` mm | Slice resolution |
| `max_error_ratio` | `0.18` | Diagnostic circularity threshold |
| `y_max` in `plot_slice_analysis` | `(0, 0.6, 3.5, 5.5, 0, 0.6)` | Y-axis limits for the three plot axes |

---

## 5. Running the Nail / Spike Analysis

The nail script analyses the **external surface** of wooden nails and spikes.

```bash
python wood_nail_analysis.py
```

### What it does, step by step

1. Scans `inputs/s/` and loads each `.ply` file.
2. **PCA alignment** using face normals (`method='Normal'`): centres and rotates the mesh to the canonical orientation.
3. **Rotation**: applies a 90° rotation (different matrix from the tenon script) to bring the main axis to Y.
4. **Slice analysis**: slices at 0.5 mm intervals, fits circles, records metrics.
5. **Y-axis normalisation**: fits a linear regression of radius vs. Y position. If radius *increases* with Y (larger end at the top), the Y coordinates are **flipped** so that the larger end always sits at Y = 0. Otherwise, Y is simply shifted so the minimum is 0. This ensures consistent orientation across all samples.
6. **Regression line**: fitted on the normalised centres.
7. **Output**: saves all result files to a per-run folder inside your chosen output directory.

### Key parameters

| Parameter | Default | Effect |
|---|---|---|
| `input_dir` | `"inputs/s"` | Source directory |
| `thickness` in `analyze_cylinder_slices` | `0.5` mm | Coarser resolution suitable for nails |
| `y_max` in `plot_slice_analysis` | `(0, 1.3, 0, 6, 0, 0.8)` | Y-axis limits scaled for nail geometry |

---

## 6. Reading the Outputs

After a successful run you will find the following in the per-run output folder:

```
outputs/
├── {sample}_tunnel_y.ply      ← Cropped tunnel mesh (tenon only)
├── {sample}_aligned.ply       ← Aligned mesh (nail only)
├── {sample}_center_xyz.ply    ← Slice centres as a point cloud
├── {sample}_regression_line.ply  ← Fitted centreline segment
├── {sample}_slices.csv        ← Per-slice data table
├── {sample}.png               ← Three-axis analysis plot
└── metrics.csv                ← One-row-per-sample summary
```

The `.ply` files can be opened in [MeshLab](https://www.meshlab.net/), [CloudCompare](https://www.danielgm.net/cc/), or any other 3D viewer that supports PLY. Load multiple files together to overlay the original mesh, the slice centres, and the regression line for a visual quality check.

See [`output_formats.md`](output_formats.md) for a full description of every column in the CSV files and every axis in the plots.

---

## 7. Troubleshooting

| Symptom | Likely cause | Fix |
|---|---|---|
| `ValueError: Could not find at least two components` | The Y-Z face filter removed too much geometry | Lower the `threshold` argument to `extract_faces_yz` (try 0.3) |
| `ValueError: No faces found with the given threshold` | Threshold too high for this mesh | Same as above |
| `ValueError: Cropping removed all geometry` | Tunnel radius estimate is too small | Check that the correct component is being selected |
| Very few slices in output | Mesh is too thin or slice thickness is too large | Reduce `thickness` |
| Circle fit errors are very large | Mesh has significant surface noise | Pre-smooth in MeshLab before running |
| Previous run overwritten | No | Each run writes to a new run folder |
