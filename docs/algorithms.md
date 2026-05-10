# Algorithms and Processing Pipeline

This document describes every algorithm used in MM_T_S_3D, the mathematical foundations behind each step, and the design choices made for this application.

---

## Pipeline Overview

Both entry-point scripts follow the same high-level pipeline, differing only in the preprocessing step:

```
Input .ply mesh
       │
       ▼
[1] PCA Alignment
       │
       ▼
[2] Preprocessing
    ├─ (Tenon) Face filtering → component split → tunnel crop
    └─ (Nail)  Direct rotation
       │
       ▼
[3] Slice-based Cross-Sectional Analysis
       │
       ▼
[4] 3D Regression Line Fitting
       │
       ▼
[5] Y-axis Normalisation  (nail only)
       │
       ▼
[6] Output generation
```

---

## Step 1 — PCA Alignment (`prin_dir`)

**File:** `mesh_analysis/fitting.py`

### Purpose

Raw 3D scans have arbitrary orientation in the scanner coordinate frame. Before any measurement can be made, all meshes must be brought into the same canonical orientation. `prin_dir` accomplishes this by finding the axes of greatest geometric variation (the *principal directions*) and rotating the mesh so that:

- The **longest** principal axis maps to **Y**
- The **second-longest** maps to **Z**
- The **shortest** maps to **X**

### Mathematical Formulation

The function builds a **weighted structure tensor** — a 3 × 3 symmetric positive semi-definite matrix that encodes the spatial distribution of the mesh:

```
T = Σᵢ wᵢ · sᵢ · sᵢᵀ
```

where **sᵢ** are sample vectors and **wᵢ** are their weights. The eigenvectors of T are the principal directions; the eigenvalues measure the variance along each direction.

### Three PCA Methods

The choice of sample vectors and weights distinguishes the three available methods:

| Method | Sample vectors **s** | Weights **w** | Best for |
|---|---|---|---|
| `'Normal'` | Unit face normals | Triangle area | Surface-dominant features; used for nails/spikes |
| `'Vertex'` | Centred vertex positions | Per-vertex surface area (⅓ of incident face areas) | Volume-distributed features; used for tenon tunnels |
| `'VertexDir'` | Normalised vertex directions | Per-vertex surface area | Directional analysis of elongated objects |

The **per-vertex surface area** is computed as the sum of one-third of the area of each incident triangle — a standard area-weighted vertex attribution.

### Implementation Details

1. **Centring**: subtract the mean vertex position before all computations.
2. **Per-face geometry**: edge vectors **e₁ = v₂ − v₁**, **e₂ = v₃ − v₁**; cross product gives area-scaled normal; face area = ½ ‖**e₁** × **e₂**‖.
3. **Structure tensor**: `T = (S ⊙ w)ᵀ · S` where S is the matrix of sample row-vectors and ⊙ denotes column-wise scaling by the weight vector.
4. **Eigendecomposition**: `np.linalg.eigh` returns eigenvalues in ascending order; reversed to get descending.
5. **Deterministic sign**: for each eigenvector, the sign is chosen so that the largest-magnitude component is positive.
6. **Right-handedness**: if `det(RotMat) < 0`, the third column is negated.
7. **Axis remapping**: `RotMat = [shortest | longest | second]` — columns reordered so that projecting onto RotMat yields (X, Y, Z) = (short, long, medium).

### Output

`prin_dir` returns:
- `VerT` — the centred and rotated vertex array (N × 3)
- `RotMat` — the 3 × 3 rotation matrix (columns = new X, Y, Z axes in original coordinates)

---

## Step 2a — Tenon Preprocessing

### Face Filtering (`extract_faces_yz`)

The aligned tenon mesh contains both the cylindrical bore surface and the flat end caps. Slice analysis requires only the bore surface. Faces are retained if and only if their outward normal has a small X component **and** a large Y or Z component:

```
keep  ⟺  |nₓ| < (1 − threshold)  AND  ( |nᵧ| > threshold  OR  |n_z| > threshold )
```

With `threshold = 0.5`, a face is kept when its normal lies within ~60° of the Y-Z plane.

### Connected Component Extraction

After face filtering, `trimesh.split()` decomposes the mesh into connected components. The **second-largest** component by face count is taken as the tunnel mesh. The largest component is typically the outer tenon body; the second-largest is the inner bore surface.

### Tunnel Cross-Section Analysis (`tunnel_cross_section_analysis`)

To determine how much of the original mesh lies within the tunnel region:

1. Project all tunnel-mesh vertices onto the Y-Z plane.
2. Compute the 2D centroid.
3. Find the maximum distance from the centroid to any projected vertex — this is the tunnel radius.
4. Lift the centroid back to 3D using the mean X coordinate.

### Radius-Based Crop (`crop_mesh_by_radius`)

The original aligned mesh is then cropped: faces where **all three vertices** lie within 1.2× the tunnel radius of the tunnel centroid are retained. The factor 1.2 provides a small margin to avoid clipping the bore boundary. After masking, the largest connected component is returned.

---

## Step 2b — Nail / Spike Preprocessing

Nails do not require component extraction. After PCA alignment, a 90° rotation is applied directly:

```
R = [[0, -1, 0],
     [1,  0, 0],
     [0,  0, 1]]
```

This is different from the tenon rotation (`[[0,1,0],[-1,0,0],[0,0,1]]`) because the PCA assigns axes differently depending on whether normals or vertices are used for the structure tensor.

---

## Step 3 — Slice-Based Cross-Sectional Analysis (`analyze_cylinder_slices`)

**File:** `mesh_analysis/slicing.py`

### Slice Extraction

The mesh is sampled by moving a slab of thickness `t` along the Y-axis from `y_min` to `y_max`. For each position `y`:

1. Collect all vertices with `y ≤ vᵧ < y + t`.
2. Skip if fewer than 6 vertices are found (too sparse to fit a circle reliably).
3. **Orientation check** — skip if the slice is dominated by Y-facing faces (see below).

### Slice Orientation Validation (`check_slice_orientation`)

End-cap regions and transitions between surfaces can produce slices where most faces are nearly parallel to the Y-axis (i.e., the slab cuts through flat surfaces rather than cylindrical walls). These slices yield poor circle fits and should be discarded.

For each slice, the function:
1. Finds all mesh faces that include at least one vertex from the slice.
2. Determines the dominant axis of each face normal (X=0, Y=1, Z=2) using `argmax(|normal|)`.
3. Computes the fraction of faces where Y dominates: `frac_y`.
4. Rejects the slice if `frac_y > max_y_fraction` (default 0.05 — i.e., 5%).

### 2D Circle Fitting (`fit_circle_2d`)

Slice vertices are projected onto the X-Z plane (ignoring Y). The least-squares circle fit is set up by expanding the circle equation:

```
(x − cₓ)² + (z − c_z)² = r²
```

into a linear form:

```
2cₓ·x  +  2c_z·z  +  (r² − cₓ² − c_z²)  =  x² + z²
```

which is solved as `Aθ = b` where:

```
A = [2x, 2z, 1]   (N × 3 matrix)
b = x² + z²       (N-vector)
θ = [cₓ, c_z, c]  (unknown vector)
```

`np.linalg.lstsq` gives the minimum-norm least-squares solution. The radius is recovered as:

```
r = √(cₓ² + c_z² + c)
```

The RMS fitting error is:

```
e_rms = √( mean( (dᵢ − r)² ) )
```

where `dᵢ = ‖(xᵢ, zᵢ) − (cₓ, c_z)‖` is the distance of each point to the circle centre.

### Slice Record

Each accepted slice produces a record:

```python
{
    'y_mid':    float,        # Y midpoint of the slab
    'center_3d': np.array,   # [cₓ, y_mid, c_z] — circle centre lifted to 3D
    'radius':   float,        # Fitted circle radius (mm)
    'error':    float,        # RMS fitting error (mm)
    'is_circle': bool         # Diagnostic: error/radius <= max_error_ratio
}
```

---

## Step 4 — 3D Regression Line Fitting (`regression_line_from_xyz`)

**File:** `mesh_analysis/fitting.py`

The collection of slice centres forms a 3D point cloud. Ideally, for a perfectly straight cylinder, all centres would be collinear. Deviations from collinearity measure curvature or misalignment.

### Line Fitting (`fit_3d_line`)

The best-fit 3D line is the first principal component of the centred point cloud, obtained via Singular Value Decomposition:

```
M = points − centroid
M = U · Σ · Vᵀ
direction = V[0, :]   (row of Vᵀ corresponding to largest singular value)
```

This is equivalent to PCA on the point cloud but computed directly through SVD.

### Perpendicular Distance (`point_line_distance`)

The perpendicular distance from a point **p** to a line defined by point **p₀** and unit direction **d** is:

```
distance = ‖(p − p₀) × d‖ / ‖d‖
```

### RMSE

The root mean square of all perpendicular distances is the primary **straightness** metric:

```
RMSE = √( (1/N) · Σᵢ dᵢ² )
```

A lower RMSE indicates a straighter centreline.

---

## Step 5 — Y-axis Normalisation (Nail / Spike Only)

Nails and spikes are tapered — they have a larger radius at one end (the head) and a smaller radius at the tip. To ensure consistent measurement orientation across all samples, the Y-axis is normalised so the **larger-radius end** is always at Y = 0.

The algorithm:
1. Collects the Y midpoints and radii of all accepted slices.
2. Fits a linear regression of radius on Y: `radius ≈ slope · Y + intercept`.
3. If `slope > 0` (radius increases with Y, so the large end is at high Y): **flip** — `Y_new = Y_max − Y_old`.
4. If `slope ≤ 0` (large end already at low Y): **shift** — `Y_new = Y_old − Y_min`.

After normalisation, the regression line is re-fitted on the adjusted centres.

---

## Coordinate System Convention

After alignment and rotation, all objects share the same convention:

| Axis | Meaning |
|---|---|
| Y | Main axis of the object (length direction) |
| X | One transverse direction |
| Z | Other transverse direction |
| Y = 0 | Larger-radius end (nails) or arbitrary end of bore (tenons) |

Cross-sections are sampled in the **X-Z plane** at each Y position.

---

## Notes on Robustness

- **Degenerate slices** (< 6 vertices, or > 5% Y-facing faces) are silently skipped. The resulting gaps in the Y-position sequence are visible in the output CSV and plot.
- **Circle fit quality** is reported via `is_circle` (boolean) and `error` (mm) in every slice record but is not used to gate further computations; all accepted slices contribute to the RMSE and mean-radius metrics.
- **1-based face indexing** (common in some mesh exporters) is auto-detected and corrected in `prin_dir`.
- **Right-handed coordinate system** is enforced after both the initial eigendecomposition and the axis-remapping step.
