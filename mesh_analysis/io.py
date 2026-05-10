import csv
import numpy as np
import os
from pathlib import Path
from datetime import datetime
import trimesh


def _ensure_parent_dir(filename: str | os.PathLike) -> None:
    Path(filename).expanduser().resolve().parent.mkdir(parents=True, exist_ok=True)


def save_xyz_as_ply(points, filename):
    """Save Nx3 points as a PLY point cloud."""
    _ensure_parent_dir(filename)
    cloud = trimesh.PointCloud(points)
    cloud.export(filename)
    print(f"Saved: {filename}")


def save_line_as_ply(line_point, line_dir, length, filename):
    """Save a regression line as a PLY (2 points representing a segment)."""
    _ensure_parent_dir(filename)
    half_len = length / 2
    p1 = line_point - line_dir * half_len
    p2 = line_point + line_dir * half_len
    line = trimesh.load_path(np.array([p1, p2]))
    line.export(filename)
    print(f"Saved: {filename}")


def get_files_full_path(directory_path, extensions=None):
    """Return full paths of files in a directory.

    Parameters
    ----------
    directory_path : str
    extensions : None or iterable of str
        If provided, only files with these suffixes will be returned.
        Examples: ['.ply', '.stl']
    """
    directory_path = str(Path(directory_path).expanduser())
    pdir = Path(directory_path)
    if not pdir.is_dir():
        raise FileNotFoundError(f"Input directory not found: {pdir}")

    exts = None
    if extensions is not None:
        exts = {e.lower() if e.startswith('.') else f'.{e.lower()}' for e in extensions}

    file_paths = []
    print(f"Scanning directory: {pdir}")
    for entry in sorted(pdir.iterdir()):
        if not entry.is_file():
            continue
        if exts is not None and entry.suffix.lower() not in exts:
            continue
        file_paths.append(str(entry))
    print(f"Found {len(file_paths)} files.")
    return file_paths


def create_output_dir(directory_path):
    """Create a new per-run output directory and return its path.

    Behavior:
      - Never deletes existing folders (avoids OneDrive/Windows file-lock issues).
      - If directory_path exists, a unique subfolder 'run_YYYYmmdd_HHMMSS_mmm' is created inside it.
      - If directory_path does not exist, it is created first, then the run folder.

    Returns
    -------
    str
        Path to the created run directory.
    """
    base = Path(directory_path).expanduser().resolve()
    base.mkdir(parents=True, exist_ok=True)

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")[:-3]  # milliseconds
    run_dir = base / f"run_{stamp}"
    run_dir.mkdir(parents=True, exist_ok=False)
    print(f"Output directory: {run_dir}")
    return str(run_dir)


def save_multi_metrics_to_csv(filename, *datasets):
    """Save multiple named metrics lists into one CSV.

    datasets: tuples of (column_header, list_of_single_key_dicts)

    Example:
        ("RMSE", rmse_values)
    """
    _ensure_parent_dir(filename)

    headers = ["name"] + [label for label, _ in datasets]

    with open(filename, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(headers)

        n = len(datasets[0][1])

        for i in range(n):
            first_dict = datasets[0][1][i]
            name = next(iter(first_dict.keys()))

            row = [name]

            for _, data_list in datasets:
                value = next(iter(data_list[i].values()))
                row.append(value)

            writer.writerow(row)


def save_slices_info_csv(slices_info, filename):
    _ensure_parent_dir(filename)
    base_headers = ['y_mid', 'center_x', 'center_y', 'center_z', 'radius', 'error']
    # Optional diagnostics written when support gating is enabled in analyze_cylinder_slices
    optional_order = [
        'line_error',
        'n_points',
        'coverage',
        'entropy',
        'dist_score',
        'comp_score',
        'support_score',
        'max_gap_frac',
        'weighted_error',
        'support_cost',
    ]

    present = set()
    for s in slices_info:
        present.update(s.keys())
    extra_headers = [k for k in optional_order if k in present]

    headers = base_headers + extra_headers
    with open(filename, 'w', newline='') as fh:
        writer = csv.writer(fh)
        writer.writerow(headers)
        for s in slices_info:
            c = s.get('center_3d', [None, None, None])
            row = [
                s.get('y_mid'),
                c[0], c[1], c[2],
                s.get('radius'),
                s.get('error')
            ]
            for k in extra_headers:
                row.append(s.get(k))
            writer.writerow(row)


def _linear_colormap_blue_to_red(values, vmin, vmax):
    """Map scalar values to RGB using a simple blue->red linear ramp."""
    vals = np.asarray(values, dtype=float)
    if vmax <= vmin:
        vmax = vmin + 1e-12
    t = (vals - vmin) / (vmax - vmin)
    t = np.clip(t, 0.0, 1.0)
    r = (255.0 * t).astype(np.uint8)
    g = np.zeros_like(r, dtype=np.uint8)
    b = (255.0 * (1.0 - t)).astype(np.uint8)
    return np.stack([r, g, b], axis=1)


def save_slices_visualization_ply(slices_info, filename, circle_resolution=64,
                                 circle_color=(200, 200, 200), center_color=(255, 255, 0),
                                 error_percentile=95):
    """Save a diagnostic PLY containing (i) slice points colored by per-point circle residuals,
    (ii) fitted circle polylines, and (iii) circle centers.

    This file is meant to be loaded alongside the aligned mesh. All coordinates are in
    the same coordinate system as the analyzed mesh.

    Notes
    -----
    - For per-point colors, each slice dict should contain:
        'slice_points': (Ni,3) array
        'point_errors': (Ni,) array
      These are produced by analyze_cylinder_slices(..., store_slice_points=True).

    - The PLY is written as ASCII with 'vertex' (with RGB) and 'edge' elements.
      Most PLY viewers (MeshLab, CloudCompare) will render vertices with color;
      edge support varies by viewer.

    Parameters
    ----------
    slices_info : list[dict]
    filename : str
    circle_resolution : int
        Number of vertices used to approximate each fitted circle.
    circle_color : tuple[int,int,int]
        RGB for fitted-circle vertices.
    center_color : tuple[int,int,int]
        RGB for slice center vertices.
    error_percentile : float
        Upper percentile for scaling the error colormap (robust to outliers).

    Returns
    -------
    None
    """
    _ensure_parent_dir(filename)

    # Collect errors for robust scaling
    all_err = []
    for s in slices_info:
        if "point_errors" in s:
            e = np.asarray(s["point_errors"], dtype=float).ravel()
            if e.size:
                all_err.append(e)
    if all_err:
        all_err = np.concatenate(all_err, axis=0)
        vmax = float(np.percentile(all_err, error_percentile))
        vmin = 0.0
        if vmax <= 0:
            vmax = float(all_err.max()) if all_err.size else 1.0
            if vmax <= 0:
                vmax = 1.0
    else:
        vmin, vmax = 0.0, 1.0

    vertices = []
    colors = []
    edges = []

    def _add_vertices(v, c):
        start = len(vertices)
        vertices.extend(v.tolist())
        colors.extend(c.tolist())
        return start, len(vertices) - 1

    circle_color = np.array(circle_color, dtype=np.uint8).reshape(1, 3)
    center_color = np.array(center_color, dtype=np.uint8).reshape(1, 3)

    for s in slices_info:
        y_mid = float(s["y_mid"])
        center = np.asarray(s["center_3d"], dtype=float).reshape(3,)
        radius = float(s["radius"])

        # Slice points with per-point error coloring
        if "slice_points" in s and "point_errors" in s:
            pts = np.asarray(s["slice_points"], dtype=float)
            err = np.asarray(s["point_errors"], dtype=float).ravel()
            if pts.ndim == 2 and pts.shape[1] == 3 and err.size == pts.shape[0]:
                c = _linear_colormap_blue_to_red(err, vmin=vmin, vmax=vmax)
                _add_vertices(pts, c)

        # Center point
        _add_vertices(center.reshape(1, 3), np.repeat(center_color, 1, axis=0))

        # Fitted circle polyline (as vertices + edges)
        if circle_resolution is None or circle_resolution < 8:
            circle_resolution = 64
        t = np.linspace(0.0, 2.0 * np.pi, int(circle_resolution), endpoint=False)
        circ = np.column_stack([
            center[0] + radius * np.cos(t),
            np.full_like(t, y_mid),
            center[2] + radius * np.sin(t),
        ])

        ccol = np.repeat(circle_color, circ.shape[0], axis=0)
        start_idx, end_idx = _add_vertices(circ, ccol)

        # Edges to connect circle vertices in a loop
        n = circ.shape[0]
        for i in range(n):
            a = start_idx + i
            b = start_idx + ((i + 1) % n)
            edges.append((a, b))

    # Write ASCII PLY with vertices + edges
    V = np.asarray(vertices, dtype=float)
    C = np.asarray(colors, dtype=np.uint8)
    E = np.asarray(edges, dtype=np.int64)

    with open(filename, "w", encoding="utf-8") as fh:
        fh.write("ply\n")
        fh.write("format ascii 1.0\n")
        fh.write(f"element vertex {V.shape[0]}\n")
        fh.write("property float x\n")
        fh.write("property float y\n")
        fh.write("property float z\n")
        fh.write("property uchar red\n")
        fh.write("property uchar green\n")
        fh.write("property uchar blue\n")
        fh.write(f"element edge {E.shape[0]}\n")
        fh.write("property int vertex1\n")
        fh.write("property int vertex2\n")
        fh.write("end_header\n")
        for i in range(V.shape[0]):
            fh.write(f"{V[i,0]:.6f} {V[i,1]:.6f} {V[i,2]:.6f} {int(C[i,0])} {int(C[i,1])} {int(C[i,2])}\n")
        for i in range(E.shape[0]):
            fh.write(f"{int(E[i,0])} {int(E[i,1])}\n")

    print(f"Saved: {filename}")
