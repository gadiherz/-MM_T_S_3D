from pathlib import Path
import traceback

import numpy as np
import trimesh

from mesh_analysis import (
    analyze_cylinder_slices,
    regression_line_from_xyz,
    annotate_slice_line_errors,
    unsigned_angle_between_vectors_deg,
    prin_dir,
    plot_slice_analysis,
    save_multi_metrics_to_csv,
    save_slices_info_csv,
    save_slices_visualization_ply,
    save_xyz_as_ply,
    save_line_as_ply,
    get_files_full_path,
    create_output_dir,
    pick_directory,
)


def _estimate_end_radius(mesh: trimesh.Trimesh, end: str, frac: float = 0.05) -> float:
    """Robustly estimate the spike radius near the min/max Y end."""
    V = np.asarray(mesh.vertices, dtype=float)
    y = V[:, 1]
    y_min = float(y.min())
    y_max = float(y.max())
    span = y_max - y_min
    if span <= 0:
        return 0.0

    if end == "min":
        mask = y <= (y_min + frac * span)
    elif end == "max":
        mask = y >= (y_max - frac * span)
    else:
        raise ValueError("end must be 'min' or 'max'")

    xz = V[mask][:, [0, 2]]
    if xz.size == 0:
        return 0.0

    center_xz = np.median(V[:, [0, 2]], axis=0)
    r = np.linalg.norm(xz - center_xz[None, :], axis=1)

    # Use a high percentile to approximate the outer envelope (robust to small defects)
    return float(np.percentile(r, 90))


def _flip_mesh_y_about_midpoint(mesh: trimesh.Trimesh) -> None:
    """Mirror the mesh in Y about its mid-Y (keeps extents, swaps ends)."""
    y = mesh.vertices[:, 1]
    y_mid = 0.5 * (float(y.min()) + float(y.max()))
    T = np.array(
        [
            [1, 0, 0, 0],
            [0, -1, 0, 2 * y_mid],
            [0, 0, 1, 0],
            [0, 0, 0, 1],
        ],
        dtype=float,
    )
    mesh.apply_transform(T)


ROOT = Path(__file__).resolve().parent

_default_input = ROOT / "inputs" / "s"
_default_output = ROOT / "outputs"
_default_input_existing = _default_input if _default_input.is_dir() else ROOT

input_dir = pick_directory(
    "Select input directory (spikes/nails)",
    default=str(_default_input_existing),
    must_exist=True,
    env_var="SPIKESTENONS_INPUT_DIR",
)
output_base = pick_directory(
    "Select output directory",
    default=str(_default_output),
    must_exist=False,
    env_var="SPIKESTENONS_OUTPUT_DIR",
)

output_dir = Path(create_output_dir(output_base))
error_log_path = output_dir / "errors.log"

input_files = get_files_full_path(
    input_dir,
    extensions=[".ply", ".stl", ".obj", ".off", ".glb", ".gltf"],
)

if len(input_files) == 0:
    print("No input mesh files found in:", input_dir)
    raise SystemExit(0)

rmse_values = []
mean_radius = []
radius_std = []
mean_rms = []
line_angle_vs_y_deg = []

for file in input_files:
    try:
        input_name = Path(file).stem
        print("Processing:", input_name)

        mesh = trimesh.load(file, force="mesh")
        if not isinstance(mesh, trimesh.Trimesh):
            raise TypeError(f"Expected a mesh, got: {type(mesh)}")

        VerT, RotMat_prin_dir = prin_dir(mesh.vertices, mesh.faces, method="Normal")
        aligned_mesh = trimesh.Trimesh(vertices=VerT, faces=mesh.faces, process=False)

        # 90° rotation around Z (consistent with v1 pipeline)
        R = np.array([
            [0, -1, 0],
            [1,  0, 0],
            [0,  0, 1],
        ])
        aligned_mesh.apply_transform(
            np.block([[R, np.zeros((3, 1))], [np.zeros((1, 3)), 1]])
        )

        # Reorient BEFORE slicing: larger end on +Y, smaller on -Y
        r_min = _estimate_end_radius(aligned_mesh, end="min", frac=0.05)
        r_max = _estimate_end_radius(aligned_mesh, end="max", frac=0.05)
        if r_max < r_min:
            _flip_mesh_y_about_midpoint(aligned_mesh)

        aligned_mesh.export(str(output_dir / f"{input_name}_aligned.ply"))

        slices_info = analyze_cylinder_slices(
            aligned_mesh, thickness=0.5, max_error_ratio=0.18, store_slice_points=True
        )

        xyz_points = np.array([info["center_3d"] for info in slices_info], dtype=float)
        line_point, line_dir, distances, line_centroid = regression_line_from_xyz(xyz_points)
        distances = annotate_slice_line_errors(slices_info, line_point, line_dir, key="line_error")
        line_angle_deg = unsigned_angle_between_vectors_deg(line_dir, np.array([0.0, 1.0, 0.0]))

        save_slices_info_csv(slices_info, str(output_dir / f"{input_name}_slices.csv"))

        save_slices_visualization_ply(
            slices_info,
            str(output_dir / f"{input_name}_slices_viz.ply"),
            circle_resolution=64,
        )

        mean_radius.append({input_name: f"{np.mean([d['radius'] for d in slices_info]):.3f}"})
        radius_std.append({input_name: f"{np.std([d['radius'] for d in slices_info]):.3f}"})
        mean_rms.append({input_name: f"{np.mean([d['error'] for d in slices_info]):.3f}"})
        rmse_values.append({input_name: f"{np.sqrt(np.mean([d**2 for d in distances])):.3f}"})
        line_angle_vs_y_deg.append({input_name: f"{line_angle_deg:.3f}"})

        save_xyz_as_ply(xyz_points, str(output_dir / f"{input_name}_center_xyz.ply"))

        line_length = np.ptp(xyz_points @ line_dir) * 1.2
        save_line_as_ply(
            line_centroid,
            line_dir,
            line_length,
            str(output_dir / f"{input_name}_regression_line.ply"),
        )

        plot_slice_analysis(
            slices_info,
            distances,
            title_name=input_name,
            save=True,
            y_max=(0, 1.3, 0, 6, 0, 0.8),
            output_dir=str(output_dir),
        )

    except Exception as e:
        msg = f"{Path(file).name}: {type(e).__name__}: {e}"
        print("WARNING -", msg)
        with open(error_log_path, "a", encoding="utf-8") as fh:
            fh.write(msg + "\n")
            fh.write(traceback.format_exc() + "\n")
        continue

if len(rmse_values) > 0:
    save_multi_metrics_to_csv(
        str(output_dir / "metrics.csv"),
        ("RMSE", rmse_values),
        ("Mean Radius", mean_radius),
        ("Radius Std", radius_std),
        ("Mean RMS", mean_rms),
        ("Line Angle vs Y (deg)", line_angle_vs_y_deg),
    )

print(f"All outputs written to: {output_dir}")
if error_log_path.exists():
    print(f"If any files failed, details are in: {error_log_path}")
