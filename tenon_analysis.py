from pathlib import Path
import traceback

import numpy as np
import trimesh

from mesh_analysis import (
    analyze_cylinder_slices,
    tunnel_cross_section_analysis,
    regression_line_from_xyz,
    annotate_slice_line_errors,
    unsigned_angle_between_vectors_deg,
    crop_mesh_by_radius,
    extract_faces_yz,
    isolate_tunnel_wall_y,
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


ROOT = Path(__file__).resolve().parent

_default_input = ROOT / "inputs" / "t"
_default_output = ROOT / "outputs"
_default_input_existing = _default_input if _default_input.is_dir() else ROOT

input_dir = pick_directory(
    "Select input directory (tenons)",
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

# Fresh per-run directory (never deletes existing output folders)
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

        VerT, RotMat_prin_dir = prin_dir(mesh.vertices, mesh.faces, method="Vertex")
        aligned_mesh = trimesh.Trimesh(vertices=VerT, faces=mesh.faces, process=False)

        yz_mesh = extract_faces_yz(aligned_mesh, threshold=0.5)

        # Avoid trimesh repair path that may require optional dependencies
        components = yz_mesh.split(only_watertight=False, repair=False)
        components_sorted = sorted(components, key=lambda m: len(m.faces), reverse=True)
        if len(components_sorted) < 2:
            raise ValueError("Could not find at least two components in the split")

        tunnel_mesh = components_sorted[1]

        tunnel_centroid, max_dist = tunnel_cross_section_analysis(tunnel_mesh)
        only_tunnel_mesh = crop_mesh_by_radius(aligned_mesh, tunnel_centroid, max_dist * 1.2)

        # 90° rotation around Z (old X becomes new Y)
        R = np.array([
            [0, 1, 0],
            [-1, 0, 0],
            [0, 0, 1],
        ])

        aligned_only_tunnel_mesh = trimesh.Trimesh(
            vertices=only_tunnel_mesh.vertices @ R.T,
            faces=only_tunnel_mesh.faces,
            process=False,
        )

        # Extra cleanup: keep faces that are (i) perpendicular to Y and (ii) near the tunnel radius
        tunnel_centroid_rot = tunnel_centroid @ R.T
        _unaltered_mesh = aligned_only_tunnel_mesh
        try:
            aligned_only_tunnel_mesh = isolate_tunnel_wall_y(
                aligned_only_tunnel_mesh,
                tunnel_center_xz=tunnel_centroid_rot[[0, 2]],
                tunnel_radius=max_dist,
                normal_perp_max_abs_y=0.45,
                radius_rel_tol=0.55,
                keep_largest_component=True,
            )
        except Exception:
            try:
                # Fallback (relax thresholds) – keep the run robust if a specimen is noisy/irregular
                aligned_only_tunnel_mesh = isolate_tunnel_wall_y(
                    aligned_only_tunnel_mesh,
                    tunnel_center_xz=tunnel_centroid_rot[[0, 2]],
                    tunnel_radius=max_dist,
                    normal_perp_max_abs_y=0.40,
                    radius_rel_tol=0.50,
                    keep_largest_component=True,
                )
            except Exception as _e:
                print(f"WARNING - tunnel wall cleanup skipped for {input_name}: {_e}")
                aligned_only_tunnel_mesh = _unaltered_mesh

        aligned_only_tunnel_mesh.export(str(output_dir / f"{input_name}_tunnel_y.ply"))

        slices_info = analyze_cylinder_slices(
            aligned_only_tunnel_mesh,
            thickness=0.1,
            max_error_ratio=0.18,
            store_slice_points=True,
        )

        xyz_points = np.array([info["center_3d"] for info in slices_info], dtype=float)
        line_point, line_dir, distances, line_centroid = regression_line_from_xyz(xyz_points)
        distances = annotate_slice_line_errors(slices_info, line_point, line_dir, key="line_error")

        # The line is fitted in the tunnel-oriented coordinate system after the extra
        # 90° Z-rotation. For the summary angle, transform the direction back to the
        # tenon-aligned coordinate system so it is measured against the tenon Y-axis.
        line_dir_tenon_axes = np.asarray(line_dir, dtype=float) @ R
        line_angle_deg = unsigned_angle_between_vectors_deg(
            line_dir_tenon_axes,
            np.array([0.0, 1.0, 0.0]),
        )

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
            y_max=(0, 0.6, 3.5, 5.5, 0, 0.6),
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
