"""Coordinate-system illustration for the peg and tenon analysis pipelines.

Produces a single two-panel figure that exemplifies the coordinate frame each
specimen sits in after positioning and segmentation:

    Panel A (left):   one peg (MM_S3) shown in a single 3D view with the
                      XYZ axes drawn and Y labelled "length". The mesh is
                      rendered semi-transparent so that the fitted central
                      axis and per-slice fitted rings remain visible through it.

    Panel B (right):  one tenon (MM_T2) shown in two views (planform on top,
                      side view below) of the *same* coordinate frame. The
                      whole tenon body is drawn semi-transparent, while the
                      tunnel wall is bolded together with its fitted central
                      axis and rings. Y here is the axis drilled through the
                      hole and is labelled "length".

Both specimens use the same alignment / segmentation procedure as
``wood_nail_analysis.py`` and ``tenon_analysis.py``, so the illustration
reflects exactly the coordinate frame in which the published measurements were
taken. The only difference for the tenon is that the *whole* aligned body is
kept (and rotated together with the tunnel) instead of being cropped away.
"""

from pathlib import Path

import numpy as np
import trimesh
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.collections import LineCollection, PolyCollection
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection

from mesh_analysis import (
    analyze_cylinder_slices,
    tunnel_cross_section_analysis,
    regression_line_from_xyz,
    crop_mesh_by_radius,
    extract_faces_yz,
    isolate_tunnel_wall_y,
    prin_dir,
    pick_file,
)


# ----------------------------- configuration -----------------------------

ROOT = Path(__file__).resolve().parent

_default_peg_dir = ROOT / "inputs" / "s"
_default_tenon_dir = ROOT / "inputs" / "t"
_peg_start = _default_peg_dir if _default_peg_dir.is_dir() else ROOT
_tenon_start = _default_tenon_dir if _default_tenon_dir.is_dir() else ROOT

PEG_PATH = Path(pick_file(
    "Select a peg / spike mesh (.ply)",
    default=str(_peg_start),
    must_exist=True,
    env_var="SPIKESTENONS_PEG_FILE",
))
TENON_PATH = Path(pick_file(
    "Select a tenon mesh (.ply)",
    default=str(_tenon_start),
    must_exist=True,
    env_var="SPIKESTENONS_TENON_FILE",
))

OUTPUT_PATH = ROOT / "docs" / "coordinate_system_illustration.png"

# Cap the tenon body face count for matplotlib rendering speed (visualization
# only — analysis is performed on the full mesh). Use a large budget so the
# decimation fallback (random face sub-sampling) does not leave a "polka-dot"
# silhouette in the 2D PolyCollection projection. Set to None to render the
# full mesh.
MAX_FACES_FOR_DISPLAY = None


# ------------------------------- helpers ---------------------------------

def _flip_mesh_y_about_midpoint(mesh: trimesh.Trimesh) -> None:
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


def _estimate_end_radius(mesh: trimesh.Trimesh, end: str, frac: float = 0.05) -> float:
    V = np.asarray(mesh.vertices, dtype=float)
    y = V[:, 1]
    span = float(y.max() - y.min())
    if span <= 0:
        return 0.0
    if end == "min":
        mask = y <= y.min() + frac * span
    else:
        mask = y >= y.max() - frac * span
    xz = V[mask][:, [0, 2]]
    if xz.size == 0:
        return 0.0
    center = np.median(V[:, [0, 2]], axis=0)
    r = np.linalg.norm(xz - center, axis=1)
    return float(np.percentile(r, 90))


def _decimate_for_display(mesh: trimesh.Trimesh, max_faces: int) -> trimesh.Trimesh:
    if len(mesh.faces) <= max_faces:
        return mesh
    try:
        return mesh.simplify_quadric_decimation(face_count=max_faces)
    except Exception:
        rng = np.random.default_rng(0)
        idx = rng.choice(len(mesh.faces), size=max_faces, replace=False)
        sub = mesh.submesh([idx], append=True, repair=False)
        return sub


# --------------------------- analysis pipelines --------------------------

def _process_peg(path: Path):
    mesh = trimesh.load(str(path), force="mesh")
    if not isinstance(mesh, trimesh.Trimesh):
        raise TypeError(f"Expected a mesh, got: {type(mesh)}")

    VerT, _ = prin_dir(mesh.vertices, mesh.faces, method="Normal")
    aligned = trimesh.Trimesh(vertices=VerT, faces=mesh.faces, process=False)

    R = np.array(
        [
            [0, -1, 0],
            [1, 0, 0],
            [0, 0, 1],
        ]
    )
    aligned.apply_transform(
        np.block([[R, np.zeros((3, 1))], [np.zeros((1, 3)), 1]])
    )

    if _estimate_end_radius(aligned, "max") < _estimate_end_radius(aligned, "min"):
        _flip_mesh_y_about_midpoint(aligned)

    slices = analyze_cylinder_slices(
        aligned, thickness=0.5, max_error_ratio=0.18
    )
    centers = np.array([s["center_3d"] for s in slices], dtype=float)
    _, line_dir, _, line_centroid = regression_line_from_xyz(centers)
    return aligned, slices, line_centroid, line_dir


def _process_tenon(path: Path):
    mesh = trimesh.load(str(path), force="mesh")
    if not isinstance(mesh, trimesh.Trimesh):
        raise TypeError(f"Expected a mesh, got: {type(mesh)}")

    VerT, _ = prin_dir(mesh.vertices, mesh.faces, method="Vertex")
    aligned = trimesh.Trimesh(vertices=VerT, faces=mesh.faces, process=False)

    yz_mesh = extract_faces_yz(aligned, threshold=0.5)
    components = sorted(
        yz_mesh.split(only_watertight=False, repair=False),
        key=lambda m: len(m.faces),
        reverse=True,
    )
    if len(components) < 2:
        raise RuntimeError("Tunnel proxy component not found")
    tunnel_proxy = components[1]
    tunnel_centroid, max_dist = tunnel_cross_section_analysis(tunnel_proxy)

    only_tunnel = crop_mesh_by_radius(aligned, tunnel_centroid, max_dist * 1.2)

    # Same rotation as in tenon_analysis.py: brings the tunnel axis onto +Y.
    R = np.array(
        [
            [0, 1, 0],
            [-1, 0, 0],
            [0, 0, 1],
        ]
    )
    rot4 = np.block([[R, np.zeros((3, 1))], [np.zeros((1, 3)), 1]])

    aligned_rot = aligned.copy()
    aligned_rot.apply_transform(rot4)

    only_tunnel_rot = trimesh.Trimesh(
        vertices=only_tunnel.vertices @ R.T,
        faces=only_tunnel.faces,
        process=False,
    )

    tunnel_centroid_rot = tunnel_centroid @ R.T
    try:
        tunnel_wall = isolate_tunnel_wall_y(
            only_tunnel_rot,
            tunnel_center_xz=tunnel_centroid_rot[[0, 2]],
            tunnel_radius=max_dist,
            normal_perp_max_abs_y=0.45,
            radius_rel_tol=0.55,
            keep_largest_component=True,
        )
    except Exception:
        tunnel_wall = only_tunnel_rot

    slices = analyze_cylinder_slices(
        tunnel_wall, thickness=0.1, max_error_ratio=0.18
    )
    centers = np.array([s["center_3d"] for s in slices], dtype=float)
    _, line_dir, _, line_centroid = regression_line_from_xyz(centers)
    return aligned_rot, tunnel_wall, slices, line_centroid, line_dir


# ----------------------------- 3D drawing --------------------------------

def _set_equal_3d(ax, mins, maxs, pad=0.05):
    """Set per-axis limits to data extent and box aspect proportional to those
    extents. This keeps the geometry undistorted (1 unit = 1 mm on all axes)
    while making the rendered box fit the actual shape, instead of an empty
    cube around a thin slab."""
    spans = (maxs - mins).astype(float) * (1.0 + pad)
    centers = (mins + maxs) / 2.0
    half = spans / 2.0
    ax.set_xlim(centers[0] - half[0], centers[0] + half[0])
    ax.set_ylim(centers[1] - half[1], centers[1] + half[1])
    ax.set_zlim(centers[2] - half[2], centers[2] + half[2])
    try:
        ax.set_box_aspect(tuple(spans))
    except Exception:
        pass


def _draw_mesh(ax, mesh, alpha, facecolor):
    tris = mesh.vertices[mesh.faces]
    pc = Poly3DCollection(
        tris, alpha=alpha, facecolor=facecolor, edgecolor="none", linewidth=0
    )
    ax.add_collection3d(pc)


def _draw_rings(ax, slices, color="tab:orange", lw=0.8, n=72):
    t = np.linspace(0.0, 2.0 * np.pi, n)
    cos_t = np.cos(t)
    sin_t = np.sin(t)
    segs = []
    for s in slices:
        c = s["center_3d"]
        r = float(s["radius"])
        y = float(s["y_mid"])
        circ = np.column_stack(
            [c[0] + r * cos_t, np.full_like(t, y), c[2] + r * sin_t]
        )
        segs.append(circ)
    coll = Line3DCollection(segs, colors=color, linewidths=lw)
    ax.add_collection3d(coll)


def _draw_central_line(ax, point, direction, length, color="red", lw=2.2):
    d = np.asarray(direction, dtype=float)
    d = d / np.linalg.norm(d)
    p0 = point - d * (length / 2.0)
    p1 = point + d * (length / 2.0)
    pts = np.vstack([p0, p1])
    ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], color=color, lw=lw)


def _draw_axes_triad(ax, origin, length, labels=("X", "Y (length)", "Z")):
    _draw_axes_triad_anisotropic(
        ax, origin=origin, lengths=(length, length, length), labels=labels
    )


def _draw_axes_triad_anisotropic(
    ax, origin, lengths, labels=("X", "Y (length)", "Z")
):
    colors = ("tab:red", "tab:green", "tab:blue")
    dirs = np.diag(np.asarray(lengths, dtype=float))
    for i in range(3):
        ax.quiver(
            origin[0], origin[1], origin[2],
            dirs[i, 0], dirs[i, 1], dirs[i, 2],
            color=colors[i], arrow_length_ratio=0.18, linewidth=2.2,
        )
        tip = origin + dirs[i] * 1.18
        ax.text(
            tip[0], tip[1], tip[2], labels[i], color=colors[i],
            fontsize=11, fontweight="bold",
        )


# ----------------------------- 2D drawing --------------------------------

# Index pairs that select the two visible coordinates for each 2D view of the
# tenon. ``perp_axis`` names the axis that points out of the page.
VIEW_PROJECTIONS = {
    "planform":  {"axes": (0, 2), "labels": ("X", "Z"), "perp_axis": "Y (length)"},
    "side view": {"axes": (0, 1), "labels": ("X", "Y (length)"), "perp_axis": "Z"},
}


def _draw_mesh_2d(ax, mesh, axes_idx, alpha, facecolor):
    tris = mesh.vertices[mesh.faces]
    tris_2d = tris[:, :, list(axes_idx)]
    pc = PolyCollection(
        tris_2d, alpha=alpha, facecolor=facecolor, edgecolor="none", linewidth=0
    )
    ax.add_collection(pc)


def _draw_mesh_silhouette_2d(
    ax, mesh, axes_idx, alpha, facecolor, edgecolor=None, lw=1.0
):
    """Draw a flat 2D silhouette of ``mesh`` projected onto the two columns in
    ``axes_idx``, as a single low-alpha convex hull polygon. This is intended
    for the tenon body, whose convex hull approximates its rectangular outline
    well and lets us keep the body semi-transparent without opacity build-up
    from many overlapping triangles."""
    from scipy.spatial import ConvexHull

    pts = mesh.vertices[:, list(axes_idx)]
    try:
        hull = ConvexHull(pts)
        boundary = pts[hull.vertices]
    except Exception:
        # Degenerate hull (e.g., near-collinear projection): fall back to the
        # axis-aligned bounding rectangle.
        x_min, y_min = pts.min(axis=0)
        x_max, y_max = pts.max(axis=0)
        boundary = np.array([
            [x_min, y_min], [x_max, y_min], [x_max, y_max], [x_min, y_max]
        ])

    poly = PolyCollection(
        [boundary], alpha=alpha, facecolor=facecolor,
        edgecolor=edgecolor if edgecolor else "none", linewidth=lw,
    )
    ax.add_collection(poly)


def _draw_mesh_shaded_2d(
    ax, mesh, axes_idx, base_color="#b89060", alpha=0.55,
    light_dir=None, ambient=0.32, backface_cull=True, zorder=2,
):
    """Render ``mesh`` as a 2D orthographic projection with per-face
    Lambertian shading, so each triangle's brightness reflects how its 3D
    normal lines up with the chosen light. With ``backface_cull=True`` only
    front-facing triangles (whose normals have a positive component along the
    out-of-page axis) are kept; this both halves the triangle count and
    avoids two layers of triangles stacking up to full opacity, which lets
    the inner features (rings, central line, tunnel hole) remain visible
    through the body at the requested ``alpha``."""
    perp_axis = ({0, 1, 2} - set(axes_idx)).pop()

    tris_3d = mesh.vertices[mesh.faces]                # (M, 3, 3)
    normals = np.asarray(mesh.face_normals, dtype=float)  # (M, 3)

    if backface_cull:
        keep = normals[:, perp_axis] > 0
        tris_3d = tris_3d[keep]
        normals = normals[keep]

    if light_dir is None:
        ld = np.zeros(3)
        ld[perp_axis] = 0.75               # mostly toward viewer
        ld[axes_idx[0]] = 0.30             # slight horizontal-right
        ld[axes_idx[1]] = 0.55             # slight vertical-up
        light_dir = ld
    light_dir = np.asarray(light_dir, dtype=float)
    light_dir = light_dir / np.linalg.norm(light_dir)

    cosine = np.maximum(0.0, normals @ light_dir)
    intensity = ambient + (1.0 - ambient) * cosine
    intensity = np.clip(intensity, 0.0, 1.0)

    base_rgb = np.array(mcolors.to_rgb(base_color), dtype=float)
    face_rgb = intensity[:, None] * base_rgb[None, :]
    face_rgba = np.column_stack(
        [face_rgb, np.full(face_rgb.shape[0], float(alpha))]
    )

    # Depth-sort back-to-front so closer triangles overdraw farther ones.
    depths = tris_3d[:, :, perp_axis].mean(axis=1)
    order = np.argsort(depths)
    tris_2d = tris_3d[order][:, :, list(axes_idx)]
    face_rgba = face_rgba[order]

    pc = PolyCollection(
        tris_2d, facecolors=face_rgba,
        edgecolor="none", linewidth=0, zorder=zorder,
    )
    ax.add_collection(pc)


def _draw_rings_2d(ax, slices, axes_idx, color="gold", lw=0.9, n=72, zorder=6):
    t = np.linspace(0.0, 2.0 * np.pi, n)
    cos_t = np.cos(t)
    sin_t = np.sin(t)
    segs = []
    for s in slices:
        c = s["center_3d"]
        r = float(s["radius"])
        y = float(s["y_mid"])
        ring3d = np.column_stack(
            [c[0] + r * cos_t, np.full_like(t, y), c[2] + r * sin_t]
        )
        segs.append(ring3d[:, list(axes_idx)])
    coll = LineCollection(segs, colors=color, linewidths=lw, zorder=zorder)
    ax.add_collection(coll)


def _draw_central_line_2d(
    ax, point, direction, length, axes_idx, color="red", lw=2.4, zorder=10
):
    """Draw the regression line as a stub of *projected* length ``length`` (mm
    of the 2D plane being plotted), centred on the line's intersection with
    that plane. Using the projected length keeps the visible stub the same
    physical size on paper across panels, regardless of how steeply the 3D
    line tilts out of the page."""
    p_2d = np.array([point[axes_idx[0]], point[axes_idx[1]]], dtype=float)
    d_2d = np.array(
        [direction[axes_idx[0]], direction[axes_idx[1]]], dtype=float
    )
    mag = float(np.linalg.norm(d_2d))
    if mag < 1e-6:
        # Line is perpendicular to this plane; mark just the intersection.
        ax.plot([p_2d[0]], [p_2d[1]], marker="x", color=color, ms=6, zorder=zorder)
        return
    d_2d = d_2d / mag
    p0 = p_2d - d_2d * (length / 2.0)
    p1 = p_2d + d_2d * (length / 2.0)
    ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color=color, lw=lw, zorder=zorder)


def _draw_axes_2d(ax, origin_2d, length, labels, perp_label):
    """Coordinate triad anchored at ``origin_2d``: in-plane arrows for the
    two visible axes plus the standard ⊙ ("out of page") symbol for the
    perpendicular axis. The X / Y arrows start at the ⊙'s edge so they
    don't visually pierce through it. Same convention used in every panel.
    """
    colors = ("tab:red", "tab:green")
    if labels[1] == "Z":
        colors = ("tab:red", "tab:blue")
    if labels[0] == "Z":
        colors = ("tab:blue", "tab:green")
    perp_color = "tab:green" if perp_label.startswith("Y") else "tab:blue"

    o = np.asarray(origin_2d, dtype=float)
    radius = length * 0.16

    circle = plt.Circle(o, radius, fill=False, edgecolor=perp_color,
                        linewidth=2.4, zorder=10)
    ax.add_patch(circle)
    ax.plot([o[0]], [o[1]], marker="o", color=perp_color,
            markersize=5, zorder=11)
    ax.text(
        o[0] - radius * 1.4, o[1] - radius * 1.0, perp_label,
        color=perp_color, fontsize=11, fontweight="bold",
        ha="right", va="top",
    )

    arrows = [
        (np.array([radius, 0.0]), np.array([length, 0.0]),
         labels[0], colors[0]),
        (np.array([0.0, radius]), np.array([0.0, length]),
         labels[1], colors[1]),
    ]
    for start_off, end_off, label, color in arrows:
        ax.annotate(
            "", xy=tuple(o + end_off), xytext=tuple(o + start_off),
            arrowprops=dict(arrowstyle="-|>", color=color, lw=2.2,
                            mutation_scale=14),
            annotation_clip=False,
        )
        tip = o + end_off * 1.10
        ax.text(tip[0], tip[1], label, color=color, fontsize=11,
                fontweight="bold", ha="left", va="center")


def _draw_perp_on_specimen(ax, position, perp_color, label,
                           ring_radius_mm=0.0, label_clearance_mm=3.0):
    """Auxiliary marker placed where the out-of-page axis threads through a
    specimen feature (e.g. the tenon's Y through the tunnel centre). The
    label is pushed clear of any orange slice ring drawn around the marker
    by adding ``ring_radius_mm`` to the standoff."""
    p = np.asarray(position, dtype=float)
    marker_radius = 1.2
    circle = plt.Circle(p, marker_radius, fill=False, edgecolor=perp_color,
                        linewidth=2.0, zorder=10)
    ax.add_patch(circle)
    ax.plot([p[0]], [p[1]], marker="o", color=perp_color,
            markersize=4, zorder=11)
    above = float(ring_radius_mm) + float(label_clearance_mm)
    ax.text(p[0], p[1] + above, label, color=perp_color,
            fontsize=11, fontweight="bold", ha="center", va="bottom")


def _hide_axes_decor_2d(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_aspect("equal", adjustable="datalim")


def _hide_axes_decor(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        try:
            axis.line.set_color((1, 1, 1, 0))
        except Exception:
            pass
        try:
            axis.pane.set_visible(False)
        except Exception:
            try:
                axis.set_pane_color((1, 1, 1, 0))
            except Exception:
                pass
    ax.grid(False)


# --------------------------------- main ----------------------------------

# Global scale for the figure: every millimetre of specimen geometry is
# drawn at the same number of inches across all three panels, so the peg
# (Panel A) and tenon (Panel B) can be visually compared at true scale.
INCH_PER_MM = 0.045

# Per-panel padding (in mm of data space) reserved around the specimen for the
# axis triad arrows, the regression line poking out, and labels. Same value
# everywhere so that 1 mm continues to mean the same thing across panels.
PANEL_PAD_MM = 18.0


CENTRAL_LINE_COLOR = "#7b2cbf"


def _draw_panel(
    ax, *, body_mesh, wall_mesh, slices, line_pt, line_dir,
    view_name, x_min, x_max, y_min, y_max,
    line_len_mm, draw_central_line=True,
    body_alpha=0.22, body_face="#a8895c", body_edge="#5a4023",
    wall_alpha=0.55, wall_face="#3d2817",
    arrow_len_mm=8.0, draw_wall=True,
    perp_on_specimen=True,
):
    """Render one orthographic 2D panel (peg side view, tenon planform, or
    tenon side view) into ``ax``.

    ``view_name`` selects which two coordinates are plotted via
    VIEW_PROJECTIONS. Limits are passed in explicitly (mm) so that the caller
    can match them to the axes' physical inch size and keep all panels on the
    same metric scale.

    ``line_len_mm`` is the *projected* (in-plane) length of the regression
    line stub, in mm. ``perp_on_specimen`` controls whether the out-of-page
    axis indicator is anchored on the regression line (True; appropriate when
    that axis literally threads through the specimen, e.g. tenon Y through
    the hole) or in the empty corner next to the in-plane arrow triad
    (False; appropriate when no such anchor exists, e.g. peg Z).
    """
    proj = VIEW_PROJECTIONS[view_name]
    axes_idx = proj["axes"]

    _draw_mesh_shaded_2d(
        ax, body_mesh, axes_idx,
        base_color=body_face, alpha=body_alpha,
        backface_cull=True, zorder=2,
    )
    if draw_wall and wall_mesh is not None:
        _draw_mesh_shaded_2d(
            ax, wall_mesh, axes_idx,
            base_color=wall_face, alpha=wall_alpha,
            backface_cull=False, zorder=3,
        )

    _draw_rings_2d(ax, slices, axes_idx, color="#ff8c00", lw=1.1)
    if draw_central_line:
        _draw_central_line_2d(
            ax, line_pt, line_dir, length=line_len_mm,
            axes_idx=axes_idx, color=CENTRAL_LINE_COLOR, lw=2.4, zorder=12,
        )

    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)
    ax.set_aspect("equal", adjustable="box")

    # Coordinate triad in the lower-left margin: same convention everywhere
    # (X / Y arrows + perpendicular ⊙ at origin).
    arrow_origin_2d = np.array([
        x_min + (x_max - x_min) * 0.05,
        y_min + (y_max - y_min) * 0.05,
    ])
    _draw_axes_2d(
        ax, origin_2d=arrow_origin_2d, length=arrow_len_mm,
        labels=proj["labels"], perp_label=proj["perp_axis"],
    )

    if perp_on_specimen:
        # Extra marker showing where the perpendicular axis threads through
        # the specimen (tunnel centre for the tenon). Label is pushed clear
        # of the orange slice ring drawn around it.
        perp_color = (
            "tab:green" if proj["perp_axis"].startswith("Y") else "tab:blue"
        )
        perp_pos_2d = np.array(
            [line_pt[axes_idx[0]], line_pt[axes_idx[1]]]
        )
        ring_r = 0.0
        if slices:
            ring_r = float(np.mean([s["radius"] for s in slices]))
        _draw_perp_on_specimen(
            ax, position=perp_pos_2d, perp_color=perp_color,
            label=proj["perp_axis"], ring_radius_mm=ring_r,
        )

    _hide_axes_decor_2d(ax)


def main():
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)

    print(f"Processing peg:   {PEG_PATH.name}")
    peg_mesh, peg_slices, peg_line_pt, peg_line_dir = _process_peg(PEG_PATH)

    print(f"Processing tenon: {TENON_PATH.name}")
    (tenon_mesh, tunnel_wall, ten_slices, ten_line_pt, ten_line_dir) = (
        _process_tenon(TENON_PATH)
    )

    if MAX_FACES_FOR_DISPLAY is not None and len(tenon_mesh.faces) > MAX_FACES_FOR_DISPLAY:
        print(
            f"Decimating tenon body for display "
            f"({len(tenon_mesh.faces)} -> <= {MAX_FACES_FOR_DISPLAY} faces)"
        )
        tenon_display = _decimate_for_display(tenon_mesh, MAX_FACES_FOR_DISPLAY)
    else:
        tenon_display = tenon_mesh
        print(f"Rendering full tenon mesh ({len(tenon_mesh.faces)} faces)")

    # ---------------------- Compute extents (mm) ----------------------
    peg_mins = peg_mesh.vertices.min(axis=0)
    peg_maxs = peg_mesh.vertices.max(axis=0)
    ten_mins = tenon_mesh.vertices.min(axis=0)
    ten_maxs = tenon_mesh.vertices.max(axis=0)

    # Panel A: peg side view, drop Z -> show (X horizontal, Y vertical).
    a_x_lo, a_x_hi = peg_mins[0] - PANEL_PAD_MM, peg_maxs[0] + PANEL_PAD_MM
    a_y_lo, a_y_hi = peg_mins[1] - PANEL_PAD_MM, peg_maxs[1] + PANEL_PAD_MM

    # Panel B1: tenon planform, drop Y -> (X horizontal, Z vertical).
    b1_x_lo, b1_x_hi = ten_mins[0] - PANEL_PAD_MM, ten_maxs[0] + PANEL_PAD_MM
    b1_y_lo, b1_y_hi = ten_mins[2] - PANEL_PAD_MM, ten_maxs[2] + PANEL_PAD_MM

    # Panel B2: tenon side view, drop Z -> (X horizontal, Y vertical).
    # Y extent is small (tunnel through-thickness); pad a bit more vertically
    # so the regression line and triad have room.
    b2_x_lo, b2_x_hi = ten_mins[0] - PANEL_PAD_MM, ten_maxs[0] + PANEL_PAD_MM
    b2_y_lo = ten_mins[1] - PANEL_PAD_MM
    b2_y_hi = ten_maxs[1] + PANEL_PAD_MM

    # ---------------------- Layout in inches --------------------------
    a_w_in = (a_x_hi - a_x_lo) * INCH_PER_MM
    a_h_in = (a_y_hi - a_y_lo) * INCH_PER_MM
    b1_w_in = (b1_x_hi - b1_x_lo) * INCH_PER_MM
    b1_h_in = (b1_y_hi - b1_y_lo) * INCH_PER_MM
    b2_w_in = (b2_x_hi - b2_x_lo) * INCH_PER_MM
    b2_h_in = (b2_y_hi - b2_y_lo) * INCH_PER_MM

    margin = 0.35
    gap_cols = 0.45
    gap_rows = 0.20

    right_stack_h_in = b1_h_in + gap_rows + b2_h_in
    column_h_in = max(a_h_in, right_stack_h_in)

    fig_w_in = margin + a_w_in + gap_cols + max(b1_w_in, b2_w_in) + margin
    fig_h_in = margin + column_h_in + margin

    fig = plt.figure(figsize=(fig_w_in, fig_h_in))

    def _pos(left_in, bottom_in, w_in, h_in):
        return [left_in / fig_w_in, bottom_in / fig_h_in,
                w_in / fig_w_in, h_in / fig_h_in]

    # Top-align both columns so peg + planform start at the same height.
    column_top_in = margin + column_h_in
    a_bottom_in = column_top_in - a_h_in
    b1_bottom_in = column_top_in - b1_h_in
    b2_bottom_in = b1_bottom_in - gap_rows - b2_h_in

    a_left_in = margin
    b_left_in = margin + a_w_in + gap_cols

    ax_a = fig.add_axes(_pos(a_left_in, a_bottom_in, a_w_in, a_h_in))
    ax_b1 = fig.add_axes(_pos(b_left_in, b1_bottom_in, b1_w_in, b1_h_in))
    ax_b2 = fig.add_axes(_pos(b_left_in, b2_bottom_in, b2_w_in, b2_h_in))

    # ---------------------- Panel A: peg side view --------------------
    # Drop Z. Y vertical (= length), X horizontal, Z is the out-of-page
    # axis (shown via the circled-dot indicator parked next to the in-plane
    # arrows; unlike the tenon's Y, the peg's Z does not pass through any
    # meaningful feature).
    peg_y_mm = float(peg_maxs[1] - peg_mins[1])
    _draw_panel(
        ax_a,
        body_mesh=peg_mesh, wall_mesh=None, slices=peg_slices,
        line_pt=peg_line_pt, line_dir=peg_line_dir,
        view_name="side view",
        x_min=a_x_lo, x_max=a_x_hi, y_min=a_y_lo, y_max=a_y_hi,
        line_len_mm=peg_y_mm * 1.15,
        body_alpha=0.70, body_face="#9c7a45", body_edge="#5a4023",
        arrow_len_mm=PANEL_PAD_MM * 0.55, draw_wall=False,
        perp_on_specimen=False,
    )
    ax_a.text(
        0.0, 1.0, "A", transform=ax_a.transAxes,
        fontsize=22, fontweight="bold", ha="left", va="top",
    )
    ax_a.text(
        1.0, 1.0, "side view", transform=ax_a.transAxes,
        fontsize=11, fontstyle="italic", ha="right", va="top",
    )

    # ---------------------- Panel B: tenon, two views -----------------
    ten_y_mm = float(ten_maxs[1] - ten_mins[1])
    # Planform: line is nearly perpendicular to the X-Z plane, so a small
    # in-plane stub is enough to indicate where it passes through.
    b1_line_len = max(ten_y_mm * 0.6, 6.0)
    # Side view: line lies essentially in-plane along Y; extend it past the
    # slab on both sides for visibility.
    b2_line_len = ten_y_mm * 2.2

    _draw_panel(
        ax_b1,
        body_mesh=tenon_display, wall_mesh=tunnel_wall, slices=ten_slices,
        line_pt=ten_line_pt, line_dir=ten_line_dir,
        view_name="planform",
        x_min=b1_x_lo, x_max=b1_x_hi, y_min=b1_y_lo, y_max=b1_y_hi,
        line_len_mm=b1_line_len, draw_central_line=False,
        body_alpha=0.70, body_face="#9c7a45",
        wall_alpha=0.65, wall_face="#52371d",
        arrow_len_mm=PANEL_PAD_MM * 0.55,
    )
    ax_b1.text(
        0.0, 1.0, "B", transform=ax_b1.transAxes,
        fontsize=22, fontweight="bold", ha="left", va="top",
    )
    ax_b1.text(
        1.0, 1.0, "planform", transform=ax_b1.transAxes,
        fontsize=11, fontstyle="italic", ha="right", va="top",
    )

    _draw_panel(
        ax_b2,
        body_mesh=tenon_display, wall_mesh=tunnel_wall, slices=ten_slices,
        line_pt=ten_line_pt, line_dir=ten_line_dir,
        view_name="side view",
        x_min=b2_x_lo, x_max=b2_x_hi, y_min=b2_y_lo, y_max=b2_y_hi,
        line_len_mm=b2_line_len,
        body_alpha=0.70, body_face="#9c7a45",
        wall_alpha=0.65, wall_face="#52371d",
        arrow_len_mm=PANEL_PAD_MM * 0.55,
    )
    ax_b2.text(
        1.0, 1.0, "side view", transform=ax_b2.transAxes,
        fontsize=11, fontstyle="italic", ha="right", va="top",
    )

    fig.savefig(OUTPUT_PATH, dpi=300)
    plt.close(fig)
    print(f"Saved figure to: {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
