import numpy as np


def fit_circle_2d_weighted(points, weights, eps=1e-12):
    """Weighted algebraic circle fit in 2D (XZ plane).

    Solves the same linear least-squares system as `fit_circle_2d`, but with
    per-point weights.

    Returns
    -------
    (cx, cz, radius, rms_error, weighted_rms_error)
    """
    x = points[:, 0]
    z = points[:, 1]
    w = np.asarray(weights, dtype=float).reshape(-1)
    if w.shape[0] != points.shape[0]:
        raise ValueError("weights must have same length as points")

    w = np.clip(w, 0.0, np.inf)
    if not np.any(w > 0):
        cx, cz, radius, rms = fit_circle_2d(points)
        return cx, cz, radius, rms, rms

    sw = np.sqrt(w + eps)
    A = np.c_[2 * x, 2 * z, np.ones_like(x)] * sw[:, None]
    b = (x ** 2 + z ** 2) * sw

    cx, cz, c = np.linalg.lstsq(A, b, rcond=None)[0]
    rad_sq = cx ** 2 + cz ** 2 + c
    if rad_sq <= 0:
        cx, cz, radius, rms = fit_circle_2d(points)
        return cx, cz, radius, rms, rms

    radius = np.sqrt(rad_sq)
    distances = np.sqrt((x - cx) ** 2 + (z - cz) ** 2)
    resid = distances - radius
    rms_error = np.sqrt(np.mean(resid ** 2))
    weighted_rms_error = np.sqrt(np.sum(w * resid ** 2) / (np.sum(w) + eps))
    return cx, cz, radius, rms_error, weighted_rms_error


def circumference_distribution_score_option1(points_2d, center_xz, n_bins=24, eps=1e-12):
    """Circumferential support score (Option 1).

    Uses angular bin occupancy (coverage) and normalized Shannon entropy of
    per-bin point counts.

    dist_score = coverage * entropy
    """
    pts = np.asarray(points_2d, dtype=float)
    c = np.asarray(center_xz, dtype=float).reshape(2)
    if pts.ndim != 2 or pts.shape[1] != 2:
        raise ValueError("points_2d must be (N,2)")
    if pts.shape[0] == 0:
        return 0.0, 0.0, 0.0, 2.0 * np.pi, np.zeros((0,), dtype=int), np.zeros((n_bins,), dtype=int)

    theta = np.arctan2(pts[:, 1] - c[1], pts[:, 0] - c[0])
    theta = (theta + 2.0 * np.pi) % (2.0 * np.pi)

    bin_ids = np.floor(theta / (2.0 * np.pi) * n_bins).astype(int)
    bin_ids = np.clip(bin_ids, 0, n_bins - 1)
    bin_counts = np.bincount(bin_ids, minlength=n_bins)

    nonempty = bin_counts > 0
    coverage = float(np.mean(nonempty))

    total = float(bin_counts.sum())
    if total <= 0:
        entropy = 0.0
    else:
        p = (bin_counts[nonempty] / total).astype(float)
        entropy = float(-np.sum(p * np.log(p + eps)) / np.log(float(n_bins)))

    dist_score = float(np.clip(coverage * entropy, 0.0, 1.0))

    if theta.size < 2:
        max_gap = 2.0 * np.pi
    else:
        ths = np.sort(theta)
        gaps = np.diff(ths)
        wrap_gap = (ths[0] + 2.0 * np.pi) - ths[-1]
        max_gap = float(np.max(np.r_[gaps, wrap_gap]))

    return dist_score, coverage, entropy, max_gap, bin_ids, bin_counts

def fit_circle_2d(points):
    """
    Fit a circle to 2D points using least squares.
    Returns (center_x, center_z, radius, rms_error)
    """
    x = points[:, 0]
    z = points[:, 1]
    A = np.c_[2*x, 2*z, np.ones_like(x)]
    b = x**2 + z**2
    cx, cz, c = np.linalg.lstsq(A, b, rcond=None)[0]
    radius = np.sqrt(cx**2 + cz**2 + c)
    distances = np.sqrt((x - cx)**2 + (z - cz)**2)
    rms_error = np.sqrt(np.mean((distances - radius)**2))
    return cx, cz, radius, rms_error


def circle_point_errors(points_2d, cx, cz, radius):
    """
    Per-point absolute residuals to the fitted circle.

    Parameters
    ----------
    points_2d : (N,2) array
        Points in XZ plane.
    cx, cz : float
        Circle center in XZ.
    radius : float
        Circle radius.

    Returns
    -------
    abs_residuals : (N,) array
        |distance_to_center - radius| for each point.
    """
    d = np.sqrt((points_2d[:, 0] - cx)**2 + (points_2d[:, 1] - cz)**2)
    return np.abs(d - radius)


def analyze_cylinder_slices(
    mesh,
    thickness=0.5,
    max_error_ratio=0.2,
    max_y_fraction=0.05,
    store_slice_points=False,
    # Support gating: prevent circle fits on sparse / sectorial wall fragments
    support_enabled=True,
    support_n_bins=24,
    support_n0=80.0,
    support_alpha=2.0,
    support_beta=1.0,
    support_min_points=6,
    support_min_score=0.15,
    support_eps=1e-12,
):
    """
    Analyze cylinder slices along Y-axis.

    mesh: trimesh.Trimesh aligned to Y-axis
    thickness: slice thickness in same units as mesh
    max_error_ratio: threshold for circularity check (relative to radius) - kept for diagnostics
    max_y_fraction: if many faces of a slice are Y-aligned, skip the slice (replaces filtering by max_error_ratio)
    store_slice_points: if True, each slice dict also includes:
        - 'slice_points': (Ni,3) array of slice vertices (in 3D)
        - 'point_errors': (Ni,) array of per-point absolute residuals to the fitted circle

    Returns
    -------
    list[dict]
        Each dict includes:
        {'y_mid', 'center_3d', 'radius', 'error', 'is_circle', ...optional per-point fields...}
    """
    y_coords = mesh.vertices[:, 1]
    y_min, y_max = y_coords.min(), y_coords.max()

    results = []
    y = y_min
    while y < y_max:
        # Get vertices in this slice
        mask = (y_coords >= y) & (y_coords < y + thickness)
        slice_vertices = mesh.vertices[mask]

        min_pts = int(support_min_points) if support_enabled else 6
        min_pts = max(min_pts, 6)
        if len(slice_vertices) < min_pts:  # Too few points
            y += thickness
            continue

        # Skip slices whose faces are mostly Y aligned (use the existing check_slice_orientation)
        if not check_slice_orientation(mesh, mask, max_y_fraction=max_y_fraction):
            y += thickness
            continue

        # Project to XZ plane
        points_2d = slice_vertices[:, [0, 2]]

        # --- Support gating (completeness + circumferential distribution) ---
        n_points = int(points_2d.shape[0])
        comp_score = 1.0
        dist_score0, coverage0, entropy0, max_gap0 = 0.0, 0.0, 0.0, 2.0 * np.pi
        support_score0 = 1.0
        bin_ids0, bin_counts0 = None, None

        if support_enabled:
            comp_score = 1.0 - float(np.exp(-n_points / float(support_n0)))
            center0 = np.mean(points_2d, axis=0)
            dist_score0, coverage0, entropy0, max_gap0, bin_ids0, bin_counts0 = (
                circumference_distribution_score_option1(
                    points_2d,
                    center0,
                    n_bins=int(support_n_bins),
                    eps=support_eps,
                )
            )
            support_score0 = (dist_score0 ** float(support_alpha)) * (comp_score ** float(support_beta))
            if (n_points < int(support_min_points)) or (support_score0 < float(support_min_score)):
                y += thickness
                continue

        # Fit circle in XZ (weighted if support gating enabled)
        weighted_rms_error = None
        if support_enabled and bin_ids0 is not None and bin_counts0 is not None:
            per_pt_counts = bin_counts0[bin_ids0]
            w = 1.0 / (per_pt_counts.astype(float) + support_eps)
            w *= float(len(w)) / (float(np.sum(w)) + support_eps)  # mean ~ 1
            try:
                cx, cz, radius, rms_error, weighted_rms_error = fit_circle_2d_weighted(points_2d, w, eps=support_eps)
            except Exception:
                cx, cz, radius, rms_error = fit_circle_2d(points_2d)
                weighted_rms_error = rms_error
        else:
            cx, cz, radius, rms_error = fit_circle_2d(points_2d)
            weighted_rms_error = rms_error

        if not np.isfinite(radius) or radius <= 0:
            y += thickness
            continue

        # Circle center in 3D
        center_3d = np.array([cx, y + thickness/2, cz])

        # Compute circularity diagnostics (kept for info, but not used for filtering here)
        is_circle = (rms_error / radius) <= max_error_ratio

        # Recompute distribution score around the fitted center (for reporting)
        dist_score, coverage, entropy, max_gap, _, _ = (dist_score0, coverage0, entropy0, max_gap0, None, None)
        support_score = support_score0
        if support_enabled:
            dist_score, coverage, entropy, max_gap, _, _ = circumference_distribution_score_option1(
                points_2d,
                np.array([cx, cz], dtype=float),
                n_bins=int(support_n_bins),
                eps=support_eps,
            )
            support_score = (dist_score ** float(support_alpha)) * (comp_score ** float(support_beta))

        support_cost = float(rms_error) / (float(support_score) + support_eps) if support_enabled else float(rms_error)

        rec = {
            'y_mid': y + thickness/2,
            'center_3d': center_3d,
            'radius': radius,
            'error': rms_error,
            'is_circle': is_circle
        }

        if support_enabled:
            rec.update({
                'n_points': n_points,
                'coverage': float(coverage),
                'entropy': float(entropy),
                'dist_score': float(dist_score),
                'comp_score': float(comp_score),
                'support_score': float(support_score),
                'max_gap_frac': float(max_gap) / (2.0 * np.pi),
                'weighted_error': float(weighted_rms_error) if weighted_rms_error is not None else float(rms_error),
                'support_cost': float(support_cost),
            })

        if store_slice_points:
            rec['slice_points'] = slice_vertices.copy()
            rec['point_errors'] = circle_point_errors(points_2d, cx, cz, radius)

        results.append(rec)

        y += thickness

    return results


def check_slice_orientation(mesh, mask, max_y_fraction=0.05):
    """
    Check if the slice is valid based on normals orientation.

    Parameters
    ----------
    mesh : trimesh.Trimesh
        Input mesh.
    mask : ndarray
        Boolean mask of vertices belonging to the slice.
    max_y_fraction : float
        Maximum allowed fraction of normals aligned with Y.

    Returns
    -------
    bool
        True if slice is valid (mostly aligned in X/Z), False if too aligned with Y.
    """
    # Get the vertex indices for this slice
    slice_indices = np.where(mask)[0]

    # Find faces that touch this slice
    face_mask = np.isin(mesh.faces, slice_indices).any(axis=1)
    face_normals = mesh.face_normals[face_mask]

    if len(face_normals) == 0:
        return False

    # Normalize absolute values of normals
    abs_normals = np.abs(face_normals)
    dominant_axis = np.argmax(abs_normals, axis=1)  # 0 = X, 1 = Y, 2 = Z

    # Fraction of faces where Y dominates
    frac_y = np.mean(dominant_axis == 1)

    return frac_y <= max_y_fraction


def tunnel_cross_section_analysis(mesh):
    """
    Analyze tunnel cross-section assuming tunnel axis is X.
    Projects vertices to YZ-plane, finds centroid and max distance,
    and then returns centroid in full 3D.

    Parameters
    ----------
    mesh : trimesh.Trimesh
        The tunnel mesh (already aligned so tunnel axis ~ X).

    Returns
    -------
    centroid_3d : (3,) array
        3D centroid of the tunnel (YZ centroid + mean X).
    max_dist : float
        Maximum distance from centroid to tunnel boundary (2D analysis).
    """
    verts = mesh.vertices

    # Project onto YZ-plane
    yz = verts[:, 1:3]

    # 2D centroid
    centroid_yz = yz.mean(axis=0)

    # Distances in 2D
    dists = np.linalg.norm(yz - centroid_yz, axis=1)
    max_dist = dists.max()

    # Lift back into 3D: (mean X, centroid_y, centroid_z)
    mean_x = verts[:, 0].mean()
    centroid_3d = np.array([mean_x, centroid_yz[0], centroid_yz[1]])

    return centroid_3d, max_dist
