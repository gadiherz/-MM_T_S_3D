import numpy as np
import trimesh
from sklearn.cluster import DBSCAN

def fit_3d_line(points):
    """
    Fit a 3D line to points using PCA.
    Returns a point on the line and a unit direction vector.
    """
    centroid = np.mean(points, axis=0)
    _, _, vh = np.linalg.svd(points - centroid)
    direction = vh[0]  # first principal component
    return centroid, direction

def point_line_distance(point, line_point, line_dir):
    """
    Compute shortest distance between a point and a line in 3D.
    """
    return np.linalg.norm(np.cross(point - line_point, line_dir)) / np.linalg.norm(line_dir)


def annotate_slice_line_errors(slices_info, line_point, line_dir, key="line_error"):
    """
    Add per-slice distances from each fitted slice center to a 3D regression line.

    Parameters
    ----------
    slices_info : list[dict]
        Slice records containing 'center_3d'. Modified in place.
    line_point : (3,) array_like
        A point on the fitted line.
    line_dir : (3,) array_like
        Direction vector of the fitted line.
    key : str
        Output key name to store in each slice dict.

    Returns
    -------
    np.ndarray
        Distances in the same order as slices_info.
    """
    lp = np.asarray(line_point, dtype=float).reshape(3,)
    ld = np.asarray(line_dir, dtype=float).reshape(3,)
    distances = []
    for s in slices_info:
        c = np.asarray(s["center_3d"], dtype=float).reshape(3,)
        d = float(point_line_distance(c, lp, ld))
        s[key] = d
        distances.append(d)
    return np.asarray(distances, dtype=float)



def unsigned_angle_between_vectors_deg(vec_a, vec_b, eps=1e-12):
    """
    Smallest unsigned angle between two 3D vectors, in degrees.

    The sign of a PCA/SVD direction vector is arbitrary, so the comparison uses
    the absolute cosine and therefore returns values in [0, 90].
    """
    a = np.asarray(vec_a, dtype=float).reshape(3,)
    b = np.asarray(vec_b, dtype=float).reshape(3,)
    na = float(np.linalg.norm(a))
    nb = float(np.linalg.norm(b))
    if na <= eps or nb <= eps:
        raise ValueError("Angle is undefined for a zero-length vector.")
    cosang = float(np.abs(np.dot(a, b)) / (na * nb))
    cosang = float(np.clip(cosang, 0.0, 1.0))
    return float(np.degrees(np.arccos(cosang)))

def regression_line_from_xyz(xyz_points):
    if xyz_points.shape[0] < 2:
        raise ValueError("Need at least 2 points to fit a line.")

    # 1. Fit regression line
    line_point, line_dir = fit_3d_line(xyz_points)

    # 2. Calculate distances from each point to the line
    distances = np.array([
        point_line_distance(p, line_point, line_dir) for p in xyz_points
    ])

    # 3. Centroid of the points
    centroid = np.mean(xyz_points, axis=0)

    return line_point, line_dir, distances, centroid


def prin_dir(vertices, faces, method='Normal'):
    """
    Principal directions of a 3D mesh, deterministic and with axis remapping:
        longest PCA axis   -> Y
        second-longest     -> Z
        shortest           -> X
    """

    V = np.asarray(vertices, dtype=float)
    F = np.asarray(faces, dtype=np.int64)

    if V.ndim != 2 or V.shape[1] != 3:
        raise ValueError("vertices must be (N,3).")
    if F.ndim != 2 or F.shape[1] != 3:
        raise ValueError("faces must be (M,3) integers.")

    # 1-based to 0-based
    if F.min() == 1 and F.max() <= len(V):
        F = F - 1

    if method not in ('Normal', 'Vertex', 'VertexDir'):
        raise ValueError("method must be 'Normal', 'Vertex', or 'VertexDir'.")

    # ---- (1) Center mesh ----
    Vc = V - V.mean(axis=0, keepdims=True)

    # ---- (2) Per-face geometry ----
    if len(F) > 0:
        v1 = Vc[F[:, 0]]
        v2 = Vc[F[:, 1]]
        v3 = Vc[F[:, 2]]

        e1 = v2 - v1
        e2 = v3 - v1
        cross_e = np.cross(e1, e2)

        face_area = 0.5 * np.linalg.norm(cross_e, axis=1)

        nlen = np.linalg.norm(cross_e, axis=1)
        unit_n = np.zeros_like(cross_e)
        nz = nlen > 0
        unit_n[nz] = cross_e[nz] / nlen[nz, None]
    else:
        face_area = np.empty((0,), dtype=float)
        unit_n = np.empty((0, 3), dtype=float)

    # ---- (3) Per-vertex surface area ----
    VerSuAr = np.zeros(len(Vc), dtype=float)
    if len(F) > 0:
        np.add.at(VerSuAr, F.ravel(), np.repeat(face_area / 3.0, 3))

    # ---- (4) Choose samples ----
    if method == 'Normal':
        samples = unit_n
        weights = face_area

    elif method == 'Vertex':
        samples = Vc
        weights = VerSuAr

    else:  # VertexDir
        norms = np.linalg.norm(Vc, axis=1)
        dirV = np.zeros_like(Vc)
        nzv = norms > 0
        dirV[nzv] = Vc[nzv] / norms[nzv, None]

        samples = dirV
        weights = VerSuAr

    if samples.shape[0] == 0 or np.all(weights == 0):
        raise ValueError("Degenerate inputs: no valid samples or all weights zero.")

    # ---- (5) Structure tensor ----
    Tens = (samples * weights[:, None]).T @ samples

    # ---- (6) Eigen decomposition ----
    evals, evecs = np.linalg.eigh(Tens)
    order = np.argsort(evals)[-1:-4:-1]  # longest -> shortest
    RotMat = evecs[:, order]

    # ======================================================================
    #          DETERMINISTIC PCA AXIS ORIENTATION
    # ======================================================================

    # (A) Ensure right-handed
    if np.linalg.det(RotMat) < 0:
        RotMat[:, 2] *= -1.0

    # (B) Deterministic sign selection
    for i in range(3):
        col = RotMat[:, i]
        idx = np.argmax(np.abs(col))
        if col[idx] < 0:
            RotMat[:, i] *= -1.0

    # ======================================================================
    #          REMAP AXES (longest->Y, second->Z, shortest->X)
    # ======================================================================

    longest  = RotMat[:, 0]
    second   = RotMat[:, 1]
    shortest = RotMat[:, 2]

    RotMat = np.column_stack([shortest, longest, second])

    # Final right-handedness check after remap
    if np.linalg.det(RotMat) < 0:
        RotMat[:, 2] *= -1.0

    # ---- (7) Rotate vertices ----
    VerT = Vc @ RotMat

    return VerT, RotMat

def prin_dir_old(vertices, faces, method='Normal'):

    """
    Principal directions of a 3D mesh, mirroring the redesigned MATLAB PrinDir.

    Parameters
    ----------
    vertices : (N,3) array_like
        Vertex coordinates.
    faces : (M,3) array_like of int
        Triangle vertex indices (0-based preferred; 1-based will be auto-converted).
    method : {'Normal','Vertex','VertexDir'}, optional
        - 'Normal'    : face unit normals, weighted by triangle area
        - 'Vertex'    : centered vertex positions, weighted by per-vertex area (1/3 incident faces)
        - 'VertexDir' : unit vertex directions, weighted by per-vertex area

    Returns
    -------
    VerT : (N,3) ndarray
        Centered and rotated vertices.
    RotMat : (3,3) ndarray
        Columns are principal directions (sorted by descending eigenvalue),
        with right-handed orientation (determinant > 0).
    """

    V = np.asarray(vertices, dtype=float)
    F = np.asarray(faces, dtype=np.int64)

    if V.ndim != 2 or V.shape[1] != 3:
        raise ValueError("vertices must be (N,3).")
    if F.ndim != 2 or F.shape[1] != 3:
        raise ValueError("faces must be (M,3) integers.")

    # Auto-convert 1-based to 0-based if needed
    if F.min() == 1 and F.max() <= len(V):
        F = F - 1

    if method not in ('Normal', 'Vertex', 'VertexDir'):
        raise ValueError("method must be 'Normal', 'Vertex', or 'VertexDir'.")

    # 1) center at origin (subtract centroid)
    Vc = V - V.mean(axis=0, keepdims=True)

    # 2) per-face geometry
    if len(F) > 0:
        v1 = Vc[F[:, 0]]
        v2 = Vc[F[:, 1]]
        v3 = Vc[F[:, 2]]
        e1 = v2 - v1
        e2 = v3 - v1
        cross_e = np.cross(e1, e2)                          # 2*area * unit_normal
        face_area = 0.5 * np.linalg.norm(cross_e, axis=1)   # (M,)

        # unit normals (like MATLAB faceNormal)
        nlen = np.linalg.norm(cross_e, axis=1)
        unit_n = np.zeros_like(cross_e)
        nz = nlen > 0
        unit_n[nz] = cross_e[nz] / nlen[nz, None]
    else:
        face_area = np.empty((0,), dtype=float)
        unit_n = np.empty((0, 3), dtype=float)
 
    # 3) per-vertex "representative" surface area: 1/3 sum of incident triangle areas
    VerSuAr = np.zeros(len(Vc), dtype=float)

    if len(F) > 0:
        # add 1/3 of each face area to its three vertices
        np.add.at(VerSuAr, F.ravel(), np.repeat(face_area / 3.0, 3))

    # 4) method-based data selection
    if method == 'Normal':
        samples = unit_n                # (M,3) unit normals
        weights = face_area             # (M,) triangle areas
        if samples.shape[0] == 0:
            raise ValueError("method='Normal' requires non-empty faces.")
    elif method == 'Vertex':
        samples = Vc                    # (N,3) centered vertices
        weights = VerSuAr               # (N,) per-vertex areas
    else:  # 'VertexDir'
        norms = np.linalg.norm(Vc, axis=1)
        dirV = np.zeros_like(Vc)
        nzv = norms > 0
        dirV[nzv] = Vc[nzv] / norms[nzv, None]
        samples = dirV
        weights = VerSuAr

    if samples.shape[0] == 0 or np.all(weights == 0):
        raise ValueError("Degenerate inputs: no valid samples or all weights zero.")

    # 5) structure tensor: sum_i w_i * s_i * s_i^T (no weight normalization, like MATLAB)
    S = samples
    w = weights
    Tens = (S * w[:, None]).T @ S   # 3x3 symmetric

    # 6) eigendecomposition (symmetric): sorted descending, enforce right-handed basis
    evals, evecs = np.linalg.eigh(Tens)      # ascending by default
    order = np.argsort(evals)[-1:-4:-1]      # indices for top->bottom
    RotMat = evecs[:, order]

    if np.linalg.det(RotMat) < 0:
        RotMat[:, 2] *= -1.0

    # 7) transform vertices
    VerT = Vc @ RotMat
    # 90° rotation around Z
    R = np.array([
        [1, 0, 0],
        [0, 0, -1],
        [0, 1, 0]
    ])
    VerT = VerT @ R.T
    return VerT, RotMat


def crop_mesh_by_radius(mesh, centroid, radius):
    """
    Keep only the part of the mesh **within** a radius from centroid.
    Returns the submesh containing only vertices/faces inside the radius.

    Parameters
    ----------
    mesh : trimesh.Trimesh
        Input mesh.
    centroid : (3,) array
        3D center point.
    radius : float
        Radius around centroid to keep.

    Returns
    -------
    cropped_mesh : trimesh.Trimesh
        Mesh containing only the part inside the radius.
    """
    verts = mesh.vertices
    dists = np.linalg.norm(verts - centroid, axis=1)

    # Keep vertices inside the radius
    face_mask = np.all(dists[mesh.faces] <= radius, axis=1)

    # Create submesh
    cropped_parts = mesh.submesh([face_mask], append=False, repair=True)

    if not cropped_parts:
        raise ValueError("Cropping removed all geometry. Try larger radius.")

    # Sort by number of faces (largest first)
    sorted_parts = sorted(cropped_parts, key=lambda m: len(m.faces), reverse=True)

    # Return the largest connected component
    return sorted_parts[0]

def extract_faces_yz(mesh, threshold=0.7):
    """
    Extract faces whose normals are mainly in Y or Z (not X).
    Returns a mesh containing only those faces.
    """
    normals = mesh.face_normals
    abs_normals = np.abs(normals)
    # Keep faces where X component is small, and Y or Z is large
    mask = (abs_normals[:, 0] < (1 - threshold)) & ((abs_normals[:, 1] > threshold) | (abs_normals[:, 2] > threshold))
    selected_faces = mesh.faces[mask]
    if selected_faces.size == 0:
        raise ValueError("No faces found with the given threshold. Try lowering threshold.")
    verts_idx = np.unique(selected_faces.flatten())
    idx_map = {old: new for new, old in enumerate(verts_idx)}
    new_faces = np.array([[idx_map[v] for v in face] for face in selected_faces])
    new_mesh = trimesh.Trimesh(vertices=mesh.vertices[verts_idx], faces=new_faces, process=False)
    return new_mesh

def isolate_tunnel_wall_y(mesh, tunnel_center_xz, tunnel_radius, normal_perp_max_abs_y=0.25, radius_rel_tol=0.35, keep_largest_component=True):
    """Isolate (approximately) the tunnel wall after the tunnel axis has been aligned to +Y.

    This is a post-crop cleanup step intended to remove non-tunnel geometry that can
    remain inside the radius crop (e.g., outer tenon faces near the bore).

    The tunnel wall is approximated as faces that:
      1) have normals approximately perpendicular to Y (|n·Y| small), and
      2) lie near the expected tunnel radius in the XZ plane.

    Parameters
    ----------
    mesh : trimesh.Trimesh
        Input mesh (already roughly aligned so the tunnel axis is Y).
    tunnel_center_xz : (2,) array-like
        Tunnel center in the XZ plane.
    tunnel_radius : float
        Expected tunnel radius (in mesh units).
    normal_perp_max_abs_y : float
        Keep faces with |normal_y| <= this value.
        Example: 0.25 corresponds roughly to angles >= ~75° away from Y.
    radius_rel_tol : float
        Relative tolerance around tunnel_radius when filtering by face-center radius.
        Example: 0.35 keeps faces with r in [0.65R, 1.35R].
    keep_largest_component : bool
        If True, return the largest connected component after filtering.

    Returns
    -------
    trimesh.Trimesh
        A mesh containing the isolated tunnel wall.
    """
    center_xz = np.asarray(tunnel_center_xz, dtype=float).reshape(2,)
    R = float(tunnel_radius)
    if R <= 0:
        raise ValueError("tunnel_radius must be > 0")

    normals = mesh.face_normals
    tri_centers = mesh.triangles_center

    # (1) normals perpendicular to Y
    mask_norm = np.abs(normals[:, 1]) <= normal_perp_max_abs_y

    # (2) face centers near expected radius in XZ
    r = np.linalg.norm(tri_centers[:, [0, 2]] - center_xz[None, :], axis=1)
    lo = (1.0 - radius_rel_tol) * R
    hi = (1.0 + radius_rel_tol) * R
    mask_rad = (r >= lo) & (r <= hi)

    face_mask = mask_norm & mask_rad
    if not np.any(face_mask):
        raise ValueError("Tunnel wall filtering removed all faces. Try relaxing thresholds.")

    # Build submesh
    sub = mesh.submesh([face_mask], append=True, repair=False)
    if sub.is_empty:
        raise ValueError("Tunnel wall submesh is empty after filtering.")

    if keep_largest_component:
        parts = sub.split(only_watertight=False, repair=False)
        if len(parts) == 0:
            raise ValueError("No components after tunnel wall filtering.")
        sub = sorted(parts, key=lambda m: len(m.faces), reverse=True)[0]

    return sub
