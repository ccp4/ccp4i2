"""A standard camera for a ligand: look along its shortest principal axis.

A gallery of binding sites is only readable if every tile is framed the same
way. The ligand itself supplies a frame that needs no reference structure:
fit an ellipsoid to its atoms (the principal axes of their covariance) and
look along the shortest axis, which presents the ligand's largest face, with
the longest axis across the picture so roll is fixed too. Two signs remain
free; both are settled deterministically:

- the viewing direction's sign puts the camera on the side with fewer
  protein atoms, so it looks into the pocket's mouth rather than out through
  the protein;
- the up vector's sign is chosen so the up vector has a positive component
  along world z (then y, then x), so a site photographed in several datasets
  of one campaign, whose frames agree, is held the same way up.

The result is expressed as Moorhen's ``view``: ``origin`` (the negative of
the point at screen centre), a ``quat`` (x, y, z, w) rotating the world into
the camera's frame, and a ``zoom`` (smaller is closer). No numpy dependency
beyond numpy itself; gemmi is the caller's business.
"""
from __future__ import annotations

import math
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

Vec = Sequence[float]

#: A binding site as a tile: closer than the receipt's EVENT_ZOOM (0.35).
#: The zoom for a ligand about 14 A long in a 640-pixel picture; smaller is
#: closer. Used when the ligand's size is not known (no pose).
GALLERY_ZOOM = 0.25
#: Zoom per Angstrom of the ligand's longest extent, so a 7 A fragment is
#: framed like a 14 A one, with a little room for its pocket (MDM2's nutlin,
#: 14 A, at 0.25 set the scale; a nutlin ring on its own looked cramped at
#: the strict proportion, hence 12 rather than 14).
ZOOM_PER_ANGSTROM = GALLERY_ZOOM / 12.0
ZOOM_RANGE = (0.12, 0.60)
#: A gallery tile frames the pocket, not the ligand: the ligand's extent
#: plus this much each side, and never less than MIN_FRAME across. A small
#: fragment filling the tile gave no sense of where it sat (Materia, first
#: full passes, 2026-12-16).
POCKET_MARGIN = 4.5
MIN_FRAME = 15.0


def principal_axes(points: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Centroid, eigenvalues (ascending) and eigenvectors (columns, matching)
    of the points' covariance. Degenerate point sets (one atom, a line) get
    arbitrary but orthonormal missing axes."""
    pts = np.asarray(points, dtype=float).reshape(-1, 3)
    if pts.shape[0] == 0:
        raise ValueError("no atoms to fit an ellipsoid to")
    centroid = pts.mean(axis=0)
    if pts.shape[0] == 1:
        return centroid, np.zeros(3), np.eye(3)
    cov = np.cov((pts - centroid).T, bias=True)
    values, vectors = np.linalg.eigh(cov)   # ascending; columns are axes
    # A right-handed set, so the frame is a rotation rather than a reflection.
    if np.linalg.det(vectors) < 0:
        vectors[:, 0] = -vectors[:, 0]
    return centroid, values, vectors


def _sign_towards_open_side(axis: np.ndarray, centroid: np.ndarray,
                            environment: Optional[np.ndarray]) -> float:
    """+1 if the camera should sit on the -axis side (looking along +axis),
    -1 otherwise: the camera goes where the fewer environment atoms are."""
    if environment is None or len(environment) == 0:
        return 1.0
    proj = (np.asarray(environment, dtype=float).reshape(-1, 3) - centroid) @ axis
    # More atoms on the +axis side: protein is there, camera goes to -axis,
    # looking along +axis (towards the protein, through the ligand).
    return 1.0 if np.sum(proj > 0) >= np.sum(proj < 0) else -1.0


def _sign_up(axis: np.ndarray) -> float:
    for component in (2, 1, 0):
        if abs(axis[component]) > 1e-6:
            return 1.0 if axis[component] > 0 else -1.0
    return 1.0


def rotation_to_quaternion(rows: np.ndarray) -> List[float]:
    """(x, y, z, w) of the rotation whose matrix is ``rows`` (3x3)."""
    m = np.asarray(rows, dtype=float)
    trace = m[0, 0] + m[1, 1] + m[2, 2]
    if trace > 0:
        s = math.sqrt(trace + 1.0) * 2
        w, x, y, z = 0.25 * s, (m[2, 1] - m[1, 2]) / s, (m[0, 2] - m[2, 0]) / s, (m[1, 0] - m[0, 1]) / s
    elif m[0, 0] > m[1, 1] and m[0, 0] > m[2, 2]:
        s = math.sqrt(1.0 + m[0, 0] - m[1, 1] - m[2, 2]) * 2
        w, x, y, z = (m[2, 1] - m[1, 2]) / s, 0.25 * s, (m[0, 1] + m[1, 0]) / s, (m[0, 2] + m[2, 0]) / s
    elif m[1, 1] > m[2, 2]:
        s = math.sqrt(1.0 + m[1, 1] - m[0, 0] - m[2, 2]) * 2
        w, x, y, z = (m[0, 2] - m[2, 0]) / s, (m[0, 1] + m[1, 0]) / s, 0.25 * s, (m[1, 2] + m[2, 1]) / s
    else:
        s = math.sqrt(1.0 + m[2, 2] - m[0, 0] - m[1, 1]) * 2
        w, x, y, z = (m[1, 0] - m[0, 1]) / s, (m[0, 2] + m[2, 0]) / s, (m[1, 2] + m[2, 1]) / s, 0.25 * s
    q = np.array([x, y, z, w])
    return [float(v) for v in q / np.linalg.norm(q)]


def camera_rows(forward: np.ndarray, up: np.ndarray) -> np.ndarray:
    """The rotation taking world axes to the camera's: rows are the camera's
    right, up and back (the camera looks down its -z), so a point at the
    centre of view maps to the screen's centre and ``forward`` to -z."""
    f = forward / np.linalg.norm(forward)
    u = up - np.dot(up, f) * f
    u = u / np.linalg.norm(u)
    r = np.cross(f, u)
    return np.vstack([r, u, -f])


def zoom_for_extent(extent: float, *, margin: float = 0.0, min_extent: float = 0.0) -> float:
    """The zoom that frames something ``extent`` Angstrom long, with
    ``margin`` Angstrom added each side and never less than ``min_extent``
    across, clamped so a single atom and a peptide both stay sensible."""
    lo, hi = ZOOM_RANGE
    framed = max(float(extent) + 2.0 * float(margin), float(min_extent), 1.0)
    return float(min(hi, max(lo, ZOOM_PER_ANGSTROM * framed)))


def ligand_view(ligand: Iterable[Vec], environment: Optional[Iterable[Vec]] = None, *,
                zoom: Optional[float] = None, axis: str = "shortest",
                conjugate: bool = False, margin: float = 0.0, min_extent: float = 0.0) -> Dict:
    """Moorhen ``view`` looking at the ligand along a principal axis.

    ``zoom`` None (the default) frames the ligand from its own extent along
    its longest axis, plus ``margin`` each side and at least ``min_extent``
    across (zoom_for_extent); give a number to fix it. ``axis`` is "shortest" (the
    standard: largest face towards the camera) or "longest" (end-on; used to
    check the convention). ``conjugate`` returns the inverse rotation, kept
    for the same empirical check and never the default.
    """
    pts = np.asarray(list(ligand), dtype=float).reshape(-1, 3)
    env = None if environment is None else np.asarray(list(environment), dtype=float).reshape(-1, 3)
    centroid, _values, vectors = principal_axes(pts)
    look_axis = vectors[:, 0] if axis == "shortest" else vectors[:, 2]
    up_axis = vectors[:, 2] if axis == "shortest" else vectors[:, 1]
    forward = look_axis * _sign_towards_open_side(look_axis, centroid, env)
    up = up_axis * _sign_up(up_axis)
    rows = camera_rows(forward, up)
    q = rotation_to_quaternion(rows)
    if conjugate:
        q = [-q[0], -q[1], -q[2], q[3]]
    if zoom is None:
        along = (pts - centroid) @ vectors[:, 2]
        zoom = zoom_for_extent(float(along.max() - along.min()), margin=margin, min_extent=min_extent)
    return {"origin": [-float(c) for c in centroid], "quat": q, "zoom": float(zoom)}
