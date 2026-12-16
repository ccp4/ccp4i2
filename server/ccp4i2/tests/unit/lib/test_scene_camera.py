"""The gallery camera: look at a ligand along its shortest principal axis,
from the open side of the pocket, held the same way up every time."""
import math

import numpy as np
import pytest

from ccp4i2.lib.utils.scene_camera import (
    GALLERY_ZOOM,
    ZOOM_RANGE,
    camera_rows,
    ligand_view,
    principal_axes,
    rotation_to_quaternion,
    zoom_for_extent,
)


def ring(n=12, radius=2.0, z=0.0):
    """A flat ring in the xy plane: its shortest axis is z."""
    return [[radius * math.cos(2 * math.pi * i / n), radius * math.sin(2 * math.pi * i / n), z] for i in range(n)]


def test_shortest_axis_of_a_flat_ring_is_its_normal():
    centroid, values, vectors = principal_axes(ring())
    assert np.allclose(centroid, [0, 0, 0], atol=1e-9)
    assert abs(abs(vectors[:, 0][2]) - 1.0) < 1e-9          # shortest axis along z
    assert values[0] < 1e-9 < values[1]
    assert np.linalg.det(vectors) > 0                        # a rotation, not a reflection


def test_camera_rows_are_a_right_handed_rotation():
    rows = camera_rows(np.array([0, 0, 1.0]), np.array([0, 1.0, 0.0]))
    assert np.allclose(rows @ rows.T, np.eye(3))
    assert np.linalg.det(rows) == pytest.approx(1.0)
    # forward maps to the camera's -z, up to +y
    assert np.allclose(rows @ np.array([0, 0, 1.0]), [0, 0, -1])
    assert np.allclose(rows @ np.array([0, 1.0, 0]), [0, 1, 0])


def test_identity_rotation_is_the_identity_quaternion():
    assert rotation_to_quaternion(np.eye(3)) == pytest.approx([0, 0, 0, 1])


def test_quaternion_of_a_known_rotation():
    # 90 degrees about z: x->y, y->-x. (x,y,z,w) = (0,0,sin45,cos45)
    rz = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], dtype=float)
    assert rotation_to_quaternion(rz) == pytest.approx([0, 0, math.sqrt(0.5), math.sqrt(0.5)])


def test_view_looks_at_the_ligand_from_the_open_side():
    lig = ring()
    protein_above = [[x, y, 5.0 + z] for x, y, z in ring(n=30, radius=4.0)]   # all on +z
    view = ligand_view(lig, protein_above)
    assert view["origin"] == pytest.approx([0, 0, 0], abs=1e-9)   # the negative of the centroid
    assert view["zoom"] == pytest.approx(zoom_for_extent(4.0))   # a ring 4 A across
    # Camera on the -z side looking along +z: the world's +z goes to the
    # camera's -z, i.e. the rotation maps (0,0,1) to (0,0,-1).
    q = np.array(view["quat"])
    x, y, z, w = q
    rot = np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ])
    assert np.allclose(rot @ np.array([0, 0, 1.0]), [0, 0, -1], atol=1e-9)


def test_protein_below_flips_the_camera_to_the_other_side():
    lig = ring()
    below = [[x, y, -5.0 + z] for x, y, z in ring(n=30, radius=4.0)]
    above = [[x, y, 5.0 + z] for x, y, z in ring(n=30, radius=4.0)]
    qa = np.array(ligand_view(lig, above)["quat"])
    qb = np.array(ligand_view(lig, below)["quat"])
    # Different cameras (not the same rotation up to sign).
    assert not (np.allclose(qa, qb) or np.allclose(qa, -qb))


def test_the_longest_axis_option_looks_end_on():
    rod = [[float(i), 0.1 * (i % 2), 0.0] for i in range(10)]     # long along x
    view = ligand_view(rod, axis="longest")
    x, y, z, w = view["quat"]
    rot_x = np.array([1 - 2 * (y * y + z * z), 2 * (x * y + z * w), 2 * (x * z - y * w)])
    assert abs(abs(rot_x[2]) - 1.0) < 1e-4                     # world x goes along the camera's z


def test_zoom_follows_the_ligand_size():
    assert zoom_for_extent(12.0) == pytest.approx(GALLERY_ZOOM)
    assert zoom_for_extent(6.0) == pytest.approx(GALLERY_ZOOM / 2)
    assert zoom_for_extent(0.0) == ZOOM_RANGE[0]          # a lone atom: the floor
    assert zoom_for_extent(100.0) == ZOOM_RANGE[1]        # a peptide: the ceiling
    assert ligand_view(ring(), zoom=0.3)["zoom"] == 0.3   # an explicit zoom is kept
    assert zoom_for_extent(6.0, margin=4.5) == pytest.approx(zoom_for_extent(15.0))     # 6 + 2 x 4.5
    assert zoom_for_extent(2.0, margin=4.5, min_extent=15.0) == pytest.approx(zoom_for_extent(15.0))  # the floor
    assert ligand_view(ring(), margin=4.5, min_extent=15.0)["zoom"] == pytest.approx(zoom_for_extent(15.0))


def test_a_single_atom_still_gives_a_view():
    view = ligand_view([[1.0, 2.0, 3.0]])
    assert view["origin"] == pytest.approx([-1, -2, -3])
    assert len(view["quat"]) == 4
