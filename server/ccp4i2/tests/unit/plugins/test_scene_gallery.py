"""scene_gallery's pure parts: which events a pass renders, and the tile's
camera from a pose and its surroundings. The database and renderer glue is
exercised against a running app."""
import pytest

from ccp4i2.lib.utils.scene_camera import MIN_FRAME, POCKET_MARGIN, ZOOM_RANGE, zoom_for_extent
from ccp4i2.wrappers.pandda_events.script import pandda_scene
from ccp4i2.wrappers.pandda_events.script.pandda_scene import GALLERY_COMPOSITION
from ccp4i2.wrappers.scene_gallery.script.scene_gallery import (
    atoms_of, camera_for, contact_residue_cids, picture_is_current, plan,
)

ROWS = [
    {"project_name": "x0002", "dtag": "x0002", "event_idx": 2, "has_picture": False},
    {"project_name": "x0001", "dtag": "x0001", "event_idx": 1, "has_picture": True},
    {"project_name": "x0002", "dtag": "x0002", "event_idx": 1, "has_picture": False},
    {"project_name": "x0001", "dtag": "x0001", "event_idx": 2, "has_picture": False},
]


def test_plan_orders_by_dataset_then_event_and_skips_pictured_ones():
    planned = plan(ROWS, only_missing=True)
    assert [(r["dtag"], r["event_idx"]) for r in planned] == [("x0001", 2), ("x0002", 1), ("x0002", 2)]


def test_plan_leaves_out_datasets_beyond_the_resolution_limit():
    rows = [dict(r, resolution=res) for r, res in zip(ROWS, [2.9, 1.8, 2.9, None])]
    planned = plan(rows, only_missing=False, max_resolution=2.7)
    assert [(r["dtag"], r["event_idx"]) for r in planned] == [("x0001", 1), ("x0001", 2)]   # 2.9 A out; unknown kept
    assert len(plan(rows, only_missing=False, max_resolution=0)) == 4                       # 0: no limit
    assert len(plan(rows, only_missing=False, max_resolution=2.9)) == 4                     # the boundary is in


def test_plan_can_redo_everything_and_cap_the_count():
    assert len(plan(ROWS, only_missing=False)) == 4
    assert [(r["dtag"], r["event_idx"]) for r in plan(ROWS, only_missing=False, max_events=2)] == [("x0001", 1), ("x0001", 2)]


PDB = """\
HETATM    1  C1  LIG A 201       0.000   0.000   0.000  1.00 20.00           C
HETATM    2  C2  LIG A 201       1.400   0.000   0.000  1.00 20.00           C
HETATM    3  C3  LIG A 201       2.100   1.200   0.000  1.00 20.00           C
HETATM    4  C4  LIG A 201       1.400   2.400   0.000  1.00 20.00           C
HETATM    5  C5  LIG A 201       0.000   2.400   0.000  1.00 20.00           C
HETATM    6  C6  LIG A 201      -0.700   1.200   0.000  1.00 20.00           C
HETATM    7  H1  LIG A 201      -0.500  -0.900   0.000  1.00 20.00           H
END
"""
PROTEIN = "".join(
    f"ATOM  {i+1:5d}  CA  ALA A {i+1:3d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           C\n"
    for i, (x, y, z) in enumerate([(0.0, 1.0, 5.0), (1.0, 1.0, 6.0), (2.0, 2.0, 5.5), (0.5, 2.0, 7.0)])
) + "HETATM   99  O   HOH A 301       0.000   0.000  -9.000  1.00 20.00           O\nEND\n"


def test_atoms_of_reads_heavy_atoms_and_skips_water(tmp_path):
    pytest.importorskip("gemmi")
    pose = tmp_path / "pose.pdb"
    pose.write_text(PDB)
    assert len(atoms_of(str(pose), skip=set())) == 6          # the hydrogen is dropped
    apo = tmp_path / "apo.pdb"
    apo.write_text(PROTEIN)
    assert len(atoms_of(str(apo))) == 4                        # water skipped


def test_camera_from_a_pose_looks_from_the_open_side(tmp_path):
    pytest.importorskip("gemmi")
    pose, apo = tmp_path / "pose.pdb", tmp_path / "apo.pdb"
    pose.write_text(PDB)
    apo.write_text(PROTEIN)                                    # protein at +z of the flat ring
    view = camera_for(str(pose), str(apo), centroid=[9, 9, 9])
    assert "quat" in view and view["zoom"] == pytest.approx(zoom_for_extent(MIN_FRAME))   # a small ring: the pocket floor
    assert view["origin"] == pytest.approx([-0.7, -1.2, 0.0], abs=0.01)   # centred on the pose, not the centroid


def test_camera_without_a_pose_centres_the_event(tmp_path):
    view = camera_for(None, None, centroid=[1.0, 2.0, 3.0])
    assert view == {"origin": [-1.0, -2.0, -3.0], "zoom": pytest.approx(zoom_for_extent(MIN_FRAME))}


def test_gallery_scene_shape():
    """Composition 2: ribbon plus contacting residues as thin grey sticks, the
    pose without hydrogens, the event map carved around the pose (its source
    hidden), the depth window on the pose."""
    event = {"idx": 3, "position": 0, "centroid": [1, 2, 3], "display_contour": 0.5,
             "ligand_id": "Z1", "has_map": True, "has_pose": True}
    scene = pandda_scene.gallery_scene("x0001", "4", "uuid-1", event, {"origin": [-1, -2, -3], "zoom": 0.3},
                                       apo=True, dictionary=True, contacts="//A/45||//A/60")
    assert scene["scene"].endswith(": gallery")
    assert [f["name"] for f in scene["files"]] == ["apo", "dict", "event3_map", "event3_pose"]
    ribbon, contacts = scene["elements"][0]["representations"]
    assert ribbon == {"style": "CRs", "alpha": pandda_scene.GALLERY_RIBBON_ALPHA}
    assert contacts["style"] == "CBs" and contacts["selection"] == "//A/45||//A/60"
    assert contacts["colour"] == pandda_scene.GALLERY_CONTACT_COLOUR
    assert "geometry" not in contacts                                                  # Moorhen's own ball-and-stick
    assert scene["elements"][1]["representations"] == [
        {"style": pandda_scene.GALLERY_POSE_STYLE, "selection": pandda_scene.HEAVY_ATOMS}]
    source, carved = scene["maps"]
    assert source["name"] == "Event 3 map" and source["visible"] is False
    assert scene["maskMaps"] == [{"name": "event3_carved", "map": "Event 3 map", "model": "event3_pose",
                                  "radius": pandda_scene.GALLERY_CARVE_RADIUS}]
    assert carved == {"name": "Event 3 density", "from": "event3_carved", "radius": pandda_scene.GALLERY_MAP_RADIUS,
                      "colour": pandda_scene.EVENT_MAP_COLOUR, "visible": True, "contourLevel": 0.5}
    # Refinement is against the whole event map, not the carved one shown.
    assert scene["activeMap"] == "Event 3 map"
    assert scene["view"]["zoom"] == 0.3
    assert scene["view"]["slab"] == {"file": "event3_pose", "pad": pandda_scene.GALLERY_SLAB_PAD}


def test_gallery_scene_without_a_pose_keeps_a_sphere_of_map():
    event = {"idx": 1, "position": 0, "centroid": [1, 2, 3], "has_map": True, "has_pose": False}
    scene = pandda_scene.gallery_scene("x0001", "4", "uuid-1", event, {"zoom": 0.3}, apo=True, dictionary=False)
    assert scene["elements"][0]["representations"] == [{"style": "CRs", "alpha": pandda_scene.GALLERY_RIBBON_ALPHA}]   # no contacts without a pose
    assert "maskMaps" not in scene
    assert scene["maps"] == [{"name": "Event 1 map", "file": "event1_map", "radius": pandda_scene.GALLERY_MAP_RADIUS,
                              "colour": pandda_scene.EVENT_MAP_COLOUR, "visible": True}]
    assert scene["activeMap"] == "Event 1 map" and "slab" not in scene["view"]


def test_contacting_residues_within_reach_of_the_pose(tmp_path):
    pytest.importorskip("gemmi")
    pose, apo = tmp_path / "pose.pdb", tmp_path / "apo.pdb"
    pose.write_text(PDB)
    apo.write_text(PROTEIN)                      # CA atoms 5 to 7 A above the ring; a water at -9
    ligand = atoms_of(str(pose), skip=set())
    assert contact_residue_cids(str(apo), ligand, radius=4.5) is None            # nothing that close
    assert contact_residue_cids(str(apo), ligand, radius=6.0) == "//A/1||//A/3"   # the two within 6 A; water skipped
    assert contact_residue_cids(None, ligand) is None


def test_a_picture_from_an_older_composition_counts_as_missing():
    assert picture_is_current(GALLERY_COMPOSITION) is True
    assert picture_is_current(GALLERY_COMPOSITION - 1) is False
    assert picture_is_current(None) is False                      # a116-a118 pictures recorded none
    assert picture_is_current(None, redo_stale=False) is True     # unless the pass is told to keep them


def test_camera_frames_the_pocket_not_the_ligand(tmp_path):
    pytest.importorskip("gemmi")
    pose = tmp_path / "pose.pdb"
    pose.write_text(PDB)
    view = camera_for(str(pose), None, centroid=[1, 1, 0])
    assert view["zoom"] == pytest.approx(zoom_for_extent(MIN_FRAME))     # a small ring: the floor, 15 A across
    assert camera_for(None, None, centroid=[1, 2, 3])["zoom"] == pytest.approx(zoom_for_extent(MIN_FRAME))


# ---- the pass itself: several renders in flight, each outcome finished in turn ----

from ccp4i2.wrappers.scene_gallery.script.scene_gallery import MAX_CONCURRENCY, concurrency_for, run_pipelined


def test_concurrency_prefers_the_job_then_the_deployment_then_one():
    assert concurrency_for(4, {}) == 4
    assert concurrency_for(0, {"CCP4I2_SCENE_RENDERER_CONCURRENCY": "3"}) == 3
    assert concurrency_for(0, {}) == 1
    assert concurrency_for(0, {"CCP4I2_SCENE_RENDERER_CONCURRENCY": "many"}) == 1
    assert concurrency_for(999, {}) == MAX_CONCURRENCY


def test_pipelined_pass_renders_concurrently_and_finishes_every_item():
    import threading
    import time

    items = list(range(12))
    peak = {"now": 0, "max": 0}
    lock = threading.Lock()
    finished = []

    def prepare(i):
        if i == 5:
            raise RuntimeError("no receipt")
        return {"i": i}

    def render(payload):
        with lock:
            peak["now"] += 1
            peak["max"] = max(peak["max"], peak["now"])
        time.sleep(0.02)
        with lock:
            peak["now"] -= 1
        if payload["i"] == 7:
            raise RuntimeError("renderer said no")
        return b"png%d" % payload["i"]

    def finish(item, result, error):
        finished.append((item, result, str(error) if error else None))

    run_pipelined(items, prepare, render, finish, workers=4)

    assert sorted(f[0] for f in finished) == items                 # every item finished exactly once
    by_item = {f[0]: f for f in finished}
    assert by_item[5] == (5, None, "no receipt")                   # a prepare failure reaches finish
    assert by_item[7] == (7, None, "renderer said no")             # so does a render failure
    assert by_item[3][1] == b"png3"
    assert peak["max"] > 1                                         # renders did overlap


def test_pipelined_pass_with_one_worker_keeps_order():
    finished = []
    run_pipelined([3, 1, 2], lambda i: i, lambda i: i * 10, lambda i, r, e: finished.append((i, r)), workers=1)
    assert finished == [(3, 30), (1, 10), (2, 20)]


def test_pipelined_pass_finishes_on_the_calling_thread():
    import threading

    main = threading.get_ident()
    seen = []
    run_pipelined([1, 2, 3], lambda i: i, lambda i: threading.get_ident(), lambda i, r, e: seen.append((threading.get_ident(), r)), workers=3)
    assert all(fin == main for fin, _ in seen)                     # finish: here, where the ORM lives
    assert any(rendered != main for _, rendered in seen)           # render: elsewhere


# ---- one composition for the picture and for the view a tile opens -----------------------

from types import SimpleNamespace

from ccp4i2.wrappers.scene_gallery.script.scene_gallery import compose_gallery_scene, output_file_path


class _Files:
    """models.File.objects, as far as output_file_path asks of it."""

    def __init__(self, paths):
        self.paths, self._path = paths, None

    def filter(self, job=None, job_param_name=None):
        self._path = self.paths.get(job_param_name)
        return self

    def select_related(self, *_):
        return self

    def order_by(self, *_):
        return self

    def first(self):
        return SimpleNamespace(path=self._path) if self._path else None


def _models(paths):
    return SimpleNamespace(File=SimpleNamespace(objects=_Files(paths)))


RECEIPT = {"dtag": "xtal-0007", "events": [
    {"position": 0, "event_idx": 3, "centroid": [9.0, 9.0, 9.0], "display_contour": 1.4,
     "ligand_id": "LIG", "has_map": True, "has_pose": True},
]}


def test_output_file_path_needs_the_row_and_the_file(tmp_path):
    pose = tmp_path / "pose.pdb"
    pose.write_text(PDB)
    models = _models({"EVENTS[0].POSE": str(pose), "DICT": str(tmp_path / "gone.cif")})
    assert output_file_path(models, object(), "EVENTS[0].POSE") == str(pose)
    assert output_file_path(models, object(), "DICT") is None          # a row whose file is gone
    assert output_file_path(models, object(), "XYZIN_APO") is None     # no row


def test_composed_scene_is_the_tile_scene_for_that_event(tmp_path):
    pytest.importorskip("gemmi")
    pose, apo = tmp_path / "pose.pdb", tmp_path / "apo.pdb"
    pose.write_text(PDB)
    apo.write_text(PROTEIN)
    models = _models({"EVENTS[0].POSE": str(pose), "XYZIN_APO": str(apo), "EVENTS[0].EVENT_MAP": str(pose)})
    job = SimpleNamespace(number="4")
    composed = compose_gallery_scene(models, job, RECEIPT, 3, dtag="xtal-0007", project_uuid="p-uuid")
    scene = composed["scene"]
    assert composed["has_pose"] is True
    assert scene["scene"] == "xtal-0007 event 3 (LIG): gallery"
    # The receipt's own outputs, by job number and parameter, in its project.
    refs = {f["name"]: (f["job"], f["param"], f["projectId"]) for f in scene["files"]}
    assert refs["apo"] == (4, "XYZIN_APO", "p-uuid")
    assert refs["event3_pose"] == (4, "EVENTS[0].POSE", "p-uuid")
    assert refs["event3_map"] == (4, "EVENTS[0].EVENT_MAP", "p-uuid")
    # The camera is on the pose, and the event map is carved around it.
    assert scene["view"]["origin"] == pytest.approx([-0.7, -1.2, 0.0], abs=0.01)
    assert scene["view"]["slab"]["file"] == "event3_pose"
    # Refinement is against the whole event map, not the carved one shown.
    assert scene["activeMap"] == "Event 3 map"
    assert scene["maskMaps"][0]["model"] == "event3_pose"


def test_composing_an_event_the_receipt_lacks_is_a_lookup_error():
    with pytest.raises(LookupError):
        compose_gallery_scene(_models({}), SimpleNamespace(number="4"), RECEIPT, 99,
                              dtag="xtal-0007", project_uuid="p-uuid")


# ---- composition 3: a tile in a site takes the site's camera -------------------------

from ccp4i2.lib.campaign_matrix import site_for_event
from ccp4i2.wrappers.scene_gallery.script.scene_gallery import site_view

SITES = [{"uuid": "s1", "position": [0.0, 0.0, 0.0], "origin": [0.0, 0.0, 0.0], "radius": 5.0,
          "quat": [0.0, 0.0, 0.0, 1.0]},
         {"uuid": "s2", "position": [8.0, 0.0, 0.0], "origin": [-8.0, 0.0, 0.0], "radius": 5.0,
          "quat": None},
         {"uuid": "s3", "position": [7.0, 0.0, 0.0], "origin": [-7.0, 0.0, 0.0], "radius": 6.0,
          "quat": [0.1, 0.2, 0.3, 0.9]}]


def test_an_event_takes_the_nearest_site_that_holds_it():
    assert site_for_event([1.0, 0.0, 0.0], SITES)["uuid"] == "s1"
    assert site_for_event([6.0, 0.0, 0.0], SITES)["uuid"] == "s3"      # in s2 (2 A) and s3 (1 A): the nearer
    assert site_for_event([30.0, 0.0, 0.0], SITES) is None             # unassigned
    assert site_for_event(None, SITES) is None
    assert site_for_event([1.0, 0.0, 0.0], SITES, mismatch="cell") is None


def test_a_site_view_is_the_sites_camera_framed_to_its_radius():
    view = site_view(SITES[2])
    assert view["quat"] == [0.1, 0.2, 0.3, 0.9] and view["origin"] == [-7.0, 0.0, 0.0]
    assert view["zoom"] == pytest.approx(zoom_for_extent(2 * 6.0 + POCKET_MARGIN))   # diameter plus a margin
    assert site_view({**SITES[2], "radius": 4.0})["zoom"] == pytest.approx(zoom_for_extent(MIN_FRAME))  # the floor
    assert site_view(SITES[1]) is None                                         # no orientation saved
    assert site_view(None) is None


def test_camera_prefers_the_site_over_the_pose(tmp_path):
    pytest.importorskip("gemmi")
    pose = tmp_path / "pose.pdb"
    pose.write_text(PDB)
    assert camera_for(str(pose), None, [1, 1, 0], site=SITES[2])["quat"] == [0.1, 0.2, 0.3, 0.9]
    assert "quat" in camera_for(str(pose), None, [1, 1, 0], site=SITES[1])    # no saved view: the pose's axes
    assert camera_for(str(pose), None, [1, 1, 0], site=SITES[1])["quat"] != [0.1, 0.2, 0.3, 0.9]


# ---- a pass over chosen sites -------------------------------------------------------------

from ccp4i2.lib.campaign_matrix import sites_of_event
from ccp4i2.wrappers.scene_gallery.script.scene_gallery import chosen_sites, frame_mismatches, site_patterns

SITE_LIST = [
    {"uuid": "a", "name": "RXL_A", "position": [0.0, 0.0, 0.0], "radius": 8.0},
    {"uuid": "b", "name": "RXL_A_Trp63", "position": [4.0, 0.0, 0.0], "radius": 8.0},
    {"uuid": "c", "name": "K4_Hinge_B", "position": [50.0, 0.0, 0.0], "radius": 8.0},
    {"uuid": "d", "name": "rxl_lower", "position": [90.0, 0.0, 0.0], "radius": None},
]


def test_site_patterns_split_on_commas_and_lines_and_drop_blanks():
    assert site_patterns("RXL*, K4_Hinge_B;\n  Back_? ,,") == ["RXL*", "K4_Hinge_B", "Back_?"]
    assert site_patterns("") == [] and site_patterns(None) == []


def test_chosen_sites_match_names_by_wildcard_case_as_written():
    names = lambda pattern: [s["name"] for s in chosen_sites(SITE_LIST, site_patterns(pattern))]
    assert names("RXL*") == ["RXL_A", "RXL_A_Trp63"]          # not rxl_lower: case as written
    assert names("RXL_A") == ["RXL_A"]                        # an exact name is one site
    assert names("K4_*, rxl*") == ["K4_Hinge_B", "rxl_lower"]
    assert names("NoSuchSite") == []


def test_plan_leaves_out_events_outside_the_chosen_sites():
    wanted = chosen_sites(SITE_LIST, ["RXL*"])
    centroids = {1: [1.0, 0.0, 0.0], 2: [50.0, 1.0, 0.0], 3: None, 4: [11.0, 0.0, 0.0]}
    rows = [{"project_name": "x1", "dtag": "x1", "event_idx": idx, "has_picture": False,
             "outside_sites": not sites_of_event({"centroid": c}, wanted)}
            for idx, c in centroids.items()]
    # 1 is in both RXL sites, 4 only in the subsite (7 A from it, 11 from RXL_A);
    # 2 is in the hinge site, 3 has no centre.
    assert [r["event_idx"] for r in plan(rows, only_missing=True)] == [1, 4]
    # With no choice made nothing is marked, and the plan is every event.
    for r in rows:
        r["outside_sites"] = False
    assert len(plan(rows, only_missing=True)) == 4


def test_frame_mismatches_follow_the_overviews_rule_per_project():
    from types import SimpleNamespace
    parent = [58.0, 85.0, 100.0, 90.0, 90.0, 90.0]
    events = [SimpleNamespace(project_id=1, cell=None),                                   # first event without a cell
              SimpleNamespace(project_id=1, cell=[58.0, 85.0, 100.0, 90.0, 90.0, 90.0]),
              SimpleNamespace(project_id=2, cell=[70.0, 85.0, 100.0, 90.0, 90.0, 90.0]),  # another form
              SimpleNamespace(project_id=3, cell=None)]
    out = frame_mismatches(events, parent, reach=60.0)
    assert out[1] is None and out[3] is None
    assert out[2]                                                # a reason, so its events are in no site
    wanted = chosen_sites(SITE_LIST, ["RXL*"])
    assert sites_of_event({"centroid": [1.0, 0.0, 0.0]}, wanted, mismatch=out[2]) == []
    assert sites_of_event({"centroid": [1.0, 0.0, 0.0]}, wanted, mismatch=out[1]) == ["a", "b"]
