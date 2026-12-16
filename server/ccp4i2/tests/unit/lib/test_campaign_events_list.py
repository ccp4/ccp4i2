"""Every event of a dataset with the sites it falls in (lib.campaign_matrix
.sites_of_event): what the contact sheet's Unassigned and All tabs are
built from, and the picture-grid report element the gallery report uses."""
import xml.etree.ElementTree as ET

from ccp4i2.lib.campaign_matrix import DEFAULT_SITE_RADIUS, sites_of_event
from ccp4i2.report.actions import PictureGrid

SITES = [{"uuid": "s1", "position": [0, 0, 0], "radius": 5.0},
         {"uuid": "s2", "position": [8, 0, 0], "radius": 5.0},
         {"uuid": "s3", "position": [50, 0, 0], "radius": None}]


def test_event_in_one_site():
    assert sites_of_event({"centroid": [1, 0, 0]}, SITES) == ["s1"]


def test_event_in_two_overlapping_sites_names_both_in_site_order():
    assert sites_of_event({"centroid": [4, 0, 0]}, SITES) == ["s1", "s2"]


def test_event_in_no_site_is_unassigned():
    assert sites_of_event({"centroid": [25, 0, 0]}, SITES) == []


def test_default_radius_applies_when_a_site_has_none():
    assert sites_of_event({"centroid": [50 + DEFAULT_SITE_RADIUS - 0.1, 0, 0]}, SITES) == ["s3"]


def test_no_centroid_or_frame_mismatch_matches_nothing():
    assert sites_of_event({"centroid": None}, SITES) == []
    assert sites_of_event({"centroid": [1, 0, 0]}, SITES, mismatch="cell differs") == []


def test_picture_grid_serialises_each_picture():
    grid = PictureGrid(jobInfo={"jobid": "j-1"}, pictures=[{"label": "x1 event 1", "relativePath": "gallery_0000.png"},
                                                            {"label": "x2 event 2", "relativePath": "gallery_0001.png"}],
                       thumbWidth=200, projectId=3)
    root = grid.as_data_etree()
    assert root.tag == "CCP4i2ReportPictureGrid"
    assert root.get("thumbWidth") == "200" and root.get("projectId") == "3" and root.get("jobId") == "j-1"
    assert [(p.get("label"), p.get("relativePath")) for p in root.findall("picture")] == [
        ("x1 event 1", "gallery_0000.png"), ("x2 event 2", "gallery_0001.png")]
    ET.tostring(root)   # well-formed
