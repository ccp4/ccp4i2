"""The scene_capture report names the scene, says what it draws and which
files it loads, and offers to open it in Moorhen. program.xml's root is the
SceneCapture element itself, which find() would not see."""
import xml.etree.ElementTree as ET

import pytest

django = pytest.importorskip("django")


@pytest.fixture(scope="module", autouse=True)
def _django_setup():
    import os
    os.environ.setdefault("DJANGO_SETTINGS_MODULE", "ccp4i2.config.test_settings")
    django.setup()


PROGRAM_XML = """\
<SceneCapture>
  <Name>MDM2 with nutlin</Name>
  <Title>Figure 2: the pocket</Title>
  <Version>1</Version>
  <Files>
    <File name="refined" kind="coordinates" source="project file 482"/>
    <File name="coeffs" kind="mtz" source="job 3 FPHIOUT"/>
  </Files>
  <Elements count="1"/>
  <Maps count="1"/>
  <Domains count="0"/>
  <Superpose count="0"/>
  <View>origin</View>
</SceneCapture>
"""


def rendered_text(report):
    return " ".join(t.text or "" for t in report.as_data_etree().iter() if t.text)


def report_for(xml):
    from ccp4i2.wrappers.scene_capture.script.scene_capture_report import scene_capture_report
    return scene_capture_report(xmlnode=ET.fromstring(xml), jobInfo={"project_pk": 1}, jobStatus="Finished")


def test_report_reads_the_root_element():
    report = report_for(PROGRAM_XML)
    text = rendered_text(report)
    assert "No scene was recorded" not in text
    # The title is the fold's label, an attribute rather than text.
    assert "Figure 2: the pocket" in ET.tostring(report.as_data_etree(), encoding="unicode")
    assert "MDM2 with nutlin" in text
    assert "1 elements, 1 maps" in text
    for cell in ("refined", "coeffs", "project file 482", "job 3 FPHIOUT"):
        assert cell in text, cell


def test_report_offers_to_open_the_scene_in_moorhen():
    tree = report_for(PROGRAM_XML).as_data_etree()
    links = [el for el in tree.iter() if (el.get("method") or "") == "capturedScene"]
    assert links, "no Moorhen link bound to capturedScene"


def test_report_without_a_scene_says_so():
    assert "No scene was recorded" in rendered_text(report_for("<Other/>"))
