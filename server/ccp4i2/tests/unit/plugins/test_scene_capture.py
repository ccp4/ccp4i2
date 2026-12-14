"""scene_capture brings a Moorhen scene into a project as a job's output: it
checks the YAML, keeps the author's bytes, names the output after the scene
(or the title given) and records what the scene draws for the report."""
import pytest

from ccp4i2.core.tasks import get_plugin_class
from ccp4i2.wrappers.scene_capture.script.scene_capture import (
    describe_ref,
    load_scene_text,
    schema_errors,
)

SCENE = """\
# lifted from the MDM2 refinement
scene: MDM2 with nutlin
version: 1
authoredIn:
  projectName: MDM2
  createdAt: 2026-12-11T13:53:11.247Z
files:
  - name: refined
    fileId: 482
  - name: nut
    kind: dictionary
    job: 2
    param: DICTOUT
    projectName: MDM2
  - name: coeffs
    kind: mtz
    job: 3
    param: FPHIOUT
    projectName: MDM2
elements:
  - file: refined
    representations:
      - style: CBs
        selection: //A/18-110
maps:
  - name: 2mFo-DFc
    file: coeffs
    columns: { F: F, PHI: PHI }
    contourLevel: 1.2
view:
  origin: [12.1, 4.5, -3.0]
"""


def _plugin(tmp_path, text, title=None):
    scene_path = tmp_path / "in.scene.yaml"
    scene_path.write_text(text, encoding="utf-8")
    work = tmp_path / "job"
    work.mkdir()
    plugin = get_plugin_class("scene_capture")(workDirectory=str(work), name="sc")
    plugin.container.inputData.SCENEIN.setFullPath(str(scene_path))
    if title is not None:
        plugin.container.controlParameters.TITLE.set(title)
    return plugin, work


def test_scene_is_copied_and_named_after_itself(tmp_path):
    plugin, work = _plugin(tmp_path, SCENE)
    assert plugin.startProcess() == plugin.SUCCEEDED
    out = work / "SCENEOUT.scene.yaml"
    assert plugin.output_path() == str(out)
    assert out.read_text(encoding="utf-8") == SCENE  # bytes untouched, comment kept
    assert plugin.postProcessCheck()[0] == plugin.SUCCEEDED
    assert plugin.processOutputFiles() == plugin.SUCCEEDED
    assert str(plugin.container.outputData.SCENEOUT.annotation) == "MDM2 with nutlin"
    program_xml = (work / "program.xml").read_text(encoding="utf-8")
    assert "<Name>MDM2 with nutlin</Name>" in program_xml
    assert 'source="project file 482"' in program_xml
    assert 'source="job 2 DICTOUT"' in program_xml
    assert 'source="job 3 FPHIOUT"' in program_xml
    assert '<Maps count="1"/>' in program_xml


def test_thumbnail_travels_with_the_scene(tmp_path):
    png = tmp_path / "view.png"
    png.write_bytes(b"\x89PNG\r\n\x1a\n" + b"\x00" * 16)
    plugin, work = _plugin(tmp_path, SCENE)
    plugin.container.inputData.THUMBIN.setFullPath(str(png))
    assert plugin.startProcess() == plugin.SUCCEEDED
    assert (work / "THUMBOUT.png").read_bytes() == png.read_bytes()
    plugin.processOutputFiles()
    assert str(plugin.container.outputData.THUMBOUT.annotation) == "MDM2 with nutlin (picture)"
    assert "<Thumbnail>THUMBOUT.png</Thumbnail>" in (work / "program.xml").read_text(encoding="utf-8")


def test_a_scene_without_a_thumbnail_is_whole(tmp_path):
    plugin, work = _plugin(tmp_path, SCENE)
    assert plugin.startProcess() == plugin.SUCCEEDED
    plugin.processOutputFiles()
    assert not (work / "THUMBOUT.png").exists()
    assert "<Thumbnail>" not in (work / "program.xml").read_text(encoding="utf-8")


def test_title_overrides_the_scene_name(tmp_path):
    plugin, _ = _plugin(tmp_path, SCENE, title="Figure 2: the pocket")
    assert plugin.startProcess() == plugin.SUCCEEDED
    plugin.processOutputFiles()
    assert str(plugin.container.outputData.SCENEOUT.annotation) == "Figure 2: the pocket"


def test_captured_scene_method_returns_the_dict(tmp_path):
    plugin, _ = _plugin(tmp_path, SCENE)
    plugin.startProcess()
    result = plugin.capturedScene()
    assert result["success"] is True
    # A lifted scene's timestamp stays text: the schema wants a string, and
    # the report's Moorhen link sends this dict as JSON.
    assert result["scene"]["authoredIn"]["createdAt"] == "2026-12-11T13:53:11.247Z"
    assert result["scene"]["scene"] == "MDM2 with nutlin"
    assert result["scene"]["files"][0]["fileId"] == 482


@pytest.mark.parametrize(
    "text, fragment",
    [
        ("scene: [unclosed", "not valid YAML"),
        ("- just\n- a list\n", "YAML mapping"),
        ("version: 1\n", "'scene'"),
        ("scene: nameless\n", "'version'"),
    ],
)
def test_malformed_scenes_fail_with_a_reason(tmp_path, text, fragment):
    with pytest.raises(ValueError, match=fragment):
        load_scene_text(text)
    plugin, work = _plugin(tmp_path, text)
    assert plugin.startProcess() == plugin.FAILED
    assert not (work / "SCENEOUT.scene.yaml").exists()
    assert plugin.errorReport.maxSeverity() >= 4


def test_schema_catches_a_wrong_shape():
    pytest.importorskip("jsonschema", reason="schema validation needs jsonschema")
    bad = load_scene_text("scene: x\nversion: 1\nfiles: notalist\n")
    errors = schema_errors(bad)
    assert errors and errors[0].startswith("files:")
    assert schema_errors(load_scene_text(SCENE)) == []


def test_describe_ref_names_each_source():
    assert describe_ref({"fileId": 7}) == "project file 7"
    assert describe_ref({"job": 3, "param": "XYZOUT"}) == "job 3 XYZOUT"
    assert describe_ref({"pdb": "1m17"}) == "PDB 1m17"
    assert describe_ref({"bundle": "assets/x.cif"}) == "bundled assets/x.cif"
    assert describe_ref({"cifText": "data_"}) == "inline CIF"
    assert describe_ref("nonsense") == ""
