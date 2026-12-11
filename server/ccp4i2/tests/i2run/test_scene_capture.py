"""scene_capture end to end: a scene file goes in, the job's output is the
same scene, annotated with its name, and the job succeeds without CCP4."""
from .utils import i2run

SCENE = """\
scene: gamma from the side
version: 1
files:
  - { name: model, pdb: 1gyu }
elements:
  - file: model
    representations:
      - style: CRs
view:
  origin: [0, 0, 0]
"""


def test_scene_capture_round_trips(tmp_path):
    scene = tmp_path / "side.scene.yaml"
    scene.write_text(SCENE, encoding="utf-8")
    args = ["scene_capture", "--SCENEIN", f"fullPath={scene}"]
    with i2run(args) as job:
        out = job / "SCENEOUT.scene.yaml"
        assert out.exists()
        assert out.read_text(encoding="utf-8") == SCENE
        assert "<Name>gamma from the side</Name>" in (job / "program.xml").read_text()


def test_scene_capture_title(tmp_path):
    scene = tmp_path / "side.scene.yaml"
    scene.write_text(SCENE, encoding="utf-8")
    args = ["scene_capture", "--SCENEIN", f"fullPath={scene}", "--TITLE", "Figure 1"]
    with i2run(args) as job:
        assert "<Title>Figure 1</Title>" in (job / "program.xml").read_text()
