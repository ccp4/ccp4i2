"""scene_capture: bring a Moorhen scene into the project as a job's output.

A scene is a file like any other in CCP4i2: it exists in a project because a
job produced it. This is that job for scenes authored outside a task -- the
viewer's Scenes tab lifts the live view into YAML and saves it here, and a
scene handed over from elsewhere comes in through the same door. The job
checks the scene is well-formed, writes it as its output (so it is gleaned,
listed, exported with the project and shown in the job list under its own
name), and its Moorhen preview applies it as written.

Runs no program and needs no CCP4: YAML and, when available, the scene's
JSON schema mirrored under ``ccp4i2/scene_contracts``.
"""
import json
import logging
import os
import shutil
from importlib.resources import files as package_files

import yaml

from ccp4i2.core import CCP4Utils
from ccp4i2.core.CCP4ErrorHandling import SEVERITY_ERROR
from ccp4i2.core.CCP4PluginScript import CPluginScript

logger = logging.getLogger(f"ccp4i2:{__name__}")

SCHEMA_RESOURCE = "moorhen-scene.ccp4i2.v1.json"


class _SceneLoader(yaml.SafeLoader):
    """SafeLoader that leaves timestamps as text. The scene format keeps
    ``authoredIn.createdAt`` as an ISO string; PyYAML would otherwise make it
    a datetime, which the schema rejects and JSON cannot carry."""


_SceneLoader.yaml_implicit_resolvers = {
    first: [(tag, regexp) for tag, regexp in resolvers if tag != "tag:yaml.org,2002:timestamp"]
    for first, resolvers in yaml.SafeLoader.yaml_implicit_resolvers.items()
}


def load_scene_text(text):
    """Parse scene YAML; raise ValueError naming what is wrong."""
    try:
        scene = yaml.load(text, Loader=_SceneLoader)
    except yaml.YAMLError as exc:
        raise ValueError(f"not valid YAML: {exc}") from exc
    if not isinstance(scene, dict):
        raise ValueError("a scene is a YAML mapping with at least 'scene' and 'version'")
    if not isinstance(scene.get("scene"), str) or not scene["scene"].strip():
        raise ValueError("'scene' (the scene's name) is missing or empty")
    if "version" not in scene:
        raise ValueError("'version' is missing")
    return scene


def schema_errors(scene):
    """Validate against the ccp4i2 scene schema. Returns a list of messages;
    empty when valid, and empty when jsonschema is not installed (the
    structural checks in load_scene_text still apply)."""
    try:
        import jsonschema
    except ImportError:
        return []
    try:
        schema = json.loads(
            (package_files("ccp4i2") / "scene_contracts" / SCHEMA_RESOURCE).read_text(encoding="utf-8")
        )
    except (OSError, json.JSONDecodeError) as exc:
        logger.warning("scene schema %s unreadable (%s); structural checks only", SCHEMA_RESOURCE, exc)
        return []
    validator = jsonschema.Draft7Validator(schema)
    out = []
    for err in sorted(validator.iter_errors(scene), key=lambda e: list(e.path)):
        where = "/".join(str(p) for p in err.path) or "(top level)"
        out.append(f"{where}: {err.message}")
    return out


def describe_ref(ref):
    """One line saying where a file ref points, for the report."""
    if not isinstance(ref, dict):
        return ""
    if ref.get("fileId") is not None:
        return f"project file {ref['fileId']}"
    if ref.get("job") is not None:
        return f"job {ref['job']} {ref.get('param', '')}".strip()
    if ref.get("projectPath"):
        return f"project path {ref['projectPath']}"
    if ref.get("pdb"):
        return f"PDB {ref['pdb']}"
    if ref.get("url"):
        return ref["url"]
    if ref.get("bundle"):
        return f"bundled {ref['bundle']}"
    if ref.get("cifText"):
        return "inline CIF"
    if ref.get("relativeUrl"):
        return ref["relativeUrl"]
    return ""


class scene_capture(CPluginScript):
    TASKNAME = "scene_capture"
    TASKTITLE = "Save a Moorhen scene"
    WHATNEXT = ["scene_render"]
    MAINTAINER = "martin.noble@newcastle.ac.uk"
    ERROR_CODES = {
        201: {"severity": SEVERITY_ERROR, "description": "The scene file could not be read"},
        202: {"severity": SEVERITY_ERROR, "description": "The scene is not a well-formed Moorhen scene"},
        203: {"severity": SEVERITY_ERROR, "description": "The scene could not be written to the job directory"},
    }

    # ---- running -----------------------------------------------------------

    def startProcess(self):
        source = str(self.container.inputData.SCENEIN.fullPath)
        try:
            with open(source, encoding="utf-8") as fh:
                text = fh.read()
        except OSError as exc:
            self.appendErrorReport(201, f"{source}: {exc}", severity=SEVERITY_ERROR)
            return CPluginScript.FAILED
        try:
            scene = load_scene_text(text)
        except ValueError as exc:
            self.appendErrorReport(202, str(exc), severity=SEVERITY_ERROR)
            return CPluginScript.FAILED
        problems = schema_errors(scene)
        if problems:
            self.appendErrorReport(202, "; ".join(problems[:5]), severity=SEVERITY_ERROR)
            return CPluginScript.FAILED

        # The file goes in the job directory, by a path this task computes.
        # The container is told afterwards: in database-aware mode a CDataFile
        # splits an absolute path into project, relPath and baseName and
        # cannot give it back without a project, so its fullPath is no place
        # to read a location from while the job runs.
        target = self.output_path()
        self.container.outputData.SCENEOUT.setFullPath(target)
        try:
            # The bytes the author saved, untouched: comments and order survive.
            shutil.copyfile(source, target)
        except OSError as exc:
            self.appendErrorReport(203, str(exc), severity=SEVERITY_ERROR)
            return CPluginScript.FAILED
        self._scene = scene
        # The picture of the view, when one came with the scene (the viewer
        # takes one at Save to project). Optional: a scene without it is whole.
        thumb = self.container.inputData.THUMBIN
        self._thumbnail = None
        if thumb.isSet() and os.path.isfile(str(thumb.fullPath)):
            try:
                shutil.copyfile(str(thumb.fullPath), self.thumbnail_path())
                self.container.outputData.THUMBOUT.setFullPath(self.thumbnail_path())
                self._thumbnail = os.path.basename(self.thumbnail_path())
            except OSError as exc:
                logger.warning("scene thumbnail not copied: %s", exc)
        return CPluginScript.SUCCEEDED

    def thumbnail_path(self):
        return os.path.join(self.getWorkDirectory(), "THUMBOUT.png")

    def output_path(self):
        return os.path.join(self.getWorkDirectory(), "SCENEOUT.scene.yaml")

    def postProcessCheck(self, processId=None):
        ok = os.path.isfile(self.output_path())
        status = CPluginScript.SUCCEEDED if ok else CPluginScript.FAILED
        return status, (0 if ok else 1), 0

    def processOutputFiles(self):
        from lxml import etree

        scene = getattr(self, "_scene", None)
        if scene is None:
            with open(self.output_path(), encoding="utf-8") as fh:
                scene = load_scene_text(fh.read())

        title = self.title_for(scene)
        self.container.outputData.SCENEOUT.annotation.set(title)
        thumbnail = getattr(self, "_thumbnail", None)
        if thumbnail is None and os.path.isfile(self.thumbnail_path()):
            thumbnail = os.path.basename(self.thumbnail_path())
        if thumbnail:
            self.container.outputData.THUMBOUT.annotation.set(f"{title} (picture)")

        root = etree.Element("SceneCapture")
        etree.SubElement(root, "Name").text = scene["scene"]
        etree.SubElement(root, "Title").text = title
        etree.SubElement(root, "Version").text = str(scene.get("version"))
        if thumbnail:
            etree.SubElement(root, "Thumbnail").text = thumbnail
        files = etree.SubElement(root, "Files")
        for ref in scene.get("files") or []:
            if not isinstance(ref, dict):
                continue
            node = etree.SubElement(files, "File")
            node.set("name", str(ref.get("name", "")))
            node.set("kind", str(ref.get("kind", "coordinates")))
            node.set("source", describe_ref(ref))
        for key in ("elements", "maps", "domains", "superpose"):
            etree.SubElement(root, key.capitalize()).set("count", str(len(scene.get(key) or [])))
        view = scene.get("view") or {}
        if isinstance(view, dict) and view:
            etree.SubElement(root, "View").text = ", ".join(sorted(k for k in view if view[k] is not None))
        with open(self.makeFileName("PROGRAMXML"), "w") as fh:
            CCP4Utils.writeXML(fh, etree.tostring(root, pretty_print=True))
        return CPluginScript.SUCCEEDED

    def title_for(self, scene):
        param = self.container.controlParameters.TITLE
        if param.isSet() and str(param).strip():
            return str(param).strip()
        return scene["scene"].strip()

    # ---- for the report and the viewer -------------------------------------

    def capturedScene(self, **kwargs):
        """The saved scene, as a dict, for the report's Open-in-Moorhen button
        (a ``...Scene`` method, called through object_method)."""
        path = self.output_path()
        try:
            with open(path, encoding="utf-8") as fh:
                scene = load_scene_text(fh.read())
        except (OSError, ValueError) as exc:
            return {"success": False, "error": f"{path}: {exc}"}
        return {"success": True, "scene": scene}
