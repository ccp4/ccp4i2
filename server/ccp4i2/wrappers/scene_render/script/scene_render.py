"""scene_render: a Moorhen scene rendered to a picture, with no viewer open.

Moorhen draws with WebGL and WebAssembly, so a picture of a scene needs a
browser engine. CCP4i2 does not carry one; a deployment that has one
registers it as the **scene renderer**, a local HTTP service that takes a
scene and returns a PNG:

    POST <CCP4I2_SCENE_RENDERER_URL>/render
    Authorization: Bearer <CCP4I2_SCENE_RENDERER_TOKEN>   (when the deployment sets one)
    {"yaml": "<the scene>", "project": "<project uuid>", "width": 1600, "height": 1000}
    -> 200 image/png, or a JSON body {"error": "..."} with a non-200 status

The token is its own variable. The desktop's CCP4I2_LOCAL_SESSION_TOKEN is
also the desktop *marker* (settings, preferences, the parent watchdog all
switch on it), so a server deployment must never set it; the desktop app
sets both to the same value, and the task falls back to the local token
only when no renderer token is given.

The desktop app provides one (client/main/ccp4i2-scene-renderer.ts: a hidden
window on the app's own viewer page). A server deployment would provide the
same contract from a headless browser. Without one registered, the task says
so at validation and cannot run.

The task itself is CCP4-free: it reads the scene, asks the renderer, and
writes what comes back as its output, so a rendered picture is a job's
output like everything else.
"""
import json
import logging
import os
import urllib.error
import urllib.request

from ccp4i2.core import CCP4ErrorHandling
from ccp4i2.core import CCP4Utils
from ccp4i2.core.CCP4ErrorHandling import SEVERITY_ERROR
from ccp4i2.core.CCP4PluginScript import CPluginScript

logger = logging.getLogger(f"ccp4i2:{__name__}")

RENDERER_URL_ENV = "CCP4I2_SCENE_RENDERER_URL"
TOKEN_ENV = "CCP4I2_SCENE_RENDERER_TOKEN"
DESKTOP_TOKEN_ENV = "CCP4I2_LOCAL_SESSION_TOKEN"
RENDER_TIMEOUT_S = 300

NO_RENDERER = (
    "No scene renderer is registered in this deployment. The CCP4i2 desktop "
    "app provides one; a server deployment registers one by setting "
    f"{RENDERER_URL_ENV} to a service that renders a scene to a picture."
)


def renderer_url():
    """Where the deployment's scene renderer listens, or '' when none is registered."""
    return os.environ.get(RENDERER_URL_ENV, "").strip().rstrip("/")


def renderer_token():
    """The bearer token the renderer expects: the dedicated variable, else
    the desktop's per-launch token (the desktop app sets both), else None."""
    return os.environ.get(TOKEN_ENV) or os.environ.get(DESKTOP_TOKEN_ENV) or None


def render_scene(url, yaml_text, *, project="", width=1600, height=1000, token=None, timeout=RENDER_TIMEOUT_S):
    """Ask the renderer for a picture. Returns PNG bytes; raises RuntimeError
    with the renderer's own message when it cannot."""
    body = json.dumps({"yaml": yaml_text, "project": project, "width": int(width), "height": int(height)}).encode("utf-8")
    request = urllib.request.Request(f"{url}/render", data=body, method="POST")
    request.add_header("Content-Type", "application/json")
    request.add_header("Accept", "image/png, application/json")
    if token:
        request.add_header("Authorization", f"Bearer {token}")
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            content_type = response.headers.get("Content-Type", "")
            data = response.read()
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", "replace")[:2000]
        try:
            detail = json.loads(detail).get("error", detail)
        except (ValueError, AttributeError):
            pass
        raise RuntimeError(f"the renderer answered {exc.code}: {detail}") from exc
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        raise RuntimeError(f"the renderer at {url} could not be reached: {exc}") from exc
    if not content_type.startswith("image/png") or not data.startswith(b"\x89PNG"):
        raise RuntimeError(f"the renderer did not return a PNG (got {content_type or 'nothing'})")
    return data


class scene_render(CPluginScript):
    TASKNAME = "scene_render"
    TASKTITLE = "Render a Moorhen scene to a picture"
    MAINTAINER = "martin.noble@newcastle.ac.uk"
    ERROR_CODES = {
        201: {"severity": SEVERITY_ERROR, "description": "The scene file could not be read"},
        202: {"severity": SEVERITY_ERROR, "description": NO_RENDERER},
        203: {"severity": SEVERITY_ERROR, "description": "The scene renderer could not produce a picture"},
        204: {"severity": SEVERITY_ERROR, "description": "The picture could not be written to the job directory"},
    }

    def validity(self):
        error = super().validity()
        if not renderer_url():
            error.append(
                klass=self.TASKNAME, code=202, details=NO_RENDERER,
                name=f"{self.TASKNAME}.container.inputData.SCENEIN",
                severity=CCP4ErrorHandling.SEVERITY_ERROR,
            )
        return error

    def output_path(self):
        return os.path.join(self.getWorkDirectory(), "IMAGEOUT.png")

    def startProcess(self):
        url = renderer_url()
        if not url:
            self.appendErrorReport(202, NO_RENDERER, severity=SEVERITY_ERROR)
            return CPluginScript.FAILED
        source = str(self.container.inputData.SCENEIN.fullPath)
        try:
            with open(source, encoding="utf-8") as fh:
                yaml_text = fh.read()
        except OSError as exc:
            self.appendErrorReport(201, f"{source}: {exc}", severity=SEVERITY_ERROR)
            return CPluginScript.FAILED
        params = self.container.controlParameters
        width = int(params.WIDTH) if params.WIDTH.isSet() else 1600
        height = int(params.HEIGHT) if params.HEIGHT.isSet() else 1000
        project = str(getattr(self, "_dbProjectId", "") or "")
        try:
            png = render_scene(url, yaml_text, project=project, width=width, height=height,
                               token=renderer_token())
        except RuntimeError as exc:
            self.appendErrorReport(203, str(exc), severity=SEVERITY_ERROR)
            return CPluginScript.FAILED
        target = self.output_path()
        try:
            with open(target, "wb") as fh:
                fh.write(png)
        except OSError as exc:
            self.appendErrorReport(204, str(exc), severity=SEVERITY_ERROR)
            return CPluginScript.FAILED
        self.container.outputData.IMAGEOUT.setFullPath(target)
        self._rendered = (width, height, len(png))
        return CPluginScript.SUCCEEDED

    def postProcessCheck(self, processId=None):
        ok = os.path.isfile(self.output_path())
        return (CPluginScript.SUCCEEDED if ok else CPluginScript.FAILED), (0 if ok else 1), 0

    def processOutputFiles(self):
        from lxml import etree

        scene_name = ""
        try:
            import yaml
            with open(str(self.container.inputData.SCENEIN.fullPath), encoding="utf-8") as fh:
                loaded = yaml.safe_load(fh.read())
            if isinstance(loaded, dict) and isinstance(loaded.get("scene"), str):
                scene_name = loaded["scene"].strip()
        except Exception:  # noqa: BLE001 -- the name is a nicety; the picture is the output
            pass
        width, height, size = getattr(self, "_rendered", (0, 0, os.path.getsize(self.output_path())))
        label = f"{scene_name} ({width}x{height})" if scene_name else f"Rendered scene ({width}x{height})"
        self.container.outputData.IMAGEOUT.annotation.set(label)

        root = etree.Element("SceneRender")
        etree.SubElement(root, "Scene").text = scene_name
        etree.SubElement(root, "Width").text = str(width)
        etree.SubElement(root, "Height").text = str(height)
        etree.SubElement(root, "Bytes").text = str(size)
        etree.SubElement(root, "Picture").text = os.path.basename(self.output_path())
        with open(self.makeFileName("PROGRAMXML"), "w") as fh:
            CCP4Utils.writeXML(fh, etree.tostring(root, pretty_print=True))
        return CPluginScript.SUCCEEDED
