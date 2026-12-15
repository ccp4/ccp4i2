"""scene_gallery: a picture of every event in a fragment campaign.

Triage wants a contact sheet: every PanDDA event of a campaign framed the
same way, so the eye can run down a site and sort the obvious from the
borderline. This job makes the pictures. For each event of the campaign (or
only those without one) it composes a gallery scene from the event's receipt
-- apo model as ribbon, the autobuilt pose as sticks, the event map close
around it -- with a camera on the pose's own principal axes
(lib.utils.scene_camera: along the shortest axis, from the open side, held
the same way up), asks the deployment's scene renderer for the picture, and
writes the pictures as its outputs. Each CampaignEvent then records which
job and output parameter its picture is under, and the campaign overview
serves the picture beside the verdict.

One job per render pass, incremental: run it again after a new fan-out and
it pictures the new events only. Needs no CCP4 program, only the renderer
(the desktop app provides one; see docs/scene-capture.md).
"""
import logging
import os
from typing import Dict, List, Optional

import numpy as np

from ccp4i2.core import CCP4ErrorHandling
from ccp4i2.core import CCP4Utils
from ccp4i2.core.CCP4ErrorHandling import SEVERITY_ERROR, SEVERITY_WARNING
from ccp4i2.core.CCP4PluginScript import CPluginScript
from ccp4i2.lib.utils.scene_camera import GALLERY_ZOOM, ligand_view
from ccp4i2.wrappers.pandda_events.script import pandda_scene
from ccp4i2.wrappers.scene_render.script.scene_render import (
    NO_RENDERER,
    TOKEN_ENV,
    render_scene,
    renderer_url,
)

logger = logging.getLogger(f"ccp4i2:{__name__}")

ENVIRONMENT_RADIUS = 12.0   # protein atoms this close to the pose decide the camera's side
SKIP_RESIDUES = {"HOH", "WAT", "SO4", "GOL", "EDO", "DMS", "PEG"}


# ---- pure helpers, tested without a database ---------------------------------------

def plan(rows: List[Dict], *, only_missing: bool, max_events: int = 0) -> List[Dict]:
    """Which events to render, in a stable order (dataset, then event).
    ``rows`` are dicts with ``project_name``, ``dtag``, ``event_idx`` and
    ``has_picture``; the ORM rows are reduced to this before planning so the
    choice can be tested."""
    todo = [r for r in rows if not (only_missing and r.get("has_picture"))]
    todo.sort(key=lambda r: (r.get("project_name") or "", r.get("dtag") or "", int(r.get("event_idx") or 0)))
    return todo[:max_events] if max_events and max_events > 0 else todo


def atoms_of(path: str, *, residue: Optional[str] = None, skip=SKIP_RESIDUES) -> np.ndarray:
    """Heavy-atom coordinates from a model: of one residue name, or of
    everything but water and the usual additives."""
    import gemmi
    structure = gemmi.read_structure(str(path))
    out = []
    for chain in structure[0]:
        for res in chain:
            if residue is not None and res.name != residue:
                continue
            if residue is None and (res.name in skip or res.is_water()):
                continue
            for atom in res:
                if atom.element.name == "H":
                    continue
                out.append([atom.pos.x, atom.pos.y, atom.pos.z])
    return np.array(out, dtype=float).reshape(-1, 3)


def camera_for(pose_path: Optional[str], apo_path: Optional[str], centroid, *, zoom: float = GALLERY_ZOOM) -> Dict:
    """The tile's view: on the pose's axes when there is a pose, framed to
    the pose's own size; else a plain look at the event centroid (the
    default orientation and zoom, which at least centres the right place)."""
    if pose_path and os.path.isfile(pose_path):
        try:
            ligand = atoms_of(pose_path, skip=set())
            if len(ligand) >= 3:
                environment = None
                if apo_path and os.path.isfile(apo_path):
                    protein = atoms_of(apo_path)
                    if len(protein):
                        d = np.linalg.norm(protein - ligand.mean(axis=0), axis=1)
                        environment = protein[d < ENVIRONMENT_RADIUS]
                return ligand_view(ligand, environment)
        except Exception as exc:  # noqa: BLE001 -- a bad pose file costs a camera, not the gallery
            logger.warning("gallery camera from %s failed: %s", pose_path, exc)
    if centroid is not None:
        return {"origin": pandda_scene.view_origin(centroid), "zoom": zoom}
    return {"zoom": zoom}


# ---- the task ---------------------------------------------------------------------------

class scene_gallery(CPluginScript):
    TASKNAME = "scene_gallery"
    TASKTITLE = "Picture every event of a fragment campaign"
    MAINTAINER = "martin.noble@newcastle.ac.uk"
    ERROR_CODES = {
        201: {"severity": SEVERITY_ERROR, "description": "The campaign could not be found"},
        202: {"severity": SEVERITY_ERROR, "description": NO_RENDERER},
        203: {"severity": SEVERITY_WARNING, "description": "An event could not be pictured"},
        204: {"severity": SEVERITY_ERROR, "description": "No event could be pictured"},
    }

    def validity(self):
        error = super().validity()
        if not renderer_url():
            error.append(klass=self.TASKNAME, code=202, details=NO_RENDERER,
                          name=f"{self.TASKNAME}.container.controlParameters.CAMPAIGN",
                          severity=CCP4ErrorHandling.SEVERITY_ERROR)
        return error

    def _params(self):
        p = self.container.controlParameters
        return dict(
            campaign=str(p.CAMPAIGN).strip() if p.CAMPAIGN.isSet() else "",
            only_missing=bool(p.ONLY_MISSING) if p.ONLY_MISSING.isSet() else True,
            max_events=int(p.MAX_EVENTS) if p.MAX_EVENTS.isSet() else 0,
            width=int(p.WIDTH) if p.WIDTH.isSet() else 640,
            height=int(p.HEIGHT) if p.HEIGHT.isSet() else 480,
        )

    def startProcess(self):
        from ccp4i2.db import models
        from ccp4i2.lib.utils.jobs.pandda_site_index import read_receipt

        url = renderer_url()
        if not url:
            self.appendErrorReport(202, NO_RENDERER, severity=SEVERITY_ERROR)
            return CPluginScript.FAILED
        params = self._params()
        group = self._group(models, params["campaign"])
        if group is None:
            self.appendErrorReport(201, f"no campaign {params['campaign']!r}", severity=SEVERITY_ERROR)
            return CPluginScript.FAILED
        me = models.Job.objects.filter(uuid=self.get_db_job_id()).first() if hasattr(self, "get_db_job_id") else None

        events = list(models.CampaignEvent.objects.filter(group=group)
                      .select_related("receipt", "project"))
        pictured = self._pictured(models, events)
        rows = [{"event": e, "project_name": e.project.name, "dtag": e.dtag, "event_idx": e.event_idx,
                 "has_picture": e.id in pictured} for e in events]
        todo = plan(rows, only_missing=params["only_missing"], max_events=params["max_events"])

        receipts: Dict[int, Optional[dict]] = {}
        out = self.container.outputData.PICTURES
        self._pictures: List[Dict] = []
        self._failures: List[str] = []
        token = os.environ.get(TOKEN_ENV)
        for row in todo:
            ev = row["event"]
            dataset = ev.project.name if not ev.dtag or ev.dtag == ev.project.name else f"{ev.project.name} {ev.dtag}"
            label = f"{dataset} event {ev.event_idx}"
            try:
                receipt = receipts.setdefault(ev.receipt_id, read_receipt(ev.receipt))
                if receipt is None:
                    raise RuntimeError("its receipt cannot be read")
                event = next((e for e in receipt["events"] if e.get("event_idx") == ev.event_idx), None)
                if event is None:
                    raise RuntimeError("its receipt has no such event")
                prefix = f"EVENTS[{event['position']}]"
                pose = self._file_path(models, ev.receipt, f"{prefix}.POSE")
                apo = self._file_path(models, ev.receipt, "XYZIN_APO")
                view = camera_for(pose, apo, event.get("centroid"))
                scene_event = {
                    "idx": ev.event_idx, "position": event["position"], "centroid": event.get("centroid"),
                    "display_contour": event.get("display_contour") or event.get("optimal_contour"),
                    "ligand_id": event.get("ligand_id"),
                    "has_map": event.get("has_map", False) or bool(self._file_path(models, ev.receipt, f"{prefix}.EVENT_MAP")),
                    "has_pose": bool(pose),
                }
                scene = pandda_scene.gallery_scene(
                    ev.dtag or ev.project.name, ev.receipt.number, str(ev.project.uuid), scene_event, view,
                    apo=bool(apo), dictionary=bool(self._file_path(models, ev.receipt, "DICT")))
                png = render_scene(url, pandda_scene.dump(scene), project=str(ev.project.uuid),
                                   width=params["width"], height=params["height"], token=token)
                index = len(self._pictures)
                filename = f"gallery_{index:04d}.png"
                with open(os.path.join(self.getWorkDirectory(), filename), "wb") as fh:
                    fh.write(png)
                item = out.makeItem()
                item.setFullPath(os.path.join(self.getWorkDirectory(), filename))
                item.annotation.set(label)
                out.append(item)
                param = f"PICTURES[{index}]"
                if me is not None:
                    ev.picture_job = me
                    ev.picture_param = param
                    ev.save(update_fields=["picture_job", "picture_param"])
                self._pictures.append({"label": label, "file": filename, "param": param,
                                       "project": ev.project.name, "dtag": ev.dtag, "event_idx": ev.event_idx,
                                       "has_pose": bool(pose)})
            except Exception as exc:  # noqa: BLE001 -- one event's failure must not end the pass
                self._failures.append(f"{label}: {exc}")
                self.appendErrorReport(203, f"{label}: {exc}", severity=SEVERITY_WARNING)
        self._planned = len(todo)
        self._total = len(events)
        if todo and not self._pictures:
            self.appendErrorReport(204, "; ".join(self._failures[:5]), severity=SEVERITY_ERROR)
            return CPluginScript.FAILED
        return CPluginScript.SUCCEEDED

    def postProcessCheck(self, processId=None):
        return CPluginScript.SUCCEEDED, 0, 0

    def processOutputFiles(self):
        from lxml import etree
        root = etree.Element("SceneGallery")
        root.set("total", str(getattr(self, "_total", 0)))
        root.set("planned", str(getattr(self, "_planned", 0)))
        root.set("rendered", str(len(getattr(self, "_pictures", []))))
        root.set("failed", str(len(getattr(self, "_failures", []))))
        for pic in getattr(self, "_pictures", []):
            node = etree.SubElement(root, "Picture")
            for key, value in pic.items():
                node.set(key, str(value))
        for failure in getattr(self, "_failures", []):
            etree.SubElement(root, "Failure").text = failure
        with open(self.makeFileName("PROGRAMXML"), "w") as fh:
            CCP4Utils.writeXML(fh, etree.tostring(root, pretty_print=True))
        return CPluginScript.SUCCEEDED

    # ---- database lookups ---------------------------------------------------

    @staticmethod
    def _group(models, text: str):
        if not text:
            return None
        qs = models.ProjectGroup.objects
        if text.isdigit():
            return qs.filter(pk=int(text)).first()
        return qs.filter(uuid=text).first()

    @staticmethod
    def _pictured(models, events) -> set:
        """Event ids whose recorded picture still has a File row."""
        keyed = {(e.picture_job_id, e.picture_param): e.id for e in events if e.picture_job_id and e.picture_param}
        if not keyed:
            return set()
        rows = models.File.objects.filter(
            job_id__in={k[0] for k in keyed}, job_param_name__in={k[1] for k in keyed}
        ).values_list("job_id", "job_param_name")
        return {keyed[k] for k in rows if k in keyed}

    @staticmethod
    def _file_path(models, job, param_name: str) -> Optional[str]:
        row = (models.File.objects.filter(job=job, job_param_name=param_name)
               .select_related("job", "job__project").order_by("-id").first())
        if row is None:
            return None
        path = str(row.path)
        return path if os.path.isfile(path) else None
