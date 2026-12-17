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
it pictures the new events only. Each picture is registered as a File the
moment it is written, so a pass stopped early (the worker's time limit) keeps
what it made and the next pass picks up where it left off. Renders go to the
renderer several at a time (CONCURRENCY, or CCP4I2_SCENE_RENDERER_CONCURRENCY),
so a deployment with several renderer replicas shares one pass among them.
Needs no CCP4 program, only the renderer (the desktop app provides one; see
docs/scene-capture.md).
"""
import fnmatch
import logging
import os
import re
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from typing import Callable, Dict, Iterable, List, Optional

import numpy as np

from ccp4i2.core import CCP4ErrorHandling
from ccp4i2.core import CCP4Utils
from ccp4i2.core.CCP4ErrorHandling import SEVERITY_ERROR, SEVERITY_WARNING
from ccp4i2.core.CCP4PluginScript import CPluginScript
from ccp4i2.lib.campaign_matrix import frame_mismatch, site_for_event, site_reach, sites_of_event
from ccp4i2.lib.utils.scene_camera import MIN_FRAME, POCKET_MARGIN, ligand_view, zoom_for_extent
from ccp4i2.wrappers.pandda_events.script import pandda_scene
from ccp4i2.wrappers.pandda_events.script.pandda_scene import GALLERY_COMPOSITION
from ccp4i2.wrappers.scene_render.script.scene_render import (
    NO_RENDERER,
    render_scene,
    renderer_token,
    renderer_url,
)

logger = logging.getLogger(f"ccp4i2:{__name__}")

ENVIRONMENT_RADIUS = 12.0   # protein atoms this close to the pose decide the camera's side
CONTACT_RADIUS = 4.5        # a residue with an atom this close to the pose is drawn as sticks
SKIP_RESIDUES = {"HOH", "WAT", "SO4", "GOL", "EDO", "DMS", "PEG"}
CONCURRENCY_ENV = "CCP4I2_SCENE_RENDERER_CONCURRENCY"
MAX_CONCURRENCY = 32
PICTURE_MIME = "image/png"


# ---- pure helpers, tested without a database ---------------------------------------

def beyond_resolution(row: Dict, max_resolution: float) -> bool:
    """Whether a row's dataset is worse than ``max_resolution`` Angstrom
    (0 or less: no limit). A dataset whose resolution is unknown is kept:
    not knowing is no reason to drop it."""
    if not max_resolution or max_resolution <= 0:
        return False
    resolution = row.get("resolution")
    return resolution is not None and float(resolution) > float(max_resolution)


def site_patterns(text: Optional[str]) -> List[str]:
    """SITES as a list of site-name patterns: commas, semicolons or new
    lines between them, shell wildcards allowed (``RXL*``). Empty: no
    choice, every event."""
    return [part.strip() for part in re.split(r"[,;\n]", text or "") if part.strip()]


def chosen_sites(sites: Iterable[Dict], patterns: List[str]) -> List[Dict]:
    """The sites whose ``name`` matches any pattern, case as written."""
    return [s for s in sites
            if any(fnmatch.fnmatchcase(str(s.get("name") or ""), pattern) for pattern in patterns)]


def frame_mismatches(events: Iterable, reference_cell, reach) -> Dict[int, Optional[str]]:
    """Per project id, why its datasets are not in the parent's frame, or
    None: the rule the campaign overview applies (campaign_matrix
    .frame_mismatch on the cell its events record), so a pass over chosen
    sites takes the events the overview shows at those sites and no others.
    ``events`` need ``project_id`` and ``cell``."""
    cells: Dict[int, Optional[list]] = {}
    for event in events:
        if not cells.get(event.project_id):
            cells[event.project_id] = event.cell
    return {project_id: frame_mismatch(cell, reference_cell, reach) if cell else None
            for project_id, cell in cells.items()}


def plan(rows: List[Dict], *, only_missing: bool, max_events: int = 0, max_resolution: float = 0.0) -> List[Dict]:
    """Which events to render, in a stable order (dataset, then event).
    ``rows`` are dicts with ``project_name``, ``dtag``, ``event_idx``,
    ``has_picture`` and, when a resolution limit is set, ``resolution`` (the
    dataset's, in Angstrom, or None); the ORM rows are reduced to this
    before planning so the choice can be tested. A campaign triaged at a
    resolution leaves the datasets beyond it, and their events, out; a pass
    over chosen sites leaves out the rows marked ``outside_sites``."""
    todo = [r for r in rows if not (only_missing and r.get("has_picture"))
            and not beyond_resolution(r, max_resolution)
            and not r.get("outside_sites")]
    todo.sort(key=lambda r: (r.get("project_name") or "", r.get("dtag") or "", int(r.get("event_idx") or 0)))
    return todo[:max_events] if max_events and max_events > 0 else todo


def concurrency_for(param: int = 0, env: Optional[Dict[str, str]] = None) -> int:
    """How many renders to keep in flight: the job's own CONCURRENCY when
    set above zero, else the deployment's CCP4I2_SCENE_RENDERER_CONCURRENCY
    (one per renderer replica is the natural value), else one."""
    env = os.environ if env is None else env
    value = int(param or 0)
    if value <= 0:
        raw = (env.get(CONCURRENCY_ENV) or "").strip()
        try:
            value = int(raw) if raw else 1
        except ValueError:
            logger.warning("%s=%r is not a number; rendering one at a time", CONCURRENCY_ENV, raw)
            value = 1
    return max(1, min(MAX_CONCURRENCY, value))


def run_pipelined(items: Iterable, prepare: Callable, render: Callable, finish: Callable, *, workers: int = 1) -> None:
    """Prepare items on this thread, render them on ``workers`` threads, and
    finish each on this thread as its render completes.

    ``prepare(item)`` composes what the renderer needs (database reads, file
    reads: not thread-safe here, so kept on the calling thread); ``render(
    payload)`` is the HTTP call, pure, so several run at once; ``finish(item,
    result, error)`` writes and records the outcome, again on the calling
    thread, in completion order. A failure in prepare or render reaches
    finish as ``error``; nothing stops the pass. At most ``2 * workers``
    items are in flight, so a campaign of thousands is composed as it goes,
    not all up front.
    """
    workers = max(1, int(workers))
    queue = iter(items)
    exhausted = False
    with ThreadPoolExecutor(max_workers=workers) as pool:
        in_flight: Dict = {}
        while True:
            while not exhausted and len(in_flight) < 2 * workers:
                try:
                    item = next(queue)
                except StopIteration:
                    exhausted = True
                    break
                try:
                    payload = prepare(item)
                except Exception as exc:  # noqa: BLE001 -- one item's failure must not end the pass
                    finish(item, None, exc)
                    continue
                in_flight[pool.submit(render, payload)] = item
            if not in_flight:
                break
            done, _ = wait(list(in_flight), return_when=FIRST_COMPLETED)
            # In submission order among those done: `done` is a set, and with
            # one worker the pass should finish items in the order it planned.
            for future in [f for f in list(in_flight) if f in done]:
                item = in_flight.pop(future)
                error = future.exception()
                finish(item, None if error else future.result(), error)


def dataset_resolutions(models, group) -> Dict[int, Optional[float]]:
    """Each member project's resolution, keyed by project id: the nominal
    resolution of its latest finished refinement's reflections, as the
    PanDDA staging reports it (lib.pandda_export.dataset_resolution, from
    the MTZ header, header-only), or None when there is no such job or
    file. Two queries and a header read per dataset for the whole
    campaign."""
    from ccp4i2.lib import pandda_export
    out: Dict[int, Optional[float]] = {}
    for project, dimple_job, _acedrg in pandda_export.collect_pandda_datasets(group):
        out[project.id] = pandda_export.dataset_resolution(dimple_job) if dimple_job is not None else None
    return out


def register_picture(models, job, param: str, filename: str, annotation: str):
    """Record one written picture as a File of ``job`` now, not at the end.

    The gleaner registers outputs when the job finishes; a job the worker
    stops never finishes, and its events then point at pictures with no File
    row, which the next pass cannot see. Same key as the gleaner (job +
    parameter name), so the gleaner updates these rows rather than doubling
    them.
    """
    file_type, _ = models.FileType.objects.get_or_create(
        name=PICTURE_MIME, defaults={"description": f"File type: {PICTURE_MIME}"})
    row, created = models.File.objects.get_or_create(
        job=job, job_param_name=param,
        defaults={"name": filename, "directory": models.File.Directory.JOB_DIR,
                  "type": file_type, "annotation": annotation})
    if not created:
        row.name, row.annotation = filename, annotation
        row.save(update_fields=["name", "annotation"])
    return row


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


def picture_is_current(composition: Optional[int], *, redo_stale: bool = True) -> bool:
    """Whether a picture made with ``composition`` still counts as present
    for an "only missing" pass. With ``redo_stale`` (the default) a picture
    from an older composition than GALLERY_COMPOSITION is rendered again; a
    picture that never recorded one (a116 to a118) is treated as the
    oldest."""
    if not redo_stale:
        return True
    return int(composition or 1) >= GALLERY_COMPOSITION


def contact_residue_cids(apo_path: Optional[str], ligand: np.ndarray, *, radius: float = CONTACT_RADIUS,
                         skip=SKIP_RESIDUES) -> Optional[str]:
    """The residues of the apo model with any heavy atom within ``radius`` of
    any ligand atom, as one Coot CID ("||"-joined), or None when there are
    none (an empty selection would draw the whole molecule). Waters and the
    usual additives are left out, as the pocket scenes leave them out."""
    if not apo_path or not os.path.isfile(apo_path) or len(ligand) == 0:
        return None
    import gemmi
    from ccp4i2.lib.campaign_scene import _residue_cid
    structure = gemmi.read_structure(str(apo_path))
    if len(structure) == 0:
        return None
    cids: List[str] = []
    for chain in structure[0]:
        for res in chain:
            if res.is_water() or res.name in skip:
                continue
            coords = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res if a.element.name != "H"], dtype=float)
            if len(coords) == 0:
                continue
            d = np.linalg.norm(coords[:, None, :] - ligand[None, :, :], axis=2)
            if d.min() <= radius:
                cids.append(_residue_cid(chain.name, res))
    return "||".join(cids) if cids else None


def site_view(site: Optional[Dict]) -> Optional[Dict]:
    """The camera a site saved, as a tile's view: the site's orientation
    (``quat``, Moorhen's own, as the site scenes pass it) and its centre
    (``origin``, Moorhen's negated form, as saved), framed to the site's
    diameter plus one pocket margin, never less than MIN_FRAME: a pose out
    at the radius then still clears the tile's edge. Every tile of a site
    shares one view, so poses can be compared across datasets. None when
    there is no site or the site saved no orientation (an old or hand-made
    site), and the tile falls back to the pose's own axes."""
    if not site or not site.get("quat") or site.get("origin") is None:
        return None
    radius = site.get("radius")
    radius = 8.0 if radius is None else float(radius)
    return {"origin": [float(c) for c in site["origin"]], "quat": [float(c) for c in site["quat"]],
            "zoom": zoom_for_extent(max(MIN_FRAME, 2.0 * radius + POCKET_MARGIN))}


def campaign_sites(models, group) -> List[Dict]:
    """The campaign's sites as the camera and matcher want them: ``uuid``,
    ``name``, ``position`` (the centre), ``origin`` (Moorhen's, negated),
    ``radius`` and ``quat``."""
    return [{"uuid": str(s.uuid), "name": s.name, "position": s.position, "origin": s.origin,
             "radius": s.radius, "quat": s.quat}
            for s in models.CampaignSite.objects.filter(group=group)]


def site_of_receipt_event(models, receipt_job, event: Dict) -> Optional[Dict]:
    """The site a receipt's event falls in, through the campaign its project
    belongs to; None when the project is in no campaign or the event is in
    no site."""
    membership = (models.ProjectGroupMembership.objects
                  .filter(project=receipt_job.project,
                          type=models.ProjectGroupMembership.MembershipType.MEMBER)
                  .select_related("group").first())
    if membership is None:
        return None
    return site_for_event(event.get("centroid"), campaign_sites(models, membership.group))


def camera_for(pose_path: Optional[str], apo_path: Optional[str], centroid, *, site: Optional[Dict] = None) -> Dict:
    """The tile's view. In a site that saved its orientation: the site's
    camera (site_view), the same for every tile of the site. Else on the
    pose's axes when there is a pose, framing the pocket (the pose's extent
    plus POCKET_MARGIN each side, at least MIN_FRAME across); else a plain
    look at the event centroid at the same minimum frame (the default
    orientation, which at least centres the right place)."""
    shared = site_view(site)
    if shared is not None:
        return shared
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
                return ligand_view(ligand, environment, margin=POCKET_MARGIN, min_extent=MIN_FRAME)
        except Exception as exc:  # noqa: BLE001 -- a bad pose file costs a camera, not the gallery
            logger.warning("gallery camera from %s failed: %s", pose_path, exc)
    zoom = zoom_for_extent(MIN_FRAME)
    if centroid is not None:
        return {"origin": pandda_scene.view_origin(centroid), "zoom": zoom}
    return {"zoom": zoom}



def output_file_path(models, job, param_name: str) -> Optional[str]:
    """Where one of a job's outputs is on disk, by its parameter name, or
    None when the job has no such File row or the file is gone."""
    row = (models.File.objects.filter(job=job, job_param_name=param_name)
           .select_related("job", "job__project").order_by("-id").first())
    if row is None:
        return None
    path = str(row.path)
    return path if os.path.isfile(path) else None


def compose_gallery_scene(models, receipt_job, receipt: Dict, event_idx: int, *,
                          dtag: str, project_uuid: str, site: Optional[Dict] = None) -> Dict:
    """One event of a receipt as its gallery scene, and what it was made of.

    The tile's picture and the view a click on the tile opens are the same
    scene, so both come through here: scene_gallery renders it, and the
    receipt's own ``galleryScene`` method hands it to a viewer. ``receipt``
    is ``read_receipt(receipt_job)``, passed in because a pass reads each
    receipt once for all its events. Reads the pose and the apo model for the
    camera and the contacting residues.

    ``site`` (campaign_sites / site_for_event) gives the tile the site's own
    camera when the event is in a site that saved one.

    Returns ``{"scene": ..., "has_pose": bool}``; raises ``LookupError`` when
    the receipt has no such event.
    """
    event = next((e for e in receipt["events"] if e.get("event_idx") == event_idx), None)
    if event is None:
        raise LookupError("its receipt has no such event")
    prefix = f"EVENTS[{event['position']}]"
    pose = output_file_path(models, receipt_job, f"{prefix}.POSE")
    apo = output_file_path(models, receipt_job, "XYZIN_APO")
    view = camera_for(pose, apo, event.get("centroid"), site=site)
    contacts = None
    if pose and apo:
        try:
            contacts = contact_residue_cids(apo, atoms_of(pose, skip=set()))
        except Exception as exc:  # noqa: BLE001 -- no contacts costs the sticks, not the tile
            logger.warning("gallery contacts for %s failed: %s", pose, exc)
    scene_event = {
        "idx": event_idx, "position": event["position"], "centroid": event.get("centroid"),
        "display_contour": event.get("display_contour") or event.get("optimal_contour"),
        "ligand_id": event.get("ligand_id"),
        "has_map": event.get("has_map", False)
        or bool(output_file_path(models, receipt_job, f"{prefix}.EVENT_MAP")),
        "has_pose": bool(pose),
    }
    scene = pandda_scene.gallery_scene(
        dtag, receipt_job.number, project_uuid, scene_event, view,
        apo=bool(apo), dictionary=bool(output_file_path(models, receipt_job, "DICT")), contacts=contacts)
    return {"scene": scene, "has_pose": bool(pose)}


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
        205: {"severity": SEVERITY_ERROR, "description": "No site of the campaign matches SITES"},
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
            redo_stale=bool(p.REDO_STALE) if p.REDO_STALE.isSet() else True,
            site_view=bool(p.SITE_VIEW) if p.SITE_VIEW.isSet() else True,
            sites=site_patterns(str(p.SITES)) if p.SITES.isSet() else [],
            max_events=int(p.MAX_EVENTS) if p.MAX_EVENTS.isSet() else 0,
            max_resolution=float(p.MAX_RESOLUTION) if p.MAX_RESOLUTION.isSet() else 0.0,
            width=int(p.WIDTH) if p.WIDTH.isSet() else 640,
            height=int(p.HEIGHT) if p.HEIGHT.isSet() else 480,
            concurrency=concurrency_for(int(p.CONCURRENCY) if p.CONCURRENCY.isSet() else 0),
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
        resolutions = dataset_resolutions(models, group) if params["max_resolution"] > 0 else {}
        all_sites = campaign_sites(models, group) if (params["site_view"] or params["sites"]) else []
        sites = all_sites if params["site_view"] else []
        # A pass over chosen sites: only the events lying in one of them.
        # Which site frames a tile is still the nearest of ALL the campaign's
        # sites (site_for_event), so a picture does not depend on which pass
        # made it.
        wanted = chosen_sites(all_sites, params["sites"]) if params["sites"] else []
        if params["sites"] and not wanted:
            names = ", ".join(sorted(str(s.get("name") or "") for s in all_sites)) or "none"
            self.appendErrorReport(
                205, f"{', '.join(params['sites'])} matches no site; this campaign's sites are: {names}",
                severity=SEVERITY_ERROR)
            return CPluginScript.FAILED
        mismatches: Dict[int, Optional[str]] = {}
        if wanted:
            from ccp4i2.lib.campaign_events import parent_cell
            mismatches = frame_mismatches(events, parent_cell(group), site_reach(all_sites))
        rows = [{"event": e, "project_name": e.project.name, "dtag": e.dtag, "event_idx": e.event_idx,
                 "resolution": resolutions.get(e.project_id),
                 "outside_sites": bool(wanted) and not sites_of_event(
                     {"centroid": e.centroid}, wanted, mismatch=mismatches.get(e.project_id)),
                 "has_picture": e.id in pictured
                 and picture_is_current(e.picture_composition, redo_stale=params["redo_stale"])}
                for e in events]
        self._site_names = sorted(str(s.get("name") or "") for s in wanted)
        self._skipped_sites = sum(1 for r in rows if r["outside_sites"])
        if wanted:
            logger.info("gallery: sites %s chosen; %d events outside them left out",
                        ", ".join(self._site_names), self._skipped_sites)
        todo = plan(rows, only_missing=params["only_missing"], max_events=params["max_events"],
                    max_resolution=params["max_resolution"])
        beyond = [r for r in rows if beyond_resolution(r, params["max_resolution"])]
        self._max_resolution = params["max_resolution"]
        self._skipped_resolution = len(beyond)
        self._datasets_skipped = len({r["event"].project_id for r in beyond})
        if beyond:
            logger.info("gallery: %d events in %d datasets beyond %.2f A left out",
                        len(beyond), self._datasets_skipped, params["max_resolution"])

        receipts: Dict[int, Optional[dict]] = {}
        out = self.container.outputData.PICTURES
        self._pictures: List[Dict] = []
        self._failures: List[str] = []
        token = renderer_token()

        def label_of(ev) -> str:
            dataset = ev.project.name if not ev.dtag or ev.dtag == ev.project.name else f"{ev.project.name} {ev.dtag}"
            return f"{dataset} event {ev.event_idx}"

        def prepare(row) -> Dict:
            """The scene and its camera: database and file reads, on this thread."""
            ev = row["event"]
            receipt = receipts.setdefault(ev.receipt_id, read_receipt(ev.receipt))
            if receipt is None:
                raise RuntimeError("its receipt cannot be read")
            try:
                composed = compose_gallery_scene(
                    models, ev.receipt, receipt, ev.event_idx,
                    dtag=ev.dtag or ev.project.name, project_uuid=str(ev.project.uuid),
                    site=site_for_event(ev.centroid, sites) if sites else None)
            except LookupError as exc:
                raise RuntimeError(str(exc)) from exc
            scene = composed["scene"]
            row["has_pose"] = composed["has_pose"]
            # No project on the request: every ref in a gallery scene names
            # its own project, so the renderer can keep one page warm across
            # the whole pass instead of one per dataset (Materia saw no gain
            # from the warm page because consecutive events were in
            # different projects).
            return {"yaml": pandda_scene.dump(scene), "project": ""}

        def render(payload: Dict) -> bytes:
            """The HTTP call alone: several run at once."""
            return render_scene(url, payload["yaml"], project=payload["project"],
                                width=params["width"], height=params["height"], token=token)

        def finish(row, png: Optional[bytes], error: Optional[BaseException]) -> None:
            """Write, register and record one outcome, on this thread."""
            ev = row["event"]
            label = label_of(ev)
            if error is not None or not png:
                reason = f"{label}: {error or 'no picture came back'}"
                self._failures.append(reason)
                self.appendErrorReport(203, reason, severity=SEVERITY_WARNING)
                return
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
                register_picture(models, me, param, filename, label)
                ev.picture_job = me
                ev.picture_param = param
                ev.picture_composition = GALLERY_COMPOSITION
                ev.save(update_fields=["picture_job", "picture_param", "picture_composition"])
            self._pictures.append({"label": label, "file": filename, "param": param,
                                   "project": ev.project.name, "dtag": ev.dtag, "event_idx": ev.event_idx,
                                   "has_pose": row.get("has_pose", False)})
            logger.info("gallery: %d/%d pictured (%s)", len(self._pictures), len(todo), label)

        logger.info("gallery: %d of %d events to picture, %d render(s) in flight",
                    len(todo), len(events), params["concurrency"])
        run_pipelined(todo, prepare, render, finish, workers=params["concurrency"])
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
        if getattr(self, "_max_resolution", 0):
            root.set("maxResolution", f"{self._max_resolution:.2f}")
            root.set("skippedResolution", str(getattr(self, "_skipped_resolution", 0)))
            root.set("datasetsSkipped", str(getattr(self, "_datasets_skipped", 0)))
        if getattr(self, "_site_names", None):
            root.set("sites", ", ".join(self._site_names))
            root.set("skippedSites", str(getattr(self, "_skipped_sites", 0)))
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
        return output_file_path(models, job, param_name)
