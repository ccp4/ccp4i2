"""Scenes for a PanDDA receipt (design note section 11).

A receipt knows what its outputs should look like: the apo model is the model
of record, the Z-map is in z units and reads at z = 3, an event map reads at
the display contour recorded for it (absolute map units, section 7.3), the
pose is a candidate drawn with the dictionary PanDDA built it from, and the
camera belongs on the event centroid. This module says so as scene documents
(the format lives in client/renderer/lib/scene; the grammar is generated,
this authors against it), referencing the receipt's own outputs by job
number and parameter, which survive a project move.
"""
from typing import Callable, Dict, List, Optional

#: Makes a scene file ref: ``ref(name, role, kind)``, where ``role`` is the
#: receipt's output parameter ("XYZIN_APO", "EVENTS[0].EVENT_MAP", ...). The
#: receipt names its outputs by job and parameter; a scene of a run still in
#: progress names the run's own files by path (pandda_campaign.eventScene).
RefMaker = Callable[[str, str, str], Optional[Dict]]

Z_CONTOUR = 3.0            # a Z-map is in z units; contour at z = 3
EVENT_MAP_COLOUR = "#3f51b5"
EVENT_ZOOM = 0.35          # a binding pocket, not the whole crystal
MAP_RADIUS = 12.0


def _ref(name: str, param: str, kind: str, job_number: str, project_id: str) -> Dict:
    return {"name": name, "kind": kind, "job": _job(job_number), "param": param, "projectId": project_id}


def _job(job_number: str):
    """The scene's job reference is the job number; an integer where it is
    one (top-level jobs), the dotted string otherwise."""
    text = str(job_number)
    return int(text) if text.isdigit() else text


def job_param_refs(job_number: str, project_id: str) -> RefMaker:
    """Refs to a receipt's own outputs, by job number and parameter."""
    return lambda name, role, kind: _ref(name, role, kind, job_number, project_id)


def _base(name: str, ref: RefMaker, dtag: str, *, apo: bool, zmap: bool,
          dictionary: bool) -> Dict:
    scene: Dict = {"scene": name, "version": 1, "files": [], "elements": [], "maps": []}
    if apo:
        scene["files"].append(ref("apo", "XYZIN_APO", "coordinates"))
        element = {"file": "apo", "representations": [{"style": "CRs"}, {"style": "CBs"}]}
        # The ligand's dictionary goes on the protein as well as on the pose:
        # a pose merged into the model (or a ligand built in it) is then read
        # with the right chemistry. Per molecule, never global.
        if dictionary:
            element["dictionaries"] = ["dict"]
        scene["elements"].append(element)
    if dictionary:
        scene["files"].append(ref("dict", "DICT", "dictionary"))
    if zmap:
        scene["files"].append(ref("zmap", "ZMAP", "map"))
        scene["maps"].append({"name": "Z-map", "file": "zmap", "isDifference": True,
                              "contourLevel": Z_CONTOUR, "radius": MAP_RADIUS})
    return scene


def _add_event(scene: Dict, event: Dict, ref: RefMaker, *, dictionary: bool,
               visible: bool) -> None:
    idx = event["idx"]
    if event.get("has_map"):
        scene["files"].append(ref(f"event{idx}_map", f"EVENTS[{event['position']}].EVENT_MAP", "map"))
        entry = {"name": f"Event {idx} map", "file": f"event{idx}_map", "radius": MAP_RADIUS,
                 "colour": EVENT_MAP_COLOUR, "visible": visible}
        if event.get("display_contour") is not None:
            entry["contourLevel"] = float(event["display_contour"])
        scene["maps"].append(entry)
    if event.get("has_pose"):
        scene["files"].append(ref(f"event{idx}_pose", f"EVENTS[{event['position']}].POSE", "coordinates"))
        element = {"file": f"event{idx}_pose", "representations": [{"style": "CBs"}]}
        if dictionary:
            element["dictionaries"] = ["dict"]
        scene["elements"].append(element)


def view_origin(point) -> List[float]:
    """Moorhen's ``view.origin`` for a real-space point: the NEGATIVE of the
    coordinates. Moorhen's origin is the translation that brings a point to
    screen centre, not the point; hand it the point itself and the camera
    goes to its reflection through the molecule origin (lib/campaign_scene.py
    records the same trap on CampaignSite.origin)."""
    return [-float(c) for c in point]


def _look_at(scene: Dict, event: Dict) -> None:
    centroid = event.get("centroid")
    if centroid is not None:
        scene["view"] = {"origin": view_origin(centroid), "zoom": EVENT_ZOOM}
    if event.get("has_map"):
        scene["activeMap"] = f"Event {event['idx']} map"


def event_scene(dtag: str, job_number: str, project_id: str, event: Dict, *, apo: bool, zmap: bool,
                dictionary: bool, ref: Optional[RefMaker] = None) -> Dict:
    """One event: the apo model, the Z-map, this event's map at its display
    contour and its pose, centred on the event. ``ref`` makes the file refs;
    by default they name the receipt's outputs by job and parameter."""
    ref = ref or job_param_refs(job_number, project_id)
    ligand = f" ({event['ligand_id']})" if event.get("ligand_id") else ""
    scene = _base(f"{dtag} event {event['idx']}{ligand}", ref, dtag,
                  apo=apo, zmap=zmap, dictionary=dictionary)
    _add_event(scene, event, ref, dictionary=dictionary, visible=True)
    _look_at(scene, event)
    return scene


def focus_event(events: List[Dict]) -> Optional[Dict]:
    """The event the overview opens on: the highest event score, else the
    first. A score is a machine opinion, not a verdict, but as the place to
    look first it is the best one going."""
    if not events:
        return None
    scored = [e for e in events if e.get("score") is not None]
    return max(scored, key=lambda e: e["score"]) if scored else events[0]


def overview_scene(dtag: str, job_number: str, project_id: str, events: List[Dict], *, apo: bool,
                   zmap: bool, dictionary: bool) -> Dict:
    """The whole receipt: every event's map and pose, the focus event's map
    shown and the rest hidden, centred on the focus event."""
    ref = job_param_refs(job_number, project_id)
    scene = _base(f"{dtag}: PanDDA events", ref, dtag,
                  apo=apo, zmap=zmap, dictionary=dictionary)
    focus = focus_event(events)
    for event in events:
        _add_event(scene, event, ref, dictionary=dictionary, visible=(event is focus))
    if focus is not None:
        _look_at(scene, focus)
    return scene


#: The gallery composition. Bump it whenever the look of a tile changes:
#: each picture records the composition it was made with
#: (CampaignEvent.picture_composition), and a pass renders again the
#: pictures made by an older one.
#:   1  ligand-tight frame, ribbon only, map in a 5 A sphere (a116-a118)
#:   2  pocket frame, half-transparent ribbon, contacting residues as
#:      ball-and-stick in pocket grey, map carved around the pose, depth to
#:      the pose, no hydrogens (Materia's first full passes, 2026-12-16)
#:   3  an event in a site that saved its orientation takes the site's
#:      camera, so every tile of a site shares one view (2026-12-17)
GALLERY_COMPOSITION = 3
#: Density for an event with no pose: a sphere this wide on the event centre.
GALLERY_MAP_RADIUS = 8.0
#: Density for an event with a pose: the event map within this of its atoms.
GALLERY_CARVE_RADIUS = 2.0
#: Ball-and-stick for the pose: thin sticks lose to the mesh at tile size.
#: "CBs", not "ligands": the ligands style draws every atom whatever the
#: selection says, so it cannot leave the hydrogens out; CBs honours it.
GALLERY_POSE_STYLE = "CBs"
#: Contacting residues: ball-and-stick at Moorhen's own size, carbons in
#: the pocket grey the site scenes use, so the ligand reads first. Thin
#: sticks were tried and judged worse at tile size (2026-12-16).
GALLERY_CONTACT_COLOUR = "#90a4ae"
#: The ribbon at half opacity: the contacting residues behind it stay
#: visible, and the pocket still reads as a fold.
GALLERY_RIBBON_ALPHA = 0.5
#: The depth window: the pose's extent plus this each way, which takes in
#: the residues that touch it and leaves the rest to fog.
GALLERY_SLAB_PAD = 5.0
#: Every atom but hydrogen, as a CID: hydrogens are most of the clutter at
#: tile size. mmdb's atom selector takes an element list in brackets.
HEAVY_ATOMS = "//*/*/*[C,N,O,S,P,F,CL,BR,I,B,SE,FE,ZN,MG,CA,MN,NI,CU,CO,NA,K]"


def gallery_scene(dtag: str, job_number: str, project_id: str, event: Dict, view: Dict, *,
                  apo: bool, dictionary: bool, contacts: Optional[str] = None,
                  ref: Optional[RefMaker] = None) -> Dict:
    """One event as a gallery tile (composition GALLERY_COMPOSITION).

    The apo model as ribbon with the residues that touch the pose as thin
    grey sticks (``contacts``, a CID the caller found: scene_gallery
    contact_residue_cids); the pose as ball-and-stick without hydrogens; the
    event map carved to within GALLERY_CARVE_RADIUS of the pose's atoms (or
    a sphere on the event centre when there is no pose); the depth window on
    the pose; and a camera the caller computed (lib.utils.scene_camera
    .ligand_view: along the ligand's shortest axis, from the open side,
    framing the pocket). No Z-map: a tile is for comparing poses across
    datasets, and the Z-map is clutter at that size.
    """
    ref = ref or job_param_refs(job_number, project_id)
    ligand = f" ({event['ligand_id']})" if event.get("ligand_id") else ""
    scene = _base(f"{dtag} event {event['idx']}{ligand}: gallery", ref, dtag,
                  apo=apo, zmap=False, dictionary=dictionary)
    if apo:
        reps = [{"style": "CRs", "alpha": GALLERY_RIBBON_ALPHA}]
        if contacts:
            reps.append({"style": "CBs", "selection": contacts, "colour": GALLERY_CONTACT_COLOUR})
        scene["elements"][0]["representations"] = reps
    _add_event(scene, event, ref, dictionary=dictionary, visible=True)
    idx = event["idx"]
    pose_file = f"event{idx}_pose"
    for element in scene["elements"][1:]:
        element["representations"] = [{"style": GALLERY_POSE_STYLE, "selection": HEAVY_ATOMS}]
    for entry in scene["maps"]:
        entry["radius"] = GALLERY_MAP_RADIUS
    active = f"Event {idx} map" if event.get("has_map") else None
    if event.get("has_map") and event.get("has_pose"):
        # The source entry stays, hidden, for the mask to read; the carved
        # map is what the tile shows.
        source = scene["maps"][-1]
        source["visible"] = False
        scene["maskMaps"] = [{"name": f"event{idx}_carved", "map": source["name"],
                              "model": pose_file, "radius": GALLERY_CARVE_RADIUS}]
        carved = {"name": f"Event {idx} density", "from": f"event{idx}_carved",
                  "radius": GALLERY_MAP_RADIUS, "colour": EVENT_MAP_COLOUR, "visible": True}
        if "contourLevel" in source:
            carved["contourLevel"] = source["contourLevel"]
        scene["maps"].append(carved)
        # The active map stays the whole event map: Moorhen refines against
        # the active map, and the carved one is zero beyond the pose, which
        # is no density at all for a neighbouring residue or a moved ligand.
    scene["view"] = dict(view)
    if event.get("has_pose"):
        scene["view"]["slab"] = {"file": pose_file, "pad": GALLERY_SLAB_PAD}
    if active:
        scene["activeMap"] = active
    return scene


def dump(scene: Dict) -> str:
    import yaml
    return yaml.safe_dump(scene, sort_keys=False, allow_unicode=False)
