"""CCP4i2 as MCP tools: the facade an agent drives the app through.

    CCP4I2_URL=http://127.0.0.1:<port>/api/ccp4i2 CCP4I2_TOKEN=<token> \\
        python -m ccp4i2.agent.mcp_server

The port and token are the ones Help > About shows (the token is needed
only where the server asks for one). Speaks MCP over stdio. It is a client
of the REST API and nothing else — no Django, no CCP4 — so the server's
validation decides everything, here as in the app, and it can run on any
Python with the ``mcp`` package (``pip install ccp4i2[agent]``).

Deliberately absent: deleting anything, changing a job's status, and any
file outside a project. See docs/agentic-knowledge.md.
"""
import json
import re
import mimetypes
import os
import urllib.error
import urllib.parse
import urllib.request
import uuid
import xml.etree.ElementTree as ET
from contextvars import ContextVar
from pathlib import Path

from mcp.server.mcpserver import MCPServer
from mcp.server.mcpserver.exceptions import ToolError

STATUS = {0: "Unknown", 1: "Pending", 2: "Queued", 3: "Running", 4: "Interrupted",
          5: "Failed", 6: "Finished", 7: "Running remotely", 8: "File holder",
          9: "To delete", 10: "Unsatisfactory"}

INSTRUCTIONS = """\
CCP4i2 runs crystallographic tasks as jobs in projects. Work like this:

0. Reflection data from outside: import them first by running the TASK
   import_merged (create_job, upload_file, run_job; for unmerged data the
   task aimless_pipe), which checks them and makes or keeps the free-R set
   every later job needs (inspect_file says which, before you start).
   Models and sequences can be uploaded where used. A sequence file is
   never typed out: upload_file it into a ProvideAsuContents job's
   inputData.SEQIN, which adds one contents row per chain in it (upload
   several files in turn: each adds its rows), then set each row's
   nCopies (inspect_file shows what a sequence file holds). With only a
   protein's name, create a ProvideAsuContents (or ProvideSequence) job, find_sequence
   for the candidates, choose (say which, and why), and fetch_sequence it,
   with the construct's residue range if known. With only a sequence
   and no search model, run mrparse: it finds homologues and predicted
   models and prepares them for MR (mrbump_basic does that and MR in one
   automated run). Do not fetch structures from outside CCP4i2.
   Jobs are named by project and job NUMBER (as project_jobs lists them and
   [n].PARAM references use), in every tool.
1. describe_task(task) before using a task: its judgement says when to use
   it, which inputs need thought, how its result is judged, its traps and
   what comes next. A task with no judgement is one nobody has written up:
   be more careful with it. Prefer a pipeline to running its stages one by
   one (e.g. shelx or crank2, not ShelxCD then the rest): the pipeline holds
   the decisions between stages. Go stage by stage only as a fallback a
   judgement points you to.
2. create_job(project, task). job_parameters(job) then lists every input
   the task takes, set or not, with each list's item_fields: read it before
   setting anything, and use its paths rather than guessing names. A new
   job is filled in from the project's latest results, as in the app:
   job_parameters(job, only_set=True) shows just those, to check they are
   the files you mean. A job does nothing until run_job: a later job can
   use only what earlier jobs have made by running.
3. Set inputs: set_file(job, path, "[n].PARAM[i]") for a file another job
   made or imported (n is a job number; -1 the latest), upload_file for a
   file from disk, set_parameter for anything else. Paths are as
   job_parameters lists them, e.g. inputData.XYZIN. A list (search
   models, sequences, ASU contents) is built an item at a time:
   add_list_item(job, path) adds one and answers with the paths of what
   it holds; set or upload into those. A list inside an item (an
   ensemble's models, inputData.ENSEMBLES[0].pdbItemList) the same way.
4. validate(job) and fix every error before run_job(job). Warnings are
   advice; say why you go on if you do.
5. wait_for_job(job) until it is Finished, Failed or Unsatisfactory. It
   returns after max_seconds (default 45, below most clients' limit on one
   call) with waited_out true and the step running now; call it again.
   Jobs can run for an hour. A job that has ended comes back with its
   verdict (outcome, the rule that fired, the first next steps): read it
   before the next job; judge_job(job) gives the numbers. "Finished" means
   it ran, not that it worked: the judgement decides. Every judgement so far is a
   draft calibrated on a few test projects: read the basis of the rule that
   fired (judge_job's "because" and the judgement's basis text) to see how
   much it rests on. Do not argue a verdict away with the numbers it
   already weighed (a low R-free does not excuse geometry the verdict
   faulted); act on its advice, or report that you stopped short and why.
6. To change a finished job, clone_job it and edit the clone.
7. When a job fails, or its judgement cannot read its numbers, job_errors
   says what it recorded and shows its log. inspect_file(path) says what a
   reflection file on disk is and which task imports it, before you start.
   file_summary("[n].XYZOUT")
   says what a model holds (chains, residues built, UNK, ligands, heavy
   atoms) without downloading it.

Report what you ran, the numbers that decided each step, and anything you
were unsure of. Never delete or overwrite a user's work.
"""

from .request_state import request_state_security  # noqa: E402

server = MCPServer("ccp4i2", instructions=INSTRUCTIONS,
                   request_state_security=request_state_security())

# Served over HTTP by the app itself (agent/http.py), each call goes back to
# the same server's REST API with the caller's own Authorization; over stdio
# the environment says where the server is and what token to use.
_caller = ContextVar("ccp4i2_mcp_caller", default=None)


class ApiError(ToolError):
    """The server refused or failed: its reason, for the agent to read."""


def _base():
    caller = _caller.get()
    if caller is not None:
        return caller["base"].rstrip("/")
    return os.environ.get("CCP4I2_URL", "http://127.0.0.1:3421/api/ccp4i2").rstrip("/")


def _auth_headers():
    """Who the REST call is for. Over HTTP: the caller's own Authorization,
    or none (the API then refuses), never the server's token; and the
    caller's address as X-Forwarded-For, so the API does not see every agent
    as 127.0.0.1. Over stdio: CCP4I2_TOKEN, the command line's own."""
    caller = _caller.get()
    headers = {}
    if caller is not None:
        if caller.get("authorization"):
            headers["Authorization"] = caller["authorization"]
        if caller.get("forwarded_for"):
            headers["X-Forwarded-For"] = caller["forwarded_for"]
    elif os.environ.get("CCP4I2_TOKEN"):
        headers["Authorization"] = f"Bearer {os.environ['CCP4I2_TOKEN']}"
    return headers


def _request(method, path, body=None, query=None, content_type="application/json"):
    url = f"{_base()}/{path.strip('/')}/"
    if query:
        url += "?" + urllib.parse.urlencode(query, doseq=True)
    data = None
    headers = {}
    if body is not None:
        data = json.dumps(body).encode() if content_type == "application/json" else body
        headers["Content-Type"] = content_type
    headers.update(_auth_headers())
    req = urllib.request.Request(url, data=data, method=method, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=300) as response:
            payload = json.loads(response.read() or b"null")
    except urllib.error.HTTPError as err:
        try:
            payload = json.loads(err.read())
        except ValueError:
            raise ApiError(f"{method} {path}: HTTP {err.code}") from None
        raise ApiError(_reason(payload)) from None
    if isinstance(payload, dict) and payload.get("success") is False:
        raise ApiError(_reason(payload))
    if isinstance(payload, dict) and "data" in payload and "success" in payload:
        return payload["data"]
    return payload


def _reason(payload):
    """A refusal as the agent should read it: the error and, when the server
    gave one, its reason. run_job on a finished job came back as the bare
    code "job_not_runnable", and gpt-oss read it as a fault to work around
    (round r1-baseline), not as "job 5 is finished; clone it"."""
    if not isinstance(payload, dict):
        return str(payload)
    error = payload.get("error") or payload.get("detail")
    reason = payload.get("reason")
    if error and reason and str(reason) not in str(error):
        return f"{error}: {reason}"
    return str(error or reason or payload)


def _text(path):
    """A file the server serves as is (a log), as text; "" if there is none."""
    url = f"{_base()}/{path.lstrip('/')}"
    headers = _auth_headers()
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=60) as r:
            return r.read().decode("utf-8", "replace")
    except urllib.error.HTTPError:
        return ""


def _get(path, **query):
    return _request("GET", path, query={k: v for k, v in query.items() if v not in (None, "", False)})


def _post(path, body=None):
    return _request("POST", path, body=body if body is not None else {})


def _jid(project_id, job):
    """The server's id for job number ``job`` (e.g. "3", or a sub-job "3.1")
    of this project: a job outside the project cannot be reached by mistake."""
    number = str(job).strip()
    if number.startswith("-") and number[1:].isdigit():
        # "-1" is the latest job, as in "[-1].PARAM" references: both Haiku
        # and gpt-oss passed job=-1 to a tool (round r1-baseline)
        tree = _get(f"projects/{project_id}/job_tree")["job_tree"]
        tops = sorted(tree, key=lambda e: int(str(e["number"]).split(".")[0]))
        index = int(number)
        if not tops or -index > len(tops):
            raise ApiError(f"No job {number}: the project has {len(tops)} jobs")
        return tops[index]["id"]

    def find(jobs):
        for entry in jobs:
            if str(entry["number"]) == number:
                return entry["id"]
            found = find(entry.get("children") or [])
            if found is not None:
                return found
        return None

    found = find(_get(f"projects/{project_id}/job_tree")["job_tree"])
    if found is None:
        raise ApiError(f"No job {number} in project {project_id}: give the job NUMBER "
                       f"as project_jobs lists it")
    return found


def _job(job_id):
    return _get(f"jobs/{job_id}")


def _errors(xml_text):
    """An error report list as plain dicts (empty if there are none)."""
    if not xml_text:
        return []
    root = ET.fromstring(xml_text)
    out = []
    for report in root.iter("errorReport"):
        entry = {child.tag: (child.text or "").strip() for child in report}
        out.append({k: v for k, v in entry.items() if v})
    return out


# -- projects and tasks ------------------------------------------------------

@server.tool()
def list_projects() -> dict:
    """The projects, with their ids."""
    return {"projects": [{"id": p["id"], "name": p["name"]} for p in _get("projects")]}


@server.tool()
def create_project(name: str) -> dict:
    """Make a new project (its directory is chosen by the server)."""
    project = _request("POST", "projects", body={"name": name})
    return {"id": project["id"], "name": project["name"]}


@server.tool()
def list_tasks(query: str = "") -> dict:
    """The tasks that can be run, optionally only those whose name, title or
    description contains any word of ``query`` ("phaser molecular
    replacement"), those matching most words first. Superseded and
    interactive (in-app window) tasks are left out. ``judged`` says whether
    the task has a judgement (describe_task gives it)."""
    # Word by word: the whole query as one phrase matched nothing for
    # "phaser molrep molecular replacement", and Haiku never saw
    # phaser_pipeline_phil
    # "mr_bump_basic" found nothing (gpt-oss, round r1-baseline): match with
    # the underscores and hyphens taken out as well
    words = [w for w in re.split(r"[\s_-]+", query.lower()) if w]
    scored = []
    for order, (name, task) in enumerate(_get("task_lookup").items()):
        if task.get("supersededBy") or task.get("interactive"):
            continue
        text = " ".join(str(task.get(k) or "") for k in ("TASKTITLE", "DESCRIPTION", "shortTitle"))
        haystack = f"{name} {text}".lower()
        score = sum(1 for word in words if word in haystack)
        if words and not score:
            continue
        scored.append((-score, order, {"task": name, "title": task.get("TASKTITLE"),
                                       "description": task.get("DESCRIPTION"),
                                       "judged": bool(task.get("hasJudgement"))}))
    return {"tasks": [entry for _, _, entry in sorted(scored, key=lambda s: s[:2])]}


@server.tool()
def describe_task(task: str, full: bool = False) -> dict:
    """What to know before running a task: its title and its judgement —
    when to use it and when not, the inputs needing thought, the outcomes it
    can be judged to, its traps and next steps. Read this before create_job.
    A summary by default; full=True gives everything, including where each
    number is read and the basis of every threshold."""
    data = _get(f"agent/tasks/{task}")
    judgement = data.get("judgement")
    if full or not judgement:
        return data

    def short(text, n=400):
        text = " ".join(str(text or "").split())
        return text if len(text) <= n else text[:n].rsplit(" ", 1)[0] + " ..."

    data["judgement"] = {
        "status": judgement.get("status"),
        "purpose": short(judgement.get("purpose"), 600),
        "use_when": [short(u) for u in judgement.get("use_when") or []],
        "not_when": [{"text": short(n.get("text") if isinstance(n, dict) else n),
                      "instead": n.get("instead") if isinstance(n, dict) else None}
                     for n in judgement.get("not_when") or []],
        "inputs": [{"param": i.get("param"), "advice": short(i.get("advice"))}
                   for i in judgement.get("inputs") or []],
        "outcomes": sorted({str(v.get("outcome")) for v in judgement.get("verdict") or []
                            if v.get("outcome")}),
        "traps": [short(t, 300) for t in judgement.get("traps") or []],
        "next": [{"when": n.get("when"), "task": n.get("task"), "advice": short(n.get("advice"), 300)}
                 for n in judgement.get("next") or []],
        "note": "Summary: describe_task(task, full=True) for where each number is read and why.",
    }
    return data


@server.tool()
def project_jobs(project_id: int) -> dict:
    """A project's jobs, newest first: job (its number, what every job tool
    and every [n].PARAM reference takes), task, status, key numbers, and the
    files each made or imported, each with a file_id that set_file and file
    fields accept."""
    tree = _get(f"projects/{project_id}/job_tree")
    out = []
    for job in tree["job_tree"]:
        files = [{"param": f.get("job_param_name"), "name": f.get("name"),
                  "type": f.get("type"), "annotation": f.get("annotation") or None,
                  "file_id": f.get("uuid")}
                 for f in job.get("files") or []]
        out.append({"job": job["number"], "task": job["task_name"],
                    "title": job.get("title"), "status": STATUS.get(job["status"], job["status"]),
                    "kpis": {**(job.get("kpis") or {}).get("float_values", {}),
                             **(job.get("kpis") or {}).get("char_values", {})},
                    "files": files})
    return {"jobs": out}


# -- making and running a job ------------------------------------------------

@server.tool()
def create_job(project_id: int, task: str) -> dict:
    """Create a job of ``task`` in a project. job_parameters(job) lists
    every input it takes; those filled in from the project's latest
    results, as in the app, are what job_parameters(job, only_set=True)
    shows."""
    if server._tool_manager.get_tool(task) is not None:
        raise ApiError(f"{task!r} is a tool, not a task: call {task}(...) directly. "
                       "list_tasks finds tasks.")
    try:
        job = _post(f"projects/{project_id}/create_task", {"task_name": task})["new_job"]
    except ApiError as err:
        if str(err).startswith("No task named"):
            raise ApiError(f"{err} list_tasks(query) finds a task by what it does.") from err
        raise
    out = {"project_id": job["project"], "job": job["number"], "task": job["task_name"]}
    carried = _carry_model_identity(job["id"], job["project"])
    if carried:
        out["also_set"] = carried
    unrun = _never_run(job["project"], job["number"])
    if unrun:
        # A small model filled in seven jobs and ran none, each waiting on
        # files the one before had not made (2026-10-12).
        out["note"] = (f"Job{'s' if len(unrun) > 1 else ''} {', '.join(unrun)} "
                       f"{'are' if len(unrun) > 1 else 'is'} Pending and never run. A job's "
                       "outputs exist only after run_job(job) and wait_for_job: run the "
                       "jobs this one needs first.")
    return out


def _never_run(project_id, but):
    """The numbers of a project's top-level jobs still Pending, ``but`` aside."""
    try:
        tree = _get(f"projects/{project_id}/job_tree").get("job_tree") or []
    except ApiError:
        return []
    return [str(j["number"]) for j in reversed(tree)
            if j.get("status") == 1 and str(j.get("number")) != str(but)]


def _carry_model_identity(job_id, project_id):
    """When a new job's XYZIN was pre-filled from an mrparse model, give its
    SEARCHSEQUENCEIDENTITY the identity mrparse recorded (set_file does the
    same for a file set by hand). The pre-fill left the 0.9 default and an
    agent guessed 0.45 where mrparse had 0.51 (2026-10-11)."""
    try:
        params = _get(f"jobs/{job_id}/parameters", query="SEARCHSEQUENCEIDENTITY").get("parameters") or []
        if not params:
            return None
        xyzin = next((e for e in (_get(f"jobs/{job_id}/parameters", query="XYZIN").get("parameters") or [])
                      if e.get("path", "").endswith(".XYZIN") and e.get("set")), None)
        file_id = (xyzin or {}).get("value", {}).get("fileId") if isinstance((xyzin or {}).get("value"), dict) else None
        if not file_id:
            return None
        resolved = _get(f"projects/{project_id}/resolve_fileuse", fileuse=str(file_id))
        identity = _model_identity(project_id, resolved)
        if identity is None:
            return None
        target = params[0]["path"]
        _post(f"jobs/{job_id}/set_parameter", {"object_path": target, "value": identity})
        return {target: identity}
    except (ApiError, KeyError, TypeError, ValueError):
        return None


def _resolve_path(job_id, path, files=False):
    """A parameter path as the job knows it, from a full path
    ("modelParameters.MIN_SPLITS"), a bare keyword ("MIN_SPLITS") or a dotted
    tail ("sgalternative.select"), any of them followed by a list index
    ("ENSEMBLES[0].pdbItemList[0].structure"): the one path ending in it,
    matched on name boundaries. Several matches refuse and list them; none
    says what is close and, for a file (``files``), what the job's file
    inputs are. Judgements can then name parameters as the program's own
    documentation does, and a guessed name is answered with the real ones:
    a small model guessed inputData.SEARCHMODELS[0].structure for three
    tasks running and never found ENSEMBLES (2026-10-12)."""
    import difflib
    wanted = str(path).strip()
    try:
        entries = (_get(f"jobs/{job_id}/parameters") or {}).get("parameters") or []
    except ApiError:
        entries = []
    paths = [e["path"] for e in entries if e.get("path")]
    if not paths or wanted in paths:
        return wanted  # canonical, or nothing to check against
    head, bracket, rest = wanted.partition("[")
    rest = bracket + rest
    if any(head == p or head.startswith(p + ".") for p in paths):
        return wanted  # a parameter, or a field within one: the server checks the rest
    tail = head.lower()
    hits = [p for p in paths if p.lower() == tail or p.lower().endswith("." + tail)]
    if len(hits) == 1:
        return hits[0] + rest
    if len(hits) > 1:
        raise ApiError(f"{head!r} names {len(hits)} parameters: {', '.join(hits)}. Give one of them.")
    name = tail.rsplit(".", 1)[-1]
    labels = {e["path"]: str(e.get("label") or "") for e in entries if e.get("path")}
    lowered = {p.lower().rsplit(".", 1)[-1]: p for p in paths}
    near = [lowered[n] for n in difflib.get_close_matches(name, lowered, n=4, cutoff=0.6)]
    by_label = [p for p, l in labels.items() if name.replace("_", " ") in l.lower()][:4]
    task = (_job(job_id) or {}).get("task_name")
    message = f"No parameter {head!r} on this {task + ' ' if task else ''}job."
    close = list(dict.fromkeys(near + by_label))
    if close:
        message += f" Close: {', '.join(close)}."
    if files:
        inputs = _file_inputs(entries)
        if inputs:
            message += " Its file inputs: " + "; ".join(inputs) + "."
            if any("[" in i for i in inputs):
                message += (" A list item must exist before a file is put in it:"
                            " add_list_item(job, <the list>) adds one and gives its paths.")
    else:
        message += " job_parameters(job) (without only_set) lists every parameter it has."
    raise ApiError(message)


def _file_inputs(entries):
    """Where a job takes files, outputs aside: each file parameter's path,
    and inside a list the path of each file an item holds, written with [i],
    [j] for the indices, with the label after it."""
    found = []

    def walk(path, fields, depth):
        for key, field in (fields or {}).items():
            here = f"{path}.{key}"
            if field.get("item_fields"):
                index = "ijk"[min(depth, 2)]
                walk(f"{here}[{index}]", field["item_fields"], depth + 1)
            elif str(field.get("class", "")).endswith("DataFile"):
                found.append(f"{here} ({field.get('label') or key})")

    for e in entries:
        path = e.get("path") or ""
        if path.startswith("outputData."):
            continue
        if e.get("item_fields"):
            walk(f"{path}[i]", e["item_fields"], 1)
        elif str(e.get("class", "")).endswith("DataFile"):
            found.append(f"{path} ({e.get('label') or path.rsplit('.', 1)[-1]})")
    return found


@server.tool()
def clone_job(project_id: int, job: str | int) -> dict:
    """Copy a job, with its inputs, as a new pending job to edit and run."""
    job_id = _jid(project_id, job)
    job = _post(f"jobs/{job_id}/clone")
    return {"project_id": job["project"], "job": job["number"], "task": job["task_name"]}


@server.tool()
def job_parameters(project_id: int, job: str | int, section: str = "", only_set: bool = False, query: str = "") -> dict:
    """A job's parameters, one entry each: path, label, value, whether set
    and required, choices, default; for a list, item_fields: what each item
    holds. ``section`` limits to one section (inputData, controlParameters,
    outputData, or a task's own such as modelParameters); ``query`` to
    paths or labels containing it. set_parameter and set_file take the
    path, or a bare keyword when it names one parameter."""
    job_id = _jid(project_id, job)
    data = _get(f"jobs/{job_id}/parameters", section=section or None,
                only_set="1" if only_set else None, query=query or None)
    return {"parameters": data["parameters"]}


def _value_at(job_id, path):
    """A parameter's value now, for a path that may reach into a list item
    (inputData.ENSEMBLES[1].pdbItemList[0].structure)."""
    import re
    if path.endswith(".selection.text"):
        # A model's atom selection is a field of the file entry (parameters.py)
        owner = path[:-len(".selection.text")]
        section, _, rest = owner.partition(".")
        entries = _get(f"jobs/{job_id}/parameters", query=rest.split(".")[-1])["parameters"]
        entry = next((e for e in entries if e.get("path") == owner), None)
        value = ((entry or {}).get("selection") or {}).get("value")
        return value, bool(value)
    if "[" not in path and path.count(".") > 1:
        # A parameter in a nested container (Phaser's keywords) is listed
        # under its whole path, not its first segment: set_parameter
        # answered "now null, set false" for a resolution limit that had
        # taken, and Haiku set it twice more (round r3, hypf job 20)
        leaf = path.rsplit(".", 1)[-1]
        whole = next((e for e in _get(f"jobs/{job_id}/parameters", query=leaf)["parameters"]
                      if e["path"] == path), None)
        if whole is not None:
            return whole.get("value"), whole.get("value") is not None
    section, _, rest = path.partition(".")
    top = re.split(r"[.\[]", rest, maxsplit=1)[0]
    entries = _get(f"jobs/{job_id}/parameters", query=top)["parameters"]
    entry = next((e for e in entries if e["path"] == f"{section}.{top}"), None)
    if entry is None:
        return None, False
    value = entry.get("value")
    for step in re.findall(r"\[(\d+)\]|\.(\w+)", rest[len(top):]):
        index, key = step
        try:
            value = value[int(index)] if index else value.get(key)
        except (IndexError, KeyError, TypeError, AttributeError):
            return None, False
    return value, value is not None


def _resolve_files(value, project_id):
    """Replace each {"file": <reference or file id>} (or a value echoed from
    job_parameters, which carries fileId) with the file as the server takes it."""
    if isinstance(value, list):
        return [_resolve_files(v, project_id) for v in value]
    if not isinstance(value, dict):
        return value
    target = value.get("fileId") or value.get("file_id") or (
        value.get("file") if set(value) <= {"file", "annotation", "fileId", "file_id"} else None)
    if target is not None and set(value) <= {"file", "annotation", "fileId", "file_id"}:
        resolved = _get(f"projects/{project_id}/resolve_fileuse", fileuse=str(target))
        resolved.pop("fullPath", None)  # a path the client is not to hand back
        return resolved
    return {k: _resolve_files(v, project_id) for k, v in value.items()}


@server.tool()
def set_parameter(project_id: int, job: str | int, path: str,
                  value: str | int | float | bool | list | dict | None) -> dict:
    """Set a parameter of a pending job (path as job_parameters gives it).
    A list is set whole, as a JSON array of items shaped as its item_fields
    say; a file anywhere in a value is {"file": "<reference like [3].XYZOUT[0],
    or a file id>"}. For a single file parameter set_file is simpler."""
    job_id = _jid(project_id, job)
    info = _job(job_id)
    project_id = info["project"]
    path = _resolve_path(job_id, path)
    _refuse_derived(info, path)
    if isinstance(value, str) and _REFERENCE.match(value.strip()):
        _refuse_own_files(info, value.strip())
    if path.endswith(".sequence"):
        _refuse_typed_sequence(value)
    for item in (value if isinstance(value, list) else [value]):
        if isinstance(item, dict) and "sequence" in item:
            _refuse_typed_sequence(item.get("sequence"))   # a list set whole
    if isinstance(value, str) and _looks_like_disk_path(value) and _is_file_input(job_id, path):
        # A path typed as the value was stored as the file's name and
        # reported set: truncated ("/Users/nmemn/ccp4i2-agent-evalu..."), it
        # failed only at validation; whole, the file was used from where it
        # lay and never imported (gpt-oss, round r2 rnase_siras, cdk1)
        if not Path(value).expanduser().is_file():
            raise ApiError(f"no file {value}: give the whole absolute path, to upload_file(job, "
                           f"{path!r}, local_path=...).")
        out = upload_file(project_id, job, path, value)
        out["note"] = "A file on disk was given: it has been imported with upload_file, which is the tool for that."
        return out
    if isinstance(value, str) and _REFERENCE.match(value.strip()) and _is_file_input(job_id, path):
        # A reference given as the value of a file input was stored as the
        # file's NAME ("[1].OBSOUT"), reported set, and failed only at
        # validation as a missing file (gpt-oss, 2026-10-12): take it as
        # set_file does
        value = {"file": value.strip()}
    try:
        answer = _post(f"jobs/{job_id}/set_parameter",
                       {"object_path": path, "value": _resolve_files(value, project_id)})
    except ApiError as err:
        if "takes a file" in str(err) and "not the text" in str(err):
            # The server's wording names resolve_fileuse, which is no tool of
            # this facade: a file name or "?" given as the value, 23 times in
            # 12 runs of gpt-oss (round r1-baseline)
            raise ApiError(f"{path} takes a file, not text ({value!r}). A file another job made "
                           f"or imported: set_file(job, {path!r}, \"[n].PARAM\") with n its job "
                           f"number (project_jobs lists each job's files). A file on disk: "
                           f"upload_file(job, {path!r}, local_path=\"<its absolute path>\").") from err
        if "[" in path and "not found" in str(err):
            # gpt-oss set ASU_CONTENT[0].name field by field on an empty
            # list, six times over (2026-10-12).
            whole = path.split("[", 1)[0]
            raise ApiError(f"{err}. That list item does not exist yet: "
                           f"add_list_item(job, {whole!r}) adds one and gives the paths of "
                           "its fields; then set them one by one.") from err
        raise
    now, is_set = _value_at(job_id, path)
    out = {"path": path, "now": now, "set": is_set}
    if isinstance(answer, dict) and answer.get("note"):
        out["note"] = answer["note"]  # what the task did in response
    return out


# A sequence typed as a placeholder ("MALK...", "#beta sequence\n>beta_lac\n
# MQDLYKSLN...") or an accession ("P11802"): gpt-oss typed one over a row its
# uploaded file had already filled, and went on with an invented sequence
# (round r3, betablip_mr_seq, cdk1_ternary_mr, cdk4_cyclind1_mr)
_ACCESSION = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")


def _refuse_typed_sequence(value):
    if not isinstance(value, str) or not value.strip():
        return
    text = value.strip()
    if _ACCESSION.match(text.upper()):
        raise ApiError(f"{text!r} is a UniProt accession, not a sequence: fetch_sequence(job, "
                       f"accession={text!r}) fills a row with its sequence.")
    if "..." in text or "\u2026" in text or re.search(r"[^A-Za-z*\-\s]", text):
        raise ApiError("Not set: this is not a sequence (it holds characters other than residue "
                       "letters, e.g. '...', '>', '#' or digits). Never type or shorten a sequence: "
                       "upload_file(job, 'inputData.SEQIN', local_path=<the sequence file>) adds a "
                       "row read from the file; fetch_sequence(job, accession) adds one from UniProt.")


_REFERENCE = re.compile(r"^(\[-?\d+\]|-?\d+|[A-Za-z_]\w*\[-?\d+\])\.\w+(\[\d+\])?$")

# Parameters a task rebuilds from its other inputs at validation and at run,
# dropping whatever was set there. gpt-oss built a second ensemble (BLIP) on a
# phaser_simple_phil job, was answered "set", and the task searched for its
# XYZIN alone (round r2, betablip_mr job 3).
DERIVED = {
    "phaser_simple_phil": {
        "inputData.ENSEMBLES": "inputData.XYZIN", "inputData.FIXENSEMBLES": "inputData.XYZIN_FIXED",
    },
}


def _refuse_derived(info, path):
    task = (info or {}).get("task_name")
    top = path.split("[", 1)[0]
    if top in DERIVED.get(task, {}):
        raise ApiError(
            f"{top} is not set by hand on {task}: the task builds it from {DERIVED[task][top]} "
            f"and drops anything set here. One search model: XYZIN, NCOPIES and "
            f"SEARCHSEQUENCEIDENTITY (with a structure already placed in this crystal: "
            f"INPUT_FIXED True and XYZIN_FIXED). Several kinds of chain placed together: "
            f"phaser_pipeline_phil, one ENSEMBLES entry per kind.")


def _refuse_own_files(info, reference):
    """A job given its own output as an input: it has none until it has run,
    and then it takes no more inputs. gpt-oss fetched a sequence into a
    ProvideAsuContents job, then tried "[2].SEQIN" on that same job three
    times, was told the job had no files, and gave up (round r2, cdk4)."""
    match = re.match(r"^\[?(\d+)\]?\.", reference)
    if not match or str((info or {}).get("number")) != match.group(1):
        return
    hint = ("The sequences fetched or uploaded into it are already rows of its contents "
            "table (inputData.ASU_CONTENT): check them and their nCopies, then run_job(job); "
            "later jobs take its ASUCONTENTFILE." if info.get("task_name") == "ProvideAsuContents"
            else "Run it; a later job takes its outputs.")
    raise ApiError(f"[{match.group(1)}] is this job itself: a job cannot take its own files. {hint}")


def _looks_like_disk_path(value):
    text = value.strip()
    return text.startswith(("/", "~")) or bool(re.match(r"^[A-Za-z]:[\\/]", text))


def _is_file_input(job_id, path):
    """Whether the parameter at ``path`` (no list index) takes a file."""
    if "[" in path:
        return False
    name = path.rsplit(".", 1)[-1]
    try:
        entries = _get(f"jobs/{job_id}/parameters", query=name).get("parameters") or []
    except ApiError:
        return False
    entry = next((e for e in entries if e.get("path") == path), None)
    return bool(entry) and str(entry.get("class", "")).endswith("DataFile")


@server.tool()
def add_list_item(project_id: int, job: str | int, path: str, values: dict | None = None) -> dict:
    """Add one item to a list parameter of a pending job, as the
    interface's "add" button does, optionally setting some of its fields
    (``values``: {field: value}, a file as {"file": "<reference or file
    id>"}). Answers with the item's path and the paths of its fields,
    files and the lists inside it: set_parameter, set_file or upload_file
    into those, and add_list_item again for a list inside the item. E.g.
    add_list_item(job, "inputData.ENSEMBLES", {"label": "beta"}), then
    add_list_item(job, "inputData.ENSEMBLES[0].pdbItemList"), then
    upload_file to inputData.ENSEMBLES[0].pdbItemList[0].structure."""
    job_id = _jid(project_id, job)
    info = _job(job_id)
    project_id = info["project"]
    path = _resolve_path(job_id, path)
    _refuse_derived(info, path)
    if isinstance(values, dict):
        _refuse_typed_sequence(values.get("sequence"))
    reused = _fill_empty_row(job_id, path, values, project_id)
    if reused is not None:
        return reused
    body = {"object_path": path}
    if values:
        body["values"] = _resolve_files(values, project_id)
    return _post(f"jobs/{job_id}/add_list_item", body)


def _is_empty(value):
    if isinstance(value, dict):
        return all(_is_empty(v) for v in value.values())
    if isinstance(value, list):
        return all(_is_empty(v) for v in value)
    return value in (None, "")


def _fill_empty_row(job_id, path, values, project_id):
    """A list that starts with one empty row (aimless_pipe's UNMERGEDFILES
    shows [null]) gets that row filled, not a second one added beside it.
    Added beside it, the empty row failed validation, and the fix agents
    found was to put the same file in it too: aimless_pipe then merged the
    data with themselves, and VapD came out in P 1 (gpt-oss, four runs of
    round r1-baseline). None when the list is not in that state. So two
    add_list_item calls without values both answer row [0]: fill a row
    before asking for the next."""
    if "[" in path:
        return None
    current, _ = _value_at(job_id, path)
    if not (isinstance(current, list) and len(current) == 1 and _is_empty(current[0])):
        return None
    top = path.rsplit(".", 1)[-1]
    entry = next((e for e in (_get(f"jobs/{job_id}/parameters", query=top) or {}).get("parameters") or []
                  if e.get("path") == path), None)
    fields = (entry or {}).get("item_fields") or {}
    if not fields:
        return None
    item = f"{path}[0]"
    for field, value in (values or {}).items():
        if field not in fields:
            raise ApiError(f"Item not changed: {item} has no field {field!r}. "
                           f"Its fields: {', '.join(fields)}")
        _post(f"jobs/{job_id}/set_parameter",
              {"object_path": f"{item}.{field}", "value": _resolve_files(value, project_id)})
    out = {"item": item, "index": 0, "length": 1, "fields": [], "files": [], "lists": []}
    for name, field in fields.items():
        kind = ("lists" if field.get("item_fields") else
                "files" if str(field.get("class", "")).endswith("DataFile") else "fields")
        out[kind].append(f"{item}.{name}")
    out["note"] = "The list held one empty row: that row is the one filled, not a second added."
    return out


@server.tool()
def set_file(project_id: int, job: str | int, path: str, reference: str) -> dict:
    """Set a file input of a pending job to a file already in the project:
    ``reference`` is a file_id from project_jobs, or "[n].PARAM" /
    "[n].PARAM[i]" (n a job NUMBER, or -1 the latest job, -2 the one before;
    PARAM the producing job's parameter), or "task[-1].PARAM" (the latest
    job of a task)."""
    job_id = _jid(project_id, job)
    job = _job(job_id)
    path = _resolve_path(job_id, path, files=True)
    _refuse_derived(job, path)
    _refuse_own_files(job, reference.strip())
    if "/" in reference or "\\" in reference or Path(reference).expanduser().exists():
        # gpt-oss gave set_file a file on disk, again and again (2026-10-13)
        raise ApiError(f"{reference!r} is a file on this computer, not one in the project: "
                       f"upload_file(job, {path!r}, local_path=...) imports it.")
    resolved = _get(f"projects/{job['project']}/resolve_fileuse", fileuse=reference)
    resolved.pop("fullPath", None)  # a path the client is not to hand back
    out = {"path": path, "file": resolved.get("baseName"), "annotation": resolved.get("annotation")}
    if resolved.get("dbFileId") and _file_id_at(job_id, path) == str(resolved["dbFileId"]).replace("-", ""):
        # Set again, the same file was read again: gpt-oss set one sequence
        # file into ProvideAsuContents five times, each set added a copy, and
        # every Phaser run failed "composition will not fit" (round r3,
        # betablip_mr)
        out["note"] = "Already set to this file: nothing was changed."
        return _with_contents(job, job_id, out)
    answer = _post(f"jobs/{job_id}/set_parameter", {"object_path": path, "value": resolved})
    if isinstance(answer, dict) and answer.get("note"):
        out["note"] = answer["note"]  # what the task did in response (a file filling a table)
    identity = _model_identity(job["project"], resolved) if path.endswith("XYZIN") else None
    if identity is not None:
        # A search model from mrparse brings its identity: the Phaser tasks'
        # SEARCHSEQUENCEIDENTITY otherwise sits at its 0.9 default, and an
        # agent had to align the sequences itself to set it (Eleanor's case).
        section = path.rsplit(".", 1)[0]
        target = f"{section}.SEARCHSEQUENCEIDENTITY"
        if _get(f"jobs/{job_id}/parameters", query="SEARCHSEQUENCEIDENTITY").get("parameters"):
            _post(f"jobs/{job_id}/set_parameter", {"object_path": target, "value": identity})
            out["also_set"] = {target: identity}
    return _with_contents(job, job_id, out)


def _file_id_at(job_id, path):
    """The id of the file a file input holds now, without dashes; None if
    none or unreadable."""
    try:
        now, _ = _value_at(job_id, path)
    except (ApiError, KeyError, TypeError, AttributeError):
        return None
    file_id = now.get("fileId") if isinstance(now, dict) else None
    return str(file_id).replace("-", "") if file_id else None


def _with_contents(info, job_id, out):
    """On a ProvideAsuContents job, the contents table as it now stands,
    after a file set or uploaded changed it: the change was silent. An
    upload into SEQIN replaced a row whose copies gpt-oss had set to 6 with
    one of 1 copy, and GerE went to MR as a monomer (round r3, gere_mr)."""
    if (info or {}).get("task_name") != "ProvideAsuContents":
        return out
    try:
        rows, _ = _value_at(job_id, "inputData.ASU_CONTENT")
    except Exception:  # noqa: BLE001 - a hint, never a failure of the set
        return out
    names = [f"{(r or {}).get('name') or '?'} x{(r or {}).get('nCopies') or '?'}" for r in rows or []]
    if names:
        out["contents_now"] = (f"inputData.ASU_CONTENT: {', '.join(names)}. Check every row's "
                               "nCopies (copies in the asymmetric unit) before run_job.")
    return out


def _model_identity(project_id, resolved):
    """The identity (a fraction) mrparse recorded for a model it produced,
    from its program.xml Models table; None for any other file."""
    rel, name = resolved.get("relPath") or "", resolved.get("baseName") or ""
    if not rel.startswith("CCP4_JOBS/") or not name:
        return None
    try:
        text = _text(f"projects/{project_id}/files_by_path/{rel}/program.xml")
    except (urllib.error.URLError, OSError):
        return None  # the identity is a convenience; the file was set
    if "<Models" not in text:
        return None
    try:
        root = ET.fromstring(text)
    except ET.ParseError:
        return None
    for model in root.iter("Model"):
        if model.get("file") == name and model.get("identity"):
            try:
                return float(model.get("identity"))
            except ValueError:
                return None
    return None


@server.tool()
def upload_file(project_id: int, job: str | int, path: str, local_path: str, column_labels: str = "") -> dict:
    """Import a file from this computer into a pending job's file input
    (an MTZ needs ``column_labels`` when it holds more than one data set,
    e.g. "/*/*/[FP,SIGFP]"). For a file inside a list item, add the item
    first with add_list_item, then upload to the path it answers with, e.g.
    inputData.ENSEMBLES[0].pdbItemList[0].structure.
    Reflection data from outside the project: import them with import_merged
    instead, which checks them and makes the free-R set."""
    job_id = _jid(project_id, job)
    source = Path(local_path).expanduser()
    if not source.is_file():
        raise ApiError(f"no file {source}")
    status = (_job(job_id) or {}).get("status")
    if status not in (None, 0, 1):
        # The upload endpoint does not check: gpt-oss uploaded a sequence into
        # a finished ProvideAsuContents job, was answered as if it had worked,
        # and ran into "job_not_runnable" (round r1-baseline, rnase_mr)
        raise ApiError(f"job {job} is {STATUS.get(status, status)}: only a pending job takes "
                       f"inputs. clone_job(job={job}) makes a pending copy to upload into and run.")
    path = _resolve_path(job_id, path, files=True)
    _refuse_derived(_job(job_id), path)
    boundary = uuid.uuid4().hex
    fields = {"objectPath": path}
    if column_labels:
        fields["column_selector"] = column_labels
    parts = []
    for key, value in fields.items():
        parts.append(f'--{boundary}\r\nContent-Disposition: form-data; name="{key}"\r\n\r\n{value}\r\n'.encode())
    kind = mimetypes.guess_type(source.name)[0] or "application/octet-stream"
    parts.append((f'--{boundary}\r\nContent-Disposition: form-data; name="file"; '
                  f'filename="{source.name}"\r\nContent-Type: {kind}\r\n\r\n').encode()
                 + source.read_bytes() + b"\r\n")
    parts.append(f"--{boundary}--\r\n".encode())
    answer = _request("POST", f"jobs/{job_id}/upload_file_param", body=b"".join(parts),
                      content_type=f"multipart/form-data; boundary={boundary}")
    now, _ = _value_at(job_id, path)
    out = {"path": path, "now": now}
    if isinstance(answer, dict) and answer.get("note"):
        out["note"] = answer["note"]  # what the task did in response (a file filling a table)
    return _with_contents(_job(job_id), job_id, out)


@server.tool()
def validate(project_id: int, job: str | int) -> dict:
    """Check a pending job before running it: the errors (which block the
    run) and warnings (advice). Includes the slower checks run at
    submission."""
    job_id = _jid(project_id, job)
    quick = _errors(_get(f"jobs/{job_id}/validation").get("xml"))
    try:
        slow = _errors(_get(f"jobs/{job_id}/run_time_validation").get("xml"))
    except ApiError as err:
        slow = [{"description": f"run-time validation failed: {err}", "severity": "4"}]
    seen, reports = set(), []
    for report in quick + slow:
        key = json.dumps(report, sort_keys=True)
        if key not in seen:
            seen.add(key)
            reports.append(report)

    def severity(report):
        # The server writes the name ("ERROR", "WARNING"); older reports a number
        text = str(report.get("severity", "0")).strip().upper()
        names = {"ERROR": 4, "WARNING": 2, "INFO": 1, "OK": 0}
        if text in names:
            return names[text]
        try:
            return int(text)
        except ValueError:
            return 4  # a severity nobody recognises is not safe to call advice
    return {"errors": [r for r in reports if severity(r) >= 4],
            "warnings": [r for r in reports if 2 <= severity(r) < 4]}


@server.tool()
def run_job(project_id: int, job: str | int) -> dict:
    """Start a pending job, then wait_for_job. As in the app, a job whose
    validation has errors is not started: the errors come back instead.
    Warnings do not stop it; they come back with the status, to read."""
    job_id = _jid(project_id, job)
    status = (_job(job_id) or {}).get("status")
    if status in (6, 10):
        # The server's "clone it and run the clone" sent gpt-oss, meaning to
        # refine a solved MrBUMP job, to run the same MrBUMP search again
        # (round r2, hypf_mr_distant jobs 6-7)
        raise ApiError(f"job {job} has already been run ({STATUS.get(status, status)}); a job runs "
                       f"once. To go on from it: create_job the next task (its verdict's next steps; "
                       f"judge_job(job={job})) and set its inputs from this job's outputs. "
                       f"clone_job only to run THIS task again with changed inputs.")
    if status in (4, 5):
        raise ApiError(f"job {job} {STATUS.get(status, status)}; a job runs once. job_errors(job={job}) "
                       f"says why; then clone_job(job={job}) and change what was wrong before running "
                       f"the clone.")
    # Queued, Running: the server's own refusal (wait for it, or cancel it) stands
    check = validate(project_id, job)
    errors = check["errors"]
    if errors:
        raise ApiError("Not started: validation has errors. " + "; ".join(
            f"{e.get('objectPath') or e.get('name') or ''}: {e.get('description') or e.get('details') or ''}".strip(": ")
            for e in errors))
    _post(f"jobs/{job_id}/run")
    status = job_status(project_id, job)
    warnings = check["warnings"]
    if warnings:
        # Advice does not stop a run, but it was written for whoever starts one
        status["warnings"] = [
            f"{w.get('objectPath') or w.get('name') or ''}: {w.get('description') or w.get('details') or ''}".strip(": ")
            for w in warnings]
    return status


@server.tool()
def job_status(project_id: int, job: str | int) -> dict:
    """A job's status and key numbers."""
    job_id = _jid(project_id, job)
    job = _job(job_id)
    return {"project_id": job["project"], "job": job["number"], "task": job["task_name"],
            "status": STATUS.get(job["status"], job["status"]),
            "kpis": {**(job.get("float_values") or {}), **(job.get("char_values") or {})}}


@server.tool()
def stop_job(project_id: int, job: str | int) -> dict:
    """Stop a running or queued job, as the app's Stop button does: its
    process tree is killed and it is marked Interrupted. It publishes
    nothing (an interrupted job registers no outputs), but what it wrote is
    still in its directory for job_errors and inspect_file. A finished job
    cannot be stopped: the server refuses, and the refusal comes back. An
    agent (Opus, 2026-10-09) had to kill process ids by hand to stop a
    MrBUMP run that was searching in the wrong space group."""
    job_id = _jid(project_id, job)
    _post(f"jobs/{job_id}/cancel")
    return job_status(project_id, job)


TERMINAL = {"Finished", "Failed", "Unsatisfactory", "Interrupted"}


@server.tool()
def wait_for_job(project_id: int, job: str | int, max_seconds: int = 45) -> dict:
    """Wait until a job ends (Finished, Failed, Unsatisfactory, Interrupted)
    or max_seconds pass, then give its status; call again while it runs.
    Keep max_seconds below your client's own limit on one tool call (many
    stop a call at about 60 s whatever this says; the default is 45). A job
    still running comes back with ``progress``: the step running now and the
    last lines of its log, so a long job (crank2, modelcraft) is not opaque."""
    job_id = _jid(project_id, job)
    import time
    deadline = time.monotonic() + max(0, min(int(max_seconds), 1800))
    while True:
        status = job_status(project_id, job)
        if status["status"] == "Pending":
            # gpt-oss waited 35 minutes, in ever longer calls, on a job it had
            # never started (2026-10-13)
            status["not_started"] = "This job has not been started: run_job(job) starts it."
            return status
        if status["status"] in TERMINAL or time.monotonic() >= deadline:
            status["waited_out"] = status["status"] not in TERMINAL
            if status["waited_out"]:
                try:
                    status["progress"] = _progress(project_id, str(job).strip())
                except ApiError:
                    pass  # progress is extra; the status stands
            else:
                status.update(_on_end(project_id, job, status["status"]))
            return status
        time.sleep(min(10, max(1, deadline - time.monotonic())))


def _on_end(project_id, job, status):
    """What a job that has just ended came to, so the agent sees the verdict
    without having to ask: gpt-oss never judged 23 finished jobs in 11 of 15
    runs (round r1-baseline), among them a data reduction judged
    check_symmetry that it went on to use in P 1, and AU contents judged
    too_sparse that it placed four copies against. Short: the outcome, the
    rule that fired and the first next steps; judge_job gives the rest."""
    if status == "Failed":
        return {"verdict": {"note": "The job failed: job_errors(job) says why."}}
    try:
        verdict = judge_job(project_id, job)
    except ApiError:
        return {}
    if not isinstance(verdict, dict) or not verdict.get("outcome"):
        return {}
    out = {k: verdict[k] for k in ("outcome", "because", "missing") if verdict.get(k)}
    out["next"] = [{k: v for k, v in step.items() if k in ("task", "inputs", "advice")}
                   for step in (verdict.get("next") or [])[:3]]
    out["more"] = "judge_job(job) for the numbers it read and every next step"
    return {"verdict": out}


@server.tool()
def wait_for_any(project_id: int, jobs: list, max_seconds: int = 45) -> dict:
    """Wait until ANY of several jobs ends, or max_seconds pass; gives every
    job's status and names the ones that ended. For two jobs running at
    once (an agent alternated sixty single-job polls between a MrBUMP and
    a SliceNDice run), call this instead of wait_for_job on each."""
    import time
    numbers = [str(j).strip() for j in (jobs or [])]
    deadline = time.monotonic() + max(0, min(int(max_seconds), 1800))
    while True:
        statuses = {n: job_status(project_id, n) for n in numbers}
        pending = [n for n, st in statuses.items() if st["status"] == "Pending"]
        if pending:
            return {"jobs": statuses, "ended": [], "not_started": pending,
                    "note": f"Not started: {', '.join(pending)}. run_job starts a job."}
        ended = [n for n, st in statuses.items() if st["status"] in TERMINAL]
        if ended or time.monotonic() >= deadline or not numbers:
            for n in ended:
                statuses[n].update(_on_end(project_id, n, statuses[n]["status"]))
            out = {"jobs": statuses, "ended": ended, "waited_out": not ended}
            if not ended:
                for n in numbers:
                    try:
                        statuses[n]["progress"] = _progress(project_id, n)
                    except ApiError:
                        pass
            return out
        time.sleep(min(10, max(1, deadline - time.monotonic())))


def _progress(project_id, number, lines=3):
    """The deepest step of a job that is running now, and its log's last lines."""
    tree = _get(f"projects/{project_id}/job_tree")["job_tree"]

    def find(entries, wanted):
        for entry in entries:
            if str(entry["number"]) == wanted:
                return entry
            found = find(entry.get("children") or [], wanted)
            if found:
                return found
        return None

    node = find(tree, number) or {}
    while True:
        running = [c for c in node.get("children") or [] if c.get("status") in (2, 3)]
        if not running:
            break
        node = running[-1]
    step = str(node.get("number", number))
    directory = "/".join(f"job_{n}" for n in step.split("."))
    log = _text(f"projects/{project_id}/files_by_path/CCP4_JOBS/{directory}/log.txt")
    tail = [line for line in log.splitlines() if line.strip()][-lines:]
    out = {"step": step, "task": node.get("task_name"), "log_tail": "\n".join(tail)}
    # The server's view first: when anything under the step's directory
    # last changed (MrBUMP's own log is silent through a 40-minute Phaser
    # run while Phaser's files change), and whether the process lives.
    activity = None
    try:
        activity = _get(f"jobs/{node['id']}/activity") if node.get("id") else None
    except ApiError:
        activity = None
    if activity and activity.get("seconds_since_change") is not None:
        quiet = int(activity["seconds_since_change"])
        out["seconds_since_any_file_changed"] = quiet
        out["newest_file"] = activity.get("newest_file")
        if activity.get("process_alive") is not None:
            out["process_alive"] = activity["process_alive"]
        if activity.get("process_alive") is False:
            out["possibly_stalled"] = ("the job's process is gone but its status is still running: "
                                       "check job_errors; stop_job clears it")
        elif quiet >= STALL_AFTER:
            out["possibly_stalled"] = (f"nothing under the step's directory has changed for {quiet // 60} min; "
                                       "a long Phaser or REFMAC step can be silent, but check job_errors and "
                                       "the step's directory, and stop_job if it is stuck")
    else:
        out.update(_stall(f"{project_id}/{step}", log))
    return out


#: Per running step, (what its log looked like, when it first looked so):
#: the facade is long-lived, so a log that has not changed between calls
#: can be said to have stood still that long.
_LOG_SEEN: dict = {}
STALL_AFTER = 600  # seconds with no change to the log before "possibly stalled"


def _stall(key, log, now=None):
    """How long the step's log has been unchanged across calls, and whether
    that is long enough to suspect a stall. An agent polled a MrBUMP job for
    fifteen minutes of identical lines (Haiku, Eleanor's case) with nothing
    to tell it the difference between slow and stuck."""
    import time
    now = time.monotonic() if now is None else now
    mark = (len(log), hash(log[-2000:]))
    seen = _LOG_SEEN.get(key)
    if seen is None or seen[0] != mark:
        _LOG_SEEN[key] = (mark, now)
        return {"log_unchanged_seconds": 0}
    unchanged = int(now - seen[1])
    out = {"log_unchanged_seconds": unchanged}
    if unchanged >= STALL_AFTER:
        out["possibly_stalled"] = (f"the log has not changed for {unchanged // 60} min; "
                                   "a long Phaser or REFMAC step can be silent, but check job_errors "
                                   "and the step's directory, and stop_job if it is stuck")
    return out


@server.tool()
def job_errors(project_id: int, job: str | int, log_lines: int = 40) -> dict:
    """Why a job failed, or what it warned about: the errors and warnings it
    recorded, the end of its log, and the same for any of its steps
    (sub-jobs) that failed. Read this before trying again differently."""
    job_id = _jid(project_id, job)
    tree = _get(f"projects/{project_id}/job_tree")["job_tree"]

    def node(entries, number):
        for entry in entries:
            if str(entry["number"]) == number:
                return entry
            found = node(entry.get("children") or [], number)
            if found:
                return found
        return None

    def report(jid, number):
        reports = []
        try:
            # A job still running (or never run) has written no diagnostic
            # yet: say what its log says rather than fail (asked of a
            # stalled MrBUMP, 2026-10-12)
            xml = _get(f"jobs/{jid}/diagnostic_xml").get("xml")
        except ApiError:
            xml = None
        for r in _errors(xml):
            keep = {k: r[k] for k in ("code", "description", "details", "severityName", "class")
                    if r.get(k)}
            if keep and keep not in reports:
                reports.append(keep)
        directory = "/".join(f"job_{n}" for n in str(number).split("."))
        log = _text(f"projects/{project_id}/files_by_path/CCP4_JOBS/{directory}/log.txt")
        tail = [line for line in log.splitlines() if line.strip()][-max(0, min(int(log_lines), 200)):]
        return {"job": number, "errors": reports, "log_tail": "\n".join(tail)}

    this = node(tree, str(job).strip()) or {}
    out = report(job_id, str(job).strip())
    out["status"] = STATUS.get(this.get("status"), this.get("status"))
    if this.get("status") in (1, 2, 3, 7):
        out["note"] = ("The job has not ended: it has recorded no errors yet. wait_for_job "
                       "shows its progress and whether it has stalled.")
    failed = [c for c in this.get("children") or [] if c.get("status") in (4, 5, 10)]
    out["failed_steps"] = [dict(report(c["id"], c["number"]), task=c["task_name"]) for c in failed]
    return out


@server.tool()
def judge_job(project_id: int, job: str | int, verbose: bool = False) -> dict:
    """Did a finished job work? Reads the numbers the task's judgement names
    from the job's files, and gives the outcome, the reason, the numbers
    that decided it, and the next steps the judgement suggests. ``missing``
    lists numbers that could not be read; an outcome resting on missing
    numbers is not to be trusted. ``unverified`` is true when the rule that
    fired rests on a threshold its author marked as recalled rather than
    checked. The default answer is short; verbose=True adds every number
    read, what each means, the rule's full basis and the next steps' whole
    advice."""
    job_id = _jid(project_id, job)
    data = _get(f"jobs/{job_id}/judgement")
    return data if verbose else _compact_judgement(data)


_UNVERIFIED = ("not verified", "as recalled", "from memory", "unverified", "not checked")


def _first_sentences(text, n=2):
    parts = [p.strip() for p in str(text or "").replace("\n", " ").split(". ") if p.strip()]
    out = ". ".join(parts[:n])
    return out + ("." if out and not out.endswith(".") else "") if len(parts) > n else out


def _compact_judgement(data):
    """The verdict an agent needs first: outcome, reason, the numbers the
    rule read, and the next steps with their inputs. A servalcat verdict ran
    to thousands of tokens of criteria tables (Haiku, Eleanor's case)."""
    if not isinstance(data, dict):
        return data
    verdict = data.get("verdict") if isinstance(data.get("verdict"), dict) else data
    decided = {}
    for clause in verdict.get("clauses") or []:
        for name, value in (clause.get("values") or {}).items():
            decided[name] = value
    basis = str(verdict.get("basis") or "").lower()
    out = {
        "status": data.get("status"),
        "task": verdict.get("task"),
        "outcome": verdict.get("outcome"),
        "tone": verdict.get("tone"),
        "because": verdict.get("because"),
        "decided_by": decided,
        "results": {k: v for k, v in (verdict.get("results") or {}).items() if v is not None},
        "missing": verdict.get("missing") or [],
        "unverified": any(mark in basis for mark in _UNVERIFIED),
        "basis": _first_sentences(verdict.get("basis")),
        "next": [{k: v for k, v in {
            "task": step.get("task"),
            "inputs": step.get("inputs"),
            "advice": _first_sentences(step.get("advice") or step.get("why")),
        }.items() if v} for step in (data.get("next") or [])],
    }
    for key in ("note", "judgement_version"):
        if data.get(key):
            out[key] = data[key]
    out["more"] = "judge_job(..., verbose=True) for every number read, its meaning, and the full basis and advice"
    return out


@server.tool()
def what_next(project_id: int, job: str | int) -> dict:
    """Next steps after a job: the judgement's (if the task has one) and the
    app's usual follow-on tasks."""
    job_id = _jid(project_id, job)
    verdict = judge_job(project_id, job)
    usual = _get(f"jobs/{job_id}/what_next").get("result", [])
    return {"from_judgement": verdict.get("next") or [],
            "usual_next_tasks": [t.get("taskName") for t in usual]}


@server.tool()
def inspect_file(path: str) -> dict:
    """What a reflection file on disk is, before importing it: its format,
    whether it is merged, whether it has anomalous pairs, cell, space group,
    resolution, and for an MTZ its datasets and their columns (to choose
    HKLIN_OBS_COLUMNS when it holds a native and derivatives). Says which
    task imports it: aimless_pipe for unmerged data, import_merged for
    merged. For a sequence file (.seq, .fasta, .pir ...) its sequences, and
    how to load them without typing them. ``path`` is read where this
    server runs (the desktop: your own disk)."""
    import os
    from ccp4i2.lib.utils.files.reflection_diagnosis import diagnose_reflection_file
    path = os.path.expanduser(path)
    if not os.path.isfile(path):
        raise ApiError(f"{path}: no such file here")
    sequences = _read_sequence_file(path)
    if sequences is not None:
        return {"path": path, "format": "sequence", "sequences": sequences,
                "advice": "Do not type these out: upload_file(job, 'inputData.SEQIN', "
                          f"local_path={path!r}) on a ProvideAsuContents job adds one contents "
                          "row per sequence; then set each row's nCopies. mrparse and "
                          "ProvideSequence take the same file as their SEQIN."}
    diagnosis = diagnose_reflection_file(path)
    if diagnosis.get("format") == "unknown":
        return {"path": path, "format": "unknown",
                "advice": "Not a reflection file this server recognises. Coordinates and "
                          "sequences are uploaded where a task uses them (upload_file)."}
    out = {"path": path, **{k: v for k, v in diagnosis.items() if v not in (None, [], "")}}
    if diagnosis.get("format") == "mtz":
        try:
            import gemmi
            mtz = gemmi.read_mtz_file(path)
            out["datasets"] = [
                {"name": f"{ds.project_name}/{ds.crystal_name}/{ds.dataset_name}",
                 "columns": [c.label for c in mtz.columns if c.dataset_id == ds.id and c.type != "H"]}
                for ds in mtz.datasets if any(c.dataset_id == ds.id and c.type != "H"
                                              for c in mtz.columns)]
        except Exception:  # noqa: BLE001 - the datasets are extra; the diagnosis stands
            pass
    merged = diagnosis.get("merged")
    task = "aimless_pipe" if merged is False else "import_merged"
    advice = [f"Import with {task}" + (" (scales and merges it)." if merged is False else ".")]
    if len(out.get("datasets", [])) > 1:
        advice.append("Several datasets: name the observation and free-R columns you mean "
                      "(HKLIN_OBS_COLUMNS, HKLIN_FREER_COLUMN); left unset, import_merged may "
                      "take a derivative's.")
    if merged is False:
        advice.append("Whether there is an anomalous signal is known after data reduction "
                      "(its judgement reads CC_anom).")
    elif diagnosis.get("anomalous"):
        advice.append("It has anomalous pairs: experimental phasing is possible if the signal "
                      "is real (the data-reduction or import judgement says).")
    out["import_with"] = task
    out["advice"] = " ".join(advice)
    return out


SEQUENCE_SUFFIXES = (".seq", ".fasta", ".fa", ".faa", ".pir", ".ali")


def _read_sequence_file(path):
    """The sequences in a FASTA, PIR or plain sequence file, as [{name,
    length, sequence}]; None for a file that is not one. inspect_file said
    only "unknown" for beta.seq, gamma.pir and rnase.fasta, and a small model
    that could not see them typed sequences instead: a 22-residue RNase, a
    placeholder "YOUR_SEQUENCE", an invented GerE (gpt-oss, round r1-baseline,
    seven of fifteen runs)."""
    if not str(path).lower().endswith(SEQUENCE_SUFFIXES):
        return None
    try:
        text = Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    records, name, lines, skip_title = [], None, [], False
    for line in text.splitlines():
        if line.startswith(">"):
            if lines or name is not None:
                records.append((name, lines))
            header = line[1:].strip()
            # PIR: ">P1;name", and the next line is a title, not sequence
            skip_title = bool(re.match(r"^[A-Z][A-Z0-9];", header))
            name, lines = (header.split(";", 1)[1] if skip_title else header).strip(), []
        elif skip_title:
            skip_title = False
        else:
            lines.append(line)
    if lines or name is not None:
        records.append((name, lines))
    out = []
    for i, (name, lines) in enumerate(records):
        sequence = re.sub(r"[^A-Za-z]", "", "".join(lines)).upper()
        if sequence:
            out.append({"name": name or f"sequence {i + 1}", "length": len(sequence),
                        "sequence": sequence})
    return out or None


SEQUENCE_TASKS = ("ProvideSequence", "ProvideAsuContents")


def _sequence_job(project_id, job):
    job_id = _jid(project_id, job)
    task = _job(job_id)["task_name"]
    if task not in SEQUENCE_TASKS:
        raise ApiError(f"job {job} is {task}; use a ProvideSequence or ProvideAsuContents job")
    return job_id, task


@server.tool()
def find_sequence(project_id: int, job: str | int, text: str, organism: str = "") -> dict:
    """UniProt entries for a protein named as a person would ("Human CDK2",
    "CDK2 from human", "cyclin D", "cyclin dependent kinase 2", an accession
    or entry name), searched from a pending ProvideSequence or
    ProvideAsuContents job. Returns how the text was read (gene or name,
    organism) and the candidates, best first (reviewed, exact name, the
    organism asked for); none is chosen: a family name gives its members.
    ``organism`` overrides one in the text. Only the text and organism go to
    UniProt. Then fetch_sequence with the accession you choose."""
    job_id, task = _sequence_job(project_id, job)
    return _post(f"jobs/{job_id}/object_method", {
        "object_path": task, "method_name": "uniprotCandidates",
        "args": [text, organism or None]})["result"]


@server.tool()
def fetch_sequence(project_id: int, job: str | int, accession: str, residue_range: str = "",
                   n_copies: int = 0) -> dict:
    """Put a UniProt entry's sequence into a pending ProvideSequence job (as
    a FASTA record naming its source) or ProvideAsuContents job (a new
    contents entry, with ``n_copies`` if given), and save it.
    ``residue_range`` ("175-432") cuts it to the crystallised construct: the
    full-length sequence is often not what was crystallised, and it changes
    the copies, the solvent content and model building's sequence docking."""
    job_id, task = _sequence_job(project_id, job)
    args = [accession, residue_range or None]
    if task == "ProvideAsuContents":
        args += [None, n_copies or None]
    out = _post(f"jobs/{job_id}/object_method", {
        "object_path": task, "method_name": "fetchUniProt", "args": args})["result"]
    if not out.get("success"):
        raise ApiError(out.get("error") or "the sequence could not be fetched")
    # What to do next, said: gpt-oss fetched CDK4 into a ProvideAsuContents
    # job, never ran it, and reported that fetch_sequence "makes no file"
    # (round r2, cdk4); another fetched three sequences into ProvideSequence,
    # whose contents went to MrBUMP padded with gaps (cdk1)
    if task == "ProvideAsuContents":
        try:
            rows, _ = _value_at(job_id, "inputData.ASU_CONTENT")
            names = [f"{(r or {}).get('name') or '?'} x{(r or {}).get('nCopies') or '?'}" for r in rows or []]
        except Exception:  # noqa: BLE001 - a hint, never a failure of the fetch
            names = []
        out["then"] = ("Fetched into this job's contents table (inputData.ASU_CONTENT"
                       + (f": now {', '.join(names)}" if names else "") + "). Fetch or upload every "
                       "other component the same way, check each row's nCopies, then run_job(job). "
                       "Later jobs take its ASUCONTENTFILE once it has run.")
    else:
        out["then"] = ("Added to this job's sequence text; run_job(job) makes its sequence files. "
                       "For molecular replacement the AU contents are what later jobs need: "
                       "fetch_sequence into a ProvideAsuContents job, which takes every component "
                       "and its copies.")
    return out


@server.tool()
def file_summary(project_id: int, file: str) -> dict:
    """What a file holds, read by the server: for a model its chains, residue
    ranges and counts, sequence per chain (X where a residue is UNK),
    ligands, waters and elements (so: which residues were left unbuilt, and
    whether heavy atoms or a ligand are in it); for reflection data its
    cell, space group, resolution and columns; for a sequence file its
    sequences. ``file`` is a reference "[n].PARAM" (n a job number, -1 the
    latest; e.g. "[7].XYZOUT") or a file id from job_parameters."""
    resolved = _get(f"projects/{project_id}/resolve_fileuse", fileuse=str(file))
    uuid = resolved.get("dbFileId")
    if not uuid:
        raise ApiError(f"{file}: no file found")
    return {"file": {"name": resolved.get("baseName"), "annotation": resolved.get("annotation"),
                     "job_directory": resolved.get("relPath")},
            "summary": _get(f"files_by_uuid/{uuid}/digest")}


def main():
    server.run("stdio")


if __name__ == "__main__":
    main()
