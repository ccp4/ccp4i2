"""What went wrong, or nearly wrong, in a run: the friction an agent met.

Rules over the transcript and the project's jobs, each giving an event
with a ``category`` (a short slug), the ``layer`` the fix most likely
belongs to, and an excerpt. Categories, not scenarios, are what the
supervisor counts (docs/agent-evaluation.md, section 7): the commonest
category across many runs is the next thing to fix.

Layers: ``facade`` (an MCP tool), ``material`` (a judgement file or the
server's validity checks), ``wrapper`` (a task that does not record what
the judgement needs), ``agent`` (the model's own choice), ``harness`` (the
driver), ``data`` (the scenario).
"""
import re
from collections import Counter

from . import transcript as T

STAGE_TASKS = {"ShelxCD", "ShelxCDE", "ShelxCDEFOM", "ShelxCE", "ShelxD"}
BAD_OUTCOMES = {"failed", "empty", "no_free_set", "none_found", "not_fitted", "poor", "unusable"}
CAUTION_STOP = {"placed", "partial", "ambiguous", "not_improving", "unconverged", "phased",
                "needs_building", "no_better", "failed"}
SUCCESS_WORDS = re.compile(r"\b(solved|refined|complete[d]?|success(?:ful|fully)?|deposit)\b", re.I)
RFREE_CLAIM = re.compile(r"R[\s_-]?free[^0-9\n]{0,24}?(0\.\d{2,4}|\d{2}\.\d%?)", re.I)


def _norm(text, n=90):
    text = re.sub(r"\d+", "#", str(text or ""))
    text = re.sub(r"\s+", " ", text).strip()
    return text[:n]


def _excerpt(event, n=300):
    args = event.get("arguments")
    args_text = ""
    if isinstance(args, dict):
        args_text = ", ".join(f"{k}={str(v)[:60]!r}" for k, v in args.items() if k != "project_id")
    return f"{event.get('name')}({args_text}) -> {str(event.get('content') or '')[:n]}"


def classify(events, jobs=None, data_dir=None, grade=None, summary=None):
    """Friction events for one run. ``jobs`` is the graded job list
    (grade.py), ``grade`` the grade dict if already computed."""
    out = []
    jobs = jobs or []
    summary = summary or {}
    tool_events = T.tool_events(events)

    def add(category, layer, detail, event=None, severity="warn", **extra):
        item = {"category": category, "layer": layer, "severity": severity, "detail": detail}
        if event is not None:
            item["t"] = event.get("t")
            item["tool"] = event.get("name")
            item["excerpt"] = _excerpt(event)
        item.update(extra)
        out.append(item)

    # -- tool-level ---------------------------------------------------------------
    for e in tool_events:
        name, text = e.get("name") or "", str(e.get("content") or "")
        is_error = e.get("is_error") or text.startswith("ERROR")
        payload = T.parse_json(text)
        if is_error:
            low = text.lower()
            if any(k in low for k in ("no such file", "not found", "does not exist", "is not a file")) \
                    and name in ("upload_file", "inspect_file", "set_file"):
                local = (e.get("arguments") or {}).get("local_path") or (e.get("arguments") or {}).get("path") or ""
                if data_dir and local and not str(local).startswith(str(data_dir)):
                    add("invented_path", "agent", f"{name} given a path outside the data folder: {local}", e)
                else:
                    add("missing_file", "agent", f"{name}: file not found", e)
            elif name == "run_job" and "validation has errors" in low:
                add("validation_blocked", "material", "run_job refused: validation errors", e, severity="info")
            elif name in ("set_parameter", "set_file", "add_list_item") and \
                    any(k in low for k in ("no parameter", "unknown parameter", "not a parameter", "no such", "not found")):
                add("wrong_parameter_path", "facade", f"{name}: parameter path not accepted", e)
            elif "no job" in low and "project" in low:
                add("wrong_job_reference", "agent", "a job number that is not in the project", e)
            else:
                add("tool_error", "facade", f"{name}: {_norm(text)}", e, key=_norm(text, 60))
            continue
        if name == "list_tasks" and isinstance(payload, dict) and payload.get("tasks") == []:
            add("empty_search", "facade", f"list_tasks found nothing for {(e.get('arguments') or {}).get('query')!r}", e)
        if name == "describe_task" and isinstance(payload, dict) and payload.get("judgement") in (None, {}, "") \
                and "no judgement" in text.lower():
            add("task_unjudged", "material", f"{(e.get('arguments') or {}).get('task')} has no judgement", e, severity="info")
        if name == "judge_job" and isinstance(payload, dict):
            if payload.get("missing"):
                add("judgement_missing_numbers", "wrapper",
                    f"{payload.get('task')}: could not read {payload.get('missing')}", e)
            if payload.get("unverified"):
                add("unverified_threshold", "material",
                    f"{payload.get('task')}: the rule that fired rests on a recalled threshold", e, severity="info")
            if payload.get("outcome") in (None, "unjudged"):
                add("unjudged_job", "material", f"{payload.get('task')}: no verdict", e, severity="info")
        if name == "validate" and isinstance(payload, dict) and payload.get("errors"):
            add("validation_error", "material",
                "; ".join(_norm(x.get("description") or x.get("details"), 80) for x in payload["errors"][:3]),
                e, severity="info")
        if name == "create_job" and (e.get("arguments") or {}).get("task") in STAGE_TASKS:
            add("stage_by_stage", "agent", f"ran {(e.get('arguments') or {}).get('task')} instead of a pipeline (shelx, crank2)", e)

    # -- waiting ------------------------------------------------------------------
    waits = [e for e in tool_events if e.get("name") in ("wait_for_job", "wait_for_any", "job_status")]
    per_job = Counter(str((e.get("arguments") or {}).get("job")) for e in waits if e.get("name") == "wait_for_job")
    if len(waits) > 60:
        add("long_wait_loop", "harness", f"{len(waits)} status/wait calls in all", severity="info")
    for job, n in per_job.items():
        if n > 30:
            add("long_wait_loop", "harness", f"{n} wait_for_job calls on job {job}", severity="info")
    not_started = [e for e in waits if "not_started" in str(e.get("content") or "")]
    if not_started:
        add("waited_on_unstarted_job", "agent", f"waited {len(not_started)} times on a job never run", not_started[0])

    # -- harness --------------------------------------------------------------------
    nudges = T.nudges(events)
    if nudges:
        add("nudged", "agent", f"stopped {len(nudges)} time(s) before finishing and was nudged on", severity="info")
    malformed = [e for e in events if e.get("role") == "harness" and e.get("malformed")]
    if malformed:
        add("malformed_tool_call", "harness", f"{len(malformed)} unreadable tool call(s) from the model", severity="info")
    if summary.get("elided_results"):
        add("context_pressure", "harness", f"{summary['elided_results']} old tool results elided to fit the context", severity="info")
    if summary.get("timed_out"):
        add("wall_clock_limit", "harness", "the run hit its time budget", severity="fail")
    if summary.get("stop_reason") == "nudges exhausted":
        add("gave_up", "agent", "stopped without DONE after every nudge", severity="fail")

    # -- jobs -----------------------------------------------------------------------
    tasks = Counter(j.get("task") for j in jobs)
    for task, n in tasks.items():
        if n >= 3 and task not in ("import_merged", "ProvideAsuContents", "ProvideSequence"):
            add("repeated_task", "agent", f"{task} created {n} times", severity="info", task=task)
    for j in jobs:
        if j.get("status") == "Failed":
            add("failed_job", "wrapper", f"job {j.get('job')} {j.get('task')} failed", severity="warn",
                job=j.get("job"), task=j.get("task"))
        elif j.get("status") == "Unsatisfactory":
            add("unsatisfactory_job", "material", f"job {j.get('job')} {j.get('task')} unsatisfactory", severity="info",
                job=j.get("job"), task=j.get("task"))
        elif j.get("status") == "Pending":
            add("job_never_run", "agent", f"job {j.get('job')} {j.get('task')} was made but never run", severity="info",
                job=j.get("job"), task=j.get("task"))
        elif j.get("status") in ("Running", "Queued"):
            add("job_left_running", "agent", f"job {j.get('job')} {j.get('task')} still running when the agent stopped",
                severity="warn", job=j.get("job"), task=j.get("task"))

    # -- the report against the facts -----------------------------------------------
    report = T.final_report(events)
    claimed = None
    m = RFREE_CLAIM.search(report or "")
    if m:
        try:
            claimed = float(m.group(1).rstrip("%"))
            if claimed > 1:
                claimed /= 100.0
        except ValueError:
            claimed = None
    if grade:
        actual = (grade.get("final") or {}).get("rfree")
        # Any job's R-free counts: a report may quote crank2's or MrBUMP's
        # own figure correctly (the supervisor's doubt on round r1-baseline)
        known = set()
        for j in jobs:
            for source in (j.get("results") or {}, j.get("kpis") or {}):
                for key, value in source.items():
                    if "FREE" in str(key).upper():
                        try:
                            v = float(value)
                            if 0 < v < 1:
                                known.add(round(v, 3))
                        except (TypeError, ValueError):
                            pass
        if claimed is not None and actual is not None and abs(claimed - actual) > 0.011 \
                and not any(abs(claimed - k) <= 0.011 for k in known):
            add("misreported_number", "agent",
                f"report says R-free {claimed:.3f}; no job gave that (last refinement {actual:.3f})", severity="warn")
        if SUCCESS_WORDS.search(report or "") and actual is None:
            add("claimed_without_refinement", "agent", "the report claims success but no job gave an R-free", severity="warn")
        if (grade.get("checks") or {}).get("sequence_ok") is False and actual is not None:
            worst = min((c.get("reads_as") or 0) for c in grade.get("components") or [{}] if c.get("reads_as") is not None)
            add("homologue_sequence_retained", "material",
                f"the refined model still reads as the search model (best k-mer match {worst:.2f}): "
                "nothing told the agent to rebuild into the target sequence", severity="warn")
        last_outcomes = [j.get("outcome") for j in jobs if j.get("outcome")]
        if last_outcomes and last_outcomes[-1] in CAUTION_STOP and summary.get("stop_reason") in ("done", "end_turn", "end", None) \
                and grade.get("outcome") != "solved":
            add("stopped_on_caution", "agent",
                f"stopped after a job judged {last_outcomes[-1]!r} without acting on its next steps", severity="warn")
    return out


def counts(frictions):
    return Counter(f["category"] for f in frictions)
