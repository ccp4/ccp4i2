"""Did the agent solve the structure? Read from the scratch server, not
from what the agent said.

Outcome, in order of what the run got to:
  solved     a refinement gave R-free at or below the scenario's bound, the
             space group matches (point group, screw axes aside) and every
             expected component is in the final model
  refined    a refinement ran but R-free is above the bound, or a component
             or the space group is wrong
  placed     an MR job judged solved/placed/partial, nothing refined after it
  phased     an experimental-phasing job judged built/phased, nothing refined
  attempted  jobs ran, none got that far
  no_result  no job finished
"""
import json
import re
from pathlib import Path

from . import friction as F
from . import transcript as T

RFREE_KEYS = ("RFREE", "R1FREE", "RFREE_FINAL", "R_FREE", "RFree", "Rfree")
REFINE_TASKS = {"prosmart_refmac", "servalcat_pipe", "refmac", "modelcraft", "buccaneer_build_refine_mr",
                "arp_warp_classic", "lorestr_i2", "pdbredo"}
MR_SOLVED = {"solved", "placed", "partial"}
EP_SOLVED = {"built", "phased"}
SCREW = re.compile(r"\b([2346])[1-5]\b")
SEQUENCE_OK = 0.9    # k-mer fraction below which a built chain still reads as the homologue


# The 65 Sohncke (chiral) space groups, the only ones a protein crystallises
# in, spaced as CCP4 writes them. A compact symbol ("P212121", as some
# programs record it) is looked up here; the compact form is ambiguous in
# general but not within this list.
SOHNCKE = """P 1  P 2  P 21  C 2  P 2 2 2  P 2 2 21  P 21 21 2  P 21 21 21  C 2 2 21  C 2 2 2  F 2 2 2
I 2 2 2  I 21 21 21  P 4  P 41  P 42  P 43  I 4  I 41  P 4 2 2  P 4 21 2  P 41 2 2  P 41 21 2  P 42 2 2
P 42 21 2  P 43 2 2  P 43 21 2  I 4 2 2  I 41 2 2  P 3  P 31  P 32  R 3  P 3 1 2  P 3 2 1  P 31 1 2
P 31 2 1  P 32 1 2  P 32 2 1  R 3 2  P 6  P 61  P 65  P 62  P 64  P 63  P 6 2 2  P 61 2 2  P 65 2 2
P 62 2 2  P 64 2 2  P 63 2 2  P 2 3  F 2 3  I 2 3  P 21 3  I 21 3  P 4 3 2  P 42 3 2  F 4 3 2  F 41 3 2
I 4 3 2  P 43 3 2  P 41 3 2  I 41 3 2"""
SOHNCKE = re.split(r"\s{2,}|\n", SOHNCKE)
SPACED = {sg.replace(" ", ""): sg for sg in (x.strip() for x in SOHNCKE) if sg}
ALIASES = {"P 1 2 1": "P 2", "P 1 21 1": "P 21", "C 1 2 1": "C 2", "H 3": "R 3", "H 3 2": "R 3 2",
           "P 2 21 21": "P 21 21 2", "P 21 2 21": "P 21 21 2", "P 21 2 2": "P 2 2 21", "P 2 21 2": "P 2 2 21",
           "C 1 2 1": "C 2", "I 1 2 1": "C 2"}


# The eleven enantiomorphic pairs: the same point group, opposite hands.
# Refinement does not settle a hand; MR does, so a scenario that names a
# hand expects that hand. A scenario unsure of the hand names the point
# group ("P 6 2 2"), which matches either.
ENANTIOMORPHS = [frozenset(pair.split("/")) for pair in (
    "P41/P43 P4122/P4322 P41212/P43212 P31/P32 P3112/P3212 P3121/P3221 "
    "P61/P65 P62/P64 P6122/P6522 P6222/P6422 P4132/P4332").split()]


def opposite_hands(a, b):
    """True when the two symbols are an enantiomorphic pair."""
    if not a or not b:
        return False
    ca, cb = (re.sub(r"\s+", "", str(x)) for x in (a, b))
    return ca != cb and frozenset((ca, cb)) in ENANTIOMORPHS


def point_group(symbol):
    """'P 21 21 21', 'P212121' and 'P 2 2 2' all give 'P 2 2 2'; 'C 1 2 1'
    and 'C 2' give 'C 2'; 'R 3' and 'H 3' give 'R 3'. Enough to call a
    space-group choice right when only the screw axes differ (which
    refinement, not the agent, settles)."""
    if not symbol:
        return None
    s = re.sub(r"\s+", " ", str(symbol).strip())
    s = ALIASES.get(s, s)
    compact = s.replace(" ", "")
    if compact.startswith("H"):
        compact = "R" + compact[1:]   # the hexagonal setting of R 3 / R 3 2, as programs write it ("H32")
    if compact in SPACED:
        s = SPACED[compact]
    s = SCREW.sub(r"\1", s)
    s = ALIASES.get(s, s)
    return s


def kmers(seq, k=5):
    seq = re.sub(r"[^A-Z]", "", (seq or "").upper())
    return {seq[i:i + k] for i in range(0, max(0, len(seq) - k + 1))}


def chain_matches(expected_seq, chain_seq, k=5):
    """Fraction of the expected sequence's k-mers found in the built chain
    (X for UNK breaks k-mers, as it should: an unassigned chain is not that
    component)."""
    exp = kmers(expected_seq, k)
    if not exp:
        return 0.0
    return len(exp & kmers(chain_seq, k)) / len(exp)


def chain_reads_as(chain_seq, expected_seq, k=5):
    """Fraction of the built chain's k-mers (those without X) that occur in
    the expected sequence: does the chain READ AS the target? Independent of
    how much of the target was crystallised (cyclin B1's construct is 267 of
    433 residues) or built. A homologue with a few substitutions scores
    about 0.85; the target's own sequence 1.0."""
    seq = re.sub(r"[^A-Z]", "", (chain_seq or "").upper())
    mine = {seq[i:i + k] for i in range(0, max(0, len(seq) - k + 1))}
    mine = {m for m in mine if "X" not in m}
    if not mine:
        return 0.0
    return len(mine & kmers(expected_seq, k)) / len(mine)


def _rfree(job):
    for key in RFREE_KEYS:
        for source in (job.get("results") or {}, job.get("kpis") or {}):
            value = source.get(key)
            if value is not None:
                try:
                    v = float(value)
                    if 0 < v < 1:
                        return v
                except (TypeError, ValueError):
                    pass
    return None


def _spacegroup(jobs):
    for job in reversed(jobs):
        for source in (job.get("results") or {}, job.get("kpis") or {}):
            for key in ("SPACEGROUP", "SpaceGroup", "spacegroup", "SPACE_GROUP"):
                if source.get(key):
                    return str(source[key])
    return None


def collect_jobs(facade, project_id):
    """Every job of the project, oldest first, with its verdict when it has one."""
    jobs = facade.project_jobs(project_id)["jobs"]
    out = []
    for j in reversed(jobs):
        entry = {"job": j["job"], "task": j["task"], "status": j["status"], "kpis": j.get("kpis") or {},
                 "files": [{"param": f.get("param"), "name": f.get("name")} for f in j.get("files") or []]}
        if j["status"] in ("Finished", "Unsatisfactory"):
            try:
                verdict = facade.judge_job(project_id, j["job"])
                entry.update({"outcome": verdict.get("outcome"), "because": verdict.get("because"),
                              "results": verdict.get("results") or {}, "missing": verdict.get("missing") or [],
                              "next": [n.get("task") for n in verdict.get("next") or []]})
            except Exception as err:  # noqa: BLE001 - a verdict that cannot be read is itself recorded
                entry.update({"outcome": None, "judge_error": str(err)[:300]})
        out.append(entry)
    return out


def _chains(facade, project_id, job_number, param="XYZOUT"):
    """The built chains of a job's model, from the server's digest of the
    file: [{id, sequence, residues}], or None if it cannot be read. The
    digest's ``sequences`` is a dict chain id -> one-letter sequence
    (lib/utils/files/digest.py); older shapes (a list of chains) are read
    too."""
    try:
        summary = facade.file_summary(project_id, f"[{job_number}].{param}")
    except Exception:  # noqa: BLE001
        return None
    digest = summary.get("summary") if isinstance(summary, dict) else None
    if isinstance(digest, dict) and isinstance(digest.get("digest"), dict) and "sequences" not in digest:
        digest = digest["digest"]
    if not isinstance(digest, dict):
        return None
    sequences = digest.get("sequences")
    out = []
    if isinstance(sequences, dict):
        for chain_id, seq in sequences.items():
            out.append({"id": chain_id, "sequence": str(seq or ""), "residues": len(str(seq or ""))})
    elif isinstance(sequences, list) or isinstance(digest.get("chains"), list):
        for c in (sequences if isinstance(sequences, list) else digest["chains"]):
            if isinstance(c, dict):
                seq = str(c.get("sequence") or "")
                out.append({"id": c.get("id") or c.get("name") or c.get("chain"), "sequence": seq,
                            "residues": c.get("residues") or c.get("n_residues") or len(seq)})
    else:
        return None
    return out


def grade_run(run_dir, scenario, facade, project_ids):
    run_dir = Path(run_dir)
    events = T.read(run_dir / "transcript.jsonl")
    summary = json.loads((run_dir / "summary.json").read_text()) if (run_dir / "summary.json").is_file() else {}
    jobs, main_project = [], None
    for pid in project_ids:
        these = collect_jobs(facade, pid)
        if len(these) > len(jobs):
            jobs, main_project = these, pid
    expect = scenario.expect
    final = {"job": None, "task": None, "rfree": None, "spacegroup": _spacegroup(jobs), "chains": None}
    for job in jobs:
        if job.get("status") == "Finished" and _rfree(job) is not None:
            final.update({"job": job["job"], "task": job["task"], "rfree": _rfree(job)})
    if final["job"] is not None and main_project is not None:
        final["chains"] = _chains(facade, main_project, final["job"])

    # components
    components = []
    components_ok = True
    sequence_ok = True
    for comp in scenario.expected_sequences():
        found, best = 0, None
        reads = None
        if final["chains"] is not None and comp.get("sequence"):
            scores = [chain_matches(comp["sequence"], c.get("sequence")) for c in final["chains"]]
            found = sum(1 for sc in scores if sc >= 0.5)
            best = round(max(scores), 3) if scores else None
            # Presence is coverage of the target; identity is whether the
            # chains that are the component read as the target. A homologue
            # with a few substitutions does not (the smoke round's gpt-oss
            # RNase model kept 3a5e's K41, T72, K74); a complete model of a
            # shorter construct does (cyclin B1, 267 of 433 residues).
            matched = [c for c, sc in zip(final["chains"], scores) if sc >= 0.5]
            if matched:
                reads = round(max(chain_reads_as(c.get("sequence"), comp["sequence"]) for c in matched), 3)
                if reads < SEQUENCE_OK:
                    sequence_ok = False
        elif final["chains"] is not None:
            found = None   # no sequence to match: judged by min_chains below
        components.append({"name": comp["name"], "required": comp["copies"], "found": found,
                           "best_match": best, "reads_as": reads})
        if found is not None and found < comp["copies"]:
            components_ok = False
    if final["chains"] is None:
        sequence_ok = None
    if expect.get("min_chains") and final["chains"] is not None:
        if len(final["chains"]) < int(expect["min_chains"]):
            components_ok = False
    if final["chains"] is None and (components or expect.get("min_chains")):
        components_ok = None   # unknown: the model could not be read

    sg_ok = None
    if expect.get("spacegroup") and final["spacegroup"]:
        sg_ok = (point_group(expect["spacegroup"]) == point_group(final["spacegroup"])
                 and not opposite_hands(expect["spacegroup"], final["spacegroup"]))
    rfree_ok = final["rfree"] is not None and final["rfree"] <= float(expect["rfree_max"])

    outcomes = [j.get("outcome") for j in jobs if j.get("outcome")]
    if final["rfree"] is not None:
        # sequence_ok False: the refined model is still the homologue (the
        # supervisor's grader doubt on the smoke round); refined, not solved
        outcome = ("solved" if rfree_ok and sg_ok is not False and components_ok is not False
                   and sequence_ok is not False else "refined")
    elif any(o in MR_SOLVED for o in outcomes):
        outcome = "placed"
    elif any(o in EP_SOLVED for o in outcomes):
        outcome = "phased"
    elif any(j.get("status") == "Finished" for j in jobs):
        outcome = "attempted"
    else:
        outcome = "no_result"

    grade = {
        "scenario": scenario.name, "model": summary.get("model_spec"), "run": run_dir.name,
        "held_out": scenario.held_out, "leaks_answer": bool(scenario.get("leaks_answer")),
        "projects": list(project_ids), "main_project": main_project,
        "jobs": [{k: v for k, v in j.items() if k != "files"} for j in jobs],
        "final": final,
        "checks": {"finished": summary.get("stop_reason") in ("done", "end_turn", "end", "success"),
                   "rfree_ok": rfree_ok, "spacegroup_ok": sg_ok, "components_ok": components_ok,
                   "sequence_ok": sequence_ok},
        "components": components, "expect": {"rfree_max": expect.get("rfree_max"), "spacegroup": expect.get("spacegroup")},
        "outcome": outcome, "solved": outcome == "solved",
        "stop_reason": summary.get("stop_reason"), "wall_seconds": summary.get("wall_seconds"),
        "cost_usd": summary.get("cost_usd"), "tool_calls": len(T.tool_events(events)),
        "final_report": T.final_report(events)[:3000],
    }
    frictions = F.classify(events, jobs=jobs, data_dir=run_dir / "data", grade=grade, summary=summary)
    grade["friction_counts"] = dict(F.counts(frictions))
    (run_dir / "grade.json").write_text(json.dumps(grade, indent=1, default=str))
    (run_dir / "friction.json").write_text(json.dumps(frictions, indent=1, default=str))
    return grade, frictions
