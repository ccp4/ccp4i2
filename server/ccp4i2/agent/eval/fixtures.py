"""Lock decisions in: snapshot the files a judgement reads from real jobs
and the verdict they gave, so a later change to a judgement that moves a
decision is seen (docs/agent-evaluation.md, section 3).

A fixture is ``tests/unit/lib/agent_fixtures/<scenario>/<run>/jobs/<NN>_<task>/``
holding params.xml, program.xml, diagnostic.xml (those that exist) and
kpis.json, with the run's ``expect.yaml`` recording each job's outcome and
the tasks its next steps offered. ``check`` re-judges every fixture with the
judgement engine, CCP4-free; the unit test does the same.
"""
import json
import shutil
from pathlib import Path

import yaml

from .config import REPO_SERVER

FIXTURES = REPO_SERVER / "ccp4i2" / "tests" / "unit" / "lib" / "agent_fixtures"
FILES = ("params.xml", "input_params.xml", "program.xml", "diagnostic.xml")
MAX_BYTES = 3_000_000


def _judgement():
    import sys
    if str(REPO_SERVER) not in sys.path:
        sys.path.insert(0, str(REPO_SERVER))
    from ccp4i2.agent import judgement
    return judgement


def snapshot_run(run_dir, grade, project_dir, facade=None, dest=FIXTURES, only_judged=True):
    """Copy the judged jobs of one graded run into a fixture. Returns the
    fixture directory, or None if nothing was worth keeping."""
    judgement = _judgement()
    run_dir = Path(run_dir)
    project_dir = Path(project_dir)
    scenario, run_name = grade["scenario"], f"{grade.get('model', 'model').replace(':', '-')}-{run_dir.name}"
    out_dir = Path(dest) / scenario / run_name
    expect = {"scenario": scenario, "model": grade.get("model"), "outcome": grade.get("outcome"),
              "source_run": str(run_dir), "jobs": []}
    kept = 0
    for job in grade.get("jobs") or []:
        if job.get("status") not in ("Finished", "Unsatisfactory", "Failed"):
            continue
        if only_judged and judgement.load(job["task"]) is None:
            continue
        number = str(job["job"]).split(".")[0]
        src = project_dir / "CCP4_JOBS" / f"job_{number}"
        if not src.is_dir():
            continue
        dst = out_dir / "jobs" / f"{int(number):02d}_{job['task']}"
        dst.mkdir(parents=True, exist_ok=True)
        copied = []
        for name in FILES:
            f = src / name
            if f.is_file() and f.stat().st_size <= MAX_BYTES:
                shutil.copy2(f, dst / name)
                copied.append(name)
        (dst / "kpis.json").write_text(json.dumps(job.get("kpis") or {}, indent=1))
        expect["jobs"].append({"job": job["job"], "task": job["task"], "status": job["status"],
                               "outcome": job.get("outcome"), "next": job.get("next") or [], "files": copied})
        kept += 1
    if not kept:
        return None
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "expect.yaml", "w", encoding="utf-8") as stream:
        yaml.safe_dump(expect, stream, sort_keys=False)
    return out_dir


def check(root=FIXTURES):
    """Re-judge every fixture. Returns a list of differences (empty = all
    decisions stand)."""
    judgement = _judgement()
    diffs = []
    for expect_path in sorted(Path(root).glob("*/*/expect.yaml")):
        with open(expect_path, encoding="utf-8") as stream:
            expect = yaml.safe_load(stream) or {}
        for job in expect.get("jobs") or []:
            if job.get("status") not in ("Finished", "Unsatisfactory"):
                continue
            number = str(job["job"]).split(".")[0]
            job_dir = expect_path.parent / "jobs" / f"{int(number):02d}_{job['task']}"
            if not job_dir.is_dir():
                diffs.append({"fixture": str(expect_path.parent), "job": job["job"], "problem": "job directory missing"})
                continue
            kpis = {}
            if (job_dir / "kpis.json").is_file():
                kpis = json.loads((job_dir / "kpis.json").read_text())
            try:
                # judge, not judge_finished: the latter writes a cache into the job dir
                verdict = judgement.judge(job["task"], job_dir, kpis=kpis)
            except Exception as err:  # noqa: BLE001
                diffs.append({"fixture": str(expect_path.parent), "job": job["job"], "task": job["task"],
                              "problem": f"judge raised {err!r}"})
                continue
            got = verdict.get("outcome")
            if got != job.get("outcome"):
                diffs.append({"fixture": str(expect_path.parent), "job": job["job"], "task": job["task"],
                              "expected": job.get("outcome"), "got": got})
            got_next = [n.get("task") for n in (verdict.get("next") or [])]
            if job.get("next") and got_next and got_next[0] != job["next"][0]:
                diffs.append({"fixture": str(expect_path.parent), "job": job["job"], "task": job["task"],
                              "expected_first_next": job["next"][0], "got_first_next": got_next[0]})
    return diffs
