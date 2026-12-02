"""Lock decisions in: snapshot the files a judgement reads from real jobs
and the verdict they gave, so a later change to a judgement that moves a
decision is seen (docs/agent-evaluation.md, section 3).

A fixture is ``tests/unit/lib/agent_fixtures/<scenario>/<run>/jobs/<NN>_<task>/``
holding params.xml, program.xml, diagnostic.xml (those that exist) and
kpis.json, with the run's ``expect.yaml`` recording each job's outcome and
the tasks its next steps offered. ``check`` re-judges every fixture with the
judgement engine, CCP4-free; the unit test does the same.
"""
import gzip
import json
import shutil
import tempfile
from pathlib import Path

import yaml

from .config import REPO_SERVER

FIXTURES = REPO_SERVER / "ccp4i2" / "tests" / "unit" / "lib" / "agent_fixtures"
FILES = ("params.xml", "input_params.xml", "program.xml", "diagnostic.xml", "i2.xml")
MAX_BYTES = 40_000_000    # raw; stored gzipped (an MrBUMP program.xml is 9 MB of logs, 0.5 MB gzipped)
GZIP_OVER = 100_000     # a servalcat program.xml is 800 KB of per-cycle tables; stored gzipped


def _judgement():
    import sys
    if str(REPO_SERVER) not in sys.path:
        sys.path.insert(0, str(REPO_SERVER))
    from ccp4i2.agent import judgement
    return judgement


def judged_files(task, judgement=None):
    """The files a task's judgement reads (its results' ``file:``, e.g.
    i2.xml or a sub-job's job_3/params.xml) plus the standard four. A
    fixture without them judges "unjudged": cdk4 gpt-oss job 11
    (mrbump_basic, round r1-baseline) did."""
    judgement = judgement or _judgement()
    names = list(FILES)
    spec = judgement.load(task) or {}
    for result in (spec.get("results") or {}).values():
        name = str((result or {}).get("file") or "").strip()
        if name and name not in names and ".." not in name and not name.startswith("/"):
            names.append(name)
    return names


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
        for name in judged_files(job["task"], judgement):
            f = src / name
            if f.is_file() and f.stat().st_size <= MAX_BYTES:
                (dst / name).parent.mkdir(parents=True, exist_ok=True)
                if f.stat().st_size > GZIP_OVER:
                    with open(f, "rb") as fin, gzip.open(dst / (name + ".gz"), "wb", compresslevel=9) as fout:
                        shutil.copyfileobj(fin, fout)
                    copied.append(name + ".gz")
                else:
                    shutil.copy2(f, dst / name)
                    copied.append(name)
        (dst / "kpis.json").write_text(json.dumps(job.get("kpis") or {}, indent=1))
        entry = {"job": job["job"], "task": job["task"], "status": job["status"],
                 "outcome": job.get("outcome"), "next": job.get("next") or [], "files": copied}
        too_large = [name for name in judged_files(job["task"], judgement)
                     if (src / name).is_file() and (src / name).stat().st_size > MAX_BYTES]
        if too_large:
            entry["skipped"] = f"too large to keep: {', '.join(too_large)}"
        expect["jobs"].append(entry)
        kept += 1
    if not kept:
        return None
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "expect.yaml", "w", encoding="utf-8") as stream:
        yaml.safe_dump(expect, stream, sort_keys=False)
    return out_dir


def materialise(job_dir, into):
    """The job's files as the judgement engine reads them: gzipped ones
    unpacked into ``into``, the rest linked. Returns the directory to judge."""
    into = Path(into)
    into.mkdir(parents=True, exist_ok=True)
    for f in Path(job_dir).rglob("*"):
        if not f.is_file():
            continue
        rel = f.relative_to(job_dir)
        target = into / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        if f.suffix == ".gz":
            with gzip.open(f, "rb") as fin, open(target.with_name(f.name[:-3]), "wb") as fout:
                shutil.copyfileobj(fin, fout)
        else:
            shutil.copy2(f, target)
    return into


def check(root=FIXTURES):
    """Re-judge every fixture. Returns a list of differences (empty = all
    decisions stand)."""
    judgement = _judgement()
    diffs = []
    scratch = Path(tempfile.mkdtemp(prefix="agent-fixtures-"))
    for expect_path in sorted(Path(root).glob("*/*/expect.yaml")):
        with open(expect_path, encoding="utf-8") as stream:
            expect = yaml.safe_load(stream) or {}
        for job in expect.get("jobs") or []:
            if job.get("status") not in ("Finished", "Unsatisfactory") or job.get("skipped"):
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
                judged = materialise(job_dir, scratch / expect_path.parent.parent.name
                                     / expect_path.parent.name / job_dir.name)
                verdict = judgement.judge(job["task"], judged, kpis=kpis)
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
    shutil.rmtree(scratch, ignore_errors=True)
    return diffs
