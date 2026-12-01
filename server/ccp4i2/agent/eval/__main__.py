"""python -m ccp4i2.agent.eval: the evaluation loop from the command line.

    list [selector...]            the corpus (method=ep, complexity=monomer, tag=demo, held_out=false, name=rnase*)
    check                         every scenario file well formed, its data present
    config                        where things are
    server start|stop|status      the scratch server
    run SCENARIO... --model M     run (and grade) scenarios with one agent
    round [selector...] --models M,M --repeat N
                                  run every selected scenario with every model, grade, report
    grade ROUND                   re-grade a round's runs (after a grader change)
    report ROUND                  the round's report (also written as report.md)
    survey ROUND                  the friction digest for the supervisor
    supervise ROUND [--apply]     the supervisor's findings (and, with --apply, its edits)
    review ROUND                  a second model reviews the supervisor's work
    snapshot ROUND                lock the round's judged jobs in as fixtures
    fixtures                      re-judge every fixture; list decisions that moved
    accept ROUND                  record the round's totals as the baseline
    loop [selector...] --rounds N the whole cycle N times
    prune ROUND                   delete the scratch projects of a round's runs (disk)
"""
import argparse
import json
import shutil
import sys
import time
from pathlib import Path

from . import fixtures as FX
from . import grade as G
from . import report as R
from . import scenario as S
from . import supervise as SV
from .config import Config
from .drivers import get_driver, model_slug
from .server import ScratchServer


def _round_dir(config, name):
    path = Path(name)
    if path.is_dir():
        return path
    return config.rounds / name


def _new_round_name():
    return time.strftime("%Y%m%d-%H%M")


def _print_json(data):
    print(json.dumps(data, indent=1, default=str))


# -- commands --------------------------------------------------------------------

def cmd_list(args, config):
    chosen = S.select(args.selector)
    print(f"{'name':24} {'method':6} {'res':>5} {'band':6} {'complexity':16} {'homology':16} {'data':8} {'held':4} {'data?':5} title")
    for s in chosen:
        a = s.axes
        print(f"{s.name:24} {s['method']:6} {a.get('resolution'):>5} {a.get('resolution_band'):6} "
              f"{a.get('complexity'):16} {a.get('homology'):16} {a.get('data'):8} "
              f"{'yes' if s.held_out else '':4} {'ok' if s.data_available() else 'MISSING':5} {s['title']}")
    print(f"{len(chosen)} scenarios")


def cmd_check(args, config):
    bad = 0
    for s in S.load_all():
        problems = s.problems()
        if not s.data_available():
            problems.append("data missing: " + ", ".join(str(f) for f in s.data_files() if not f.exists()))
        if problems:
            bad += 1
            print(f"{s.name}:")
            for p in problems:
                print(f"   - {p}")
    print(f"{len(S.load_all()) - bad} ok, {bad} with problems")
    return 1 if bad else 0


def cmd_config(args, config):
    config.ensure_workspace()
    print(config.describe())


def cmd_server(args, config):
    server = ScratchServer(config)
    if args.action == "start":
        print(server.start())
    elif args.action == "stop":
        print(server.stop())
    elif args.action == "migrate":
        print(server.migrate())
    else:
        print(server.status())


def run_one(scenario, model_spec, round_dir, config, hours=None, challenge=False, index=1):
    """Stage, run, grade one scenario with one agent. Returns the grade."""
    server = ScratchServer(config)
    server.ensure_running()
    facade = server.facade()
    run_dir = round_dir / scenario.name / model_slug(model_spec) / f"r{index}"
    run_dir.mkdir(parents=True, exist_ok=True)
    data_dir = scenario.stage(run_dir)
    prompt = scenario.render_prompt(data_dir)
    (run_dir / "prompt.txt").write_text(prompt)
    before = {p["id"] for p in facade.list_projects()["projects"]}
    (run_dir / "projects_before.json").write_text(json.dumps(sorted(before)))
    driver, model_name = get_driver(model_spec)
    hours = hours or min(config.hours, scenario.budget_hours) if config.hours else scenario.budget_hours
    print(f"[{time.strftime('%H:%M')}] run {scenario.name} with {model_spec} (budget {hours:g} h) -> {run_dir}", flush=True)
    kwargs = {"challenge": challenge} if model_spec.startswith("ollama:") else {}
    try:
        summary = driver(prompt, run_dir, model_name, config, hours=hours, **kwargs)
    except Exception as err:  # noqa: BLE001 - the run is recorded as failed, the round goes on
        summary = {"stop_reason": f"driver error: {err}", "model_spec": model_spec}
        (run_dir / "summary.json").write_text(json.dumps(summary, indent=1))
        print(f"   driver error: {err}", flush=True)
    after = {p["id"] for p in facade.list_projects()["projects"]}
    new_projects = sorted(after - before)
    (run_dir / "projects.json").write_text(json.dumps(new_projects))
    # Anything the agent left running would compete with the next run for the CPU
    for pid in new_projects:
        try:
            for job in facade.project_jobs(pid)["jobs"]:
                if job["status"] in ("Running", "Queued"):
                    facade.stop_job(pid, job["job"])
                    print(f"   stopped job {job['job']} ({job['task']}) left running", flush=True)
        except Exception as err:  # noqa: BLE001
            print(f"   could not stop leftovers in project {pid}: {err}", flush=True)
    grade, frictions = G.grade_run(run_dir, scenario, facade, new_projects)
    rf = (grade.get("final") or {}).get("rfree")
    print(f"[{time.strftime('%H:%M')}] {scenario.name} / {model_spec}: {grade['outcome']}"
          f"{f' R-free {rf:.3f}' if rf is not None else ''}; {len(frictions)} friction events; "
          f"stop {summary.get('stop_reason')}; {grade.get('tool_calls')} tool calls", flush=True)
    return grade


def cmd_run(args, config):
    round_dir = _round_dir(config, args.round or _new_round_name())
    round_dir.mkdir(parents=True, exist_ok=True)
    for name in args.scenario:
        scenario = S.get(name)
        for i in range(1, (args.repeat or 1) + 1):
            run_one(scenario, args.model, round_dir, config, hours=args.hours, challenge=args.challenge, index=i)
    print(R.render(round_dir, _accepted(config)))
    print(f"round: {round_dir}")


def cmd_round(args, config):
    round_dir = _round_dir(config, args.round or _new_round_name())
    round_dir.mkdir(parents=True, exist_ok=True)
    chosen = S.select(args.selector)
    if not args.include_missing:
        chosen = [s for s in chosen if s.data_available()]
    models = [m.strip() for m in (args.models or ",".join(config.models)).split(",") if m.strip()]
    repeat = args.repeat or config.repeat
    print(f"round {round_dir.name}: {len(chosen)} scenarios x {len(models)} models x {repeat}")
    for scenario in chosen:
        for model in models:
            for i in range(1, repeat + 1):
                run_one(scenario, model, round_dir, config, hours=args.hours, challenge=args.challenge, index=i)
    print(R.render(round_dir, _accepted(config)))
    print(f"round: {round_dir}")


def cmd_grade(args, config):
    round_dir = _round_dir(config, args.round)
    server = ScratchServer(config)
    server.ensure_running()
    facade = server.facade()
    for run_dir in sorted(round_dir.glob("*/*/r*")):
        if not (run_dir / "transcript.jsonl").is_file():
            continue
        scenario = S.get(run_dir.parents[1].name)
        projects = json.loads((run_dir / "projects.json").read_text()) if (run_dir / "projects.json").is_file() else []
        grade, frictions = G.grade_run(run_dir, scenario, facade, projects)
        print(f"{scenario.name:24} {run_dir.parent.name:22} {run_dir.name}: {grade['outcome']} ({len(frictions)} friction)")
    print(R.render(round_dir, _accepted(config)))


def _accepted(config):
    if config.accepted_path.is_file():
        try:
            return json.loads(config.accepted_path.read_text())
        except ValueError:
            return None
    return None


def cmd_report(args, config):
    print(R.render(_round_dir(config, args.round), _accepted(config)))


def cmd_survey(args, config):
    print(SV.survey(_round_dir(config, args.round), config))


def cmd_supervise(args, config):
    round_dir = _round_dir(config, args.round)
    path = SV.propose(round_dir, config, model=args.model, apply=args.apply, hours=args.hours or 1.0)
    print(path.read_text())
    print(f"\nwritten: {path}")


def cmd_review(args, config):
    path = SV.review(_round_dir(config, args.round), config, model=args.model)
    print(path.read_text())
    print(f"\nwritten: {path}")


def cmd_snapshot(args, config):
    round_dir = _round_dir(config, args.round)
    server = ScratchServer(config)
    server.ensure_running()
    facade = server.facade()
    made = 0
    for grade in R.load_grades(round_dir):
        if grade.get("held_out") and not args.include_held_out:
            continue
        pid = grade.get("main_project")
        if pid is None:
            continue
        project = facade._get(f"projects/{pid}")
        out = FX.snapshot_run(grade["_path"], grade, project["directory"])
        if out:
            made += 1
            print(f"fixture: {out}")
    print(f"{made} fixtures written under {FX.FIXTURES}")


def cmd_fixtures(args, config):
    diffs = FX.check()
    if not diffs:
        print(f"every fixture decision stands ({FX.FIXTURES})")
        return 0
    for d in diffs:
        print(json.dumps(d))
    print(f"{len(diffs)} decisions moved")
    return 1


def cmd_accept(args, config):
    round_dir = _round_dir(config, args.round)
    grades = R.load_grades(round_dir)
    data = {"round": round_dir.name, "accepted_at": time.strftime("%Y-%m-%d %H:%M"), "totals": R.totals(grades)}
    config.accepted_path.write_text(json.dumps(data, indent=1))
    print(f"accepted {round_dir.name}: {data['totals'].get('all')}")


def cmd_loop(args, config):
    """Run, survey, supervise (apply), check fixtures, repeat. Each round is
    kept; the person reads the reports and the diffs, and commits or reverts."""
    for i in range(args.rounds):
        name = f"{_new_round_name()}-loop{i + 1}"
        args.round = name
        cmd_round(args, config)
        round_dir = _round_dir(config, name)
        SV.survey(round_dir, config)
        if not args.no_supervise:
            path = SV.propose(round_dir, config, model=args.model, apply=args.apply, hours=1.0)
            print(f"supervisor: {path}")
            if args.apply:
                diffs = FX.check()
                print(f"fixture decisions moved after the supervisor's edits: {len(diffs)}")
                for d in diffs:
                    print("   " + json.dumps(d))
        print(f"--- round {i + 1}/{args.rounds} done: {round_dir}")


def cmd_prune(args, config):
    round_dir = _round_dir(config, args.round)
    server = ScratchServer(config)
    if not server.alive():
        print("the scratch server must be running to find the projects")
        return 1
    facade = server.facade()
    removed = 0
    for run_dir in sorted(round_dir.glob("*/*/r*")):
        projects_file = run_dir / "projects.json"
        if not projects_file.is_file():
            continue
        for pid in json.loads(projects_file.read_text()):
            try:
                project = facade._get(f"projects/{pid}")
            except Exception:  # noqa: BLE001
                continue
            directory = Path(project.get("directory") or "")
            if directory.is_dir() and str(directory).startswith(str(config.workspace)):
                size = sum(f.lstat().st_size for f in directory.rglob("*") if f.is_file() and not f.is_symlink())
                if args.dry_run:
                    print(f"would remove {directory} ({size / 1e6:.0f} MB)")
                else:
                    shutil.rmtree(directory)
                    removed += size
                    print(f"removed {directory} ({size / 1e6:.0f} MB); the database entry stays")
    if not args.dry_run:
        print(f"freed {removed / 1e9:.2f} GB")


# -- argument parsing --------------------------------------------------------------

def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m ccp4i2.agent.eval",
                                     description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--workspace", help="the evaluation workspace (default ~/ccp4i2-agent-eval)")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("list"); p.add_argument("selector", nargs="*"); p.set_defaults(func=cmd_list)
    p = sub.add_parser("check"); p.set_defaults(func=cmd_check)
    p = sub.add_parser("config"); p.set_defaults(func=cmd_config)
    p = sub.add_parser("server"); p.add_argument("action", choices=["start", "stop", "status", "migrate"]); p.set_defaults(func=cmd_server)

    def run_args(p):
        p.add_argument("--round", help="round name or directory (default: a new timestamped round)")
        p.add_argument("--hours", type=float, help="wall-clock budget per run")
        p.add_argument("--repeat", type=int, help="runs per scenario per model")
        p.add_argument("--challenge", action="store_true", help="Ollama only: ask for evidence on the first DONE")

    p = sub.add_parser("run"); p.add_argument("scenario", nargs="+"); p.add_argument("--model", required=True)
    run_args(p); p.set_defaults(func=cmd_run)
    p = sub.add_parser("round"); p.add_argument("selector", nargs="*"); p.add_argument("--models")
    p.add_argument("--include-missing", action="store_true", help="also scenarios whose data is absent")
    run_args(p); p.set_defaults(func=cmd_round)
    p = sub.add_parser("grade"); p.add_argument("round"); p.set_defaults(func=cmd_grade)
    p = sub.add_parser("report"); p.add_argument("round"); p.set_defaults(func=cmd_report)
    p = sub.add_parser("survey"); p.add_argument("round"); p.set_defaults(func=cmd_survey)
    p = sub.add_parser("supervise"); p.add_argument("round"); p.add_argument("--model")
    p.add_argument("--apply", action="store_true", help="let the supervisor edit judgement files and the facade")
    p.add_argument("--hours", type=float); p.set_defaults(func=cmd_supervise)
    p = sub.add_parser("review"); p.add_argument("round"); p.add_argument("--model"); p.set_defaults(func=cmd_review)
    p = sub.add_parser("snapshot"); p.add_argument("round"); p.add_argument("--include-held-out", action="store_true")
    p.set_defaults(func=cmd_snapshot)
    p = sub.add_parser("fixtures"); p.set_defaults(func=cmd_fixtures)
    p = sub.add_parser("accept"); p.add_argument("round"); p.set_defaults(func=cmd_accept)
    p = sub.add_parser("loop"); p.add_argument("selector", nargs="*"); p.add_argument("--models")
    p.add_argument("--rounds", type=int, default=1); p.add_argument("--model", help="supervisor model")
    p.add_argument("--apply", action="store_true"); p.add_argument("--no-supervise", action="store_true")
    p.add_argument("--include-missing", action="store_true")
    run_args(p); p.set_defaults(func=cmd_loop)
    p = sub.add_parser("prune"); p.add_argument("round"); p.add_argument("--dry-run", action="store_true")
    p.set_defaults(func=cmd_prune)

    args = parser.parse_args(argv)
    config = Config(args.workspace)
    result = args.func(args, config)
    return int(result or 0)


if __name__ == "__main__":
    sys.exit(main())
