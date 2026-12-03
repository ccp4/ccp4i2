"""The supervisor: read a round's failures in bulk, group the friction, and
propose changes to the material at the right layer.

Two stages, kept apart on purpose:

- ``survey`` is deterministic: it writes ``friction-digest.md`` from the
  graded runs (held-out scenarios left out), grouped by category, with the
  evidence (scenario, model, job, excerpt) and the judgement files involved.
- ``propose`` gives that digest to a model (``claude -p``, the configured
  supervisor model) with read access to the repository and the scratch
  projects, and asks for findings and concrete changes. With ``--apply`` it
  may edit judgement files (``*.agent.yaml``) and facade/validity code in
  the working tree; the diff is then reviewed by a person (or a second
  model, ``review``) before it is kept. This is the draft/review split the
  judgement files were written with (.claude/skills/agent-judgement).
"""
import json
import os
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

from . import report as R
from .config import REPO_ROOT, REPO_SERVER
from .drivers import parse_model

SKILL = REPO_ROOT / ".claude" / "skills" / "agent-judgement"


def _judgement_paths(tasks):
    import sys
    if str(REPO_SERVER) not in sys.path:
        sys.path.insert(0, str(REPO_SERVER))
    from ccp4i2.agent.judgement import judgement_path
    out = {}
    for task in sorted(t for t in tasks if t):
        try:
            p = judgement_path(task)
        except Exception:  # noqa: BLE001
            p = None
        out[task] = str(p.relative_to(REPO_ROOT)) if p and p.is_file() else None
    return out


def survey(round_dir, config, max_excerpts=6):
    round_dir = Path(round_dir)
    grades = [g for g in R.load_grades(round_dir) if not g.get("held_out")]
    held = [g for g in R.load_grades(round_dir) if g.get("held_out")]
    by_cat = defaultdict(list)
    tasks = set()
    for g in grades:
        for j in g.get("jobs") or []:
            tasks.add(j.get("task"))
        for f in g.get("_friction") or []:
            by_cat[f["category"]].append((g, f))
    paths = _judgement_paths(tasks)
    lines = [f"# Friction digest: round `{round_dir.name}`", ""]
    lines.append(f"{len(grades)} graded runs read ({len(held)} held-out runs withheld). "
                 "Grouped by category; counts first, then the evidence.")
    lines.append("")
    lines.append("## Outcomes")
    lines.append("")
    for g in grades:
        final = g.get("final") or {}
        route = " -> ".join(f"{j['task']}[{j.get('outcome') or j.get('status')}]" for j in g.get("jobs") or [])
        rfree_text = f" R-free {final['rfree']:.3f}" if final.get("rfree") is not None else ""
        lines.append(f"- **{g['scenario']}** / {g.get('model')} / {g.get('run')}: **{g.get('outcome')}**"
                     f"{rfree_text}"
                     f" (bound {(g.get('expect') or {}).get('rfree_max')}); stop: {g.get('stop_reason')}; "
                     f"{g.get('tool_calls')} tool calls")
        lines.append(f"  - route: {route or 'no jobs'}")
        checks = g.get("checks") or {}
        bad = [k for k, v in checks.items() if v is False]
        if bad:
            lines.append(f"  - failed checks: {', '.join(bad)}; components: {g.get('components')}; "
                         f"space group {final.get('spacegroup')} vs {(g.get('expect') or {}).get('spacegroup')}")
        if g.get("final_report"):
            lines.append(f"  - agent's report: {g['final_report'][:600].replace(chr(10), ' ')}")
    lines.append("")
    lines.append("## Friction by category")
    lines.append("")
    for cat, items in sorted(by_cat.items(), key=lambda kv: -len(kv[1])):
        layer = items[0][1].get("layer")
        lines.append(f"### {cat} ({len(items)}; layer: {layer})")
        lines.append("")
        seen = 0
        for g, f in items:
            if seen >= max_excerpts:
                lines.append(f"- ... {len(items) - seen} more")
                break
            where = f"{g['scenario']} / {g.get('model')} / {g.get('run')}"
            lines.append(f"- {where}: {f.get('detail')}")
            if f.get("excerpt"):
                lines.append(f"  - `{f['excerpt'][:400]}`")
            seen += 1
        lines.append("")
    lines.append("## Judgement files for the tasks these runs used")
    lines.append("")
    for task, path in paths.items():
        lines.append(f"- {task}: {path or 'NO JUDGEMENT FILE'}")
    lines.append("")
    lines.append("## Where the job files are")
    lines.append("")
    lines.append(f"Scratch projects: `{config.projects}` (each project's `CCP4_JOBS/job_<n>/` holds "
                 "program.xml, params.xml, diagnostic.xml and the logs). Each run directory holds "
                 "transcript.jsonl, grade.json and friction.json.")
    for g in grades:
        lines.append(f"- {g['scenario']} / {g.get('model')} / {g.get('run')}: `{g['_path']}` "
                     f"(project id {g.get('main_project')})")
    text = "\n".join(lines)
    (round_dir / "friction-digest.md").write_text(text)
    return text


BRIEF = """You are the supervisor of an evaluation of AI agents driving CCP4i2, a
crystallographic computing environment, through an MCP facade. Agents of
different strengths (local Ollama models, Claude Haiku, Claude Sonnet) were
given scenarios (solve a structure by MR or experimental phasing) and only the
facade's tools. The aim is to make structure determination succeed for the
WEAKEST agents by improving the material they are given, not by improving the
agents: the per-task judgement files (<task>.agent.yaml beside each task's
def.xml), the facade (server/ccp4i2/agent/mcp_server.py), the server's
validity checks (validity()/runTimeValidity() in the task plugins) and the
numbers wrappers record in program.xml.

Read first:
- docs/agentic-knowledge.md (the design; section 3 is the judgement-file format)
- docs/agent-evaluation.md (the loop you are a step of)
- .claude/skills/agent-judgement/SKILL.md (the judgement the format cannot hold:
  judge on the number a threshold was made for, vocabulary per kind of task,
  never name an interactive task as a next step, placeholders are worse than
  nothing, thresholds from memory are marked as such)
Then the digest below, then the transcripts (transcript.jsonl), grades and the
job files it points to. Read the agent's transcript BEFORE explaining a failure:
the first explanation guessed from a judgement has been wrong before.

Work by failure class, not by scenario. For each class, largest first:
1. Name it and count it (which scenarios, which models).
2. Find the cause in the job files and the transcript: quote the tool call and
   the result, or the judgement clause, or the validity message.
3. Say which layer the fix belongs to: judgement condition, judgement advice,
   facade tool, validity check, wrapper (a number missing from program.xml),
   server instructions (the facade's INSTRUCTIONS text), or the scenario
   itself (a bad prompt or expectation). Prefer a condition over prose: prose
   conditions do not route an agent.
4. Give the change concretely. For judgement files, the exact YAML to change,
   with the basis for any threshold stated (which job, which number). For code,
   a unified diff or a precise description.
5. Give the decision to lock in as a fixture: scenario, job number, the
   expected outcome and first next step (or the validity code).
Also list what the agents did RIGHT that the material should keep making easy,
and any check in the grader that looks wrong (a solved structure graded as not).

Constraints: thresholds you have not verified in a job file are marked
"unverified" in their basis. Never make a task impossible for a weak agent by
adding a check a strong one would not need. Do not invent program behaviour:
if a number is not in program.xml, the finding is that the wrapper should
record it. Held-out scenarios were withheld from this digest on purpose; do
not go looking for them.
"""

APPLY = """
You MAY edit files in this working tree: judgement files (*.agent.yaml), the
facade (server/ccp4i2/agent/*.py), validity checks in task plugins, and the
scenario files (server/ccp4i2/agent/eval/scenarios/*.yaml) when the scenario
itself is at fault. Make the smallest change that fixes the class. After
editing, run from server/:
    .venv/bin/python -m pytest ccp4i2/tests/unit/lib/test_agent_judgement.py ccp4i2/tests/unit/lib/test_agent_eval.py -q
and fix what fails. Do not commit. Leave code changes outside those files as
findings with diffs rather than editing them.
"""

FINDINGS_FORMAT = """
Write your findings as Markdown to stdout, in this shape:

# Supervisor findings: round <id>
## Summary (five lines at most)
## Failure classes (largest first)
### <class> - <count> runs
- Evidence: ...
- Cause: ...
- Layer: ...
- Change: ...
- Lock in: ...
## What worked
## Grader doubts
## Changes made (if --apply; the files edited, one line each)
"""


def propose(round_dir, config, model=None, apply=False, hours=1.0, extra_paths=()):
    round_dir = Path(round_dir)
    digest = round_dir / "friction-digest.md"
    if not digest.is_file():
        survey(round_dir, config)
    spec = model or config.supervisor_model
    kind, name = parse_model(spec)
    if kind != "claude":
        raise RuntimeError("the supervisor runs on the Claude CLI (claude:<model>)")
    claude = shutil.which("claude")
    if not claude:
        raise RuntimeError("claude CLI not on PATH")
    prompt = (BRIEF + (APPLY if apply else "") + FINDINGS_FORMAT
              + f"\n\nRound directory: {round_dir}\nRepository: {REPO_ROOT}\n\n--- friction-digest.md ---\n"
              + digest.read_text())
    tools = "Read,Grep,Glob,Bash(git diff*),Bash(ls*),Bash(head*),Bash(tail*),Bash(wc*),Bash(grep*)"
    if apply:
        tools += ",Edit,Write,Bash(.venv/bin/python -m pytest*),Bash(cd *)"
    cmd = [claude, "-p", prompt, "--model", name, "--allowedTools", tools,
           "--disallowedTools", "WebFetch,WebSearch,Task,Agent",
           "--add-dir", str(round_dir), "--add-dir", str(config.projects),
           *(a for p in extra_paths for a in ("--add-dir", str(p))),
           "--setting-sources", "project", "--no-session-persistence", "--output-format", "text"]
    env = dict(os.environ)
    env.pop("CLAUDECODE", None)
    env.pop("DJANGO_SETTINGS_MODULE", None)
    out_path = round_dir / ("supervisor-findings-applied.md" if apply else "supervisor-findings.md")
    with open(out_path, "w") as out, open(round_dir / "supervisor-stderr.txt", "w") as err:
        try:
            subprocess.run(cmd, cwd=REPO_ROOT, env=env, stdout=out, stderr=err, timeout=hours * 3600, check=False)
        except subprocess.TimeoutExpired:
            out.write("\n\n[supervisor hit its time budget]\n")
    if apply:
        diff = subprocess.run(["git", "diff", "--stat"], cwd=REPO_ROOT, capture_output=True, text=True).stdout
        (round_dir / "supervisor-diff-stat.txt").write_text(diff)
    return out_path


REVIEW = """You are reviewing another model's proposed changes to the material that
lets AI agents drive CCP4i2 (judgement files, facade, validity checks). Read
.claude/skills/agent-judgement/review-brief.md for how a review is done here:
check every result name against the job files, every threshold against the
numbers in program.xml, every "next" step against the task registry (no
interactive tasks), and every claim against its basis. Write findings, not a
rewrite: for each proposed change say KEEP, CHANGE (how) or DROP (why), with
the file and line. Then list anything the proposal missed in the digest.
"""


def review(round_dir, config, model=None, hours=0.5):
    round_dir = Path(round_dir)
    spec = model or config.reviewer_model
    kind, name = parse_model(spec)
    findings = None
    for candidate in ("supervisor-findings-applied.md", "supervisor-findings.md"):
        if (round_dir / candidate).is_file():
            findings = round_dir / candidate
            break
    if findings is None:
        raise RuntimeError("no supervisor findings to review: run propose first")
    diff = subprocess.run(["git", "diff"], cwd=REPO_ROOT, capture_output=True, text=True).stdout
    prompt = (REVIEW + f"\n\nRound directory: {round_dir}\n\n--- findings ---\n" + findings.read_text()
              + "\n\n--- working-tree diff ---\n" + diff[:120000]
              + "\n\n--- friction digest ---\n" + (round_dir / "friction-digest.md").read_text())
    claude = shutil.which("claude")
    cmd = [claude, "-p", prompt, "--model", name, "--allowedTools", "Read,Grep,Glob",
           "--add-dir", str(round_dir), "--add-dir", str(config.projects),
           "--setting-sources", "project", "--no-session-persistence", "--output-format", "text"]
    env = dict(os.environ)
    env.pop("CLAUDECODE", None)
    out_path = round_dir / "review.md"
    with open(out_path, "w") as out, open(round_dir / "review-stderr.txt", "w") as err:
        try:
            subprocess.run(cmd, cwd=REPO_ROOT, env=env, stdout=out, stderr=err, timeout=hours * 3600, check=False)
        except subprocess.TimeoutExpired:
            out.write("\n\n[reviewer hit its time budget]\n")
    return out_path
