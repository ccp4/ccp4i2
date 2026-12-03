"""A Claude model driving the facade through ``claude -p``: only the ccp4i2
MCP tools, no files, no shell, no web. The same recipe as the Haiku control
runs of 2026-10-13 (``~/ccp4i2-haiku-runs/run_haiku.sh``)."""
import json
import os
import shutil
import signal
import subprocess
import time
from pathlib import Path

from .. import transcript

AUTONOMY = (
    "You are an autonomous agent operating CCP4i2, a crystallographic computing "
    "environment, through the tools you have been given. You act only through those "
    "tools. Nobody is available to answer questions while you work: make your own "
    "decisions, and keep going until the task is done or you are certain it cannot be "
    "done. Jobs can take many minutes; use wait_for_job or wait_for_any repeatedly while "
    "they run. When you have finished, give a short final report: what you did, the job "
    "numbers, and the key statistics.")

DISALLOWED = ("Bash,Read,Write,Edit,Glob,Grep,WebFetch,WebSearch,Task,Agent,NotebookEdit,"
              "TodoWrite,Artifact,ArtifactComments,ArtifactData,CronCreate,CronDelete,CronList,"
              "DesignSync,EnterWorktree,ExitWorktree,ListAgents,Monitor,PushNotification,"
              "RemoteTrigger,ReportFindings,ScheduleWakeup,SendMessage,Skill,TaskStop,Workflow")


def run(prompt, run_dir, model, config, hours=3.0, extra_args=()):
    run_dir = Path(run_dir)
    work = run_dir / "work"
    work.mkdir(parents=True, exist_ok=True)
    raw = run_dir / "claude-stream.jsonl"
    stderr_path = run_dir / "stderr.txt"
    claude = shutil.which("claude")
    if not claude:
        raise RuntimeError("claude CLI not on PATH")
    cmd = [claude, "-p", prompt, "--model", model,
           "--mcp-config", str(config.mcp_json), "--strict-mcp-config",
           "--allowedTools", "mcp__ccp4i2",
           "--disallowedTools", DISALLOWED,
           "--append-system-prompt", AUTONOMY,
           "--setting-sources", "project", "--no-session-persistence",
           "--output-format", "stream-json", "--verbose", *extra_args]
    env = dict(os.environ)
    env.pop("DJANGO_SETTINGS_MODULE", None)
    env.pop("CLAUDECODE", None)  # a nested session refuses to start otherwise
    t0 = time.time()
    timed_out = False
    with open(raw, "w") as out, open(stderr_path, "w") as err:
        proc = subprocess.Popen(cmd, cwd=work, env=env, stdout=out, stderr=err, start_new_session=True)
        try:
            proc.wait(timeout=hours * 3600)
        except subprocess.TimeoutExpired:
            timed_out = True
            os.killpg(proc.pid, signal.SIGTERM)
            try:
                proc.wait(timeout=30)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
    events, summary = transcript.from_claude_stream(raw, prompt=prompt)
    if timed_out:
        events.append({"t": round(time.time() - t0, 1), "role": "harness", "content": "wall-clock limit"})
        summary["stop_reason"] = "wall-clock limit"
    summary.update({"driver": "claude", "model_spec": f"claude:{model}", "exit_code": proc.returncode,
                    "wall_seconds": round(time.time() - t0, 1), "timed_out": timed_out})
    transcript.write(run_dir / "transcript.jsonl", events)
    (run_dir / "summary.json").write_text(json.dumps(summary, indent=1))
    return summary
