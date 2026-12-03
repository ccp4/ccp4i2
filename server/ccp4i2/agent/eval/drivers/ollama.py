"""A local model (Ollama) driving the facade over stdio, headless.

Ported from the trials of 2026-10-12/13 (``~/ccp4i2-qwen-trials/qwen_agent.py``):
the MCP tools are offered to Ollama's native tool calling, results are fed
back, old results are elided to keep the context within budget, a stopped
model is nudged a bounded number of times, and the optional ``challenge``
asks for evidence on the first DONE. Lessons that shaped it: ollmcp dropped
the whole exchange when a turn ended in an error; a 32 GB machine holds ONE
model slot; gpt-oss emits malformed tool JSON now and then."""
import asyncio
import json
import os
import time
import urllib.error
import urllib.request
from pathlib import Path

from .. import transcript
from .claude_cli import AUTONOMY

CHALLENGE = ("(automated, once) You have stopped. If the structure is solved and refined, "
             "restate the final job and its R-free and say DONE again. If something prevents "
             "going on, quote the tool result that says so and say DONE again. Otherwise, "
             "continue with the next step your last judge_job or describe_task gave.")

NUDGE = ("(automated) Nobody is available to answer. If the structure is not yet "
         "solved and refined, continue working with the tools. If you have truly "
         "finished, reply with your final report and the word DONE.")

MAX_RESULT_CHARS = 12000
CONTEXT_CHARS = 60000


def _chat(url, model, messages, tools, num_ctx):
    if model.startswith("gpt-oss"):
        think, options = "medium", {"temperature": 1.0, "top_p": 1.0}
    else:
        think, options = True, {"temperature": 0.6, "top_p": 0.95, "top_k": 20}
    body = {"model": model, "messages": messages, "tools": tools, "stream": False,
            "think": think, "keep_alive": "4h", "options": {"num_ctx": num_ctx, **options}}
    req = urllib.request.Request(f"{url.rstrip('/')}/api/chat", json.dumps(body).encode(),
                                 {"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=3600) as r:
        return json.load(r)


def _trim(messages):
    size = lambda: sum(len(m.get("content") or "") + len(json.dumps(m.get("tool_calls", "")))
                       for m in messages)
    elided = 0
    for m in messages[2:]:
        if size() <= CONTEXT_CHARS:
            break
        if m["role"] == "tool" and not m["content"].startswith("[elided"):
            m["content"] = "[elided: earlier tool output removed to save context; call the tool again if needed]"
            elided += 1
    return elided


async def _run(prompt, run_dir, model, config, hours, challenge, max_turns, max_nudges):
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    run_dir = Path(run_dir)
    events = []
    t0 = time.time()

    def record(**kw):
        kw["t"] = round(time.time() - t0, 1)
        events.append(kw)
        with open(run_dir / "transcript.jsonl", "a", encoding="utf-8") as log:
            log.write(json.dumps(kw, ensure_ascii=False) + "\n")

    (run_dir / "transcript.jsonl").write_text("")
    env = dict(os.environ)
    env.pop("DJANGO_SETTINGS_MODULE", None)
    params = StdioServerParameters(command=str(config.i2mcp_script), env=env, cwd=str(run_dir))
    stop_reason = "end"
    turns = 0
    elided_total = 0
    async with stdio_client(params) as (r, w), ClientSession(r, w) as session:
        init = await session.initialize()
        system = ("Instructions from the ccp4i2 MCP server (the tools you have):\n\n"
                  + (init.instructions or "").strip() + "\n\n" + AUTONOMY)
        tools = [{"type": "function", "function": {
                    "name": t.name, "description": t.description or "", "parameters": t.input_schema}}
                 for t in (await session.list_tools()).tools]
        messages = [{"role": "system", "content": system}, {"role": "user", "content": prompt}]
        record(role="harness", content="ollama session started", model=model, challenge=challenge)
        record(role="user", content=prompt)
        nudges = failures = 0
        challenged = False
        for turn in range(max_turns):
            turns = turn + 1
            if time.time() - t0 > hours * 3600:
                stop_reason = "wall-clock limit"
                record(role="harness", content=stop_reason)
                break
            elided_total += _trim(messages)
            try:
                resp = await asyncio.to_thread(_chat, config.ollama_url, model, messages, tools,
                                               config.ollama_num_ctx)
            except Exception as err:   # noqa: BLE001 - every failure is recorded, then retried
                detail = err.read().decode(errors="replace")[:400] if hasattr(err, "read") else ""
                record(role="harness", content=f"ollama error: {err} {detail}", malformed=True)
                failures += 1
                if failures >= 3:
                    messages.append({"role": "user", "content":
                        "(automated) Your last reply could not be read: a tool call's arguments must be "
                        "valid JSON (no expressions such as \"A\"*20). Try again."})
                    failures = 0
                await asyncio.sleep(5)
                continue
            failures = 0
            msg = resp["message"]
            calls = msg.get("tool_calls") or []
            record(role="assistant", content=msg.get("content", ""), thinking=msg.get("thinking", ""),
                   tool_calls=[{"name": c["function"]["name"], "arguments": c["function"].get("arguments")}
                               for c in calls],
                   tokens={"in": resp.get("prompt_eval_count"), "out": resp.get("eval_count")})
            messages.append({"role": "assistant", "content": msg.get("content", ""),
                             **({"tool_calls": calls} if calls else {})})
            if not calls:
                done = "DONE" in (msg.get("content") or "")
                if done and challenge and not challenged:
                    challenged = True
                    messages.append({"role": "user", "content": CHALLENGE})
                    record(role="user", content=CHALLENGE, nudge=True, challenge=True)
                    continue
                if done:
                    stop_reason = "done"
                    break
                if nudges >= max_nudges:
                    stop_reason = "nudges exhausted"
                    record(role="harness", content=stop_reason)
                    break
                nudges += 1
                messages.append({"role": "user", "content": NUDGE})
                record(role="user", content=NUDGE, nudge=True)
                continue
            for call in calls:
                name = call["function"]["name"]
                arguments = call["function"].get("arguments") or {}
                if isinstance(arguments, str):
                    try:
                        arguments = json.loads(arguments)
                    except ValueError:
                        record(role="harness", content=f"malformed arguments for {name}", malformed=True)
                        arguments = {}
                try:
                    res = await session.call_tool(name, arguments)
                    text = "\n".join(getattr(c, "text", str(c)) for c in res.content)
                    is_error = bool(res.is_error)
                except Exception as err:   # noqa: BLE001
                    text, is_error = f"ERROR: {err}", True
                record(role="tool", name=name, arguments=arguments, content=text, is_error=is_error)
                if len(text) > MAX_RESULT_CHARS:
                    text = text[:MAX_RESULT_CHARS] + f"\n[... truncated, {len(text)} chars in all]"
                messages.append({"role": "tool", "tool_name": name,
                                 "content": ("ERROR: " + text) if is_error and not text.startswith("ERROR") else text})
        else:
            stop_reason = "turn limit"
            record(role="harness", content=stop_reason)
    record(role="harness", content=f"end: {stop_reason}", turns=turns)
    summary = {"driver": "ollama", "model": model, "model_spec": f"ollama:{model}",
               "stop_reason": stop_reason, "num_turns": turns, "nudges": nudges,
               "elided_results": elided_total, "wall_seconds": round(time.time() - t0, 1),
               "timed_out": stop_reason == "wall-clock limit", "cost_usd": 0.0}
    (run_dir / "summary.json").write_text(json.dumps(summary, indent=1))
    return summary


def run(prompt, run_dir, model, config, hours=3.0, challenge=False, max_turns=600, max_nudges=20):
    return asyncio.run(_run(prompt, Path(run_dir), model, config, hours, challenge, max_turns, max_nudges))
