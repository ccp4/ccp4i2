"""One transcript format for every driver.

A run's ``transcript.jsonl`` holds one event per line:

    {"t": seconds, "role": "user" | "assistant" | "tool" | "harness",
     "content": text, ...}

- assistant: ``content`` (text), ``thinking``, ``tool_calls`` [{name, arguments}],
  ``tokens`` {in, out}
- tool: ``name``, ``arguments``, ``content`` (the result text), ``is_error``
- user: the prompt, then any automated nudge (``nudge: true``)
- harness: what the driver did (started, nudged, hit a limit, ended)

Tool names carry no client prefix (``create_job``, not
``mcp__ccp4i2__create_job``). The Claude CLI's stream-json is translated
here; the Ollama driver writes the format directly.
"""
import json
import re
from pathlib import Path

PREFIX = re.compile(r"^mcp__[^_]+(?:_[^_]+)*__")   # mcp__ccp4i2__name


def strip_prefix(name):
    if name.startswith("mcp__"):
        parts = name.split("__")
        if len(parts) >= 3:
            return "__".join(parts[2:])
    return name


def read(path):
    path = Path(path)
    if not path.is_file():
        return []
    events = []
    with open(path, encoding="utf-8") as stream:
        for line in stream:
            line = line.strip()
            if line:
                try:
                    events.append(json.loads(line))
                except ValueError:
                    continue
    return events


def write(path, events):
    with open(path, "w", encoding="utf-8") as stream:
        for event in events:
            stream.write(json.dumps(event, ensure_ascii=False) + "\n")


def _content_text(blocks):
    if isinstance(blocks, str):
        return blocks
    out = []
    for block in blocks or []:
        if isinstance(block, dict):
            if block.get("type") == "text":
                out.append(block.get("text") or "")
            elif block.get("type") == "tool_reference":
                out.append(f"[tool {block.get('tool_name')}]")
        elif isinstance(block, str):
            out.append(block)
    return "\n".join(o for o in out if o)


def from_claude_stream(raw_path, prompt=None):
    """Events from ``claude -p --output-format stream-json --verbose``.
    Returns (events, summary); summary has cost, usage and the stop reason."""
    events, summary = [], {}
    pending = {}            # tool_use id -> (name, arguments)
    t0 = None
    if prompt:
        events.append({"t": 0.0, "role": "user", "content": prompt})
    for line in Path(raw_path).read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            item = json.loads(line)
        except ValueError:
            continue
        kind = item.get("type")
        if kind == "system" and item.get("subtype") == "init":
            summary["model"] = item.get("model")
            summary["mcp_servers"] = item.get("mcp_servers")
            events.append({"t": 0.0, "role": "harness", "content": "claude session started",
                           "model": item.get("model")})
        elif kind == "assistant":
            message = item.get("message") or {}
            calls = []
            for block in message.get("content") or []:
                if block.get("type") == "tool_use":
                    name = strip_prefix(block.get("name") or "")
                    args = block.get("input") or {}
                    pending[block.get("id")] = (name, args)
                    calls.append({"name": name, "arguments": args, "id": block.get("id")})
            usage = message.get("usage") or {}
            events.append({"t": None, "role": "assistant",
                           "content": _content_text(message.get("content")),
                           "tool_calls": calls,
                           "tokens": {"in": (usage.get("input_tokens") or 0)
                                      + (usage.get("cache_read_input_tokens") or 0)
                                      + (usage.get("cache_creation_input_tokens") or 0),
                                      "out": usage.get("output_tokens") or 0}})
        elif kind == "user":
            message = item.get("message") or {}
            for block in message.get("content") or []:
                if isinstance(block, dict) and block.get("type") == "tool_result":
                    name, args = pending.pop(block.get("tool_use_id"), ("?", {}))
                    text = _content_text(block.get("content"))
                    events.append({"t": None, "role": "tool", "name": name, "arguments": args,
                                   "content": text, "is_error": bool(block.get("is_error"))})
        elif kind == "result":
            summary.update({
                "stop_reason": item.get("stop_reason") or item.get("subtype"),
                "cost_usd": item.get("total_cost_usd"),
                "duration_ms": item.get("duration_ms"),
                "duration_api_ms": item.get("duration_api_ms"),
                "num_turns": item.get("num_turns"),
                "usage": item.get("usage"),
                "is_error": item.get("is_error"),
                "result": (item.get("result") or "")[:4000],
            })
            events.append({"t": None, "role": "harness", "content": f"end: {summary['stop_reason']}"})
    # Spread timestamps evenly when the stream carried none: the order is what matters
    n = len(events)
    total = (summary.get("duration_ms") or 0) / 1000.0
    for i, event in enumerate(events):
        if event.get("t") is None:
            event["t"] = round(total * i / max(1, n - 1), 1) if total else float(i)
    return events, summary


# -- views over events ---------------------------------------------------------

def tool_events(events):
    return [e for e in events if e.get("role") == "tool"]


def assistant_texts(events):
    return [e.get("content") or "" for e in events if e.get("role") == "assistant" and e.get("content")]


def final_report(events):
    texts = assistant_texts(events)
    return texts[-1] if texts else ""


def nudges(events):
    return [e for e in events if e.get("role") == "user" and e.get("nudge")]


def harness_notes(events):
    return [e.get("content") or "" for e in events if e.get("role") == "harness"]


def parse_json(text):
    """A tool result as JSON, or None if it is not JSON."""
    if not isinstance(text, str):
        return None
    text = text.strip()
    if not text or text[0] not in "{[":
        return None
    try:
        return json.loads(text)
    except ValueError:
        return None
