"""Agents that drive the facade: the Claude CLI (``claude:<model>``) and
Ollama models (``ollama:<model>``). Each ``run`` writes the run directory's
``transcript.jsonl`` (transcript.py's format) and ``summary.json``."""
import re


def parse_model(spec):
    """("claude", "haiku") from "claude:haiku"; ("ollama", "gpt-oss:20b")
    from "ollama:gpt-oss:20b". A bare name is a Claude model alias."""
    kind, sep, name = spec.partition(":")
    if not sep:
        return "claude", kind
    if kind not in ("claude", "ollama"):
        raise ValueError(f"model {spec!r}: use claude:<model> or ollama:<model>")
    return kind, name


def model_slug(spec):
    return re.sub(r"[^A-Za-z0-9.+-]+", "-", spec).strip("-")


def get_driver(spec):
    kind, name = parse_model(spec)
    if kind == "claude":
        from . import claude_cli
        return claude_cli.run, name
    from . import ollama
    return ollama.run, name
