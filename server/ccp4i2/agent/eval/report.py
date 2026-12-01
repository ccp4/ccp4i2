"""A round's report: pass rates by scenario and model, friction by
category, and the change against the last accepted round."""
import json
from collections import Counter, defaultdict
from pathlib import Path


def load_grades(round_dir):
    grades = []
    for path in sorted(Path(round_dir).glob("*/*/r*/grade.json")):
        try:
            g = json.loads(path.read_text())
        except ValueError:
            continue
        g["_path"] = str(path.parent)
        try:
            g["_friction"] = json.loads((path.parent / "friction.json").read_text())
        except (OSError, ValueError):
            g["_friction"] = []
        grades.append(g)
    return grades


def totals(grades):
    """Per model: runs, solved, pass rate, cost; plus the all-model figure."""
    out = {}
    for model in sorted({g.get("model") or "?" for g in grades}):
        these = [g for g in grades if (g.get("model") or "?") == model]
        solved = sum(1 for g in these if g.get("solved"))
        out[model] = {"runs": len(these), "solved": solved,
                      "rate": round(solved / len(these), 3) if these else None,
                      "cost_usd": round(sum(g.get("cost_usd") or 0 for g in these), 2),
                      "friction": sum(sum((g.get("friction_counts") or {}).values()) for g in these)}
    solved = sum(1 for g in grades if g.get("solved"))
    out["all"] = {"runs": len(grades), "solved": solved, "rate": round(solved / len(grades), 3) if grades else None,
                  "cost_usd": round(sum(g.get("cost_usd") or 0 for g in grades), 2),
                  "friction": sum(sum((g.get("friction_counts") or {}).values()) for g in grades)}
    return out


def _cell(g):
    mark = {"solved": "PASS", "refined": "refined", "placed": "placed", "phased": "phased",
            "attempted": "tried", "no_result": "nothing"}.get(g.get("outcome"), g.get("outcome"))
    rf = (g.get("final") or {}).get("rfree")
    text = mark + (f" {rf:.3f}" if rf is not None else "")
    if g.get("stop_reason") == "wall-clock limit":
        text += " (time)"
    return text


def render(round_dir, accepted=None):
    round_dir = Path(round_dir)
    grades = load_grades(round_dir)
    models = sorted({g.get("model") or "?" for g in grades})
    by = defaultdict(list)
    for g in grades:
        by[(g["scenario"], g.get("model") or "?")].append(g)
    scenarios = sorted({g["scenario"] for g in grades})
    lines = [f"# Agent evaluation round `{round_dir.name}`", ""]
    lines.append(f"{len(grades)} graded runs, {len(scenarios)} scenarios, {len(models)} models.")
    lines.append("")
    # outcome table
    lines.append("| scenario | " + " | ".join(models) + " |")
    lines.append("|---|" + "---|" * len(models))
    for s in scenarios:
        held = any(g.get("held_out") for g in grades if g["scenario"] == s)
        cells = []
        for m in models:
            runs = by.get((s, m)) or []
            cells.append("<br>".join(_cell(g) for g in runs) if runs else "-")
        lines.append(f"| {s}{' (held out)' if held else ''} | " + " | ".join(cells) + " |")
    lines.append("")
    # totals
    tot = totals(grades)
    lines.append("## Totals")
    lines.append("")
    lines.append("| model | runs | solved | rate | friction events | cost USD |")
    lines.append("|---|---|---|---|---|---|")
    for m, t in tot.items():
        rate = f"{t['rate']:.0%}" if t["rate"] is not None else "-"
        lines.append(f"| {m} | {t['runs']} | {t['solved']} | {rate} | {t['friction']} | {t['cost_usd']} |")
    lines.append("")
    if accepted:
        lines.append("## Against the last accepted round")
        lines.append("")
        for m, t in tot.items():
            prev = (accepted.get("totals") or {}).get(m)
            if prev and prev.get("rate") is not None and t["rate"] is not None:
                delta = t["rate"] - prev["rate"]
                sign = "+" if delta >= 0 else ""
                lines.append(f"- {m}: {prev['rate']:.0%} -> {t['rate']:.0%} ({sign}{delta:.0%}), "
                             f"friction {prev.get('friction')} -> {t['friction']}")
        lines.append("")
    # friction by category and layer, held-out excluded
    lines.append("## Friction (held-out scenarios excluded)")
    lines.append("")
    cat = Counter()
    layer_of = {}
    per_model = defaultdict(Counter)
    for g in grades:
        if g.get("held_out"):
            continue
        for f in g.get("_friction") or []:
            cat[f["category"]] += 1
            layer_of[f["category"]] = f.get("layer")
            per_model[g.get("model") or "?"][f["category"]] += 1
    lines.append("| category | layer | total | " + " | ".join(models) + " |")
    lines.append("|---|---|---|" + "---|" * len(models))
    for c, n in cat.most_common():
        lines.append(f"| {c} | {layer_of.get(c)} | {n} | " + " | ".join(str(per_model[m][c]) for m in models) + " |")
    lines.append("")
    text = "\n".join(lines)
    (round_dir / "report.md").write_text(text)
    (round_dir / "totals.json").write_text(json.dumps(tot, indent=1))
    return text
