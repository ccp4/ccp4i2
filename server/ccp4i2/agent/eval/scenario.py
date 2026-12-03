"""The scenario corpus: what each structure is, what the agent is told, and
what counts as having solved it.

One YAML file per scenario in ``scenarios/``. The fields:

    name, title, method (mr | ep), axes {resolution, resolution_band,
    complexity, homology, data, difficulty}, tags, held_out, leaks_answer,
    data {source, files}, prompt (with {data} for the staged folder),
    expect {spacegroup, rfree_max, components [{name, sequence, copies}],
    min_chains, route_hint}, notes, budget_hours

``held_out`` scenarios are run and graded but never shown to the supervisor
(docs/agent-evaluation.md, section 6.4). ``leaks_answer`` marks scenarios
whose target entry a search (mrparse) can find, so a pass says less.
"""
import os
import re
from pathlib import Path

import yaml

from .config import DEMO_DATA, REPO_SERVER, SCENARIOS_DIR

METHODS = {"mr", "ep"}
RESOLUTION_BANDS = {"high", "medium", "low"}
COMPLEXITIES = {"monomer", "homo_oligomer", "hetero_oligomer"}
HOMOLOGIES = {"close", "moderate", "distant", "predicted", "complex_template", "none", "self"}
DATA_KINDS = {"merged", "unmerged"}

CONSTRAINTS = (
    "Work only through your ccp4i2 tools: create a new project of your own for "
    "this, and do not inspect or use information, data or jobs from any other "
    "project in the ccp4i2 database. Do not fetch information from external "
    "resources yourself (the ccp4i2 tasks may do so). Nobody is available to "
    "answer questions: decide for yourself and keep going until the structure is "
    "solved and refined, or you are certain it cannot be done. Finish with a short "
    "report: the job numbers, what each did, and the numbers that decided each step."
)


class ScenarioError(ValueError):
    pass


class Scenario:
    def __init__(self, data, path=None):
        self.data = data
        self.path = Path(path) if path else None

    def __getitem__(self, key):
        return self.data[key]

    def get(self, key, default=None):
        return self.data.get(key, default)

    @property
    def name(self):
        return self.data["name"]

    @property
    def axes(self):
        return self.data.get("axes") or {}

    @property
    def expect(self):
        return self.data.get("expect") or {}

    @property
    def held_out(self):
        return bool(self.data.get("held_out"))

    @property
    def budget_hours(self):
        return float(self.data.get("budget_hours") or 3.0)

    # -- data ---------------------------------------------------------------
    @property
    def source_dir(self):
        source = str(self.data["data"]["source"])
        path = Path(os.path.expanduser(source))
        if path.is_absolute():
            return path
        if source.startswith("demo_data/"):
            return DEMO_DATA / source[len("demo_data/"):]
        return REPO_SERVER / "ccp4i2" / source

    def data_files(self):
        return [self.source_dir / f for f in self.data["data"]["files"]]

    def data_available(self):
        return all(f.exists() for f in self.data_files())

    def stage(self, run_dir):
        """Link the scenario's files into ``run_dir/data`` and return that
        folder. Links, not copies: an XDS file is 60 MB and the disk is not
        ours to fill. The agent only reads them (upload_file copies)."""
        data_dir = Path(run_dir) / "data"
        data_dir.mkdir(parents=True, exist_ok=True)
        for src in self.data_files():
            if not src.exists():
                raise ScenarioError(f"{self.name}: data file missing: {src}")
            dst = data_dir / src.name
            if dst.is_symlink() or dst.exists():
                dst.unlink()
            os.symlink(src, dst)
        return data_dir

    def render_prompt(self, data_dir):
        text = str(self.data["prompt"]).strip().replace("{data}", str(data_dir))
        return text + "\n\n" + CONSTRAINTS

    def expected_sequences(self):
        """The components' sequences, read from the staged sequence files
        (fasta, pir or bare), for the grader's chain matching."""
        out = []
        for comp in self.expect.get("components") or []:
            seq = None
            if comp.get("sequence"):
                seq = read_sequence(self.source_dir / comp["sequence"])
            out.append({"name": comp.get("name") or comp.get("sequence"),
                        "copies": int(comp.get("copies") or 1), "sequence": seq})
        return out

    # -- selection -----------------------------------------------------------
    def matches(self, selector):
        """``key=value`` over name, method, held_out, tags (``tag=x``) and
        axes (``complexity=monomer`` or ``axes.complexity=monomer``)."""
        key, _, value = selector.partition("=")
        key = key.strip().removeprefix("axes.")
        value = value.strip()
        if key == "name":
            return self.name == value or re.fullmatch(value.replace("*", ".*"), self.name) is not None
        if key == "tag":
            return value in (self.data.get("tags") or [])
        if key == "held_out":
            return str(self.held_out).lower() == value.lower()
        if key == "method":
            return self.data.get("method") == value
        if key in self.axes:
            return str(self.axes[key]) == value
        return False

    def problems(self):
        """What is wrong with the file, as text; empty when well formed."""
        out = []
        d = self.data
        for key in ("name", "title", "method", "axes", "data", "prompt", "expect"):
            if key not in d:
                out.append(f"missing field {key}")
        if out:
            return out
        if d["method"] not in METHODS:
            out.append(f"method {d['method']!r} not in {sorted(METHODS)}")
        axes = d["axes"]
        for key, allowed in (("resolution_band", RESOLUTION_BANDS), ("complexity", COMPLEXITIES),
                             ("homology", HOMOLOGIES), ("data", DATA_KINDS)):
            if axes.get(key) not in allowed:
                out.append(f"axes.{key} {axes.get(key)!r} not in {sorted(allowed)}")
        if not isinstance(axes.get("resolution"), (int, float)):
            out.append("axes.resolution must be a number (angstrom)")
        if "{data}" not in d["prompt"]:
            out.append("prompt must mention {data}, the staged folder")
        if not isinstance(d["data"].get("files"), list) or not d["data"]["files"]:
            out.append("data.files must list the files")
        for f in d["data"].get("files") or []:
            if not re.search(r"\b" + re.escape(Path(f).name) + r"\b", d["prompt"]):
                out.append(f"prompt does not name data file {f}")
        exp = d["expect"]
        if not isinstance(exp.get("rfree_max"), (int, float)):
            out.append("expect.rfree_max must be a number")
        for comp in exp.get("components") or []:
            if comp.get("sequence") and comp["sequence"] not in (d["data"].get("files") or []):
                out.append(f"component sequence {comp['sequence']} is not among data.files")
        if self.path and self.path.stem != d["name"]:
            out.append(f"file {self.path.name} holds scenario {d['name']!r}")
        return out


def read_sequence(path):
    """One-letter sequence from a fasta, pir or bare file (first record)."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    lines = [l.strip() for l in text.splitlines()]
    seq, in_record, skip_title = [], False, False
    for line in lines:
        if line.startswith(">"):
            if in_record:
                break
            in_record = True
            # PIR (">P1;name") always has one title line after the header
            skip_title = line[1:3] in ("P1", "DL", "F1", "N3", "N1") and line[3:4] == ";"
            continue
        if skip_title:
            skip_title = False
            continue
        if not in_record and (not line or line.startswith(";")):
            continue
        seq.append(re.sub(r"[^A-Za-z*]", "", line))
    return "".join(seq).upper().rstrip("*")


def load_all(directory=None):
    directory = Path(directory or SCENARIOS_DIR)
    out = []
    for path in sorted(directory.glob("*.yaml")):
        with open(path, encoding="utf-8") as stream:
            out.append(Scenario(yaml.safe_load(stream), path))
    return out


def get(name, directory=None):
    for s in load_all(directory):
        if s.name == name:
            return s
    raise ScenarioError(f"no scenario {name!r} (python -m ccp4i2.agent.eval list)")


def select(selectors, directory=None):
    """Scenarios matching every selector (an empty list matches all)."""
    chosen = []
    for s in load_all(directory):
        if all(s.matches(sel) for sel in selectors):
            chosen.append(s)
    return chosen
