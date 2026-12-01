"""Where an evaluation lives on this machine.

A workspace directory (``~/ccp4i2-agent-eval`` unless ``CCP4I2_EVAL_WORKSPACE``
says otherwise) holds ``eval.yaml``, the scratch server's home and projects,
and one directory per round of runs. Nothing is written anywhere else: never
into a live CCP4i2 home, never into the repository except by ``snapshot``.
"""
import glob
import os
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
REPO_SERVER = HERE.parents[2]           # .../server: where manage.py is
REPO_ROOT = REPO_SERVER.parent
DEMO_DATA = REPO_SERVER / "ccp4i2" / "demo_data"
SCENARIOS_DIR = HERE / "scenarios"

DEFAULTS = {
    "ccp4": None,                 # a CCP4 tree with bin/ccp4.setup-sh; found if unset
    "port": 3491,                 # the scratch server's port (the desktop app uses 3421+)
    "workers": 2,                 # uvicorn workers, as the desktop runs
    "shelxdir": None,             # SHELX binaries, if the CCP4 tree has none
    "models": ["claude:haiku"],   # the agents a round runs by default
    "supervisor_model": "claude:opus",
    "reviewer_model": "claude:fable",
    "hours": 3.0,                 # wall-clock budget of one run
    "repeat": 1,                  # runs of each scenario per model per round
    "ollama_url": "http://127.0.0.1:11434",
    "ollama_num_ctx": 32768,
}


def find_ccp4():
    for env in ("CCP4I2_EVAL_CCP4", "CCP4"):
        if os.environ.get(env) and (Path(os.environ[env]) / "bin" / "ccp4.setup-sh").is_file():
            return Path(os.environ[env])
    candidates = sorted(glob.glob(str(Path("~/Developer/ccp4-2*").expanduser())), reverse=True)
    for c in candidates:
        if (Path(c) / "bin" / "ccp4.setup-sh").is_file():
            return Path(c)
    return None


class Config:
    def __init__(self, workspace=None):
        self.workspace = Path(workspace or os.environ.get("CCP4I2_EVAL_WORKSPACE")
                              or "~/ccp4i2-agent-eval").expanduser().resolve()
        self.values = dict(DEFAULTS)
        self.path = self.workspace / "eval.yaml"
        if self.path.is_file():
            with open(self.path, encoding="utf-8") as stream:
                self.values.update(yaml.safe_load(stream) or {})
        if not self.values.get("ccp4"):
            found = find_ccp4()
            self.values["ccp4"] = str(found) if found else None
        if not self.values.get("shelxdir") and Path("/Applications/ccp4-9/bin/shelxd").exists():
            self.values["shelxdir"] = "/Applications/ccp4-9/bin"

    def __getattr__(self, name):
        try:
            return self.values[name]
        except KeyError:
            raise AttributeError(name) from None

    # -- places --------------------------------------------------------------
    @property
    def home(self):
        return self.workspace / "home"

    @property
    def projects(self):
        """Where the scratch server puts projects: under its home. (Its
        preferences decide this; CCP4I2_PROJECTS_DIR in the environment
        does not win, as config/preferences.py says.)"""
        return self.home / "projects"

    @property
    def rounds(self):
        return self.workspace / "rounds"

    @property
    def token_path(self):
        return self.workspace / "token"

    @property
    def pid_path(self):
        return self.workspace / "server.pid"

    @property
    def server_log(self):
        return self.workspace / "server.log"

    @property
    def mcp_json(self):
        return self.workspace / "mcp.json"

    @property
    def i2mcp_script(self):
        return self.workspace / "i2-mcp.sh"

    @property
    def accepted_path(self):
        return self.workspace / "accepted.json"

    @property
    def url(self):
        return f"http://127.0.0.1:{self.port}/api/ccp4i2"

    @property
    def token(self):
        if self.token_path.is_file():
            return self.token_path.read_text().strip()
        return None

    @property
    def driver_python(self):
        """The Python the stdio facade runs on: this one (it has mcp and yaml)."""
        return sys.executable

    def ensure_workspace(self):
        for d in (self.workspace, self.home, self.projects, self.rounds):
            d.mkdir(parents=True, exist_ok=True)
        if not self.path.is_file():
            with open(self.path, "w", encoding="utf-8") as stream:
                yaml.safe_dump({k: v for k, v in self.values.items()}, stream, sort_keys=False)

    def describe(self):
        lines = [f"workspace   {self.workspace}", f"eval.yaml   {'present' if self.path.is_file() else 'defaults'}",
                 f"ccp4        {self.ccp4 or 'NOT FOUND (set ccp4: in eval.yaml)'}",
                 f"server      {self.url}", f"shelxdir    {self.shelxdir or '-'}",
                 f"models      {', '.join(self.models)}", f"supervisor  {self.supervisor_model}",
                 f"python      {self.driver_python}", f"repo        {REPO_ROOT}"]
        return "\n".join(lines)
