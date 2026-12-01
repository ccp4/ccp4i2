"""The scratch CCP4i2 server the agents drive.

Its home and projects live in the workspace, never in a real CCP4i2 home.
It runs on ccp4-python from the configured CCP4 tree (jobs need CCP4), as
the desktop app runs it: uvicorn, two workers, a local session token. The
facade reaches it over stdio (``i2-mcp.sh``) with that token.
"""
import json
import os
import secrets
import signal
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

from .config import REPO_SERVER


class ServerError(RuntimeError):
    pass


class ScratchServer:
    def __init__(self, config):
        self.config = config

    # -- environment ---------------------------------------------------------
    def env(self):
        c = self.config
        if not c.ccp4:
            raise ServerError("no CCP4 tree: set ccp4: in eval.yaml")
        env = dict(os.environ)
        env.pop("DJANGO_SETTINGS_MODULE", None)
        env.update({
            "CCP4I2_HOME": str(c.home),
            "CCP4I2_PROJECTS_DIR": str(c.projects),
            "CCP4I2_DB_FILE": str(c.home / "db.sqlite3"),
            "CCP4I2_JOB_TARGET": "local",
            "CCP4I2_LOCAL_SESSION_TOKEN": self.token(),
            "DJANGO_SETTINGS_MODULE": "ccp4i2.config.settings",
            "CCP4I2_BACKEND": "django",
            "CCP4I2_MCP": "0",
            "PYTHONUNBUFFERED": "1",
        })
        if c.shelxdir:
            env["SHELXDIR"] = str(c.shelxdir)
        return env

    def _bash(self, command):
        setup = Path(self.config.ccp4) / "bin" / "ccp4.setup-sh"
        return ["bash", "-c", f"source '{setup}' >/dev/null 2>&1 && exec {command}"]

    def token(self):
        c = self.config
        if not c.token_path.is_file():
            c.ensure_workspace()
            c.token_path.write_text(secrets.token_hex(24))
            c.token_path.chmod(0o600)
        return c.token_path.read_text().strip()

    # -- the facade's way in ----------------------------------------------------
    def write_client_files(self):
        c = self.config
        script = (
            "#!/bin/bash\n"
            "# The CCP4i2 MCP facade over stdio, against the scratch server.\n"
            f"export CCP4I2_URL={c.url}\n"
            f"export CCP4I2_TOKEN=$(cat '{c.token_path}')\n"
            f"export PYTHONPATH='{REPO_SERVER}'${{PYTHONPATH:+:$PYTHONPATH}}\n"
            "unset DJANGO_SETTINGS_MODULE\n"
            f"exec '{c.driver_python}' -m ccp4i2.agent.mcp_server\n")
        c.i2mcp_script.write_text(script)
        c.i2mcp_script.chmod(0o755)
        c.mcp_json.write_text(json.dumps(
            {"mcpServers": {"ccp4i2": {"command": str(c.i2mcp_script), "args": []}}}, indent=1))

    def facade(self):
        """The facade's tool functions as plain Python, pointed at this
        server: ``facade().project_jobs(pid)`` and so on."""
        os.environ["CCP4I2_URL"] = self.config.url
        os.environ["CCP4I2_TOKEN"] = self.token()
        if str(REPO_SERVER) not in sys.path:
            sys.path.insert(0, str(REPO_SERVER))
        from ccp4i2.agent import mcp_server
        return mcp_server

    # -- lifecycle ---------------------------------------------------------------
    def alive(self):
        try:
            req = urllib.request.Request(f"{self.config.url}/projects/",
                                         headers={"Authorization": f"Bearer {self.token()}"})
            with urllib.request.urlopen(req, timeout=5) as r:
                return r.status == 200
        except (urllib.error.URLError, OSError):
            return False

    def pid(self):
        try:
            return int(self.config.pid_path.read_text().strip())
        except (OSError, ValueError):
            return None

    def migrate(self):
        self.config.ensure_workspace()
        cmd = self._bash("ccp4-python manage.py migrate --noinput")
        result = subprocess.run(cmd, cwd=REPO_SERVER, env=self.env(), capture_output=True, text=True)
        if result.returncode:
            raise ServerError("migrate failed:\n" + result.stdout[-2000:] + result.stderr[-2000:])
        return result.stdout.strip().splitlines()[-1] if result.stdout.strip() else "migrated"

    def start(self, wait=180):
        c = self.config
        c.ensure_workspace()
        self.write_client_files()
        if self.alive():
            return f"already running at {c.url}"
        self.migrate()
        log = open(c.server_log, "a")
        log.write(f"\n==== start {time.strftime('%Y-%m-%d %H:%M:%S')} ====\n")
        cmd = self._bash(
            f"ccp4-python -m uvicorn ccp4i2.config.asgi:application --host 127.0.0.1 "
            f"--port {c.port} --workers {c.workers} --ws none --log-level warning")
        proc = subprocess.Popen(cmd, cwd=REPO_SERVER, env=self.env(), stdout=log, stderr=subprocess.STDOUT,
                                start_new_session=True)
        c.pid_path.write_text(str(proc.pid))
        deadline = time.monotonic() + wait
        while time.monotonic() < deadline:
            if self.alive():
                return f"running at {c.url} (pid {proc.pid}, log {c.server_log})"
            if proc.poll() is not None:
                raise ServerError(f"server exited with {proc.returncode}; see {c.server_log}")
            time.sleep(1)
        raise ServerError(f"server did not answer within {wait}s; see {c.server_log}")

    def stop(self):
        pid = self.pid()
        if pid is None:
            return "not running (no pid file)"
        try:
            os.killpg(pid, signal.SIGTERM)
        except ProcessLookupError:
            self.config.pid_path.unlink(missing_ok=True)
            return "not running"
        for _ in range(30):
            try:
                os.killpg(pid, 0)
            except ProcessLookupError:
                break
            time.sleep(0.5)
        else:
            os.killpg(pid, signal.SIGKILL)
        self.config.pid_path.unlink(missing_ok=True)
        return f"stopped (pid {pid})"

    def status(self):
        pid = self.pid()
        return f"{'alive' if self.alive() else 'down'} at {self.config.url}" + (f", pid {pid}" if pid else "")

    def ensure_running(self):
        if not self.alive():
            return self.start()
        self.write_client_files()
        return "running"
