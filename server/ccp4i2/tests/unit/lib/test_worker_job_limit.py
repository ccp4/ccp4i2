"""The deployment worker's job time limit and the record it leaves.

``server/worker.py`` is the Service Bus worker of a server deployment. It
used to stop every job at a literal hour and write nothing into the job
about it. The limit now comes from CCP4I2_JOB_TIMEOUT_S, and the reason
goes into the job's diagnostic.xml through ``set_job_status --message``.

worker.py imports the Azure SDK at module level, which the test
environment does not have, so it is loaded here with those modules
stubbed. Only pure functions are exercised.
"""
import importlib.util
import subprocess
import sys
import types
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from ccp4i2.core.base_object.error_reporting import (
    SEVERITY_ERROR, SEVERITY_WARNING, CErrorReport, append_diagnostic_xml, write_diagnostic_xml,
)

WORKER_PY = Path(__file__).resolve().parents[4] / "worker.py"


@pytest.fixture(scope="module")
def worker():
    stubs = {}
    for name in ("azure", "azure.servicebus", "azure.identity"):
        if name not in sys.modules:
            module = types.ModuleType(name)
            sys.modules[name] = module
            stubs[name] = module
    sys.modules["azure.servicebus"].ServiceBusClient = object
    sys.modules["azure.identity"].DefaultAzureCredential = object
    spec = importlib.util.spec_from_file_location("ccp4i2_deployment_worker", WORKER_PY)
    module = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(module)
        yield module
    finally:
        for name in stubs:
            sys.modules.pop(name, None)


def test_default_limit_is_an_hour(worker):
    assert worker.job_timeout_seconds({}) == 3600
    assert worker.DEFAULT_JOB_TIMEOUT_S == 3600


def test_limit_comes_from_the_environment(worker):
    assert worker.job_timeout_seconds({"CCP4I2_JOB_TIMEOUT_S": "36000"}) == 36000
    assert worker.job_timeout_seconds({"CCP4I2_JOB_TIMEOUT_S": " 7200.5 "}) == 7200.5


def test_zero_or_negative_means_no_limit(worker):
    assert worker.job_timeout_seconds({"CCP4I2_JOB_TIMEOUT_S": "0"}) is None
    assert worker.job_timeout_seconds({"CCP4I2_JOB_TIMEOUT_S": "-1"}) is None


def test_unreadable_limit_falls_back_to_the_default(worker):
    assert worker.job_timeout_seconds({"CCP4I2_JOB_TIMEOUT_S": "an hour"}) == 3600


def test_timeout_message_names_the_limit_and_the_setting(worker):
    message = worker.timeout_message(5400)
    assert "5400 s" in message and "CCP4I2_JOB_TIMEOUT_S" in message


def test_status_update_carries_the_message(worker, monkeypatch):
    """update_job_status passes --message through to set_job_status."""
    captured = {}

    class Result:
        returncode = 0
        stdout = stderr = ""

    def fake_run(cmd, **kwargs):
        captured["cmd"] = cmd
        return Result()

    monkeypatch.setenv("CCP4_PYTHON", "/usr/bin/python3")
    monkeypatch.setattr(subprocess, "run", fake_run)
    assert worker.update_job_status("abc", "FAILED", message="stopped at the limit") is True
    cmd = captured["cmd"]
    assert cmd[cmd.index("-s") + 1] == "FAILED"
    assert cmd[cmd.index("--message") + 1] == "stopped at the limit"


def test_status_update_without_message_adds_no_flag(worker, monkeypatch):
    captured = {}

    class Result:
        returncode = 0
        stdout = stderr = ""

    def fake_run(cmd, **kwargs):
        captured["cmd"] = cmd
        return Result()

    monkeypatch.setenv("CCP4_PYTHON", "/usr/bin/python3")
    monkeypatch.setattr(subprocess, "run", fake_run)
    worker.update_job_status("abc", "FAILED")
    assert "--message" not in captured["cmd"]


# ---- the diagnostics file the message lands in ------------------------------------

def _entries(path):
    return [(e.findtext("class"), e.findtext("details"), int(e.findtext("severity")))
            for e in ET.parse(path).getroot().findall("errorReport")]


def test_append_writes_a_new_diagnostic_when_there_is_none(tmp_path):
    report = CErrorReport()
    report.append(klass="worker", code=1, details="stopped", severity=SEVERITY_ERROR)
    path = append_diagnostic_xml(report, tmp_path)
    assert Path(path) == tmp_path / "diagnostic.xml"
    assert _entries(path) == [("worker", "stopped", SEVERITY_ERROR)]


def test_append_keeps_what_the_job_already_wrote(tmp_path):
    own = CErrorReport()
    own.append(klass="scene_gallery", code=203, details="x0001 event 2: no receipt", severity=SEVERITY_WARNING)
    write_diagnostic_xml(own, tmp_path)
    later = CErrorReport()
    later.append(klass="worker", code=1, details="stopped at the limit", severity=SEVERITY_ERROR)
    append_diagnostic_xml(later, tmp_path)
    assert _entries(tmp_path / "diagnostic.xml") == [
        ("scene_gallery", "x0001 event 2: no receipt", SEVERITY_WARNING),
        ("worker", "stopped at the limit", SEVERITY_ERROR),
    ]


def test_append_survives_a_corrupt_file(tmp_path):
    (tmp_path / "diagnostic.xml").write_text("<errorReportList><errorReport>")
    report = CErrorReport()
    report.append(klass="worker", code=1, details="stopped", severity=SEVERITY_ERROR)
    assert append_diagnostic_xml(report, tmp_path) is not None
    assert _entries(tmp_path / "diagnostic.xml") == [("worker", "stopped", SEVERITY_ERROR)]
