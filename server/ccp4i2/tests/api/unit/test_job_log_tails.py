"""GET jobs/{id}/log_tails/: the ends of a failed job's logs, for the error
report a user sends on (issue #922)."""
import pytest
from rest_framework.test import APIClient

from ccp4i2.db import models
from ccp4i2.lib.utils.jobs import reports

API = "/api/ccp4i2"


@pytest.fixture
def client(bypass_api_permissions):
    return APIClient()


@pytest.fixture
def project(tmp_path):
    directory = tmp_path / "logtails"
    (directory / "CCP4_JOBS").mkdir(parents=True)
    return models.Project.objects.create(name="logtails", directory=str(directory))


def _job(project, number, status, parent=None, task="prosmart_refmac"):
    job = models.Job.objects.create(
        project=project, number=number, title=task, task_name=task,
        status=status, parent=parent)
    job.directory.mkdir(parents=True)
    return job


def _tails(client, job, query=""):
    r = client.get(f"{API}/jobs/{job.id}/log_tails/{query}")
    assert r.status_code == 200, r.content
    return r.json()["data"]["log_tails"]


def test_tail_is_the_end_of_each_log_blank_lines_dropped(client, project):
    job = _job(project, "1", models.Job.Status.FAILED)
    (job.directory / "log.txt").write_text(
        "\n".join(f"line {i}" for i in range(100)) + "\n\n\n")
    (job.directory / "stderr.txt").write_text("Traceback\n  boom\n")
    (job.directory / "stdout.txt").write_text("")
    (job.directory / "hklout.mtz").write_bytes(b"\x00binary")

    [entry] = _tails(client, job, "?lines=3")

    assert entry["job"] == "1" and entry["status"] == "Failed"
    assert entry["task"] == "prosmart_refmac"
    assert entry["files"]["log.txt"] == "line 97\nline 98\nline 99"
    assert entry["files"]["stderr.txt"] == "Traceback\n  boom"
    # An empty log says nothing, and nothing but the named logs is read.
    assert set(entry["files"]) == {"log.txt", "stderr.txt"}


def test_failed_steps_follow_the_job_and_finished_ones_do_not(client, project):
    top = _job(project, "2", models.Job.Status.FAILED, task="pipeline")
    ok = _job(project, "2.1", models.Job.Status.FINISHED, parent=top)
    bad = _job(project, "2.2", models.Job.Status.FAILED, parent=top, task="refmac")
    deeper = _job(project, "2.2.1", models.Job.Status.FAILED, parent=bad)
    other = _job(project, "20", models.Job.Status.FAILED)  # "2" is a prefix of "20"
    for job in (top, ok, bad, deeper, other):
        (job.directory / "log.txt").write_text(f"log of {job.number}\n")

    tails = _tails(client, top)

    assert [t["job"] for t in tails] == ["2", "2.2", "2.2.1"]
    assert tails[1]["task"] == "refmac"


def test_a_job_with_no_logs_has_no_tails(client, project):
    job = _job(project, "3", models.Job.Status.FAILED)
    assert _tails(client, job) == []


def test_long_lines_and_line_counts_are_bounded(client, project):
    job = _job(project, "4", models.Job.Status.FAILED)
    (job.directory / "log.txt").write_text(
        "\n".join(["x" * 450] * 500) + "\n")

    [entry] = _tails(client, job, "?lines=100000")

    lines = entry["files"]["log.txt"].splitlines()
    assert len(lines) == reports.LOG_TAIL_MAX_LINES
    assert all(len(line) <= reports.LOG_TAIL_MAX_LINE_LENGTH + len(" [...]")
               for line in lines)


def test_undecodable_bytes_do_not_fail_the_request(client, project):
    job = _job(project, "5", models.Job.Status.FAILED)
    (job.directory / "log.txt").write_bytes(b"caf\xe9 au lait\n")
    [entry] = _tails(client, job)
    assert "au lait" in entry["files"]["log.txt"]


def test_bad_requests(client, project):
    job = _job(project, "6", models.Job.Status.FAILED)
    assert client.get(f"{API}/jobs/{job.id}/log_tails/?lines=many").status_code == 400
    assert client.get(f"{API}/jobs/999999/log_tails/").status_code == 404


def test_only_the_end_of_a_huge_log_is_read(client, project):
    job = _job(project, "7", models.Job.Status.FAILED)
    with open(job.directory / "log.txt", "w") as handle:
        for i in range(60000):
            handle.write(f"line {i}\n")

    [entry] = _tails(client, job, "?lines=2")

    assert entry["files"]["log.txt"] == "line 59998\nline 59999"
