"""File.missing_since: a cache of whether a tracked file is on disk, kept in
line with the disk when a job or a project is opened and when a read fails,
and never by the list requests the interface polls (issue #918)."""
from pathlib import Path

import pytest
from rest_framework.test import APIClient

from ccp4i2.db import models
from ccp4i2.lib.utils.files import existence

API = "/api/ccp4i2"


@pytest.fixture
def client(bypass_api_permissions):
    return APIClient()


@pytest.fixture(autouse=True)
def no_sweep_memory():
    existence._last_sweep.clear()
    yield
    existence._last_sweep.clear()


@pytest.fixture
def project(tmp_path):
    directory = tmp_path / "existence"
    (directory / "CCP4_JOBS").mkdir(parents=True)
    (directory / "CCP4_IMPORTED_FILES").mkdir()
    return models.Project.objects.create(name="existence", directory=str(directory))


def _job(project, number, parent=None):
    job = models.Job.objects.create(
        project=project, number=number, title="t", task_name="refmac",
        status=models.Job.Status.FINISHED, parent=parent)
    job.directory.mkdir(parents=True)
    return job


def _file(job, name, on_disk=True, directory=models.File.Directory.JOB_DIR):
    file_type, _ = models.FileType.objects.get_or_create(
        name="chemical/x-pdb", defaults={"description": "Model coordinates"})
    record = models.File.objects.create(
        name=name, directory=directory, type=file_type, job=job,
        job_param_name="XYZOUT")
    if on_disk:
        Path(record.path).write_text("ATOM\n")
    return record


def _missing(record):
    record.refresh_from_db()
    return record.missing_since is not None


def test_opening_a_job_finds_its_missing_files_and_its_steps(client, project):
    top = _job(project, "1")
    step = _job(project, "1.1", parent=top)
    other = _job(project, "10")  # "1" is a prefix of "10"
    here = _file(top, "here.pdb")
    gone = _file(top, "gone.pdb", on_disk=False)
    step_gone = _file(step, "step.pdb", on_disk=False)
    elsewhere = _file(other, "other.pdb", on_disk=False)

    r = client.post(f"{API}/jobs/{top.id}/check_files/")

    assert r.status_code == 200, r.content
    data = r.json()["data"]
    assert (data["checked"], data["missing"], data["newly_missing"]) == (3, 2, 2)
    assert data["changed"] is True
    assert not _missing(here) and _missing(gone) and _missing(step_gone)
    # Another job's file is not this job's business.
    assert not _missing(elsewhere)


def test_a_file_that_comes_back_is_no_longer_missing(client, project):
    job = _job(project, "1")
    record = _file(job, "back.pdb", on_disk=False)
    client.post(f"{API}/jobs/{job.id}/check_files/")
    assert _missing(record)
    first_seen = record.missing_since

    again = client.post(f"{API}/jobs/{job.id}/check_files/").json()["data"]
    record.refresh_from_db()
    # Still absent: nothing changed, and the date it went is kept.
    assert again["changed"] is False and record.missing_since == first_seen

    Path(record.path).write_text("ATOM\n")
    back = client.post(f"{API}/jobs/{job.id}/check_files/").json()["data"]
    assert back["found_again"] == 1 and back["changed"] is True
    assert not _missing(record)


def test_imported_files_are_looked_for_in_the_import_directory(client, project):
    job = _job(project, "1")
    there = _file(job, "there.mtz", directory=models.File.Directory.IMPORT_DIR)
    gone = _file(job, "gone.mtz", on_disk=False,
                 directory=models.File.Directory.IMPORT_DIR)

    client.post(f"{API}/jobs/{job.id}/check_files/")

    assert not _missing(there) and _missing(gone)


def test_opening_a_project_sweeps_it_once_a_minute(client, project):
    job = _job(project, "1")
    first = _file(job, "first.pdb", on_disk=False)

    swept = client.post(f"{API}/projects/{project.id}/check_files/").json()["data"]
    assert swept["skipped"] is False and swept["missing"] == 1
    assert _missing(first)

    second = _file(job, "second.pdb", on_disk=False)
    skipped = client.post(f"{API}/projects/{project.id}/check_files/").json()["data"]
    assert skipped == {"skipped": True, "changed": False}
    assert not _missing(second)

    forced = client.post(f"{API}/projects/{project.id}/check_files/",
                         data={"force": True}, format="json").json()["data"]
    assert forced["skipped"] is False and forced["newly_missing"] == 1
    assert _missing(second)


def test_the_file_lists_carry_the_state_and_never_look_at_the_disk(
        client, project, monkeypatch):
    job = _job(project, "1")
    gone = _file(job, "gone.pdb", on_disk=False)
    _file(job, "here.pdb")
    client.post(f"{API}/jobs/{job.id}/check_files/")

    def no_disk(*args, **kwargs):
        raise AssertionError("a file list touched the file system")

    monkeypatch.setattr(Path, "exists", no_disk)
    monkeypatch.setattr(Path, "is_file", no_disk)
    monkeypatch.setattr(Path, "stat", no_disk)

    listed = client.get(f"{API}/files/?project={project.id}").json()
    by_name = {row["name"]: row for row in listed}
    assert by_name["gone.pdb"]["missing_since"] is not None
    assert by_name["here.pdb"]["missing_since"] is None


def test_a_download_that_finds_no_file_records_it(client, project):
    job = _job(project, "1")
    record = _file(job, "gone.pdb", on_disk=False)
    assert not _missing(record)

    r = client.get(f"{API}/files/{record.id}/download/")

    assert r.status_code == 404
    assert "not on disk" in r.content.decode()
    assert _missing(record)


def test_refreshing_does_not_schedule_a_project_snapshot(project, monkeypatch):
    """missing_since is a cache of the disk, not project history."""
    from ccp4i2.db import project_snapshot

    job = _job(project, "1")
    _file(job, "gone.pdb", on_disk=False)
    scheduled = []
    monkeypatch.setattr(project_snapshot, "schedule_snapshot",
                        lambda project: scheduled.append(project))
    monkeypatch.setattr("ccp4i2.db.signals.schedule_snapshot",
                        lambda project: scheduled.append(project), raising=False)

    result = existence.refresh_job(job)

    assert result["newly_missing"] == 1
    assert scheduled == []


def test_unknown_ids(client):
    assert client.post(f"{API}/jobs/999999/check_files/").status_code == 404
    assert client.post(f"{API}/projects/999999/check_files/").status_code == 404
