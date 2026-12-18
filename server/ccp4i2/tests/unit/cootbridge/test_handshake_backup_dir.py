"""Coot's backups belong in the job directory (issue #923).

Coot 1 writes backups to the XDG cache unless COOT_BACKUP_DIR names a
directory that already exists, so the handshake must both create the
directory and export the variable.
"""

import os
from pathlib import Path

from ccp4i2.cootbridge import handshake


class _Plugin:
    _dbJobId = None
    _dbProjectId = None
    _dbProjectName = None


def _export(monkeypatch, work_dir: Path):
    env = {}
    monkeypatch.setattr(handshake.os, "environ", env)
    drop_dir = work_dir / "COOT_FILE_DROP"
    handshake.export_handshake(_Plugin(), work_dir, drop_dir)
    return env


def test_backup_dir_is_in_the_job_and_exists(tmp_path, monkeypatch):
    work_dir = tmp_path / "CCP4_JOBS" / "job_7"
    work_dir.mkdir(parents=True)

    env = _export(monkeypatch, work_dir)

    backup_dir = work_dir / "coot-backup"
    assert env["COOT_BACKUP_DIR"] == str(backup_dir)
    # Coot ignores the variable unless the directory is already there.
    assert backup_dir.is_dir()


def test_a_second_job_does_not_inherit_the_first_jobs_directory(
        tmp_path, monkeypatch):
    first = tmp_path / "CCP4_JOBS" / "job_1"
    second = tmp_path / "CCP4_JOBS" / "job_2"
    first.mkdir(parents=True)
    second.mkdir(parents=True)
    env = {}
    monkeypatch.setattr(handshake.os, "environ", env)

    handshake.export_handshake(_Plugin(), first, first / "COOT_FILE_DROP")
    handshake.export_handshake(_Plugin(), second, second / "COOT_FILE_DROP")

    assert env["COOT_BACKUP_DIR"] == str(second / "coot-backup")


def test_uncreatable_backup_dir_clears_a_stale_value(tmp_path, monkeypatch):
    work_dir = tmp_path / "CCP4_JOBS" / "job_3"
    work_dir.mkdir(parents=True)
    # A file where the directory should go: mkdir fails.
    (work_dir / "coot-backup").write_text("in the way")
    env = {"COOT_BACKUP_DIR": "/some/other/job/coot-backup"}
    monkeypatch.setattr(handshake.os, "environ", env)

    handshake.export_handshake(_Plugin(), work_dir, work_dir / "COOT_FILE_DROP")

    assert "COOT_BACKUP_DIR" not in env
