"""Whether a project's files are on disk, cached on their records.

A file the database tracks can go missing: deleted by hand, lost in a move,
never copied when a project changed machines. Offering it as though it were
there ends in a job that fails for a reason the user could have been told at
the start (issue #918).

Asking the file system each time a list of files is wanted is exact, and on a
local disk it is free: a few microseconds a file. On a network mount it is
about a millisecond a file, the task editor polls the whole project's list
every five seconds, and a stalled mount stalls the request. So the answer is
kept on the record (``File.missing_since``) and brought back into line with
the disk at moments chosen for being cheap or rare:

* a job is opened: its own files, a handful (``refresh_job``);
* a project is opened: all of them, once, off the interface's critical path
  and no more than once a minute (``refresh_project``);
* an attempt to read a file fails: that file (``note_absent``).

Nothing here raises for a file-system error: an unreadable mount is reported
as files being absent, which is what the user will find.
"""

import logging
import time
from typing import Dict, Iterable

from django.utils import timezone

from ccp4i2.db import models

logger = logging.getLogger(f"ccp4i2:{__name__}")

#: A project is not swept again within this many seconds, however many
#: windows open it. Per process, which is all the precision it needs.
PROJECT_SWEEP_INTERVAL = 60.0

_last_sweep: Dict[int, float] = {}


def _on_disk(file_record: models.File) -> bool:
    try:
        path = file_record.path
        return path is not None and path.exists()
    except (OSError, AttributeError):
        # AttributeError: a file with no job has no path to look at.
        return False


def refresh(files: Iterable[models.File]) -> Dict:
    """Bring ``missing_since`` into line with the disk for these records.

    Returns counts: ``checked``, ``missing`` (absent now), ``newly_missing``
    and ``found_again``. Writes with ``update`` and only where the answer
    changed, so a sweep that finds nothing new writes nothing, and no
    snapshot is scheduled for what is a cache of the disk, not project
    history.
    """
    newly_missing, found_again = [], []
    checked = missing = 0
    for file_record in files:
        checked += 1
        present = _on_disk(file_record)
        if not present:
            missing += 1
        if present and file_record.missing_since is not None:
            found_again.append(file_record.pk)
        elif not present and file_record.missing_since is None:
            newly_missing.append(file_record.pk)
    if newly_missing:
        models.File.objects.filter(pk__in=newly_missing).update(
            missing_since=timezone.now()
        )
    if found_again:
        models.File.objects.filter(pk__in=found_again).update(missing_since=None)
    return {
        "checked": checked,
        "missing": missing,
        "newly_missing": len(newly_missing),
        "found_again": len(found_again),
        "changed": bool(newly_missing or found_again),
    }


def _files_of(**filters):
    return models.File.objects.filter(**filters).select_related("job__project")


def refresh_job(job: models.Job) -> Dict:
    """The files of one job and of its steps."""
    own = _files_of(job=job)
    steps = _files_of(
        job__project=job.project, job__number__startswith=job.number + "."
    )
    return refresh(list(own) + list(steps))


def refresh_project(project: models.Project, force: bool = False) -> Dict:
    """Every file of a project, unless it was swept within the last minute.

    A skipped sweep returns ``{"skipped": True, "changed": False}``.
    """
    now = time.monotonic()
    last = _last_sweep.get(project.pk)
    if not force and last is not None and now - last < PROJECT_SWEEP_INTERVAL:
        return {"skipped": True, "changed": False}
    _last_sweep[project.pk] = now
    started = time.perf_counter()
    result = refresh(_files_of(job__project=project))
    result["skipped"] = False
    result["seconds"] = round(time.perf_counter() - started, 3)
    if result["seconds"] > 2:
        logger.info(
            "Checking %d files of project '%s' took %.1f s",
            result["checked"], project.name, result["seconds"],
        )
    return result


def note_absent(file_record: models.File) -> None:
    """Record that a read of this file has just failed for want of the file."""
    if file_record.missing_since is None:
        models.File.objects.filter(pk=file_record.pk, missing_since=None).update(
            missing_since=timezone.now()
        )
