"""Keep an on-disk record of each project, so the database can be rebuilt.

Everything CCP4i2 knows about a project's *files* is recoverable from the
project directory: job directories, ``params.xml``, the files themselves. What
is not recoverable is everything the user typed. Annotations, job titles and
comments, evaluations of good and rejected, tags, the project description --
none of that has an on-disk artefact. It lives only in ``db.sqlite3``, and if
that is lost or corrupted it is gone.

The Qt-era CCP4i2 wrote a per-project ``DATABASE.db.xml`` as jobs started and
finished, and kept a list of known project directories outside the database, so
a lost database could be reconstructed. The Django app has had neither. This
module restores both.

The snapshot is the same format the project export already produces and the
project import already reads -- the interchange format that project zips carry
and that legacy project directories on disk already contain. Reusing it means
one recovery path rather than two, and it keys on UUIDs rather than on primary
keys or on the current shape of the models, which is what a file written to be
read back after something went wrong needs.

Writing is driven by signals rather than by calls at each endpoint, so it
catches every write path -- REST, i2run, management commands, the job runner --
including ones that do not exist yet.

**On coalescing.** A single request can touch many rows: saving a task writes a
dozen files, a finishing job writes its outputs. Snapshots are therefore
registered with ``transaction.on_commit`` and de-duplicated per transaction, so
one request produces one write however much it changed. That is coalescing by
transaction, not by wall-clock: there is deliberately no timer anywhere here.
The desktop app runs uvicorn with two workers and the CLI runs in processes that
exit immediately, so there is no long-lived process for a timer to live in, and
an in-process one would be either duplicated or never fire.
"""

import json
import logging
import os
import tempfile
import threading
from contextlib import contextmanager
from pathlib import Path
from typing import Dict, List, Optional
from xml.etree import ElementTree as ET

from django.db import transaction

from .export_project import generate_project_xml_tree
from .models import Project

logger = logging.getLogger(f"ccp4i2:{__name__}")


#: Written at the root of each project directory. The name the export and the
#: import already agree on, and the one legacy project directories carry.
SNAPSHOT_NAME = "DATABASE.db.xml"

#: Where our snapshot goes when the directory already holds a
#: ``DATABASE.db.xml`` we did not write. A project adopted from Qt-era CCP4i2
#: where it lies may still be in use by that program, which reads and
#: rewrites its own file: ours is written beside it, never over it.
SIDE_SNAPSHOT_NAME = "DATABASE.ccp4i2-django.xml"

#: Legacy. Until the side snapshot existed, a foreign snapshot was copied here
#: and then overwritten. Nothing writes this name any more; directories adopted
#: by earlier versions still carry it.
PRESERVED_NAME = "DATABASE.db.xml.pre-ccp4i2-django"

#: Stamped into the header, so a later run can tell our snapshots from one a
#: Qt-era CCP4i2 left in the project directory.
GENERATOR_MARK = "ccp4i2-django"

#: The element as it appears in the file. Recognition matches this rather than
#: the marker alone, which occurs in ordinary directory paths.
GENERATOR_ELEMENT = f"<generator>{GENERATOR_MARK}</generator>"

#: The header is the first thing in the file; no need to read further.
GENERATOR_SEARCH_BYTES = 8192

#: A list of every project directory known to this installation, kept outside
#: the database so that a lost database can be told where to look.
REGISTRY_NAME = "project_directories.json"

#: Set to disable snapshot writing entirely -- for bulk imports, migrations and
#: tests that would otherwise snapshot after every row.
DISABLE_ENV = "CCP4I2_DISABLE_PROJECT_SNAPSHOT"


_state = threading.local()


@contextmanager
def suspended():
    """Suspend snapshot writing for the duration of the block.

    For bulk work -- importing a project zip, migrating a legacy database --
    where the caller will snapshot once at the end rather than after every row.
    """
    previous = getattr(_state, "suspended", False)
    _state.suspended = True
    try:
        yield
    finally:
        _state.suspended = previous


def is_enabled() -> bool:
    if getattr(_state, "suspended", False):
        return False
    return os.environ.get(DISABLE_ENV, "").lower() not in ("1", "true", "yes")


# ---------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------


def is_foreign(directory: Path) -> bool:
    """True when ``directory`` holds a ``DATABASE.db.xml`` we did not write.

    That is the mark of a project some other CCP4i2 made and may still be
    using. Nothing already in such a directory is ours to change: the snapshot
    goes beside the foreign one, and a restore does not rewrite paths.
    """
    main = Path(directory) / SNAPSHOT_NAME
    return main.is_file() and not _was_written_here(main)


def write_target(directory: Path) -> Path:
    """Where this installation writes its snapshot of ``directory``.

    ``DATABASE.db.xml``, unless that name is taken by a file we did not write,
    in which case the side name. Sticky: once a side snapshot exists it stays
    the one written, so there are never two of ours to disagree.
    """
    directory = Path(directory)
    side = directory / SIDE_SNAPSHOT_NAME
    if side.is_file() or is_foreign(directory):
        return side
    return directory / SNAPSHOT_NAME


def readable_snapshot(directory: Path) -> Optional[Path]:
    """The snapshot to read ``directory``'s project from, if it has one.

    Ours when there is one (it records what this installation knew, including
    work done since the project was adopted); otherwise whatever
    ``DATABASE.db.xml`` is there, which is how a Qt-era project first comes in.
    """
    directory = Path(directory)
    for name in (SIDE_SNAPSHOT_NAME, SNAPSHOT_NAME):
        path = directory / name
        if path.is_file():
            return path
    return None


def snapshot_path(project: Project) -> Path:
    """Where ``project``'s snapshot is, or will be, written."""
    return write_target(Path(project.directory))


def write_snapshot(project: Project) -> Optional[Path]:
    """Write ``project``'s snapshot, atomically. Returns the path, or None.

    Never raises. A snapshot is a safety net: failing to write one must not
    fail the operation that triggered it, and a job that has just finished
    should not be reported as failed because its directory is read-only.
    """
    directory = Path(project.directory)
    if not directory.is_dir():
        logger.debug(
            "Not snapshotting project '%s': %s does not exist", project.name, directory
        )
        return None

    target = write_target(directory)

    try:
        root = generate_project_xml_tree(project)
        _carry_unplaced_campaign_rows(target, root)
        header = root.find("ccp4i2_header")
        if header is not None:
            ET.SubElement(header, "generator").text = GENERATOR_MARK
        ET.indent(root, space="  ")
        payload = ET.tostring(root, encoding="utf-8", xml_declaration=True)
        path = _atomic_write_bytes(directory, target.name, payload)
        logger.debug("Wrote project snapshot %s (%d bytes)", path, len(payload))
        return path
    except Exception as err:
        logger.warning(
            "Could not write snapshot for project '%s': %s", project.name, err
        )
        return None


def _carry_unplaced_campaign_rows(previous: Path, root: ET.Element) -> None:
    """Keep campaign rows the database cannot hold yet.

    A member project's snapshot carries its verdicts and its memberships,
    which refer to sites and campaigns that only the *parent's* snapshot
    defines. Restore the member first and those rows have nowhere to go: the
    import skips them, and the snapshot then written from the database would
    be the first snapshot ever to lack them -- the one record of the user's
    verdicts, overwritten by the act of recovering. So a row in the previous
    snapshot whose site or campaign is unknown to the database is copied into
    the new one verbatim, and keeps being copied until the parent is back and
    the member is restored again with replace.
    """
    if not previous.is_file():
        return
    try:
        old = ET.parse(previous).getroot()
    except ET.ParseError:
        return
    from .models import CampaignSite, ProjectGroup

    body = root.find("ccp4i2_body")
    if body is None:
        return

    def carry(table_name, row_name, key, known):
        old_rows = old.findall(f"ccp4i2_body/{table_name}/{row_name}")
        if not old_rows:
            return
        table = body.find(table_name)
        present = {row.get(key) for row in table.findall(row_name)} if table is not None else set()
        for row in old_rows:
            ref = row.get(key)
            if not ref or ref in present or known(ref):
                continue
            if table is None:
                table = ET.SubElement(body, table_name)
            table.append(row)
            present.add(ref)

    carry("siteevaluationTable", "siteevaluation", "siteuuid",
          lambda ref: CampaignSite.objects.filter(uuid=ref).exists())
    carry("campaignmembershipTable", "campaignmembership", "campaignuuid",
          lambda ref: ProjectGroup.objects.filter(uuid=ref).exists())


def _was_written_here(path: Path) -> bool:
    """True if this module wrote ``path`` (it stamps a generator element).

    Matches the whole element, not the marker on its own. A bare substring
    search finds the marker inside any path that happens to contain it -- and
    real project directories do: the first project this was tried on referenced
    ``/Users/.../ccp4i2-djangodbapi/demo_data``, and was consequently mistaken
    for one of ours and would have been overwritten without being preserved.
    """
    try:
        with open(path, "rb") as stream:
            head = stream.read(GENERATOR_SEARCH_BYTES)
    except OSError:
        return False
    return GENERATOR_ELEMENT.encode("utf-8") in head


def _atomic_write_bytes(directory: Path, name: str, payload: bytes) -> Path:
    """Write via a temp file and os.replace, so a reader never sees a partial.

    The desktop app runs two uvicorn workers, so two processes can write the
    same snapshot at once. Both read the same database, so their content agrees
    and last-writer-wins is harmless -- but a half-written file would not be.
    """
    target = directory / name
    handle, temp_name = tempfile.mkstemp(dir=str(directory), prefix=f".{name}-")
    try:
        with os.fdopen(handle, "wb") as stream:
            stream.write(payload)
        os.replace(temp_name, target)
    finally:
        if os.path.exists(temp_name):
            os.unlink(temp_name)
    return target


def _already_scheduled(project_pk) -> bool:
    """True when this transaction has a snapshot pending for ``project_pk``.

    The pending set is Django's own ``run_on_commit`` list rather than one kept
    alongside it. That matters: Django clears that list on rollback as well as
    on commit, so the de-duplication state lives exactly as long as the
    transaction does. A separate set would keep an entry for a transaction that
    rolled back, and the next change to that project would be silently skipped
    -- a safety net with a hole in it that nothing would ever report.

    In autocommit there is no pending list, so every call schedules its own
    write, which is correct: each save is its own transaction.
    """
    for entry in transaction.get_connection().run_on_commit:
        callback = entry[1]
        if getattr(callback, "snapshot_project_pk", None) == project_pk:
            return True
    return False


def schedule_snapshot(project: Optional[Project]) -> None:
    """Arrange for ``project`` to be snapshotted when this transaction commits.

    Repeated calls within one transaction collapse to a single write, so a
    request that touches thirty files still writes once.
    """
    if project is None or not is_enabled():
        return

    project_pk = project.pk
    if _already_scheduled(project_pk):
        return

    def run():
        # Re-read: the instance that triggered this may be stale by commit time,
        # and may have been deleted altogether.
        current = Project.objects.filter(pk=project_pk).first()
        if current is not None:
            write_snapshot(current)
        update_registry()

    run.snapshot_project_pk = project_pk
    transaction.on_commit(run)


# ---------------------------------------------------------------------------
# The registry of known project directories
# ---------------------------------------------------------------------------


def registry_path() -> Path:
    from ..config.preferences import ccp4i2_home

    return ccp4i2_home() / REGISTRY_NAME


def update_registry() -> Optional[Path]:
    """Rewrite the list of known project directories. Never raises.

    A snapshot inside a project directory is only useful if something can find
    the project directory in the first place. With the database gone, this file
    is the only thing that knows where the projects are.
    """
    if not is_enabled():
        return None
    try:
        entries = [
            {
                "uuid": str(project.uuid),
                "name": project.name,
                "directory": str(project.directory),
            }
            for project in Project.objects.all().order_by("name")
        ]
        home = registry_path().parent
        home.mkdir(parents=True, exist_ok=True)
        payload = json.dumps({"projects": entries}, indent=2).encode("utf-8")
        return _atomic_write_bytes(home, REGISTRY_NAME, payload)
    except Exception as err:
        logger.warning("Could not update the project directory registry: %s", err)
        return None


def read_registry() -> List[Dict[str, str]]:
    """The known project directories, or an empty list if there is no registry."""
    try:
        with open(registry_path(), encoding="utf-8") as stream:
            data = json.load(stream)
    except (OSError, json.JSONDecodeError):
        return []
    projects = data.get("projects") if isinstance(data, dict) else None
    return projects if isinstance(projects, list) else []


# ---------------------------------------------------------------------------
# Rebuilding everything at once
# ---------------------------------------------------------------------------


def has_snapshot(project: Project) -> bool:
    """True when this installation has written a snapshot for ``project``.

    A Qt-era ``DATABASE.db.xml`` sitting in the directory does not count: it
    describes whatever that installation knew, which is not necessarily what
    this database holds.
    """
    path = snapshot_path(project)
    return path.is_file() and _was_written_here(path)


def snapshot_status() -> List[Dict]:
    """Per project, whether it is protected and when it was last written."""
    status = []
    for project in Project.objects.all().order_by("name"):
        path = snapshot_path(project)
        exists = path.is_file()
        status.append(
            {
                "id": project.pk,
                "name": project.name,
                "directory": str(project.directory),
                "directory_exists": Path(project.directory).is_dir(),
                "has_snapshot": exists and _was_written_here(path),
                "foreign_snapshot": is_foreign(Path(project.directory)),
                "written": (
                    int(path.stat().st_mtime) if exists else None
                ),
            }
        )
    return status


def snapshot_all_projects(missing_only: bool = False) -> Dict[str, int]:
    """Snapshot every project, and refresh the registry.

    Projects that predate this mechanism never trigger a signal -- a finished,
    dormant project is exactly the kind you most want protected and exactly the
    kind that nothing will touch again -- so there has to be a way to write
    them all out on demand.

    Args:
        missing_only: skip projects this installation has already snapshotted.
            Cheap enough to run on every start-up; use False to refresh all.
    """
    written, skipped, already = 0, 0, 0
    for project in Project.objects.all().order_by("name"):
        if missing_only and has_snapshot(project):
            already += 1
            continue
        if write_snapshot(project) is not None:
            written += 1
        else:
            skipped += 1
    update_registry()
    logger.info(
        "Snapshotted %d project(s); %d already current, %d could not be written",
        written,
        already,
        skipped,
    )
    return {"written": written, "skipped": skipped, "already_current": already}
