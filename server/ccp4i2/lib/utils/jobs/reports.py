"""
Job report generation utilities.

Provides access to various job reports: parameters, execution results, diagnostics.
"""

import logging
from pathlib import Path
from xml.etree import ElementTree as ET
from ccp4i2.db import models
from ccp4i2.lib.response import Result
from ..reporting.i2_report import generate_job_report, report_is_failure

logger = logging.getLogger(f"ccp4i2:{__name__}")


def get_job_params_xml(job: models.Job) -> Result[str]:
    """
    Get job parameters XML.

    Returns the job's parameter configuration in XML format, either from
    params.xml (for completed jobs) or input_params.xml (for pending jobs).

    Args:
        job: Job model instance

    Returns:
        Result containing XML string

    Example:
        >>> result = get_job_params_xml(job)
        >>> if result.success:
        ...     with open('output.xml', 'w') as f:
        ...         f.write(result.data)
    """
    try:
        # Determine which file to check first based on status
        if job.status in [models.Job.Status.UNKNOWN, models.Job.Status.PENDING]:
            primary_path = job.directory / "input_params.xml"
            fallback_path = job.directory / "params.xml"
        else:
            primary_path = job.directory / "params.xml"
            fallback_path = job.directory / "input_params.xml"

        # Try primary path
        try:
            with open(primary_path, "r", encoding="UTF-8") as f:
                return Result.ok(f.read())
        except FileNotFoundError:
            pass

        # Try fallback path
        try:
            with open(fallback_path, "r", encoding="UTF-8") as f:
                return Result.ok(f.read())
        except FileNotFoundError:
            return Result.fail(
                f"No params file found for job {job.uuid}",
                details={
                    "tried_paths": [str(primary_path), str(fallback_path)],
                    "job_status": models.Job.Status(job.status).label
                }
            )

    except Exception as err:
        logger.exception("Failed to get params XML for job %s", job.uuid, exc_info=err)
        return Result.fail(
            f"Failed to read params XML: {str(err)}",
            details={"job_id": str(job.uuid), "error_type": type(err).__name__}
        )


def get_job_report_xml(job: models.Job, regenerate: bool = False) -> Result[bytes]:
    """
    Generate and retrieve XML report for a job.

    Creates a comprehensive XML report containing job results, statistics,
    and analysis outcomes. Reports are cached unless regenerate=True.

    Args:
        job: Job model instance
        regenerate: If True, regenerate report even if cached

    Returns:
        Result containing XML bytes

    Example:
        >>> result = get_job_report_xml(job)
        >>> if result.success:
        ...     with open('report.xml', 'wb') as f:
        ...         f.write(result.data)
    """
    try:
        # For pending jobs, return simple status
        if job.status in [models.Job.Status.PENDING, models.Job.Status.UNKNOWN]:
            report_xml = ET.Element("report")
            ET.SubElement(report_xml, "status").text = "PENDING"
            ET.indent(report_xml, space="\t", level=0)
            return Result.ok(ET.tostring(report_xml))

        # For completed/failed jobs
        if job.status in [
            models.Job.Status.FAILED,
            models.Job.Status.UNSATISFACTORY,
            models.Job.Status.INTERRUPTED,
            models.Job.Status.FINISHED,
        ]:
            report_xml_path = job.directory / "report_xml.xml"

            # Use cached report if exists and not regenerating
            if report_xml_path.exists() and not regenerate:
                with open(report_xml_path, "rb") as f:
                    return Result.ok(f.read())

            # Generate new report
            report_xml = generate_job_report(job)
            ET.indent(report_xml, space="\t", level=0)
            xml_bytes = ET.tostring(report_xml)

            # Only cache successful reports (not error/placeholder reports).
            # The failure path marks its own root rather than being recognised
            # by its prose: this used to grep the markup for "No report
            # because", which a task's own report is free to contain.
            is_error_report = report_is_failure(report_xml)

            if not is_error_report:
                with open(report_xml_path, "wb") as f:
                    f.write(xml_bytes)
            elif report_xml_path.exists():
                # A report class is written against the program.xml its
                # wrapper produced at the time, so a newer report class can
                # fail on an older job's output through no fault of the job.
                # The cached copy is a rendering that did work, and only
                # non-error reports are ever cached. Keep it and serve it:
                # replacing a good report with an error message loses the
                # only rendering that job will ever have.
                logger.warning(
                    "Report regeneration for job %s produced an error; "
                    "keeping the cached report", job.uuid,
                )
                with open(report_xml_path, "rb") as f:
                    return Result.ok(f.read())
            # Not cached and not cacheable: serve the failure panel itself. It
            # names the line that raised and still lists the job's files.

            return Result.ok(xml_bytes)

        # For running jobs
        report_xml = generate_job_report(job)
        ET.indent(report_xml, space="\t", level=0)
        return Result.ok(ET.tostring(report_xml))

    except Exception as err:
        logger.exception("Failed to generate report for job %s", job.uuid, exc_info=err)
        return Result.fail(
            f"Failed to generate report: {str(err)}",
            details={"job_id": str(job.uuid), "error_type": type(err).__name__}
        )


def get_job_diagnostic_xml(job: models.Job) -> Result[str]:
    """
    Retrieve diagnostic information as XML.

    Returns detailed diagnostic data generated during job execution,
    including error messages, warnings, and debugging information.

    Args:
        job: Job model instance

    Returns:
        Result containing diagnostic XML string

    Example:
        >>> result = get_job_diagnostic_xml(job)
        >>> if result.success:
        ...     print(result.data)
    """
    try:
        diagnostic_path = job.directory / "diagnostic.xml"

        if not diagnostic_path.exists():
            return Result.fail(
                f"Diagnostic file not found for job {job.uuid}",
                details={
                    "path": str(diagnostic_path),
                    "job_status": models.Job.Status(job.status).label
                }
            )

        with open(diagnostic_path, "r", encoding="UTF-8") as f:
            return Result.ok(f.read())

    except Exception as err:
        logger.exception("Failed to read diagnostic XML for job %s", job.uuid, exc_info=err)
        return Result.fail(
            f"Failed to read diagnostic XML: {str(err)}",
            details={"job_id": str(job.uuid), "error_type": type(err).__name__}
        )


#: Files in a job directory whose endings say why it failed, in the order a
#: reader wants them: the program's log, then what leaked to the streams.
LOG_TAIL_FILES = ("log.txt", "stderr.txt", "stdout.txt")

#: Bounds on a log-tail request. A tail is read to be pasted into an email, so
#: both the number of steps and the width of a line are capped: one MTZ dump
#: or a base64 blob on a single line must not make the report unsendable.
LOG_TAIL_MAX_LINES = 200
LOG_TAIL_MAX_STEPS = 6
LOG_TAIL_MAX_LINE_LENGTH = 400
#: How much of the end of a file is read; a multi-gigabyte log is never loaded.
_LOG_TAIL_READ_BYTES = 256 * 1024


def _tail_of(path: Path, lines: int) -> str:
    """The last ``lines`` non-blank lines of a text file, long lines clipped."""
    size = path.stat().st_size
    with open(path, "rb") as handle:
        if size > _LOG_TAIL_READ_BYTES:
            handle.seek(size - _LOG_TAIL_READ_BYTES)
        text = handle.read().decode("utf-8", errors="replace")
    kept = [line.rstrip() for line in text.splitlines() if line.strip()]
    if size > _LOG_TAIL_READ_BYTES and kept:
        kept = kept[1:]  # the first line read is probably a fragment
    clipped = [
        line if len(line) <= LOG_TAIL_MAX_LINE_LENGTH
        else line[:LOG_TAIL_MAX_LINE_LENGTH] + " [...]"
        for line in kept[-lines:]
    ]
    return "\n".join(clipped)


def get_job_log_tails(job: models.Job, lines: int = 40) -> list:
    """The ends of the logs of a job and of its steps that failed.

    What a developer asks for first when told a job failed, gathered so a
    user can send it without knowing where a job directory is. Returns a
    list, the job itself first and then its failed descendants deepest
    last, of ``{"job", "task", "status", "files": {name: tail}}``; a step
    with no readable log is left out, and at most LOG_TAIL_MAX_STEPS steps
    are returned. Text only, from LOG_TAIL_FILES: never data files.
    """
    lines = max(1, min(int(lines), LOG_TAIL_MAX_LINES))
    failed = (models.Job.Status.FAILED, models.Job.Status.UNSATISFACTORY)
    steps = [job] + sorted(
        models.Job.objects.filter(
            project=job.project,
            number__startswith=job.number + ".",
            status__in=failed,
        ),
        key=lambda step: [int(n) if n.isdigit() else 0
                          for n in step.number.split(".")],
    )
    out = []
    for step in steps:
        files = {}
        for name in LOG_TAIL_FILES:
            path = step.directory / name
            try:
                if path.is_file():
                    tail = _tail_of(path, lines)
                    if tail:
                        files[name] = tail
            except OSError:
                continue
        if files:
            out.append({
                "job": step.number,
                "task": step.task_name,
                "status": models.Job.Status(step.status).label,
                "files": files,
            })
        if len(out) >= LOG_TAIL_MAX_STEPS:
            break
    return out
