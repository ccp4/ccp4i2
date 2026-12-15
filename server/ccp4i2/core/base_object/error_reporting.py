"""Error reporting and validation system for CData objects.

This module implements the CCP4i2-compatible error handling system, providing
error tracking, severity levels, and validation reporting capabilities.
"""

from typing import List, Optional, Dict, Any
from enum import IntEnum
import os
import xml.etree.ElementTree as ET


class Severity(IntEnum):
    """Error severity levels for validation and error reporting."""
    OK = 0
    UNDEFINED = 1
    WARNING = 2
    UNDEFINED_ERROR = 3
    ERROR = 4


# Legacy compatibility constants
SEVERITY_OK = Severity.OK
SEVERITY_UNDEFINED = Severity.UNDEFINED
SEVERITY_WARNING = Severity.WARNING
SEVERITY_UNDEFINED_ERROR = Severity.UNDEFINED_ERROR
SEVERITY_ERROR = Severity.ERROR


class CErrorReport:
    """Error report container for tracking validation errors and warnings.

    CErrorReport holds a list of errors, each containing:
    - klass: The class name where the error occurred
    - code: Error code number (from ERROR_CODES dictionary)
    - details: Additional details about the error
    - name: Object name where error occurred
    - severity: Severity level (0=OK, 1=UNDEFINED, 2=WARNING, 3=UNDEFINED_ERROR, 4=ERROR)

    Example:
        >>> report = CErrorReport()
        >>> report.append("CInt", 101, "Value exceeds maximum", "myInt", Severity.ERROR)
        >>> print(report.maxSeverity())
        4
        >>> print(report.report())
        ERROR in CInt 'myInt': Value exceeds maximum (code 101)
    """

    def __init__(self):
        """Initialize an empty error report."""
        self._errors: List[Dict[str, Any]] = []

    def append(self, klass: str, code: int, details: str, name: str = "",
               severity: int = SEVERITY_ERROR, description: str = "",
               stack: str = ""):
        """Add a single error to the report.

        Args:
            klass: Class name where error occurred
            code: Error code number
            details: what went wrong on *this* occasion --- the specifics
            name: Object name (optional): which parameter the report is about
            severity: Severity level (default: SEVERITY_ERROR)
            description: what this error code means in general, from the
                task's ``ERROR_CODES``. The Diagnostics panel shows it above
                the details, so the reader gets the sentence before the
                specifics.
            stack: a traceback, when there is one. Kept apart from *details*
                so the panel can fold it away.
        """
        self._errors.append({
            'description': description or '',
            'stack': stack or '',
            'class': klass or '',
            'code': code,
            # An unset name must serialise as an empty element, not as the
            # word "None": str(None) is what the panel would otherwise show
            # as the parameter this report is about.
            'details': details or '',
            'name': '' if name is None else name,
            'severity': severity
        })

    def extend(self, other: 'CErrorReport'):
        """Merge another error report into this one.

        Args:
            other: Another CErrorReport to merge
        """
        if isinstance(other, CErrorReport):
            self._errors.extend(other._errors)

    def downgrade_to_warnings(self):
        """Downgrade all errors with severity > WARNING to WARNING.

        This is used when child validation errors should not block execution
        because the parent object is optional and not set.
        """
        for error in self._errors:
            if error['severity'] > SEVERITY_WARNING:
                error['severity'] = SEVERITY_WARNING

    def count(self, cls=None, code=None) -> int:
        """Return the number of errors in this report.

        Args:
            cls: Optional class filter (legacy Qt API compatibility)
            code: Optional error code filter

        Returns:
            Number of errors matching the filters (or all errors if no filters)
        """
        if cls is None and code is None:
            return len(self._errors)

        # Filter errors by cls and/or code
        count = 0
        for error in self._errors:
            if code is not None and error.get('code') != code:
                continue
            # cls parameter is ignored in Qt-free implementation
            # (it was used to filter by plugin class in Qt version)
            count += 1
        return count

    def maxSeverity(self) -> int:
        """Return the maximum severity level of all errors.

        Returns:
            Maximum severity (0-4), or SEVERITY_OK if no errors
        """
        if not self._errors:
            return SEVERITY_OK
        return max(error['severity'] for error in self._errors)

    def report(self, severity_threshold: int = SEVERITY_WARNING) -> str:
        """Generate a formatted report of errors at or above severity threshold.

        Args:
            severity_threshold: Minimum severity to include (default: WARNING)

        Returns:
            Formatted error report string
        """
        if not self._errors:
            return "No errors"

        lines = []
        severity_names = {
            SEVERITY_OK: "OK",
            SEVERITY_UNDEFINED: "UNDEFINED",
            SEVERITY_WARNING: "WARNING",
            SEVERITY_UNDEFINED_ERROR: "UNDEFINED_ERROR",
            SEVERITY_ERROR: "ERROR"
        }

        for error in self._errors:
            if error['severity'] >= severity_threshold:
                severity_name = severity_names.get(error['severity'], "UNKNOWN")
                name_part = f" '{error['name']}'" if error['name'] else ""
                lines.append(
                    f"{severity_name} in {error['class']}{name_part}: "
                    f"{error['details']} (code {error['code']})"
                )

        return "\n".join(lines) if lines else f"No errors at or above severity {severity_threshold}"

    def __str__(self) -> str:
        """Return a string representation of the error report.

        Returns:
            Formatted error report
        """
        return self.report(SEVERITY_WARNING)

    def __bool__(self) -> bool:
        """Return True if there are errors with severity >= WARNING.

        Returns:
            True if there are warnings or errors
        """
        return self.maxSeverity() >= SEVERITY_WARNING

    def __len__(self) -> int:
        """Return the number of errors.

        Returns:
            Number of errors
        """
        return self.count()

    def getErrors(self) -> List[Dict[str, Any]]:
        """Get the list of all errors.

        Returns:
            List of error dictionaries
        """
        return self._errors.copy()

    def clear(self):
        """Clear all errors from the report."""
        self._errors.clear()

    def getEtree(self) -> ET.Element:
        """Serialize error report to an XML ElementTree element.

        Creates an XML structure compatible with CCP4i2 diagnostic.xml format.

        Returns:
            ET.Element: Root 'errorReportList' element containing 'errorReport' children

        Example output:
            <errorReportList>
                <errorReport>
                    <class>CInt</class>
                    <code>101</code>
                    <details>Value out of range</details>
                    <name>myInt</name>
                    <severity>4</severity>
                </errorReport>
            </errorReportList>
        """
        severity_names = {
            SEVERITY_OK: "OK",
            SEVERITY_UNDEFINED: "UNDEFINED",
            SEVERITY_WARNING: "WARNING",
            SEVERITY_UNDEFINED_ERROR: "UNDEFINED_ERROR",
            SEVERITY_ERROR: "ERROR"
        }

        root = ET.Element("errorReportList")

        for error in self._errors:
            error_elem = ET.SubElement(root, "errorReport")

            # Add class element
            class_elem = ET.SubElement(error_elem, "class")
            class_elem.text = str(error.get('class', ''))

            # Add code element
            code_elem = ET.SubElement(error_elem, "code")
            code_elem.text = str(error.get('code', 0))

            # Add details element
            details_elem = ET.SubElement(error_elem, "details")
            details_elem.text = str(error.get('details', ''))

            # Add name element
            name_elem = ET.SubElement(error_elem, "name")
            name_elem.text = str(error.get('name', ''))

            # What the code means in general, and the traceback, when known.
            # Both are optional: emitted only when there is something to say,
            # so a reader is never shown an empty heading over nothing.
            if error.get('description'):
                description_elem = ET.SubElement(error_elem, "description")
                description_elem.text = str(error['description'])

            if error.get('stack'):
                stack_elem = ET.SubElement(error_elem, "stack")
                stack_elem.text = str(error['stack'])

            # Add severity element (both as number and name)
            severity = error.get('severity', SEVERITY_OK)
            severity_elem = ET.SubElement(error_elem, "severity")
            severity_elem.text = str(severity)

            severity_name_elem = ET.SubElement(error_elem, "severityName")
            severity_name_elem.text = severity_names.get(severity, "UNKNOWN")

        return root

    # ========================================================================
    # Legacy CCP4i2 Compatibility
    # ========================================================================

    @property
    def _reports(self):
        """Legacy compatibility: Alias for _errors.

        Old CCP4i2 code expects _reports instead of _errors.
        """
        return self._errors

    def get_broken_files(self) -> List[str]:
        """Get list of file names that have errors (legacy CCP4i2 API).

        This method provides backward compatibility with legacy plugins that
        expect checkInputData() to return a list of broken file names.

        Returns:
            List of file names that have validation errors
        """
        broken_files = []
        for error in self._errors:
            if error.get('name') and error.get('name') not in broken_files:
                broken_files.append(error['name'])
        return broken_files

    def __contains__(self, item: str) -> bool:
        """Check if a file name has errors (legacy compatibility).

        Allows legacy code to use: if 'XYZIN' in error_report

        Args:
            item: File name to check

        Returns:
            True if the file name has validation errors
        """
        return item in self.get_broken_files()

    def __iter__(self):
        """Iterate over broken file names (legacy compatibility).

        Allows legacy code to use: for filename in error_report

        Returns:
            Iterator over broken file names
        """
        return iter(self.get_broken_files())

    def entries(self) -> List[Dict[str, Any]]:
        """The individual reports, in the order they were made.

        A shallow copy of the list, so callers can iterate while the report is
        still being added to.
        """
        return list(self._errors)

    @staticmethod
    def _identity(error: Dict[str, Any]):
        return (error.get('class'), error.get('code'),
                error.get('name'), error.get('details'))

    def absorb(self, other: 'CErrorReport', label: str,
               severity_threshold: int = SEVERITY_WARNING,
               downgrade: bool = False) -> int:
        """Take *other*'s causes as one's own, each named for where it came from.

        A pipeline that reports only "child step failed" tells the user which
        step broke but never why. Absorbing the child's report puts the actual
        cause in the parent's diagnostics, tagged with *label* --- the subjob's
        working-directory name --- so the reader can see the path from the job
        they ran down to the program that broke.

        Paths accumulate rather than nest: a cause that already reads
        ``job_4/XYZIN`` becomes ``job_1/job_4/XYZIN`` one level up, so an
        arbitrarily deep pipeline still yields a flat list.

        Args:
            other: the subjob's report.
            label: how to name the subjob, e.g. ``job_2``.
            severity_threshold: entries below this are left behind.
            downgrade: cap what is taken at WARNING. Used when the absorbing
                job went on to succeed: the child's failure is still shown,
                but it does not mark a finished job as failed. Severity only
                ever moves down, so a warning stays a warning however many
                levels it travels.

        Returns:
            How many entries were taken.
        """
        if not isinstance(other, CErrorReport) or not label:
            return 0
        seen = {self._identity(e) for e in self._errors}
        taken = 0
        for error in other._errors:
            if error.get('severity', SEVERITY_ERROR) < severity_threshold:
                continue
            merged = dict(error)
            merged['fromSubjob'] = True
            if downgrade and merged.get('severity', SEVERITY_ERROR) > SEVERITY_WARNING:
                merged['severity'] = SEVERITY_WARNING
            name = str(merged.get('name') or '')
            merged['name'] = f"{label}/{name}" if name else label
            identity = self._identity(merged)
            if identity in seen:
                continue
            seen.add(identity)
            self._errors.append(merged)
            taken += 1
        return taken

    def remove(self, item: str):
        """Remove all errors for a specific file name (legacy compatibility).

        Allows legacy code to use: error_report.remove('XYZIN')

        Args:
            item: File name to remove errors for
        """
        self._errors = [e for e in self._errors if e.get('name') != item]


class CException(CErrorReport, Exception):
    """Exception class that combines CErrorReport functionality with Python exceptions.

    This allows errors to be both raised as exceptions and tracked in error reports.

    Example:
        >>> exc = CException("CInt", 101, "Value out of range", "myInt", Severity.ERROR)
        >>> raise exc
    """

    def __init__(self, klass: str = "", code: int = 0, details: str = "",
                 name: str = "", severity: int = SEVERITY_ERROR):
        """Initialize exception with error details.

        Args:
            klass: Class name where error occurred
            code: Error code number
            details: Error description
            name: Object name
            severity: Severity level
        """
        CErrorReport.__init__(self)
        Exception.__init__(self, details)

        if klass or code or details:
            self.append(klass, code, details, name, severity)


def write_diagnostic_xml(report: "CErrorReport", directory) -> Optional[str]:
    """Write *report* as ``diagnostic.xml`` in *directory*.

    Every job that fails writes one of these in its own working directory ---
    subjobs included. A pipeline used to leave a single diagnostic.xml at the
    top, so the one thing the user needed (which step broke, and why) was the
    one thing not on disk.

    Never raises: a job that is already failing must not fail again over its
    own diagnostics.

    Returns:
        The path written, or None if it could not be written.
    """
    import logging

    try:
        path = os.path.join(str(directory), "diagnostic.xml")
        etree = report.getEtree()
        ET.indent(etree, space="\t", level=0)
        with open(path, "wb") as f:
            f.write(ET.tostring(etree, encoding="utf-8"))
        return path
    except Exception as err:
        logging.getLogger(__name__).warning(f"Failed to write diagnostic.xml: {err}")
        return None


def append_diagnostic_xml(report: "CErrorReport", directory) -> Optional[str]:
    """Add *report*'s entries to the ``diagnostic.xml`` in *directory*,
    writing a new one when there is none.

    For a cause that arrives after the job has written its own file, or
    instead of it: the worker stopping a job at its time limit, say. The
    existing entries are kept, so a subjob's reasons are not lost under the
    worker's. Never raises.

    Returns:
        The path written, or None if it could not be written.
    """
    import logging

    path = os.path.join(str(directory), "diagnostic.xml")
    if not os.path.isfile(path):
        return write_diagnostic_xml(report, directory)
    try:
        root = ET.parse(path).getroot()
        for entry in report.getEtree():
            root.append(entry)
        ET.indent(root, space="\t", level=0)
        with open(path, "wb") as f:
            f.write(ET.tostring(root, encoding="utf-8"))
        return path
    except Exception as err:
        logging.getLogger(__name__).warning(f"Failed to append to diagnostic.xml: {err}")
        return write_diagnostic_xml(report, directory)
