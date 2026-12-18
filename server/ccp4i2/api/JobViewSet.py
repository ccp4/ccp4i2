"""
CCP4X Job Management API ViewSet

This module provides a comprehensive REST API for managing CCP4 crystallographic computing jobs
within the CCP4i2 Django application. It handles job lifecycle operations including creation,
execution, monitoring, cloning, and export functionality.

The JobViewSet follows Django REST Framework patterns and integrates with the CCP4 task management
system to provide a robust interface for computational crystallography workflows.

Classes:
    JobViewSet: Main REST API viewset for job operations

Dependencies:
    - Django REST Framework for API structure
    - CCP4i2 core libraries for crystallographic computing
    - XML processing for job parameters and reports
    - Subprocess management for job execution

Author: CCP4i2 Development Team
License: CCP4 License
Version: Compatible with CCP4i2 and Django 4.2+

    - Supports distributed file storage
    - Handles container-based job execution
    - Includes proper error handling for cloud environments
"""

import datetime
import json
import logging
import os
import sys
import tempfile
from pathlib import Path

from django.core.exceptions import ValidationError
from xml.etree import ElementTree as ET

from django.http import FileResponse, Http404, JsonResponse
from pytz import timezone
from rest_framework.decorators import action
from rest_framework.parsers import FormParser, JSONParser, MultiPartParser
from rest_framework.permissions import IsAuthenticated
from rest_framework.response import Response
from rest_framework.viewsets import ModelViewSet

from ccp4i2.core import CCP4ErrorHandling
from ccp4i2.core.tasks import locate_def_xml

from ..db import models
from ..db.export_project import export_project_to_zip
from ..lib.response import api_error, api_success
from ..lib.utils.containers.json_encoder import CCP4i2JsonEncoder
from ..lib.utils.containers.validate import getEtree
from ..lib.utils.files.digest import digest_param_file
from ..lib.utils.files.upload_param import upload_file_param
from ..lib.utils.files.staged_upload import StagedUploadError
from ..lib.utils.helpers.object_method import object_method
from ..lib.utils.helpers.plugin_method import plugin_method as call_plugin_method
from ..lib.utils.jobs.clone import clone_job
from ..lib.utils.jobs.i2run import (
    i2run_ccp4_setup,
    i2run_command_line,
    i2run_environment,
)
from ..lib.utils.jobs.preview import preview_job
from ..lib.utils.navigation.dependencies import (
    delete_job_and_dependents,
    delete_multiple_jobs_and_dependents,
    find_bulk_dependent_jobs,
    find_dependent_jobs,
    imported_files_at_stake,
)
from ..lib.utils.navigation.what_next import get_what_next
from ..lib.utils.parameters.load_xml import load_nested_xml
from ..lib.utils.parameters.set_input_by_context import set_input_by_context_job
from ..lib.utils.plugins.get_plugin import get_job_plugin
from . import serializers

logger = logging.getLogger(f"ccp4i2:{__name__}")


def _delete_imported_files_flag(value) -> bool:
    """Whether a delete should take the job's imported files with it.

    Absent means no: like Qt-i2, deleting a job keeps the files it imported
    unless the user asks otherwise (issue #587).
    """
    if isinstance(value, bool):
        return value
    return str(value or "").lower() in ("1", "true", "yes")


#: Statuses a job may be started from. Anything else -- running, queued,
#: finished, failed -- is refused with the reason, never silently accepted
#: (a re-run of a failed job did nothing on Materia, 2026-09-27; the right
#: move is to clone it, and the response says so).
RUNNABLE_JOB_STATUSES = frozenset({models.Job.Status.PENDING, models.Job.Status.UNKNOWN})


def _not_runnable(job):
    if job.status in RUNNABLE_JOB_STATUSES:
        return None
    # An interactive task's Run opens (or reopens) its session, and a job with
    # an open session is RUNNING: open_session already refuses what must be
    # refused (a queued job, or one running under a real process).
    from ..lib.utils.jobs.interactive import is_interactive_job
    if is_interactive_job(job):
        return None
    label = job.get_status_display().lower()
    if job.status in models.TERMINAL_JOB_STATUSES:
        advice = "clone it and run the clone"
    elif job.status == models.Job.Status.RUNNING_REMOTELY:
        advice = "reconcile it (reconcile_dispatch) instead"
    else:
        advice = "wait for it, or cancel it first"
    return {"error": "job_not_runnable", "status": job.status,
            "reason": f"job {job.number} is {label}; {advice}"}

class JobViewSet(ModelViewSet):
    """
    Django REST Framework ViewSet for managing CCP4 crystallographic computing jobs.

    This ViewSet provides comprehensive job management functionality including:
    - Standard CRUD operations (list, create, retrieve, update, delete)
    - Job execution and monitoring
    - Parameter management and validation
    - File handling and export
    - Job cloning and dependency tracking
    - XML report generation


    Attributes:
        queryset (QuerySet): All Job model instances
        serializer_class (JobSerializer): Serializer for Job model
        parser_classes (list): Supported content parsers for requests
        filterset_fields (list): Fields available for filtering

    API Endpoints:
        Standard REST endpoints:
        - GET /api/jobs/ - List all jobs
        - POST /api/jobs/ - Create new job
        - GET /api/jobs/{id}/ - Retrieve specific job
        - PUT /api/jobs/{id}/ - Update job
        - DELETE /api/jobs/{id}/ - Delete job and dependencies

        Custom action endpoints:
        - GET /api/jobs/{id}/what_next/ - Get suggested next steps
        - POST /api/jobs/{id}/set_context_job/ - Set context for job input
        - POST /api/jobs/{id}/object_method/ - Execute method on job object
        - GET /api/jobs/{id}/params_xml/ - Get job parameters as XML
        - GET /api/jobs/{id}/report_xml/ - Get job report as XML
        - GET /api/jobs/{id}/dependent_jobs/ - Get jobs that depend on this job
        - POST /api/jobs/{id}/clone/ - Clone an existing job
        - POST /api/jobs/{id}/run/ - Execute a job
        - GET /api/jobs/{id}/container/ - Get job container data
        - GET /api/jobs/{id}/diagnostic_xml/ - Get diagnostic information
        - GET /api/jobs/{id}/digest/ - Get file digest information
        - GET /api/jobs/{id}/i2run_command/ - Get command line for job execution
        - GET /api/jobs/{id}/digest_param_file/ - Digest specific parameter file
        - GET /api/jobs/{id}/def_xml/ - Get job definition XML
        - GET /api/jobs/{id}/validation/ - Validate job parameters
        - POST /api/jobs/{id}/set_parameter/ - Set job parameter
        - POST /api/jobs/{id}/upload_file_param/ - Upload file parameter
        - POST /api/jobs/{id}/preview/ - Preview job with external viewer
        - GET /api/jobs/{id}/files/ - Get files associated with job
        - GET /api/jobs/{id}/export_job/ - Export job as ZIP archive

        - Jobs execute in container environments
        - Subprocess execution adapted for container constraints
        - Error handling includes cloud-specific scenarios
        - Export functionality supports blob storage integration

    Security Notes:
        - All endpoints require appropriate authentication
        - File operations validate paths to prevent directory traversal
        - Subprocess execution uses secure parameter validation
        - Sensitive data is masked in logs

    Example Usage:
        ```python
        # Get job report
        GET /api/jobs/123/report_xml/

        # Clone a job
        POST /api/jobs/123/clone/

        # Run a job
        POST /api/jobs/123/run/

        # Export job data
        GET /api/jobs/123/export_job/
        ```
    """

    # Prefetch the KPI reverse-FKs so JobSerializer's float_values /
    # char_values method fields don't N+1 on list/detail endpoints.
    queryset = models.Job.objects.all().prefetch_related(
        "float_values", "char_values"
    )
    serializer_class = serializers.JobSerializer
    parser_classes = [FormParser, MultiPartParser, JSONParser]
    filterset_fields = ["project"]
    permission_classes = [IsAuthenticated]

    def get_queryset(self):
        # Manual ?project= / ?project__uuid= / ?task_name= / ?status= / ?parent=
        # filtering. The DjangoFilterBackend is
        # NOT active (a second REST_FRAMEWORK block in settings.py drops
        # DEFAULT_FILTER_BACKENDS), so filterset_fields=["project"] is inert and
        # `jobs/?project=<pk>` would otherwise return jobs across ALL projects —
        # which made scene job+param resolution pick a job-number-1 from the wrong
        # project. Mirror FileViewSet's own manual get_queryset filtering.
        queryset = super().get_queryset()
        project = self.request.query_params.get("project")
        if project is not None:
            queryset = queryset.filter(project_id=project)
        project_uuid = self.request.query_params.get("project__uuid")
        if project_uuid is not None:
            queryset = queryset.filter(project__uuid=project_uuid)
        # The remaining filters are additive with the two above. Without them a
        # caller asking for "the pandda_campaign jobs" got the whole table
        # (180k rows on a production instance) and had to filter client-side.
        task_name = self.request.query_params.get("task_name")
        if task_name is not None:
            queryset = queryset.filter(task_name=task_name)
        status = self.request.query_params.get("status")
        if status is not None:
            try:
                queryset = queryset.filter(status=int(status))
            except ValueError:
                queryset = queryset.none()
        parent = self.request.query_params.get("parent")
        if parent is not None:
            # ?parent=null (or "none") selects top-level jobs; otherwise a job id.
            if parent.lower() in ("null", "none", ""):
                queryset = queryset.filter(parent__isnull=True)
            else:
                try:
                    queryset = queryset.filter(parent_id=int(parent))
                except ValueError:
                    queryset = queryset.none()
        return queryset

    def destroy(self, request, *args, **kwargs):
        """
        Delete a job and all its dependent jobs.

        This method safely removes a job and all jobs that depend on it,
        maintaining data integrity across the project hierarchy.

        Args:
            request (Request): HTTP request object
            *args: Variable length argument list
            **kwargs: Arbitrary keyword arguments

        Returns:
            Response: Success response with status message

        Raises:
            Http404: If the job is not found

        Example:
            DELETE /api/jobs/123/
            DELETE /api/jobs/123/?delete_imported_files=true

            - Ensures proper cleanup of container-based job artifacts
            - Files the job imported are kept (the job stays as a file
              holder) unless ``delete_imported_files`` is true, in which case
              they go too, with every job that used them.
        """
        delete_imported_files = _delete_imported_files_flag(
            request.query_params.get("delete_imported_files")
        )
        try:
            instance = self.get_object()
            logger.warning("Deleting job %s", instance)
            delete_job_and_dependents(instance, delete_imported_files)
            # Note: Adding response body to prevent JavaScript network error
            # when response has no body content
            return api_success({"deleted": True})
        except Http404:
            return api_error("Job not found", status=404)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def what_next(self, request, pk=None):
        """
        Get suggested next steps for workflow continuation.

        Analyzes the current job state and provides recommendations for
        subsequent analysis steps based on CCP4 crystallographic workflows.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job

        Returns:
            JsonResponse: Dictionary containing suggested next steps

        Response Format:
            {
                "status": "Success",
                "suggestions": [
                    {
                        "task_name": "refmac5",
                        "description": "Refinement with Refmac5",
                        "priority": "high"
                    }
                ]
            }

        Example:
            GET /api/jobs/123/what_next/
        """
        try:
            job = models.Job.objects.get(id=pk)
            what_next_data = get_what_next(job)
            return api_success(what_next_data)
        except ValueError as err:
            logging.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=400)
        except models.Job.DoesNotExist as err:
            logging.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=404)
        except Exception as err:
            logging.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.JobSerializer,
    )
    def set_context_job(self, request, pk=None):
        """
        Set context job for automatic input parameter configuration.

        Links the current job to a context job, automatically configuring
        input parameters based on the context job's output files.

        Args:
            request (Request): HTTP request with JSON body containing:
                - context_job_uuid (str): UUID of the context job
            pk (int): Primary key of the target job

        Returns:
            JsonResponse: Updated job data or error message

        Request Body:
            {
                "context_job_uuid": "550e8400-e29b-41d4-a716-446655440000"
            }

        Response Format:
            {
                "status": "Success",
                "new_job": {<serialized job data>}
            }

        Example:
            POST /api/jobs/123/set_context_job/
            {
                "context_job_uuid": "550e8400-e29b-41d4-a716-446655440000"
            }
        """
        try:
            job = models.Job.objects.get(id=pk)
            form_data = json.loads(request.body.decode("utf-8"))
            context_job_uuid = form_data["context_job_uuid"]
            set_input_by_context_job(str(job.uuid), context_job_uuid)
            serializer = serializers.JobSerializer(job)
            return api_success({"new_job": serializer.data})
        except CCP4ErrorHandling.CException as err:
            error_tree = getEtree(err)
            ET.indent(error_tree, " ")
            return api_error(ET.tostring(error_tree).decode("utf-8"), status=400)
        except models.Job.DoesNotExist as err:
            logging.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=404)
        except Exception as err:
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.JobSerializer,
    )
    def object_method(self, request, pk=None):
        """
        Execute a method on a job object within the CCP4 framework.

        Provides dynamic access to CCP4 job object methods for advanced
        parameter manipulation and data extraction.

        Args:
            request (Request): HTTP request with JSON body containing:
                - object_path (str): Path to the target object
                - method_name (str): Name of method to execute
                - args (list, optional): Method arguments
                - kwargs (dict, optional): Method keyword arguments
            pk (int): Primary key of the job

        Returns:
            JsonResponse: Method execution result or error

        Request Body:
            {
                "object_path": "inputData.XYZIN",
                "method_name": "getFileName",
                "args": [],
                "kwargs": {}
            }

        Response Format:
            {
                "status": "Success",
                "result": <method return value>
            }

        Example:
            POST /api/jobs/123/object_method/

        Security Notes:
            - Method execution is sandboxed within CCP4 framework
            - Only CCP4-defined methods are accessible
        """
        form_data = json.loads(request.body.decode("utf-8"))
        job = models.Job.objects.get(id=pk)
        object_path = form_data["object_path"]
        method_name = form_data["method_name"]
        args = form_data.get("args", [])
        kwargs = form_data.get("kwargs", {})
        try:
            result = object_method(job, object_path, method_name, args, kwargs)
            logger.debug("result %s", result)
            return api_success({"result": result})
        except CCP4ErrorHandling.CException as err:
            error_tree = getEtree(err)
            logger.debug("error_tree %s", error_tree)
            ET.indent(error_tree, " ")
            return api_error(ET.tostring(error_tree).decode("utf-8"), status=400)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.JobSerializer,
    )
    def plugin_method(self, request, pk=None):
        """
        Execute a method on a job's CPluginScript instance.

        Provides dynamic access to CPluginScript methods for server-side
        computation (e.g., calling external binaries, parameter derivation).

        Request Body:
            {
                "method_name": "compute_anomalous_scattering",
                "args": [],
                "kwargs": {"atom_type": "SE", "wavelength": 0.9793}
            }

        Response:
            {"status": "Success", "data": {"result": <method return value>}}
        """
        form_data = json.loads(request.body.decode("utf-8"))
        job = models.Job.objects.get(id=pk)
        method_name = form_data["method_name"]
        args = form_data.get("args", [])
        kwargs = form_data.get("kwargs", {})
        try:
            result = call_plugin_method(job, method_name, args, kwargs)
            logger.debug("plugin_method result %s", result)
            return api_success({"result": result})
        except CCP4ErrorHandling.CException as err:
            error_tree = getEtree(err)
            ET.indent(error_tree, " ")
            return api_error(ET.tostring(error_tree).decode("utf-8"), status=400)
        except (AttributeError, RuntimeError) as err:
            return api_error(str(err), status=400)
        except models.Job.DoesNotExist as err:
            return api_error(str(err), status=404)
        except Exception as err:
            logger.exception("plugin_method error", exc_info=err)
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["get", "put"],
        serializer_class=serializers.JobSerializer,
    )
    def params_xml(self, request, pk=None):
        """
        Retrieve or update job parameters as XML document.

        GET: Returns the job's parameter configuration in XML format, either from
        params.xml (for completed jobs) or input_params.xml (for pending jobs).

        PUT: Updates the job's input_params.xml with the provided XML content.
        Only allowed for jobs in PENDING status.

        Uses the unified utility from ccp4i2.lib.utils.jobs.reports for
        consistent behavior with CLI commands.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job

        Returns:
            Response: XML content or error message

        Response Format (GET):
            {
                "status": "Success",
                "xml": "<xml>...</xml>"
            }

        Response Format (PUT):
            {
                "status": "Success",
                "message": "Parameters saved successfully"
            }

        File Priority (GET):
            1. params.xml (for running/completed jobs)
            2. input_params.xml (fallback for pending jobs)

        Example:
            GET /api/jobs/123/params_xml/
            PUT /api/jobs/123/params_xml/  (body: {"xml": "<CCP4i2_body>...</CCP4i2_body>"})

        Architecture:
            - Uses get_job_params_xml() utility for GET
            - Direct file write for PUT (validation via CPluginScript planned)
            - Shared with get_job_report --type params command
            - Consistent file path logic and error handling
        """
        try:
            the_job = models.Job.objects.get(id=pk)

            if request.method == "PUT":
                return self._put_params_xml(request, the_job)

            # GET request - use unified utility
            from ..lib.utils.jobs.reports import get_job_params_xml

            result = get_job_params_xml(the_job)

            if result.success:
                return api_success({"xml": result.data})
            else:
                return api_error(result.error, status=404)

        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(f"Job not found: {str(err)}", status=404)
        except Exception as err:
            logger.exception("Unexpected error getting params XML for job %s", pk, exc_info=err)
            return api_error(f"Unexpected error: {str(err)}", status=500)

    def _put_params_xml(self, request, job):
        """
        Handle PUT request to update job's input_params.xml.

        Only allowed for jobs in PENDING status. Validates the XML is well-formed
        before saving.

        Args:
            request: HTTP request with JSON body containing 'xml' key
            job: Job model instance

        Returns:
            Response with success/error status
        """
        import xml.etree.ElementTree as ET

        # Check job status - only allow editing pending jobs
        if job.status not in [models.Job.Status.UNKNOWN, models.Job.Status.PENDING]:
            return api_error(
                f"Cannot modify parameters on job with status '{job.get_status_display()}'. "
                f"Only PENDING jobs can be edited.",
                status=400,
                details={
                    "job_id": str(job.uuid),
                    "job_status": job.status,
                    "allowed_statuses": ["UNKNOWN", "PENDING"]
                }
            )

        try:
            # Parse request body
            body = json.loads(request.body.decode("utf-8"))
            xml_content = body.get("xml")

            if not xml_content:
                return api_error("Missing 'xml' field in request body", status=400)

            # Validate XML is well-formed
            try:
                ET.fromstring(xml_content)
            except ET.ParseError as e:
                return api_error(
                    f"Invalid XML: {str(e)}",
                    status=400,
                    details={"parse_error": str(e)}
                )

            # Write to input_params.xml
            input_params_file = job.directory / "input_params.xml"
            logger.info("Saving params XML to %s for job %s", input_params_file, job.uuid)

            with open(input_params_file, "w", encoding="utf-8") as f:
                f.write(xml_content)

            logger.info("Successfully saved params XML to %s", input_params_file)
            return api_success({
                "message": "Parameters saved successfully",
                "file": str(input_params_file)
            })

        except json.JSONDecodeError as e:
            return api_error(f"Invalid JSON in request body: {str(e)}", status=400)
        except IOError as e:
            logger.exception("Failed to write params XML for job %s", job.uuid)
            return api_error(f"Failed to write file: {str(e)}", status=500)
        except Exception as e:
            logger.exception("Unexpected error saving params XML for job %s", job.uuid)
            return api_error(f"Unexpected error: {str(e)}", status=500)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def report_xml(self, request, pk=None):
        """
        Generate and retrieve XML report for a job.

        Creates a comprehensive XML report containing job results, statistics,
        and analysis outcomes. Reports are cached for performance and regenerated
        as needed based on job status.

        Uses the unified utility from ccp4i2.lib.utils.jobs.reports for
        consistent behavior with CLI commands.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job

        Returns:
            Response: XML report content with cache headers

        Response Format:
            {
                "status": "Success",
                "xml": b"<report>...</report>"
            }

        Report Content:
            - Job execution statistics
            - Result quality metrics
            - Output file summaries
            - Error/warning messages
            - Crystallographic statistics (if applicable)

        Caching Strategy:
            - Generated reports cached to report_xml.xml
            - Cache invalidated on job status changes
            - No-cache headers for real-time updates

        Example:
            GET /api/jobs/123/report_xml/

        Architecture:
            - Uses get_job_report_xml() utility
            - Shared with get_job_report --type report command
            - Consistent caching logic and report generation
        """
        try:
            the_job = models.Job.objects.get(id=pk)

            # Use unified utility
            from ..lib.utils.jobs.reports import get_job_report_xml

            # Check if regeneration requested
            regenerate = request.GET.get('regenerate', 'false').lower() == 'true'

            result = get_job_report_xml(the_job, regenerate=regenerate)

            if result.success:
                response = api_success({"xml": result.data})
                # Add no-cache headers for real-time updates
                response["Cache-Control"] = "no-store, no-cache, must-revalidate, max-age=0"
                response["Pragma"] = "no-cache"
                response["Expires"] = "0"
                return response
            else:
                error_status = 404 if "not found" in result.error.lower() else 500
                return api_error(result.error, status=error_status)

        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(f"Job not found: {str(err)}", status=404)
        except Exception as err:
            logger.exception("Unexpected error getting report XML for job %s", pk, exc_info=err)
            return api_error(f"Unexpected error: {str(err)}", status=500)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.JobSerializer,
    )
    def regenerate_report(self, request, pk=None):
        """
        Force regeneration of the job's report XML.

        Deletes any cached report and regenerates it from scratch. This is useful
        when report generation logic has been updated or when the cached report
        may be stale or corrupted.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job

        Returns:
            Response: Success status with regenerated report XML

        Response Format:
            {
                "status": "Success",
                "data": {
                    "regenerated": true,
                    "xml": "<report>...</report>"
                }
            }

        Example:
            POST /api/jobs/123/regenerate_report/
        """
        try:
            the_job = models.Job.objects.get(id=pk)

            # Use unified utility with regenerate=True
            from ..lib.utils.jobs.reports import get_job_report_xml

            result = get_job_report_xml(the_job, regenerate=True)

            if result.success:
                response = api_success({
                    "regenerated": True,
                    "xml": result.data
                })
                # Add no-cache headers
                response["Cache-Control"] = "no-store, no-cache, must-revalidate, max-age=0"
                response["Pragma"] = "no-cache"
                response["Expires"] = "0"
                return response
            else:
                error_status = 404 if "not found" in result.error.lower() else 500
                return api_error(result.error, status=error_status)

        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(f"Job not found: {str(err)}", status=404)
        except Exception as err:
            logger.exception("Unexpected error regenerating report for job %s", pk, exc_info=err)
            return api_error(f"Unexpected error: {str(err)}", status=500)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def dependent_jobs(self, request, pk=None):
        """
        Retrieve jobs that depend on the specified job.

        Returns a list of jobs that use outputs from the current job as inputs,
        enabling dependency tracking and impact analysis for job modifications.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job

        Returns:
            Response: Serialized list of dependent jobs

        Response Format:
            [
                {
                    "id": 456,
                    "title": "Refinement Job",
                    "task_name": "refmac5",
                    "status": "FINISHED",
                    ...
                }
            ]

        Use Cases:
            - Impact analysis before job deletion
            - Workflow visualization
            - Dependency validation

        Example:
            GET /api/jobs/123/dependent_jobs/
            GET /api/jobs/123/dependent_jobs/?delete_imported_files=true

        Jobs that only used a file this job imported count only with
        ``delete_imported_files``, matching what DELETE would remove.
        """
        follow_imports = _delete_imported_files_flag(
            request.query_params.get("delete_imported_files")
        )
        try:
            the_job = models.Job.objects.get(id=pk)
            dependent_jobs = find_dependent_jobs(
                the_job, follow_imported_files=follow_imports
            )
            # Re-fetch through the prefetched queryset so JobSerializer's
            # float_values / char_values don't N+1 over the dependency chain.
            dep_ids = [j.id for j in dependent_jobs]
            dep_map = {j.id: j for j in self.get_queryset().filter(id__in=dep_ids)}
            ordered = [dep_map[i] for i in dep_ids if i in dep_map]
            serializer = serializers.JobSerializer(ordered, many=True)
            # DRF standard for list endpoints - return array directly
            return Response(serializer.data)
        except (ValueError, models.Job.DoesNotExist) as err:
            logging.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=404)

    @action(
        detail=False,
        methods=["post"],
    )
    def bulk_dependent_jobs(self, request):
        """
        For a list of job IDs, return the union of all their dependents
        that aren't in the selection (jobs that would additionally be deleted).

        POST /api/jobs/bulk_dependent_jobs/
        Body: {"job_ids": [1, 2, 3], "delete_imported_files": false}
        """
        job_ids = request.data.get("job_ids", [])
        if not job_ids:
            return api_error("No job IDs provided", status=400)
        delete_imported_files = _delete_imported_files_flag(
            request.data.get("delete_imported_files")
        )

        try:
            bulk_info = find_bulk_dependent_jobs(job_ids, delete_imported_files)
            # Re-fetch through prefetched queryset so JobSerializer's
            # float_values / char_values don't N+1 across the bulk set.
            all_ids = (
                [j.id for j in bulk_info["selected_jobs"]]
                + [j.id for j in bulk_info["additional_dependents"]]
            )
            qs_map = {j.id: j for j in self.get_queryset().filter(id__in=all_ids)}
            sel = [qs_map[j.id] for j in bulk_info["selected_jobs"] if j.id in qs_map]
            add = [qs_map[j.id] for j in bulk_info["additional_dependents"] if j.id in qs_map]
            return api_success({
                "selected_jobs": serializers.JobSerializer(sel, many=True).data,
                "additional_dependents": serializers.JobSerializer(add, many=True).data,
                "total_to_delete": len(bulk_info["all_jobs_to_delete"]),
                "has_active_dependents": bulk_info["has_active_dependents"],
            })
        except Exception as err:
            logger.exception("Error computing bulk dependencies")
            return api_error(str(err), status=500)

    @action(
        detail=False,
        methods=["post"],
    )
    def bulk_delete(self, request):
        """
        Delete multiple jobs and all their dependents.

        POST /api/jobs/bulk_delete/
        Body: {"job_ids": [1, 2, 3], "delete_imported_files": false}

        Files the jobs imported are kept unless ``delete_imported_files``.
        """
        job_ids = request.data.get("job_ids", [])
        if not job_ids:
            return api_error("No job IDs provided", status=400)
        delete_imported_files = _delete_imported_files_flag(
            request.data.get("delete_imported_files")
        )

        try:
            jobs_before = models.Job.objects.count()
            delete_multiple_jobs_and_dependents(job_ids, delete_imported_files)
            jobs_after = models.Job.objects.count()
            deleted_count = jobs_before - jobs_after
            return api_success({"deleted": True, "count": deleted_count})
        except Exception as err:
            logger.exception("Error during bulk delete")
            return api_error(str(err), status=500)

    @action(
        detail=False,
        methods=["post"],
    )
    def delete_preview(self, request):
        """
        What deleting some jobs would remove, both ways the user can choose.

        POST /api/jobs/delete_preview/
        Body: {"job_ids": [1, 2, 3]}

        Response data:
            selected_jobs: the jobs asked for
            imported_files: files those jobs (or the jobs that would go with
                them) imported, each with the jobs outside the selection
                that used it. Empty means there is no choice to offer.
            keep_imported_files / delete_imported_files: for each choice,
                {additional_dependents, total_to_delete,
                 has_active_dependents}. Keeping spares the jobs that only
                used an imported file.
        """
        job_ids = request.data.get("job_ids", [])
        if not job_ids:
            return api_error("No job IDs provided", status=400)

        try:
            plans = {
                flag: find_bulk_dependent_jobs(job_ids, flag)
                for flag in (False, True)
            }
            all_ids = {
                j.id
                for plan in plans.values()
                for j in plan["all_jobs_to_delete"]
            }
            qs_map = {j.id: j for j in self.get_queryset().filter(id__in=all_ids)}

            def serialise(jobs):
                return serializers.JobSerializer(
                    [qs_map[j.id] for j in jobs if j.id in qs_map], many=True
                ).data

            def choice(plan):
                return {
                    "additional_dependents": serialise(plan["additional_dependents"]),
                    "total_to_delete": len(plan["all_jobs_to_delete"]),
                    "has_active_dependents": plan["has_active_dependents"],
                }

            return api_success({
                "selected_jobs": serialise(plans[True]["selected_jobs"]),
                "imported_files": imported_files_at_stake(
                    plans[True]["all_jobs_to_delete"],
                    plans[True]["selected_jobs"],
                ),
                "keep_imported_files": choice(plans[False]),
                "delete_imported_files": choice(plans[True]),
            })
        except Exception as err:
            logger.exception("Error computing delete preview")
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.JobSerializer,
    )
    def clone(self, request, pk=None):
        """
        Create a copy of an existing job with identical parameters.

        Clones a job including all input parameters, allowing users to rerun
        analyses with modifications or create variations of successful workflows.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job to clone

        Returns:
            Response: Serialized data of the newly created job

        Response Format:
            {
                "id": 789,
                "uuid": "new-uuid-here",
                "title": "Copy of Original Job",
                "task_name": "same_task",
                "status": "PENDING",
                ...
            }

        Cloning Process:
            1. Copy job configuration and parameters
            2. Generate new UUID and job number
            3. Reset status to PENDING
            4. Preserve input file references
            5. Clear output data

        Example:
            POST /api/jobs/123/clone/

            - Preserves file references without duplication
        """
        try:
            old_job_id = models.Job.objects.get(id=pk).uuid
            result = clone_job(old_job_id)

            if result.success:
                serializer = serializers.JobSerializer(result.data)
                # DRF standard for create - return serializer data directly
                return Response(serializer.data, status=201)
            else:
                return result.to_response(error_status=400)

        except models.Job.DoesNotExist as err:
            logging.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=404)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.JobSerializer,
    )
    def apply_next(self, request, pk=None):
        """Make the job one of this job's judgement next steps describes.

        POST jobs/<id>/apply_next/ {"index": i}: a follow-on job of the
        step's task, or for a rerun step a clone of this job, with the step's
        inputs set (references to this job's task pinned to this job). The
        new job is left pending, with what was and was not set.
        """
        from ..lib.utils.jobs.apply_next import ApplyNextError, apply_next

        try:
            the_job = models.Job.objects.get(id=pk)
            body = json.loads(request.body.decode("utf-8") or "{}")
            outcome = apply_next(the_job, int(body.get("index", -1)))
            outcome["job"] = serializers.JobSerializer(outcome["job"]).data
            return api_success(outcome)
        except models.Job.DoesNotExist:
            return api_error("Job not found", status=404)
        except (ApplyNextError, ValueError) as err:
            return api_error(str(err), status=400)
        except Exception as err:
            logger.exception("apply_next failed for job %s", pk, exc_info=err)
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.JobSerializer,
    )
    def run(self, request, pk=None):
        """
        Execute a job using environment-appropriate backend.

        Automatically adapts to deployment context:
        - Local Mode: Executes job via subprocess (laptop/development)
        - a registered remote target (a deployment's own, e.g. a job queue)

        The target is the deployment's CCP4I2_JOB_TARGET (default "local");
        see docs/run-target-dispatch.md.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job to execute

        Returns:
            Response: Updated job data with appropriate status

        Example:
            POST /api/jobs/123/run/

        Settings:
            CCP4I2_JOB_TARGET: name of the run target (default "local")
            CCP4I2_RUN_TARGETS: name -> class map the deployment registered
            CCP4: Path to CCP4 installation (for the local target)
        """
        try:
            from ..lib.utils.jobs.context_run import run_job_context_aware

            job = models.Job.objects.get(id=pk)
            refusal = _not_runnable(job)
            if refusal:
                return Response(refusal, status=409)

            # Execute job using context-aware backend
            result = run_job_context_aware(job)

            if result["success"]:
                serializer = serializers.JobSerializer(result["data"])
                # DRF standard - return serializer data directly
                return Response(serializer.data)
            else:
                return api_error(result["error"], status=result["status"])

        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=404)
        except Exception as err:
            logger.exception("Unexpected error running job %s", pk, exc_info=err)
            return api_error(f"Unexpected error: {str(err)}", status=500)

    @action(detail=True, methods=["get"])
    def pandda_resolution(self, request, pk=None):
        """What resolution this pandda_campaign job would be processed at.

        GET /api/jobs/123/pandda_resolution/

        PanDDA processes a dataset at the WORST resolution among its
        comparators, and takes comparators regardless of resolution until it
        has ``max_shell_datasets`` of them. So a campaign with fewer datasets
        than that is processed at the resolution of its worst crystal, however
        good the rest are, and nothing says so until the run is over. This
        reports it before anyone pays for one.

        Reads each dataset's MTZ header -- a few milliseconds per file.
        Completeness is not reported: an MTZ header does not carry it.
        """
        import gemmi

        from ..wrappers.pandda_campaign.script import pandda_invocation

        try:
            job = models.Job.objects.get(id=pk)
        except models.Job.DoesNotExist as err:
            return api_error(str(err), status=404)

        params = self._pandda_dataset_files(job)
        datasets = []
        for dtag, path in params:
            resolution = None
            try:
                if path and Path(path).is_file():
                    resolution = round(gemmi.read_mtz_file(str(path)).resolution_high(), 2)
            except Exception:      # noqa: BLE001 - an unreadable file reports nothing
                resolution = None
            datasets.append({"dtag": dtag, "resolution": resolution})

        resolutions = [d["resolution"] for d in datasets if d["resolution"]]
        max_shell = pandda_invocation.MAX_SHELL_DATASETS
        shell, dragged = pandda_invocation.shell_resolution(resolutions, max_shell)
        return api_success({
            "datasets": datasets,
            "best": min(resolutions) if resolutions else None,
            "worst": max(resolutions) if resolutions else None,
            "processing": shell,
            "dragged_by_comparator_floor": dragged,
            "max_shell_datasets": max_shell,
        })

    @staticmethod
    def _pandda_dataset_files(job):
        """``(dtag, hklin path)`` for each dataset in a pandda_campaign job."""
        from xml.etree import ElementTree

        path = Path(job.directory) / "input_params.xml"
        if not path.is_file():
            return []
        try:
            root = ElementTree.parse(path).getroot()
        except ElementTree.ParseError:
            return []
        out = []
        for item in root.iter("CPanddaDataset"):
            dtag = item.findtext("DTAG") or ""
            hklin = item.find("HKLIN")
            if hklin is None:
                continue
            project = hklin.findtext("project")
            base = hklin.findtext("baseName")
            rel = hklin.findtext("relPath") or ""
            if not (project and base):
                continue
            try:
                directory = models.Project.objects.get(uuid=project).directory
            except (models.Project.DoesNotExist, ValidationError):
                continue
            out.append((dtag, str(Path(directory) / rel / base)))
        return out

    @action(detail=True, methods=["post"])
    def reconcile_dispatch(self, request, pk=None):
        """
        Reconcile a job whose program runs on a program run target.

        POST /api/jobs/123/reconcile_dispatch/

        Idempotent: asks the target how the run is doing and acts on the
        answer (docs/run-target-dispatch.md). A job that is not running
        remotely, or has no dispatch record, is left alone and says so.
        """
        from ..lib.utils.jobs.dispatch_record import reconcile
        try:
            job = models.Job.objects.get(id=pk)
        except models.Job.DoesNotExist as err:
            return api_error(str(err), status=404)
        result = reconcile(job)
        job.refresh_from_db()
        return api_success({**result, "job": serializers.JobSerializer(job).data})

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.JobSerializer,
    )
    def run_local(self, request, pk=None):
        """
        Execute a job locally regardless of environment configuration.

        Forces the local target even when the deployment's job target is remote, useful for:
        - Tasks requiring direct filesystem access
        - Interactive or GUI-based tasks
        - Tasks with specific local dependencies
        - Development and debugging scenarios

        This endpoint bypasses the automatic environment detection and
        always executes jobs via subprocess on the current machine.

        Args:
            request (Request): HTTP request object with optional JSON body:
                - synchronous (bool): If True, blocks until job completes.
                    Default is False (returns immediately after starting).
            pk (int): Primary key of the job to execute

        Returns:
            Response: Updated job data with appropriate status.
            When synchronous=True, returns the final job state after completion.

        Request Body (optional):
            {
                "synchronous": true
            }

        Example:
            # Asynchronous (default) - returns immediately
            POST /api/jobs/123/run_local/

            # Synchronous - blocks until job completes
            POST /api/jobs/123/run_local/
            {"synchronous": true}

        Note:
            - Requires CCP4 installation on local machine
            - May not work in pure container environments
            - Frontend can selectively use this for specific task types
            - Synchronous mode is useful for scripting and automation
        """
        try:
            from ..lib.utils.jobs.context_run import (
                run_job_context_aware,
                can_run_local,
                ccp4_available,
            )

            job = models.Job.objects.get(id=pk)
            refusal = _not_runnable(job)
            if refusal:
                return Response(refusal, status=409)

            # Parse request body: synchronous, and an optional on_unavailable hint
            # ("queue" => fall back to async dispatch instead of being told no).
            synchronous = False
            on_unavailable = None
            if request.body:
                try:
                    body_data = json.loads(request.body.decode("utf-8"))
                    synchronous = body_data.get("synchronous", False)
                    on_unavailable = body_data.get("on_unavailable")
                except (json.JSONDecodeError, UnicodeDecodeError):
                    pass  # Use defaults if body is invalid

            # Pre-flight feasibility: the client *requests* local execution, but the
            # server decides whether it is actually possible here. A task that needs
            # a CCP4 binary cannot run inline on a CCP4-free server.
            if not can_run_local(job.task_name):
                if on_unavailable == "queue":
                    # Caller opted into async fallback: dispatch via the normal
                    # (environment-determined) execution path rather than forcing local.
                    logger.info(
                        "Local execution not possible for job %s (task=%s, no CCP4); "
                        "caller requested queue fallback",
                        job.id, job.task_name,
                    )
                    result = run_job_context_aware(job, synchronous=False)
                    if result["success"]:
                        return Response(
                            {"disposition": "queued",
                             "reason": "local execution unavailable; dispatched asynchronously",
                             "job": serializers.JobSerializer(result["data"]).data},
                            status=202,
                        )
                    return api_error(result["error"], status=result["status"])

                # Default: notify and let the caller decide what to do.
                logger.info(
                    "Refusing local execution for job %s: task=%s needs CCP4, none on this server",
                    job.id, job.task_name,
                )
                return Response(
                    {"error": "local_execution_unavailable",
                     "task": job.task_name,
                     "reason": (f"task '{job.task_name}' requires a CCP4 installation, "
                                "which is not present on this server"),
                     "ccp4_available": ccp4_available(),
                     "async_available": True},
                    status=409,
                )

            logger.info(
                "Forcing local execution for job %s (uuid=%s, task=%s, synchronous=%s)",
                job.id,
                job.uuid,
                job.task_name,
                synchronous,
            )

            # Execute job with forced local mode
            result = run_job_context_aware(job, force_local=True, synchronous=synchronous)

            if result["success"]:
                serializer = serializers.JobSerializer(result["data"])
                # DRF standard - return serializer data directly
                return Response(serializer.data)
            else:
                return api_error(result["error"], status=result["status"])

        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=404)
        except Exception as err:
            logger.exception(
                "Unexpected error running job locally %s", pk, exc_info=err
            )
            return api_error(f"Unexpected error: {str(err)}", status=500)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def container(self, request, pk=None):
        """
        Retrieve job container data as JSON.

        Returns the CCP4 container object data in JSON format, providing
        access to the complete job configuration and runtime information.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job

        Returns:
            Response: JSON representation of job container

        Response Format:
            {
                "status": "Success",
                "result": {
                    "inputData": {...},
                    "outputData": {...},
                    "controlParameters": {...}
                }
            }

        Container Data:
            - Input data definitions and values
            - Output data specifications
            - Control parameters and settings
            - Task-specific configuration

        Example:
            GET /api/jobs/123/container/
        """
        try:
            the_job = models.Job.objects.get(id=pk)

            # Modern approach: Use CPluginScript architecture
            # get_job_plugin automatically creates a dbHandler for file path resolution
            plugin = get_job_plugin(the_job)

            # Serialize container to JSON using modern encoder
            container_json = json.dumps(
                plugin.container,
                cls=CCP4i2JsonEncoder
            )

            return api_success({"result": json.loads(container_json)})

        except models.Job.DoesNotExist as err:
            logger.exception("Job %s not found", pk, exc_info=err)
            return api_error("Job not found", status=404)
        except FileNotFoundError as err:
            logger.exception(
                "Failed to find parameters for job %s",
                pk,
                exc_info=err,
            )
            return api_error("Job parameters not found", status=404)
        except Exception as err:
            logger.exception(
                "Failed to get container for job %s",
                pk,
                exc_info=err,
            )
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def parameters(self, request, pk=None):
        """The job's parameters, one line each: what an agent sets them from.

        GET /api/jobs/123/parameters/?section=inputData&only_set=1&query=ncs
        Each entry: path (for set_parameter, after "<task>.container."),
        class, label, tip, set, value, required, choices, default, file_type.
        The container endpoint has everything; this has what is needed.
        """
        from ..agent.parameters import summarise

        try:
            the_job = models.Job.objects.get(id=pk)
            plugin = get_job_plugin(the_job)  # held: the container dies with it
            sections = request.GET.getlist("section") or None  # None: every section the task declares
            result = summarise(
                plugin.container,
                sections=tuple(sections) if sections else None,
                only_set=request.GET.get("only_set") in ("1", "true", "True"),
                query=request.GET.get("query") or None,
            )
            return api_success({"task_name": the_job.task_name, "parameters": result})
        except models.Job.DoesNotExist:
            return api_error("Job not found", status=404)
        except Exception as err:
            logger.exception("Failed to summarise parameters for job %s", pk, exc_info=err)
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def judgement(self, request, pk=None):
        """The task's judgement applied to this job: did it work, and what next.

        Reads the results the task's ``<task>.agent.yaml`` names from the
        job's files and KPIs, and returns the first verdict that holds
        (docs/agentic-knowledge.md). ``outcome`` is null when the task has no
        judgement written; a draft judgement says so in ``note``.
        """
        from ..agent.judgement import judge, judge_finished, load, pin_references

        try:
            the_job = models.Job.objects.get(id=pk)
            kpis = {
                item.key.name: item.value
                for item in models.JobFloatValue.objects.filter(job=the_job).select_related("key")
            }
            kpis.update({
                item.key.name: item.value
                for item in models.JobCharValue.objects.filter(job=the_job).select_related("key")
            })
            if (the_job.status in (models.Job.Status.UNKNOWN, models.Job.Status.PENDING)
                    and load(the_job.task_name) is not None):
                # Nothing has been written to judge, and the rules would read
                # the absence as a result ("empty: no sequence was recorded").
                # What a pending job lacks is its validation's to say.
                return api_success({
                    "task": the_job.task_name, "outcome": None,
                    "status": the_job.get_status_display(),
                    "note": (f"Job {the_job.number} has not run: a job is judged once it "
                             "has ended. Until then its validation says what it lacks."),
                })
            finished = the_job.status in (models.Job.Status.FINISHED, models.Job.Status.FAILED,
                                          models.Job.Status.UNSATISFACTORY,
                                          models.Job.Status.INTERRUPTED)
            if finished:
                # judged once, kept in the job as judgement.json until the
                # judgement itself changes
                verdict = judge_finished(the_job.task_name, the_job.directory, kpis=kpis)
            else:
                verdict = judge(the_job.task_name, the_job.directory, kpis=kpis)
            verdict = dict(verdict, next=pin_references(verdict.get("next") or [],
                                                        the_job.task_name, the_job.number))
            verdict["status"] = the_job.get_status_display()
            return api_success(verdict)
        except models.Job.DoesNotExist:
            return api_error("Job not found", status=404)
        except Exception as err:
            logger.exception("Failed to judge job %s", pk, exc_info=err)
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def diagnostic_xml(self, request, pk=None):
        """
        Retrieve diagnostic information as XML.

        Returns detailed diagnostic data generated during job execution,
        including error messages, warnings, and debugging information.

        Uses the unified utility from ccp4i2.lib.utils.jobs.reports for
        consistent behavior with CLI commands.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job

        Returns:
            Response: XML diagnostic content or error message

        Response Format:
            {
                "status": "Success",
                "xml": "<diagnostic>...</diagnostic>"
            }

        Diagnostic Content:
            - Execution errors and warnings
            - Resource usage statistics
            - Input validation results
            - Program-specific debug information

        Example:
            GET /api/jobs/123/diagnostic_xml/

        Note:
            Diagnostic files are created during job execution and may not
            exist for jobs that haven't run or failed early.

        Architecture:
            - Uses get_job_diagnostic_xml() utility
            - Shared with get_job_report --type diagnostic command
            - Consistent error handling
        """
        try:
            the_job = models.Job.objects.get(id=pk)

            # Use unified utility
            from ..lib.utils.jobs.reports import get_job_diagnostic_xml

            result = get_job_diagnostic_xml(the_job)

            if result.success:
                return api_success({"xml": result.data})
            else:
                return api_error(result.error, status=404)

        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(f"Job not found: {str(err)}", status=404)
        except Exception as err:
            logger.exception("Unexpected error getting diagnostic XML for job %s", pk, exc_info=err)
            return api_error(f"Unexpected error: {str(err)}", status=500)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def digest(self, request, pk=None):
        """
        Generate digest information for a specific object path.

        Creates a summary digest of data at the specified object path,
        providing quick access to key information without full data retrieval.

        Args:
            request (Request): HTTP request with query parameters:
                - object_path (str): Path to the object to digest
            pk (int): Primary key of the job

        Returns:
            Response: Digest information dictionary

        Query Parameters:
            - object_path: CCP4 object path (e.g., "inputData.XYZIN")

        Example:
            GET /api/jobs/123/digest/?object_path=inputData.XYZIN
        """
        try:
            the_job = models.Job.objects.get(id=pk)
            object_path = request.GET.get("object_path", "")
            # Strip trailing slash if present (but don't strip last character otherwise)
            if object_path.endswith("/"):
                object_path = object_path[:-1]
            logger.info("Digesting file %s", object_path)
            response_dict = digest_param_file(the_job, object_path)
            return api_success(response_dict)
        except (ValueError, models.Job.DoesNotExist) as err:
            logging.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=400)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def i2run_command(self, request, pk=None):
        """
        Generate command line equivalent for job execution.

        Returns the i2run command that would execute this job from the
        command line, useful for debugging and external execution.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job

        Returns:
            Response: Command string or error message

        Response Format:
            {
                "success": true,
                "data": {
                    "command": "task_name --project_name proj --PARAM ...",
                    "command_line": "ccp4-python -m ccp4i2.cli.i2run task_name ...",
                    "working_directory": "/path/to/server" | null,
                    "environment": {"CCP4I2_PROJECTS_DIR": "/path"},
                    "ccp4_setup": "/path/to/ccp4/bin/ccp4.setup-sh" | null,
                    "platform": "darwin"
                }
            }

        ``command`` is the argument list alone (what i2run itself parses);
        ``command_line`` is the whole thing, ready to paste into a terminal.
        ``working_directory`` is where it has to be run from, or null when it
        runs from anywhere.

        ``environment`` is the variables this server runs with that a fresh
        terminal would not have, ``ccp4_setup`` the script to source first
        (null on Windows, which has none), and ``platform`` is
        ``sys.platform`` so the client can quote for the right shell. A client
        should render all of it, in that order, and display ``command_line``
        last: a command run without ``environment`` can address a different
        database and give no sign of it.

        Example:
            GET /api/jobs/123/i2run_command/
        """
        try:
            the_job = models.Job.objects.get(id=pk)
            working_directory, arguments, command_line = i2run_command_line(
                the_job
            )
            if not command_line:
                # No container means no parameters to render, and a command
                # with none is worse than an error: it looks runnable.
                return api_error(
                    f"Could not read the parameters of job {the_job.number} "
                    f"({the_job.task_name}), so there is no i2run command to show.",
                    status=400,
                )
            return api_success(
                {
                    "command": arguments,
                    "command_line": command_line,
                    "working_directory": (
                        str(working_directory) if working_directory else None
                    ),
                    # What this server runs with that a terminal will not.
                    # Without these the command can address a different
                    # database entirely and look like it worked.
                    "environment": i2run_environment(),
                    "ccp4_setup": i2run_ccp4_setup(),
                    # So the client can quote for the right shell.
                    "platform": sys.platform,
                }
            )
        except (ValueError, models.Job.DoesNotExist) as err:
            logging.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=400)
        except Exception as err:
            # Rendering walks the whole parameter container, so a task with an
            # awkward parameter can raise anything. A 400 carrying the reason
            # beats a 500 the UI can only report as "failed".
            logging.exception("Failed to build i2run command for job %s", pk, exc_info=err)
            return api_error(f"Could not build the i2run command: {err}", status=400)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def digest_param_file(self, request, pk=None):
        """
        Generate digest for a specific parameter file.

        Creates a digest summary of a file parameter, automatically determining
        whether it's an input or output file based on job associations.

        Args:
            request (Request): HTTP request with query parameters:
                - job_param_name (str): Name of the job parameter
            pk (int): Primary key of the job

        Returns:
            Response: File digest information

        Response Format:
            {
                "status": "Success",
                "digest": {
                    "file_type": "PDB",
                    "content_summary": "...",
                    "statistics": {...}
                }
            }

        Example:
            GET /api/jobs/123/digest_param_file/?job_param_name=XYZIN
        """
        job_param_name = request.GET.get("job_param_name")
        object_path = job_param_name[:-1]
        try:
            the_job = models.Job.objects.get(id=pk)
            the_file = models.File.objects.get(
                job=the_job, job_param_name=job_param_name[:-1]
            )
            imports = models.FileImport.objects.filter(file=the_file)
            is_import = imports.count() > 0
            if is_import:
                object_path = f"{the_job.task_name}.inputData.{job_param_name[:-1]}"
            else:
                object_path = f"{the_job.task_name}.outputData.{job_param_name[:-1]}"
            response_dict = digest_param_file(the_job, object_path)
            return api_success({"digest": response_dict})
        except (ValueError, models.Job.DoesNotExist) as err:
            logging.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=400)
        except Exception as err:
            logging.exception(
                "Failed to digest file %s %s", pk, object_path, exc_info=err
            )
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def def_xml(self, request, pk=None):
        """
        Retrieve task definition XML for the job.

        Returns the CCP4 task definition XML that defines the structure
        and parameters for the job's computational task.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job

        Returns:
            Response: Unpacked XML task definition

        Response Format:
            {
                "status": "Success",
                "xml": b"<task_definition>...</task_definition>"
            }

        XML Content:
            - Task parameter definitions
            - Input/output specifications
            - Validation rules
            - GUI layout information

        Example:
            GET /api/jobs/123/def_xml/
        """
        try:
            the_job = models.Job.objects.get(id=pk)
            def_xml_path = locate_def_xml(the_job.task_name)
            with open(def_xml_path, "r") as def_xml_file:
                def_xml = def_xml_file.read()
                packedXML = ET.fromstring(def_xml)
                unpackedXML = load_nested_xml(packedXML)
                ET.indent(unpackedXML, " ")
                return api_success({"xml": ET.tostring(unpackedXML).decode("utf-8")})
        except (ValueError, models.Job.DoesNotExist) as err:
            logging.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=400)
        except FileNotFoundError as err:
            logger.exception(
                "Failed to find file %s",
                def_xml_path,
                exc_info=err,
            )
            return api_error(str(err), status=404)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def validation(self, request, pk=None):
        """
        Validate job parameters and return error report.

        Performs comprehensive validation of job parameters against
        task requirements and returns detailed error information in XML format.

        Uses the unified CPluginScript architecture for proper container
        hierarchy and consistent behavior with CLI validation commands.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job

        Returns:
            Response: XML validation error report

        Response Format:
            {
                "status": "Success",
                "xml": b"<error_report>...</error_report>"
            }

        Validation Checks:
            - Required parameter validation
            - Data type verification
            - File existence checks
            - Parameter dependency validation
            - Value range verification

        Error Report Structure:
            - Parameter-specific errors
            - Severity levels (error, warning, info)
            - Suggested corrections
            - Dependency conflict details

        Example:
            GET /api/jobs/123/validation/

        Architecture:
            - Uses CPluginScript + dbHandler for proper context
            - Shared with validate_job management command
            - Uses new CErrorReport.getErrors() API
            - Consistent Result[T] pattern for error handling
        """
        try:
            the_job = models.Job.objects.get(id=pk)

            # Use unified utility (CPluginScript architecture)
            from ..lib.utils.jobs.validate import validate_job

            result = validate_job(the_job)

            if result.success:
                error_etree = result.data
                # Remove stack traces from output (too verbose for API)
                stack_elements = error_etree.findall(".//stack")
                for stack_element in stack_elements:
                    parent = error_etree.find(f".//*[stack='{stack_element}']/..")
                    if parent is not None:
                        parent.remove(stack_element)

                ET.indent(error_etree, " ")
                return api_success({"xml": ET.tostring(error_etree).decode("utf-8")})
            else:
                return api_error(result.error, status=400, details=result.error_details)

        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(f"Job not found: {str(err)}", status=404)
        except Exception as err:
            logger.exception(
                "Unexpected error validating job %s", pk, exc_info=err
            )
            return api_error(f"Unexpected error: {str(err)}", status=500)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def directory(self, request, pk=None):
        """
        List this job's own directory tree.

        GET /api/jobs/123/directory/

        Same node shape as ``projects/<id>/directory``, rooted at the job
        rather than the project, because that is what the job's Directory
        tab shows. The project-wide listing had to walk every job to deliver
        one, which on a campaign parent with a PanDDA job (a directory per
        dataset) is thousands of entries per poll.

        GET /api/jobs/123/directory/?path=<relative> lists one folder of the
        job; ?search=<term> searches it by name (see ``browse``).
        """
        from ..lib.utils.navigation.list_project import browse, job_directory, list_job

        try:
            result = browse(job_directory(pk), request.GET)
            if result is None:
                result = list_job(pk)
        except models.Job.DoesNotExist as err:
            return api_error(f"Job not found: {err}", status=404)
        except ValueError as err:
            return api_error(str(err), status=400)
        try:
            return JsonResponse({"status": "Success", "container": result})
        except TypeError as err:
            logger.exception("Failed encoding listing of job %s", pk, exc_info=err)
            return JsonResponse({"status": "Failed", "container": {"Reason": "TypeError"}})

    @action(
        detail=True,
        methods=["get"],
        url_path="run_time_validation",
        serializer_class=serializers.JobSerializer,
    )
    def run_time_validation(self, request, pk=None):
        """
        Run-time validation including heavier pre-flight checks.

        Like validation/ but also runs expensive checks that plugins
        define in runTimeValidity() (e.g. monomer dictionary coverage).
        Called by the run-confirmation dialog, not on every parameter edit.

        Example:
            GET /api/jobs/123/run_time_validation/
        """
        try:
            the_job = models.Job.objects.get(id=pk)

            from ..lib.utils.jobs.validate import validate_job_run_time

            result = validate_job_run_time(the_job)

            if result.success:
                error_etree = result.data
                stack_elements = error_etree.findall(".//stack")
                for stack_element in stack_elements:
                    parent = error_etree.find(f".//*[stack='{stack_element}']/..")
                    if parent is not None:
                        parent.remove(stack_element)

                ET.indent(error_etree, " ")
                return api_success({"xml": ET.tostring(error_etree).decode("utf-8")})
            else:
                return api_error(result.error, status=400, details=result.error_details)

        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(f"Job not found: {str(err)}", status=404)
        except Exception as err:
            logger.exception(
                "Unexpected error in run-time validation for job %s", pk, exc_info=err
            )
            return api_error(f"Unexpected error: {str(err)}", status=500)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.JobSerializer,
    )
    def set_parameter(self, request, pk=None):
        """
        Set a parameter value in the job's input configuration.

        Updates a specific parameter in the job's input_params.xml file,
        allowing dynamic modification of job configuration before execution.

        Uses the unified CPluginScript architecture for proper database
        synchronization and consistent behavior with CLI commands.

        Args:
            request (Request): HTTP request with JSON body containing:
                - object_path (str): Path to the parameter to modify
                - value (any): New value for the parameter
            pk (int): Primary key of the job

        Returns:
            JsonResponse: Status and updated parameter information

        Request Body:
            {
                "object_path": "inputData.XYZIN.fileName",
                "value": "/path/to/new/file.pdb"
            }

        Response Format (the contract's envelope, docs/CCP4I2_SERVICE_CONTRACT.md):
            {
                "success": true,
                "data": {
                    "path": "inputData.XYZIN",
                    "value": {...},
                    "object_type": "CPdbDataFile",
                    "file_path": "/path/to/file.pdb",
                    "db_file_id": "uuid",
                    "base_name": "file.pdb"
                }
            }
            or {"success": false, "error": "...", "details": {...}} with 400
            (a value the parameter cannot take; a file input given a string
            that is not an absolute path), 404 (no such job).

        Example:
            POST /api/jobs/123/set_parameter/

        Security Notes:
            - Parameter paths validated against task definition
            - File paths checked for security violations
            - Type checking enforced for parameter values

        Architecture:
            - Uses CPluginScript + dbHandler for proper DB sync
            - Shared with set_job_parameter management command
            - Consistent Result[T] pattern for error handling
        """
        try:
            form_data = json.loads(request.body.decode("utf-8"))
            job = models.Job.objects.get(id=pk)
            object_path = form_data["object_path"]
            value = form_data["value"]

            # Use unified utility (CPluginScript architecture)
            from ..lib.utils.parameters.set_param import set_parameter as set_job_param

            result = set_job_param(job, object_path, value)

            if result.success:
                return api_success(result.data)
            else:
                return api_error(result.error, status=400, details=result.error_details)

        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(f"Job not found: {str(err)}", status=404)
        except Exception as err:
            logger.exception("Unexpected error setting parameter for job %s", pk, exc_info=err)
            return api_error(f"Unexpected error: {str(err)}", status=500)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.JobSerializer,
    )
    def add_list_item(self, request, pk=None):
        """
        Append an item to a list parameter of a pending job, as the
        interface's "add" button does, optionally setting some of its fields.

        Request body: {"object_path": "inputData.ENSEMBLES",
                       "values": {"label": "beta"}}   (values optional)

        Response data: {"item": "inputData.ENSEMBLES[1]", "index": 1,
                        "length": 2, "fields": [...], "files": [...],
                        "lists": ["inputData.ENSEMBLES[1].pdbItemList"]}
        """
        try:
            form_data = json.loads(request.body.decode("utf-8"))
            job = models.Job.objects.get(id=pk)
            object_path = form_data["object_path"]
            values = form_data.get("values") or None

            from ..lib.utils.parameters.add_list_item import add_list_item as add_item

            result = add_item(job, object_path, values)
            if result.success:
                return api_success(result.data)
            return api_error(result.error, status=400, details=result.error_details)

        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(f"Job not found: {str(err)}", status=404)
        except KeyError as err:
            return api_error(f"Missing required field: {err}", status=400)
        except Exception as err:
            logger.exception("Unexpected error adding a list item for job %s", pk, exc_info=err)
            return api_error(f"Unexpected error: {str(err)}", status=500)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def get_parameter(self, request, pk=None):
        """
        Get a parameter value from the job's configuration.

        Retrieves a specific parameter from the job's current configuration,
        allowing inspection of job setup before or after execution.

        Uses the unified CPluginScript architecture for consistent behavior
        with set_parameter and CLI commands.

        Args:
            request (Request): HTTP request with query parameter:
                - object_path (str): Path to the parameter to retrieve
            pk (int): Primary key of the job

        Returns:
            JsonResponse: Status and parameter information

        Query Parameters:
            ?object_path=inputData.XYZIN

        Response Format:
            {
                "success": true,
                "data": {
                    "path": "inputData.XYZIN",
                    "value": "/path/to/file.pdb",
                    "object_type": "CDataFile",
                    "file_path": "/path/to/file.pdb",
                    "db_file_id": "uuid-string",
                    "base_name": "file.pdb"
                }
            }

        Example:
            GET /api/jobs/123/get_parameter/?object_path=inputData.NCYCLES

        Architecture:
            - Uses CPluginScript for proper object hierarchy
            - Shared with get_job_parameter management command
            - Consistent Result[T] pattern for error handling
        """
        try:
            job = models.Job.objects.get(id=pk)
            object_path = request.GET.get("object_path")

            if not object_path:
                return api_error("Missing required parameter: object_path", status=400)

            # Use unified utility (CPluginScript architecture)
            from ..lib.utils.parameters.get_param import get_parameter as get_job_param

            result = get_job_param(job, object_path)

            if result.success:
                return api_success(result.data)
            else:
                return api_error(result.error, status=400, details=result.error_details)

        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(f"Job not found: {str(err)}", status=404)
        except Exception as err:
            logger.exception("Unexpected error getting parameter for job %s", pk, exc_info=err)
            return api_error(f"Unexpected error: {str(err)}", status=500)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.JobSerializer,
    )
    def upload_file_param(self, request, pk=None):
        """
        Upload and set a file parameter for the job.

        Handles file upload and associates it with a specific job parameter,
        managing file storage and parameter configuration automatically.

        Args:
            request (Request): Multipart HTTP request with file upload
            pk (int): Primary key of the job

        Returns:
            JsonResponse: Status and updated parameter information

        Request Format:
            - Multipart form data with file attachment
            - Additional fields for parameter configuration

        Response Format:
            {
                "success": true,
                "updated_item": {
                    "parameter_name": "XYZIN",
                    "file_path": "/uploaded/file/path",
                    "file_size": 12345
                },
                "duplicate_of": [
                    {"uuid": "...", "baseName": "gamma.mtz", "jobNumber": "3", ...}
                ]
            }

            duplicate_of lists files already imported into this project from
            byte-identical source bytes. It is advisory --- the upload has been
            done either way --- and lets the client offer the earlier file.

        Example:
            POST /api/jobs/123/upload_file_param/
            Content-Type: multipart/form-data

            - Secure file handling with validation
            - Atomic upload operations
        """
        job = models.Job.objects.get(id=pk)
        try:
            result = upload_file_param(job, request)
            # result carries updated_item plus duplicate_of (advisory: earlier
            # imports of the same source bytes in this project).
            return api_success(result)
        except StagedUploadError as err:
            # A bad staged handle (unknown/foreign 404, unfinished, expired 410,
            # etc.) -- surface its own status, not a generic 400.
            return api_error(err.message, status=err.status)
        except CCP4ErrorHandling.CException as err:
            error_tree = getEtree(err)
            ET.indent(error_tree, " ")
            return api_error(ET.tostring(error_tree).decode("utf-8"), status=400)
        except Exception as err:
            logger.exception("upload_file_param failed: %s", err)
            return api_error(str(err), status=400)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.JobSerializer,
    )
    def preview(self, request, pk=None):
        """
        Launch external viewer for job results preview.

        Opens job results in an external molecular viewer application
        for interactive analysis and visualization.

        Args:
            request (Request): HTTP request with viewer specification
            pk (int): Primary key of the job

        Returns:
            Response: Success status or error message

        Request Data:
            - viewer (str): Name of the viewer application

        Supported Viewers:
            - CCP4mg: Molecular graphics program
            - Coot: Electron density fitting tool
            - PyMOL: Molecular visualization system

        Example:
            POST /api/jobs/123/preview/
            {
                "viewer": "ccp4mg"
            }

        Note:
            This endpoint triggers external process launch and requires
            appropriate viewer software installation.
        """
        try:
            the_job = models.Job.objects.get(id=pk)
            the_viewer = request.data.get("viewer")
            preview_job(the_viewer, str(the_job.directory))
            return api_success({"previewed": True})
        except models.File.DoesNotExist as err:
            logging.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=404)

    # files() @action removed — consumers should hit /files/?job={id} instead.
    # FileViewSet's filterset_fields=["job"] supports this natively; the
    # last_access-on-read side effect is dropped (and was always tangential —
    # listing files of a job is not necessarily project-level engagement).

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def export_job(self, request, pk=None):
        """
        Export job and its dependencies as a ZIP archive.

        Creates a downloadable ZIP archive containing the job data,
        associated files, and dependency information for backup,
        sharing, or migration purposes.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job to export

        Returns:
            FileResponse: ZIP archive download or error response

        Archive Contents:
            - Job configuration and parameters
            - Input and output files
            - Reports and logs
            - Dependency information
            - Project metadata

        Response Headers:
            - Content-Type: application/zip
            - Content-Disposition: attachment
            - X-Export-Info: JSON metadata about export

        Export Metadata:
            - Project information
            - Job details
            - Export timestamp
            - File inventory

        Example:
            GET /api/jobs/123/export_job/

        Download:
            - Filename: {project_name}_job_{number}_{title}.zip
            - Streaming download for large archives
            - Automatic cleanup of temporary files

            - Streaming download optimized for bandwidth
            - Temporary file cleanup handled automatically

        Error Handling:
            - Validates job existence
            - Handles file access permissions
            - Manages storage space constraints
            - Provides detailed error messages
        """
        try:
            # Get the job and infer the project
            job = models.Job.objects.get(id=pk)
            project = job.project

            # Create job selection set (just this job number as string)
            job_selection = {str(job.number)}

            # Create temporary file for the export
            with tempfile.NamedTemporaryFile(suffix=".zip", delete=False) as temp_file:
                temp_path = Path(temp_file.name)

            try:
                # Export the project with job selection
                result_path = export_project_to_zip(
                    project=project, output_path=temp_path, job_selection=job_selection
                )

                # Generate a meaningful filename
                safe_project_name = "".join(
                    c for c in project.name if c.isalnum() or c in "._-"
                )
                safe_job_title = "".join(
                    c
                    for c in (job.title or job.task_name or f"job_{job.number}")
                    if c.isalnum() or c in "._-"
                )
                filename = f"{safe_project_name}_job_{job.number}_{safe_job_title}.zip"

                # Create file response
                def file_iterator():
                    with open(result_path, "rb") as f:
                        yield from f
                    # Clean up temp file after reading
                    try:
                        os.unlink(result_path)
                    except OSError:
                        pass

                response = FileResponse(
                    file_iterator(),
                    as_attachment=True,
                    filename=filename,
                    content_type="application/zip",
                )

                # Add custom headers with export info
                response["X-Export-Info"] = json.dumps(
                    {
                        "project_name": project.name,
                        "project_uuid": str(project.uuid),
                        "job_number": job.number,
                        "job_title": job.title or job.task_name,
                        "job_uuid": str(job.uuid),
                        "export_type": "job_selection",
                    }
                )

                logger.info(
                    f"Exported project archive for job {job.number} in project {project.name}"
                )
                return response

            except Exception as e:
                # Clean up temp file on error
                try:
                    os.unlink(temp_path)
                except OSError:
                    pass

                logger.exception("Export failed for job %s", pk, exc_info=e)
                return api_error(f"Export failed: {str(e)}", status=500)

        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=404)
        except Exception as err:
            logger.exception(
                "Unexpected error during export for job %s", pk, exc_info=err
            )
            return api_error(f"Unexpected error: {str(err)}", status=500)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def export_job_file_menu(self, request, pk=None):
        """
        Retrieve file menu data for job export functionality.

        Gets the task-specific file menu configuration from the CCP4 Task Manager,
        which provides information about exportable files and their categories
        for the job's task type.

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job

        Returns:
            JsonResponse: File menu configuration data or error message

        Response Format:
            {
                "status": "Success",
                "result": {
                    "menu_items": [...],
                    "file_categories": [...],
                    "export_options": [...]
                }
            }

        Menu Data Content:
            - Available file types for export
            - File category groupings
            - Export format options
            - Task-specific file handling rules

        Example:
            GET /api/jobs/123/export_job_file_menu/

            - Optimized for distributed computing environments

        Error Handling:
            - Validates job existence
            - Handles CCP4 Task Manager initialization errors
            - Provides detailed error messages for debugging
        """
        try:
            job = models.Job.objects.get(id=pk)
        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=404)

        from ..lib.utils.jobs.export import export_job_file_menu

        menu = export_job_file_menu(job)
        return api_success({"result": menu})

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def export_job_file(self, request, pk=None):
        """
        Export a specific file from a job using CCP4 Task Manager.

        Retrieves and exports a specific file associated with the job using the
        CCP4 Task Manager's exportJobFiles functionality. The exported file is
        returned as a downloadable response.

        Args:
            request (Request): HTTP request object with query parameters:
                - mode (str): Export mode parameter for Task Manager
            pk (int): Primary key of the job

        Returns:
            FileResponse: Downloaded file or error response

        Query Parameters:
            - mode: Export mode (e.g., "pdb", "mtz", "log", etc.)

        Response:
            - Success: File download with appropriate headers
            - Error: JSON response with error details

        Example:
            GET /api/jobs/123/export_job_file/?mode=pdb
        """
        export_mode = request.GET.get("mode")
        if not export_mode:
            return api_error("Missing required 'mode' parameter", status=400)

        from ..lib.utils.jobs.export import export_job_file

        file_response, error_response = export_job_file(pk, export_mode)
        return error_response if error_response else file_response

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobSerializer,
    )
    def bibliography(self, request, pk=None):
        """
        Compiled bibliography for a job: references for its task + all subjobs
        (recursively), optionally including input-file progenitors.

        Query params:
            progenitors=0|1  include tasks of input-file provenance (default 0)

        Response:
            {"success": true, "data": {"result": [
                {"pmid", "title", "authors": [...], "source", "link", "cited_by"}
            ]}}

        Example:
            GET /api/jobs/123/bibliography/?progenitors=1
        """
        try:
            job = models.Job.objects.get(id=pk)
        except models.Job.DoesNotExist as err:
            logger.exception("Failed to retrieve job with id %s", pk, exc_info=err)
            return api_error(str(err), status=404)

        from ..lib.utils.jobs.bibliography import bibliography_for_job

        progenitors = str(request.query_params.get("progenitors", "0")) in (
            "1", "true", "True",
        )
        refs = bibliography_for_job(
            job, include_subjobs=True, include_progenitors=progenitors
        )
        return api_success({"result": refs})

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.JobSerializer,
    )
    def cancel(self, request, pk=None):
        """
        Cancel a running or queued job.

        Works on the local target and on a remote one:
        - Local: Kills the process tree via its stored PID
        - Remote target: Sets job status to INTERRUPTED in the database

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the job to cancel

        Returns:
            Response: Updated job data or error

        Example:
            POST /api/jobs/123/cancel/
        """
        try:
            job = models.Job.objects.get(id=pk)
        except models.Job.DoesNotExist:
            return api_error(f"Job {pk} not found", status=404)

        cancellable = {
            models.Job.Status.RUNNING,
            models.Job.Status.RUNNING_REMOTELY,
            models.Job.Status.QUEUED,
        }
        if job.status not in cancellable:
            return api_error(
                f"Job is not running or queued (status: {job.get_status_display()})",
                status=400,
            )

        # Attempt to kill the local process if we have a PID
        if job.process_id:
            try:
                import psutil

                proc = psutil.Process(job.process_id)
                # Kill entire process tree (the job may have spawned children)
                children = proc.children(recursive=True)
                for child in children:
                    child.kill()
                proc.kill()
                logger.info("Killed process tree for job %s (pid %s)", pk, job.process_id)
            except psutil.NoSuchProcess:
                logger.info("Process %s already exited for job %s", job.process_id, pk)
            except psutil.AccessDenied:
                logger.warning("Access denied killing process %s for job %s", job.process_id, pk)
            except Exception as e:
                logger.warning("Error killing process for job %s: %s", pk, e)

        # An interactive session has no process; cancelling it ends the
        # session and nothing is harvested.
        from ..lib.utils.jobs.interactive import cancel_session

        cancel_session(job)

        # Mark job as interrupted regardless — for a remote worker this is the
        # primary cancellation mechanism (it sees the status on its next check)
        job.status = models.Job.Status.INTERRUPTED
        job.save()

        logger.info("Cancelled job %s", pk)
        serializer = serializers.JobSerializer(job)
        return Response(serializer.data)

    @action(detail=True, methods=["post"])
    def check_files(self, request, pk=None):
        """Check that this job's files (and its steps') are on disk.

        POST /api/jobs/123/check_files/ ->
            {"checked": 6, "missing": 1, "newly_missing": 1,
             "found_again": 0, "changed": true}

        Called when a job is opened. Updates File.missing_since, which the
        file lists then carry; ``changed`` tells the caller whether its
        lists are stale (issue #918).
        """
        try:
            the_job = models.Job.objects.get(id=pk)
        except models.Job.DoesNotExist:
            return api_error(f"Job not found: {pk}", status=404)
        from ..lib.utils.files.existence import refresh_job

        return api_success(refresh_job(the_job))

    @action(detail=True, methods=["get"])
    def log_tails(self, request, pk=None):
        """The ends of the logs of a job and of its failed steps.

        GET /api/jobs/123/log_tails/?lines=40 ->
            {"log_tails": [{"job": "12", "task": "prosmart_refmac",
                            "status": "Failed",
                            "files": {"log.txt": "...", "stderr.txt": "..."}},
                           {"job": "12.1", ...}]}

        For the error report a user sends on (issue #922): the recorded
        errors say what was raised, the log says what the program was
        doing. Text logs only, bounded in lines, line length and steps.
        """
        try:
            the_job = models.Job.objects.get(id=pk)
        except models.Job.DoesNotExist:
            return api_error(f"Job not found: {pk}", status=404)
        try:
            lines = int(request.query_params.get("lines", 40))
        except (TypeError, ValueError):
            return api_error("lines must be an integer", status=400)
        from ..lib.utils.jobs.reports import get_job_log_tails

        return api_success({"log_tails": get_job_log_tails(the_job, lines)})

    @action(detail=True, methods=["get"])
    def activity(self, request, pk=None):
        """Signs of life of a job: when anything under its directory last
        changed, and whether its process is still running.

        GET /api/jobs/123/activity/ ->
            {"seconds_since_change": 42, "newest_file": "search_mrbump_1/.../phaser.log",
             "process_alive": true}

        The facade's stall signal read only the job's own log.txt, which
        MrBUMP writes between forty-minute Phaser runs, so a healthy job
        looked stalled; the newest file anywhere under the job says
        otherwise. Walks the tree with a cap on entries so a PanDDA
        campaign's thousands of files do not make the call slow.
        """
        try:
            the_job = models.Job.objects.get(id=pk)
        except models.Job.DoesNotExist:
            return api_error("Job not found", status=404)
        import time
        newest, newest_path, seen = 0.0, None, 0
        root = str(the_job.directory)
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames[:] = [d for d in dirnames if not d.startswith(".")]
            for name in filenames:
                seen += 1
                if seen > 20000:
                    dirnames[:] = []
                    break
                try:
                    mtime = os.stat(os.path.join(dirpath, name)).st_mtime
                except OSError:
                    continue
                if mtime > newest:
                    newest, newest_path = mtime, os.path.relpath(os.path.join(dirpath, name), root)
        alive = None
        if the_job.process_id:
            try:
                os.kill(int(the_job.process_id), 0)
                alive = True
            except ProcessLookupError:
                alive = False
            except (PermissionError, OSError, ValueError):
                alive = None
        return api_success({
            "seconds_since_change": int(time.time() - newest) if newest else None,
            "newest_file": newest_path,
            "files_seen": seen,
            "process_alive": alive,
        })

    @action(detail=True, methods=["get"])
    def dictionaries(self, request, pk=None):
        """The ligand dictionaries that belong with this job: the ones it
        produced or imported, and the ones it took as input. A subjob with
        none inherits its pipeline's. This is what a viewer associates with
        the job's coordinates; nothing else is, because a project can hold
        several ligands of the same residue name.

        GET /api/jobs/{id}/dictionaries/ -> [File + {"role": "own"|"input"}]
        """
        from ..lib.utils.jobs.dictionaries import job_dictionaries

        try:
            job = models.Job.objects.get(id=pk)
        except models.Job.DoesNotExist:
            return api_error(f"Job {pk} not found", status=404)
        return api_success([
            {**serializers.FileSerializer(the_file).data, "role": role}
            for the_file, role in job_dictionaries(job)
        ])

    @action(detail=True, methods=["post"])
    def fetch_repository_file(self, request, pk=None):
        """Fetch a file from a public repository into the project and set a
        parameter to it, on the server (no bytes through the browser).

        POST /api/jobs/{id}/fetch_repository_file/
            {"object_path": "ImportMap.inputData.MAPIN",
             "repository": "emdb", "entry": "EMD-11638",
             "file": "emd_11638_half_map_1.map.gz", "sub_type": 5,
             "description": "optional provenance note"}

        The file must be one the entry lists (see repositories/<repo>/<entry>/)
        and sub_type, if given, must agree with what it is. Returns what
        upload_file_param returns plus source_url, annotation, entry, kind.
        """
        from ..lib.utils.files import repository_fetch as repo

        try:
            job = models.Job.objects.get(id=pk)
        except models.Job.DoesNotExist:
            return api_error(f"Job {pk} not found", status=404)
        body = request.data if isinstance(request.data, dict) else {}
        try:
            spec = repo.RepositoryFetch(
                repository=str(body.get("repository") or "emdb"),
                entry=str(body.get("entry") or ""),
                file=str(body.get("file") or ""),
                object_path=str(body.get("object_path") or body.get("objectPath") or ""),
                sub_type=body.get("sub_type"),
                description=str(body.get("description") or ""),
            )
            if not spec.object_path or not spec.file:
                return api_error("object_path and file are required", status=400)
            return api_success(repo.fetch_repository_file(job, spec))
        except repo.RepositoryError as err:
            return api_error(str(err), status=err.status)
        except CCP4ErrorHandling.CException as err:
            error_tree = getEtree(err)
            ET.indent(error_tree, " ")
            return api_error(ET.tostring(error_tree).decode("utf-8"), status=400)
        except Exception as err:
            logger.exception("fetch_repository_file failed for job %s", pk)
            return api_error(str(err), status=400)

    # -- interactive sessions (the recorded Moorhen task) -------------------
    # A job whose "program" is a window in the app. Run opened a session
    # instead of dispatching; these four are what the window does while it
    # is open and how the user ends it. See lib/utils/jobs/interactive.py.

    def _interactive_job(self, pk):
        from ..lib.utils.jobs import interactive

        job = models.Job.objects.get(id=pk)
        if not interactive.is_interactive_job(job):
            raise interactive.SessionError(
                400, f"Task '{job.task_name}' is not interactive")
        return job

    def _interactive(self, pk, act):
        from ..lib.utils.jobs import interactive

        try:
            job = self._interactive_job(pk)
            return api_success(act(interactive, job))
        except models.Job.DoesNotExist:
            return api_error(f"Job {pk} not found", status=404)
        except interactive.SessionError as err:
            return api_error(str(err), status=err.status)
        except Exception as err:
            logger.exception("Interactive session request failed for job %s", pk)
            return api_error(str(err), status=500)

    @action(detail=True, methods=["get"])
    def interactive_session(self, request, pk=None):
        """The session's state, load plan and saved files so far.

        GET /api/jobs/{id}/interactive_session/
        """
        return self._interactive(pk, lambda lib, job: lib.session_state(job))

    @action(detail=True, methods=["post"])
    def interactive_heartbeat(self, request, pk=None):
        """A window is attached. Informational only: no timer acts on it.

        POST /api/jobs/{id}/interactive_heartbeat/
        """
        return self._interactive(pk, lambda lib, job: lib.heartbeat(job))

    @action(detail=True, methods=["post"])
    def interactive_drop(self, request, pk=None):
        """Save a model or dictionary into the session's drop directory.

        POST /api/jobs/{id}/interactive_drop/  (multipart)
            file        the coordinates or dictionary
            kind        "model" (default) or "dictionary"
            annotation  optional label for the harvested output
        """
        upload = request.FILES.get("file")
        if upload is None:
            return api_error("No file uploaded (multipart field 'file')", status=400)
        kind = request.POST.get("kind", "model")
        annotation = request.POST.get("annotation", "")
        return self._interactive(
            pk, lambda lib, job: lib.drop_file(job, upload, kind=kind,
                                               annotation=annotation))

    @action(detail=True, methods=["post"])
    def interactive_finish(self, request, pk=None):
        """End the session (Finish), or say a window closed.

        POST /api/jobs/{id}/interactive_finish/
            {"finished": true}   Finish: dispatch the job to harvest what was
                                 saved, or mark it for deletion if nothing was.
            {"finished": false}  A window closed: finish only if nothing was
                                 saved; otherwise keep the session open.
        """
        finished = True
        payload = None
        try:
            payload = request.data if hasattr(request, "data") else None
            if not payload and request.body:
                payload = json.loads(request.body.decode("utf-8"))
        except Exception:
            payload = None
        if isinstance(payload, dict) and "finished" in payload:
            value = payload.get("finished")
            finished = value not in (False, "false", "False", 0, "0")
        return self._interactive(
            pk, lambda lib, job: lib.finish_session(job, finished=finished))
