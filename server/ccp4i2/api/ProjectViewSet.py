import datetime
import json
import logging
import os
import pathlib
import platform
import subprocess

from asgiref.sync import async_to_sync
from django.conf import settings
from django.core.management import call_command
from django.db import transaction
from django.db.models import Prefetch
from django.http import FileResponse, Http404, JsonResponse
from django.urls import reverse
from django.utils.text import get_valid_filename, slugify
from pytz import timezone
from rest_framework import status
from rest_framework.decorators import action
from rest_framework.parsers import FormParser, JSONParser, MultiPartParser
from rest_framework.permissions import IsAuthenticated
from rest_framework.response import Response
from rest_framework.viewsets import ModelViewSet

from ccp4i2_api.file_grants import grant_ttl, mint_grant

from ..db import models
from ..db.delete_project_directory import remove_project_directory
from ..lib.async_create_job import UnknownTaskError, create_job_async
from ..lib.kpi_labels import kpi_labels
from ..lib.kpi_values import kpi_map
from ..lib.response import api_error, api_success
from ..lib.utils.files.preview import preview_file
from ..lib.utils.files.resolve_fileuse import resolve_fileuse
from ..lib.utils.files.upload_param import resolve_importable_path
from ..lib.utils.files import staged_upload
from ..lib.utils.files.staged_upload import StagedUploadError
from ..lib.utils.navigation.list_project import browse, list_project
from . import serializers

logger = logging.getLogger(f"ccp4i2:{__name__}")


# Reading a project out of a directory means reading a path on the *server's*
# filesystem. On the desktop that is the user's own machine and their own files,
# which is the whole point. In a served deployment it is someone else's disk, so
# these routes are desktop-only -- the same boundary, and the same signal, that
# gates writing preferences.json (see api/views.py).
_SERVER_PATH_REFUSAL = (
    "Importing or restoring a project from a directory is available only in the "
    "desktop app, where the folder you pick is on your own machine. In a server "
    "deployment, upload the project as a zip instead."
)


def _project_clash(summary: dict) -> str | None:
    """Why a project zip cannot be imported alongside the existing projects.

    Re-importing the same project (same uuid) updates it in place, so only a
    different project holding the name or the directory counts as a clash.
    """
    others = models.Project.objects.all()
    if summary.get("project_uuid"):
        others = others.exclude(uuid=summary["project_uuid"])
    name = summary.get("project_name")
    if name and others.filter(name=name).exists():
        return f"A project named '{name}' already exists"
    recorded = summary.get("recorded_directory")
    if recorded:
        directory = pathlib.Path(settings.CCP4I2_PROJECTS_DIR) / pathlib.Path(recorded).name
        if others.filter(directory=str(directory)).exists():
            return f"Another project already uses the directory {directory}"
    return None


class ProjectViewSet(ModelViewSet):
    """
    ProjectViewSet

    This viewset provides various actions to interact with the `Project` model and its related entities.
    It includes endpoints for importing projects, retrieving associated files, jobs, and metadata, as well
    as handling project-specific operations like directory listing, file retrieval, and task creation.

    Actions:
        - import_project: Handles the upload and import of project files (ZIP format).
        - files: Retrieves a list of files associated with a specific project.
        - jobs: Retrieves a list of jobs associated with a specific project.
        - tags: Retrieves tags associated with a specific project.
        - directory: Retrieves the directory listing of a specific project.
        - project_file: Retrieves a specific file from the project's directory.
        - preview_file: Previews a specific file from the project's directory using a specified viewer.
        - create_task: Creates a new task (job) within a specific project.

    Attributes:
        - queryset: The queryset used to retrieve `Project` objects.
        - serializer_class: The default serializer class for the viewset.
        - parser_classes: The parsers allowed for handling incoming data.

    Notes:
        - The `import_project` action ensures secure file handling and validates file types.
        - Several actions update the `last_access` timestamp of the project to track usage.
        - Directory traversal attacks are mitigated in file-related actions by validating file paths.
        - Logging is used extensively to capture errors and important events.

    Security:
        - All endpoints require authentication via Azure AD middleware.
        - The IsAuthenticated permission class provides an additional layer of defense.
    """

    queryset = models.Project.objects.all()
    serializer_class = serializers.ProjectSerializer
    parser_classes = [JSONParser, FormParser, MultiPartParser]
    permission_classes = [IsAuthenticated]

    def get_queryset(self):
        """Optimize queryset based on action."""
        queryset = super().get_queryset()
        # Exact lookups by uuid / name so a client can resolve a project
        # authoritatively (e.g. a scene's projectId) without paging the full list.
        uuid = self.request.query_params.get("uuid")
        if uuid is not None:
            queryset = queryset.filter(uuid=uuid)
        name = self.request.query_params.get("name")
        if name is not None:
            queryset = queryset.filter(name=name)
        queryset = self._filter_by_tag(queryset)
        if self.action == 'list':
            # List view: order by most recent first, prefetch tags
            return queryset.prefetch_related('tags').order_by('-last_access')
        else:
            # Detail view: include tags
            return queryset.prefetch_related('tags')

    def _filter_by_tag(self, queryset):
        """Narrow the list to one node of the tag tree.

        ``?tag=<id>`` rolls up: the node answers for everything filed anywhere
        beneath it, which is what a nested browser needs from an ancestor node
        that has no projects of its own. ``?descendants=false`` restricts it to
        what is filed directly on that tag. ``?untagged=true`` serves the node
        that catches everything with no tags at all.
        """
        if self.request.query_params.get("untagged") in ("true", "1"):
            return queryset.filter(tags__isnull=True)

        tag_id = self.request.query_params.get("tag")
        if tag_id is None:
            return queryset

        try:
            tag = models.ProjectTag.objects.get(pk=tag_id)
        except (models.ProjectTag.DoesNotExist, ValueError, TypeError):
            return queryset.none()

        include_descendants = self.request.query_params.get("descendants") not in (
            "false",
            "0",
        )
        if include_descendants:
            return queryset.filter(tags__in=tag.self_and_descendants()).distinct()
        return queryset.filter(tags=tag)

    def get_serializer_class(self):
        """Use lightweight serializer for list view."""
        if self.action == 'list':
            return serializers.ProjectListSerializer
        return serializers.ProjectSerializer

    def destroy(self, request, *args, **kwargs):
        """Delete a project's records; its directory only when asked.

        ``?delete_files=true`` removes the project directory from disk as well.
        Without it the directory is left exactly as it is - the Qt-era default -
        so a project deleted from the list can be brought back with
        Import -> a project folder. Jobs, files, file uses and imports go with
        the project through the database cascades; nothing on disk is touched.
        """
        delete_files = str(request.query_params.get("delete_files", "")).lower() in (
            "1",
            "true",
            "yes",
        )
        try:
            instance = self.get_object()
            directory = pathlib.Path(instance.directory)
            logger.warning(
                "Deleting project %s (%s its files on disk)",
                instance,
                "removing" if delete_files else "keeping",
            )
            with transaction.atomic():
                # XData rows restrict the deletion of their job; everything else
                # hanging off a project cascades.
                models.XData.objects.filter(job__project=instance).delete()
                instance.delete()
            logger.warning("Deleted project records for %s", directory)

            files_deleted, reason = (
                remove_project_directory(directory) if delete_files else (False, None)
            )
            payload = {
                "deleted": True,
                "directory": str(directory),
                "files_deleted": files_deleted,
            }
            if reason is not None:
                payload["files_kept_because"] = reason
            # Note I am adding a bit of body to the response because of an odd
            # javascript feature which presents as network error if no body in response.
            return api_success(payload)
        except Http404:
            return api_error("Project not found", status=404)

    @action(
        detail=False,
        methods=["post"],
        parser_classes=[
            JSONParser,
            FormParser,
            MultiPartParser,
        ],  # Allow JSON and form data
    )
    def import_project(self, request):
        from ..db.import_i2xml import ProjectArchiveError, inspect_ccp4_project_zip

        # Import-by-path (copy) when the deployment permits it, in priority order:
        # a served deployment's owner-bound staged handles (cloud, past the ingress
        # cap), then desktop local files, then the multipart body -- the web
        # default. In a served deployment a client-named local_path is not trusted;
        # only a staged handle is, and it is server-named and owner-bound. The zip
        # is read straight from disk; import_ccp4_project_zip copies its *contents*
        # into the project store, so nothing is adopted in place.
        #
        # Each source is (display name, zip path, staged row or None). The row is
        # consumed after dispatch -- with delete=False, because the importer runs
        # detached and still needs the file; the sweeper reaps it later.
        try:
            staged_ids = request.POST.getlist("staged_upload")
            sources = []
            if staged_ids and staged_upload.staging_enabled():
                owner = staged_upload.owner_key(request)
                for sid in staged_ids:
                    row, path = staged_upload.resolve_for_import(sid, owner)
                    sources.append((path.name, path, row))
            else:
                local = [p for p in (
                    resolve_importable_path(lp)
                    for lp in request.POST.getlist("local_path")) if p is not None]
                sources = [(p.name, p, None) for p in local]
        except StagedUploadError as err:
            return api_error(err.message, status=err.status)

        if not sources:
            uploaded_files = request.FILES.getlist("files")
            if not uploaded_files:
                return api_error("No file provided", status=400)
            secure_storage_dir = pathlib.Path(settings.MEDIA_ROOT) / "uploaded_files"
            secure_storage_dir.mkdir(parents=True, exist_ok=True)
            for uploaded_file in uploaded_files:
                if not uploaded_file.name.endswith(".zip"):
                    return api_error("Invalid file type", status=400)
                # get_valid_filename, not slugify: slugify strips the dot, so
                # "project.zip" was stored as "projectzip" and the very next
                # guard below -- which requires a .zip suffix -- rejected every
                # uploaded project with "Invalid file type". get_valid_filename
                # is Django's sanitiser for *filenames*: it keeps the extension
                # and still removes path separators, so nothing can escape
                # secure_storage_dir.
                #
                # Same shape as the staged-upload path in
                # lib/utils/files/staged_upload.py, which had it right all
                # along: take the basename first rather than trusting the name
                # for the path, and keep a fallback for a name that sanitises
                # away to nothing.
                safe_name = get_valid_filename(
                    pathlib.Path(uploaded_file.name).name
                ) or "upload.zip"
                file_path = secure_storage_dir / safe_name
                with open(file_path, "wb") as destination:
                    for chunk in uploaded_file.chunks():
                        destination.write(chunk)
                sources.append((uploaded_file.name, file_path, None))

        # Check every archive before dispatching any, so a rejected one does not
        # leave the others in the request half-imported.
        summaries = []
        for name, file_path, _ in sources:
            if not str(file_path).endswith(".zip"):
                return api_error("Invalid file type", status=400)

            # The import itself runs detached, so anything not caught here fails
            # in a subprocess with nobody watching and the upload still reports
            # success -- which is exactly how a wrongly-rolled zip came to look
            # like a working import.
            try:
                summary = inspect_ccp4_project_zip(file_path)
            except ProjectArchiveError as err:
                logger.warning("Rejected %s: %s", name, err)
                return api_error(f"{name}: {err}", status=400)
            clash = _project_clash(summary)
            if clash is not None:
                logger.warning("Rejected %s: %s", name, clash)
                return api_error(f"{name}: {clash}", status=409)
            summaries.append(summary)

        imported = []
        for (name, file_path, staged_row), summary in zip(sources, summaries):
            try:
                call_command("import_ccp4_project_zip", str(file_path), "--detach")
            except Exception as e:
                logger.exception(
                    "Failed to import project from %s", file_path, exc_info=e
                )
                return api_error(str(e), status=500)
            logger.warning("Project imported from %s", file_path)
            # Retire the handle so it can't be reused; keep the file for the
            # detached importer -- the sweeper deletes it once past the TTL.
            if staged_row is not None:
                staged_upload.consume(staged_row, delete=False)
            imported.append(
                {
                    "file": name,
                    "project_name": summary["project_name"],
                    "project_uuid": summary["project_uuid"],
                    "jobs": summary["jobs"],
                }
            )

        return api_success({"imported": True, "projects": imported})

    # files() @action removed — consumers should hit /files/?project={id} instead.
    # The FileViewSet supports the project filter natively; consolidating on the
    # filter form removes a duplicate code path and a tangential
    # last_access-on-read side effect.

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.FileSerializer,
    )
    def file_uses(self, request, pk=None):
        """
        Retrieve a list of file_uses associated with a specific project.

        Parameters:

            request (Request): The HTTP request object.
            pk (int, optional): The primary key of the project.

        Returns:
            Response: A Response object containing serialized file_use data.
        """

        project = models.Project.objects.get(pk=pk)
        serializer = serializers.FileUseSerializer(
            models.FileUse.objects.filter(job__project=project), many=True
        )
        project.last_access = datetime.datetime.now(tz=timezone("UTC"))
        project.save()
        return Response(serializer.data)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.ProjectSerializer,
    )
    def bibliography(self, request, pk=None):
        """
        Compiled bibliography for a project: the deduped union of references for
        every task run in the project (all jobs, subjobs included).

        Response:
            {"success": true, "data": {"result": [
                {"pmid", "title", "authors": [...], "source", "link", "cited_by"}
            ]}}

        Example:
            GET /api/projects/{id}/bibliography/
        """
        try:
            project = models.Project.objects.get(pk=pk)
        except models.Project.DoesNotExist:
            return api_error(f"Project {pk} not found", status=404)

        from ..lib.utils.jobs.bibliography import bibliography_for_project

        return api_success({"result": bibliography_for_project(project)})

    # jobs() @action removed — consumers should hit /jobs/?project={id} instead.
    # JobViewSet's existing filterset_fields=["project"] supports this natively;
    # last_access-on-read removed for the same reason as files() above.

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobFloatValueSerializer,
    )
    def job_float_values(self, request, pk=None):
        """
        Retrieve all JobFloatValue instances associated with a specific project.
        Args:
            request (Request): The HTTP request object.
            pk (int, optional): The primary key of the project.
        Returns:
            Response: A Response object containing serialized data of JobFloatValue instances.
        """

        project = models.Project.objects.get(pk=pk)
        serializer = serializers.JobFloatValueSerializer(
            models.JobFloatValue.objects.filter(job__project=project), many=True
        )
        project.last_access = datetime.datetime.now(tz=timezone("UTC"))
        project.save()
        return Response(serializer.data)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.JobCharValueSerializer,
    )
    def job_char_values(self, request, pk=None):
        """
        Retrieve job characteristic values for a specific project.
        Args:
            request (Request): The HTTP request object.
            pk (int, optional): The primary key of the project.
        Returns:
            Response: A Response object containing serialized job characteristic values.
        """

        project = models.Project.objects.get(pk=pk)
        serializer = serializers.JobCharValueSerializer(
            models.JobCharValue.objects.filter(job__project=project), many=True
        )
        project.last_access = datetime.datetime.now(tz=timezone("UTC"))
        project.save()
        return Response(serializer.data)

    @action(
        detail=True,
        methods=["get"],
    )
    def job_tree(self, request, pk=None):
        """
        Consolidated endpoint for job tree view.

        Returns hierarchical job data with embedded files and KPIs in a single request.
        This replaces separate calls to: jobs/, files/

        The response is structured as a tree where each job includes:
        - All job fields (id, uuid, number, title, status, etc.)
        - files: Array of files associated with this job
        - kpis: Object with float_values and char_values for this job
        - children: Array of child jobs (recursively structured the same way)

        Jobs are sorted by job number (highest first) at each level.

        Args:
            request (Request): The HTTP request object.
            pk (int, optional): The primary key of the project.

        Returns:
            Response: A Response object containing the hierarchical job tree.
        """
        try:
            project = models.Project.objects.get(pk=pk)

            # Single optimized query with all related data prefetched
            # Note: related_name values from models.py:
            #   File.job -> related_name="files"
            #   JobFloatValue.job -> related_name="float_values"
            #   JobCharValue.job -> related_name="char_values"
            jobs = list(
                models.Job.objects.filter(project=project)
                .prefetch_related(
                    Prefetch(
                        "files",
                        queryset=models.File.objects.all(),
                    ),
                    # JobValueKey.name is the primary key, so we just need key_id (no select_related needed)
                    Prefetch(
                        "float_values",
                        queryset=models.JobFloatValue.objects.all(),
                    ),
                    Prefetch(
                        "char_values",
                        queryset=models.JobCharValue.objects.all(),
                    ),
                )
                .select_related("parent")
            )

            # Build lookup dictionaries for O(1) access
            jobs_by_id = {job.id: job for job in jobs}
            children_by_parent = {}
            for job in jobs:
                parent_id = job.parent_id
                if parent_id not in children_by_parent:
                    children_by_parent[parent_id] = []
                children_by_parent[parent_id].append(job)

            def parse_job_number(job_number: str) -> list:
                """Parse job number like '1.2.3' into [1, 2, 3] for sorting."""
                try:
                    return [int(part) for part in job_number.split(".")]
                except (ValueError, AttributeError):
                    return [0]

            def build_job_node(job):
                """Build a single job node with embedded files and KPIs."""
                # Serialize job data
                job_data = serializers.JobSerializer(job).data

                # Add embedded files (uses prefetched 'files' relation)
                job_data["files"] = serializers.FileSerializer(
                    job.files.all(), many=True
                ).data

                # Add embedded KPIs as a structured object
                float_vals = kpi_map(job.float_values.all(), context=f"job {job.number}")
                char_vals = kpi_map(job.char_values.all(), context=f"job {job.number}")

                # Debug logging
                if float_vals or char_vals:
                    logger.debug(f"Job {job.number} KPIs: float={float_vals}, char={char_vals}")

                # labels: what each key is called on screen (#596). The keys
                # are field names and stay so; the client shows these.
                job_data["kpis"] = {
                    "float_values": float_vals,
                    "char_values": char_vals,
                    "labels": kpi_labels([*char_vals, *float_vals]),
                }

                # Recursively build children
                child_jobs = children_by_parent.get(job.id, [])
                # Sort children by job number (highest first)
                child_jobs.sort(key=lambda j: parse_job_number(j.number), reverse=True)
                job_data["children"] = [build_job_node(child) for child in child_jobs]

                return job_data

            # Build tree starting from root jobs (parent=None)
            root_jobs = children_by_parent.get(None, [])
            # Sort root jobs by job number (highest first)
            root_jobs.sort(key=lambda j: parse_job_number(j.number), reverse=True)
            job_tree = [build_job_node(job) for job in root_jobs]

            # Update last_access only once
            project.last_access = datetime.datetime.now(tz=timezone("UTC"))
            project.save()

            return Response(
                {
                    "job_tree": job_tree,
                    "total_jobs": len(jobs),
                    "total_files": sum(len(job.files.all()) for job in jobs),
                }
            )

        except models.Project.DoesNotExist:
            return api_error("Project not found", status=404)
        except Exception as e:
            logger.exception("Failed to build job tree for project %s", pk, exc_info=e)
            return api_error(str(e), status=500)

    @action(
        detail=True,
        methods=["get", "post"],
        serializer_class=serializers.ProjectTagSerializer,
    )
    def tags(self, request, pk=None):
        """
        Retrieve tags for a specific project (GET) or add a tag to a project (POST).

        GET: Returns list of tags for the project
        POST: Expects 'tag_id' in request data to add tag to project
        """
        project = models.Project.objects.get(pk=pk)

        if request.method == "GET":
            # Return project tags
            project_tag_serializer = serializers.ProjectTagSerializer(
                project.tags, many=True
            )
            project.last_access = datetime.datetime.now(tz=timezone("UTC"))
            project.save()
            return Response(project_tag_serializer.data)

        elif request.method == "POST":
            # Add tag to project
            try:
                tag_id = request.data.get("tag_id")

                if not tag_id:
                    return Response(
                        {"error": "tag_id is required"},
                        status=status.HTTP_400_BAD_REQUEST,
                    )

                tag = models.ProjectTag.objects.get(pk=tag_id)
                project.tags.add(tag)
                project.last_access = datetime.datetime.now(tz=timezone("UTC"))
                project.save()

                return Response(
                    {
                        "status": "success",
                        "message": f"Tag '{tag.text}' added to project",
                    },
                    status=status.HTTP_200_OK,
                )

            except models.ProjectTag.DoesNotExist:
                return Response(
                    {"error": "Tag not found"},
                    status=status.HTTP_404_NOT_FOUND,
                )
            except Exception as e:
                logger.exception("Failed to add tag to project", exc_info=e)
                return Response(
                    {"error": str(e)},
                    status=status.HTTP_500_INTERNAL_SERVER_ERROR,
                )

    @action(
        detail=True,
        methods=["post"],
        url_path="add_tag_by_text",
        serializer_class=serializers.ProjectTagSerializer,
    )
    def add_tag_by_text(self, request, pk=None):
        """
        Add a tag to a project by text (get-or-create semantics).

        POST: Expects 'text' in request data. Creates the tag if it doesn't exist,
              then adds it to the project.

        Returns the tag that was added.
        """
        try:
            project = models.Project.objects.get(pk=pk)
            text = request.data.get("text")

            if not text:
                return Response(
                    {"error": "text is required"},
                    status=status.HTTP_400_BAD_REQUEST,
                )

            # Get or create the tag (with no parent)
            tag, created = models.ProjectTag.objects.get_or_create(
                text=text,
                parent=None,
            )

            # Add tag to project
            project.tags.add(tag)
            project.last_access = datetime.datetime.now(tz=timezone("UTC"))
            project.save()

            return Response(
                {
                    "status": "success",
                    "tag": serializers.ProjectTagSerializer(tag).data,
                    "created": created,
                    "message": f"Tag '{tag.text}' added to project",
                },
                status=status.HTTP_200_OK,
            )

        except models.Project.DoesNotExist:
            return Response(
                {"error": "Project not found"},
                status=status.HTTP_404_NOT_FOUND,
            )
        except Exception as e:
            logger.exception("Failed to add tag to project by text", exc_info=e)
            return Response(
                {"error": str(e)},
                status=status.HTTP_500_INTERNAL_SERVER_ERROR,
            )

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.ProjectSerializer,
    )
    def directory(self, request, pk=None):
        """
        Handles the request to retrieve the directory listing of a project.

        Args:
            request (HttpRequest): The HTTP request object.
            pk (int, optional): The primary key of the project to retrieve the directory listing for.

        Returns:
            JsonResponse: A JSON response containing the status and the directory listing of the project.
                          If successful, the response contains the directory listing in the "container" field.
                          If a TypeError occurs during JSON encoding, the response contains an error message.

        Raises:
            Project.DoesNotExist: If no project with the given primary key exists.
        """

        the_project = models.Project.objects.get(pk=pk)
        try:
            result = browse(the_project.directory, request.GET)
        except ValueError as err:
            return api_error(str(err), status=400)
        if result is None:
            result = list_project(str(the_project.uuid))
        try:
            return JsonResponse({"status": "Success", "container": result})
        except TypeError as err:
            logger.exception("Failed encoding listing of %s", exc_info=err)
            return JsonResponse(
                {"status": "Failed", "container": {"Reason": "TypeError"}}
            )

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.ProjectSerializer,
    )
    def project_file(self, request, pk=None):
        """
        Retrieve a file from the specified project directory.
        This view handles GET requests to retrieve a file from a project's directory.
        It ensures that the requested file path is within the project's directory to
        prevent directory traversal attacks.

        Args:
            request (HttpRequest): The HTTP request object containing query parameters.
            pk (int, optional): The primary key of the project.

        Raises:
            Http404: If the requested file path is not within the project's directory.

        Returns:
            FileResponse: A response object containing the requested file.
        """
        the_project = models.Project.objects.get(pk=pk)
        file_path = request.GET.get("path")
        logger.info("File path %s", file_path)
        composite_path: pathlib.Path = pathlib.Path(the_project.directory) / file_path
        if pathlib.Path(the_project.directory) not in composite_path.resolve().parents:
            raise Http404("Unacceptable file")

        return FileResponse(open(composite_path, "rb"), filename=composite_path.name)

    # files_by_path is registered as a manual URL pattern in urls.py
    # (not a DRF @action) to avoid format-suffix routing that strips file extensions.

    def files_by_path(self, request, pk=None, file_path=None):
        """Serve a file from the project directory using a path-based URL.

        Unlike project_file (which uses a query parameter), this endpoint
        encodes the file path in the URL itself.  This allows multi-page HTML
        sites (e.g. ProSMART reports) to use relative links that the browser
        resolves correctly against the directory hierarchy.
        """
        the_project = models.Project.objects.get(pk=pk)
        file_path = file_path.rstrip("/")
        composite_path: pathlib.Path = pathlib.Path(the_project.directory) / file_path
        if pathlib.Path(the_project.directory) not in composite_path.resolve().parents:
            raise Http404("Unacceptable file")
        if not composite_path.exists():
            raise Http404("File not found")
        return FileResponse(open(composite_path, "rb"), filename=composite_path.name)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.ProjectSerializer,
    )
    def file_grant(self, request, pk=None):
        """Mint a short-lived read grant for one directory of the project.

        Opening a task's HTML report in a browser tab means the page's own
        images, stylesheets and relative fetches are issued by the browser
        with no Authorization header, so they 401. The client mints a grant
        for the report's directory and hands it to the tab; the proxy turns
        it into a path-scoped cookie that rides along on those requests.

        The grant authorises GET/HEAD under that one directory of
        files_by_path and expires within the hour — it is a capability for
        reading a report, not a stand-in for the caller's credentials.
        """
        the_project = models.Project.objects.get(pk=pk)
        relative_path = (request.data.get("path") or "").strip("/")
        project_root = pathlib.Path(the_project.directory).resolve()
        directory = (project_root / relative_path).resolve()
        # Same containment rule as files_by_path: the grant can only ever
        # name a directory inside the project it belongs to.
        if directory != project_root and project_root not in directory.parents:
            return api_error("Unacceptable path", status=404)
        if not directory.is_dir():
            return api_error("Directory not found", status=404)
        prefix = reverse(
            "project-files-by-path",
            kwargs={"pk": the_project.pk, "file_path": relative_path},
        )
        return api_success(
            {
                "grant": mint_grant(user_pk=request.user.pk, path_prefix=prefix),
                "expires_in": grant_ttl(),
            }
        )

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.ProjectSerializer,
    )
    def preview_file(self, request, pk=None):
        """
        Preview a file from the specified project directory, using the specified viewer.
        This view handles POST requests to preview a file from a project's directory.
        It ensures that the requested file path is within the project's directory to
        prevent directory traversal attacks.

        Args:
            request (HttpRequest): The HTTP request object containing query parameters.
            pk (int, optional): The primary key of the project.

        Raises:
            Http404: If the requested file path is not within the project's directory.

        Returns:
            JsonResponse: A JSON response indicating success or failure of the viewer launch.
        """
        the_project = models.Project.objects.get(pk=pk)
        file_path = request.data.get("path")
        viewer = request.data.get("viewer")
        composite_path = pathlib.Path(the_project.directory) / (
            file_path if not file_path.startswith("/") else file_path[1:]
        )
        if not composite_path.resolve().is_relative_to(
            pathlib.Path(the_project.directory)
        ):
            raise Http404("Unacceptable file - outside project directory")

        logger.info("Previewing file %s with viewer %s", composite_path, viewer)
        try:
            # call_command("preview_file", "-d", "-e", viewer, "-p", str(composite_path))
            preview_file(viewer, str(composite_path))
            return api_success({"previewed": True})
        except Exception as err:
            logger.exception(
                "Failed to preview file %s with viewer %s",
                composite_path,
                viewer,
                exc_info=err,
            )
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.ProjectSerializer,
    )
    def create_task(self, request, pk=None):
        """
        Create a new task/job in the project.

        Modern implementation using async_create_job (same as management command).

        Request body should contain:
            - task_name: Plugin name (required, e.g., "ctruncate", "refmac")
            - title: Job title (optional)
            - parent_job_uuid: Parent job UUID for nested jobs (optional)
            - input_params: Dict of input parameters (optional)
            - context_job_uuid: Context job UUID for input population (optional).
                If not provided, uses the most recent job in the project.
            - auto_context: Whether to auto-select context job (default: True).
                Set to False to create a job without context-based input population.

        Returns:
            JSON with status and new job details
        """
        try:
            the_project = models.Project.objects.get(pk=pk)

            # Parse request body
            body = json.loads(request.body.decode("utf-8"))
            task_name = body.get("task_name")

            if not task_name:
                return api_error("task_name is required", status=400)

            # Extract optional parameters
            title = body.get("title")
            parent_job_uuid = body.get("parent_job_uuid")
            input_params = body.get("input_params")
            auto_context = body.get("auto_context", True)

            # Convert context_job_uuid string to UUID if provided
            context_job_uuid_str = body.get("context_job_uuid")
            context_job_uuid = None
            if context_job_uuid_str:
                import uuid as uuid_module
                context_job_uuid = uuid_module.UUID(context_job_uuid_str)

            # Use modern async job creation (same as management command)
            # Use async_to_sync to properly handle Django database connections
            result = async_to_sync(create_job_async)(
                project_uuid=the_project.uuid,
                task_name=task_name,
                title=title,
                parent_job_uuid=parent_job_uuid,
                save_params=True,
                input_params=input_params,
                context_job_uuid=context_job_uuid,
                auto_context=auto_context,
            )

            # Get the created job from database
            new_job = models.Job.objects.get(uuid=result['job_uuid'])
            serializer = serializers.JobSerializer(new_job)

            return api_success({"new_job": serializer.data})

        except models.Project.DoesNotExist:
            logger.exception("Project %s not found", pk)
            return api_error("Project not found", status=404)
        except UnknownTaskError as e:
            return api_error(str(e), status=400)
        except KeyError as e:
            logger.exception("Missing required field: %s", e)
            return api_error(f"Missing required field: {e}", status=400)
        except Exception as e:
            logger.exception("Failed to create task", exc_info=e)
            return api_error(str(e), status=500)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.ProjectSerializer,
    )
    def move(self, request, pk=None):
        """
        Move a project to a new location on disk.

        The project directory is relocated and every absolute path that CCP4i2
        still reads back - job parameters, Coot scripts, ccp4mg scenes - is
        rebased onto the new root. Cached reports are deleted and regenerate on
        demand; logs and command scripts are left as the historical record they
        are.

        POST body:
            directory (str): destination path, including the project directory
                name itself.
            dry_run (bool, optional): report what would change without doing it.

        Returns a summary of the files rewritten, plus ``stale_roots``: any
        other locations still referenced inside the project, which a follow-up
        ``repair_paths`` call can clean up.
        """
        from ..db.move_project import MoveProjectError, dry_run_move, move_project

        the_project = self.get_object()
        destination = request.data.get("directory")
        if not destination:
            return api_error("No destination directory supplied", status=400)

        dry_run = str(request.data.get("dry_run", "")).lower() in ("1", "true", "yes")

        try:
            if dry_run:
                return api_success(dry_run_move(the_project, pathlib.Path(destination)))
            return api_success(move_project(the_project, pathlib.Path(destination)))
        except MoveProjectError as err:
            logger.warning("Refused to move project %s: %s", the_project.name, err)
            return api_error(str(err), status=400)
        except Exception as err:
            logger.exception(
                "Failed to move project %s to %s", the_project.name, destination
            )
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.ProjectSerializer,
    )
    def relocate(self, request, pk=None):
        """
        Record that a project now lives somewhere else, and rebase its paths.

        Nothing is moved. This is for the case where the directory is intact
        but its absolute path changed underneath the user - a drive renamed, a
        share remounted, a projects folder moved outside CCP4i2 - so the
        database points at somewhere that no longer exists. ``move`` cannot
        help there, because it needs the files to still be where the database
        says they are.

        POST body:
            directory (str): where the project actually is now.
            dry_run (bool, optional): report what would change without doing it.
        """
        from ..db.move_project import MoveProjectError, relocate_project

        the_project = self.get_object()
        directory = request.data.get("directory")
        if not directory:
            return api_error("No directory supplied", status=400)

        dry_run = str(request.data.get("dry_run", "")).lower() in ("1", "true", "yes")

        try:
            return api_success(
                relocate_project(
                    the_project, pathlib.Path(directory), dry_run=dry_run
                )
            )
        except MoveProjectError as err:
            logger.warning("Refused to re-point project %s: %s", the_project.name, err)
            return api_error(str(err), status=400)
        except Exception as err:
            logger.exception("Failed to re-point project %s", the_project.name)
            return api_error(str(err), status=500)

    @action(
        detail=False,
        methods=["get"],
        url_path="restorable",
        serializer_class=serializers.ProjectSerializer,
    )
    def restorable(self, request):
        """
        Projects that could be rebuilt from the snapshots in their directories.

        Read-only. Defaults to the project directory registry, which is kept
        outside the database precisely so it survives one; pass ``?scan=PATH``
        to look through a folder directly, for when the registry has been lost
        as well.
        """
        from ..config.preferences import is_desktop
        from ..db.project_snapshot import read_registry, registry_path
        from ..db.restore_project import discover_restorable, inspect

        scan = request.query_params.get("scan")
        if scan and not is_desktop():
            return api_error(_SERVER_PATH_REFUSAL, status=409)
        try:
            if scan:
                directories = discover_restorable(pathlib.Path(scan))
                source = {"kind": "scan", "path": str(pathlib.Path(scan).expanduser())}
            else:
                entries = read_registry()
                directories = [
                    pathlib.Path(entry["directory"])
                    for entry in entries
                    if entry.get("directory")
                ]
                source = {
                    "kind": "registry",
                    "path": str(registry_path()),
                    "entries": len(entries),
                }

            candidates = [inspect(directory).as_dict() for directory in directories]
            return api_success(
                {
                    "source": source,
                    "candidates": candidates,
                    "restorable": len(
                        [c for c in candidates if c["project_uuid"] is not None]
                    ),
                }
            )
        except Exception as err:
            logger.exception("Failed to look for restorable projects")
            return api_error(str(err), status=500)

    @action(
        detail=False,
        methods=["post"],
        serializer_class=serializers.ProjectSerializer,
    )
    def restore(self, request):
        """
        Rebuild database rows from the snapshots in project directories.

        A restore, not an import: the directories are the truth and the
        database is being repaired, so nothing is renumbered and every job
        comes back under the number its directory already has on disk.

        POST body:
            source: "registry" (default), "scan" or "directory".
            path: required for "scan" and "directory".
            replace (bool): rebuild projects already in the database. Without
                it they are left alone, since overwriting a live project with
                an older snapshot loses work rather than recovering it.
            dry_run (bool): report what would be restored and change nothing.
            copy (bool): for source "directory" only, and true by default —
                copy the directory into the projects store and adopt the copy,
                leaving the original untouched. Ignored for a directory that
                is already in the projects store: that is one of ours, and it
                is adopted where it lies, as "scan" would.

        On copying, and why the sources differ. "registry" and "scan" are
        RECOVERY: your own projects, rebuilding your own database after losing
        it, where adopting the directories where they lie is the entire point.
        "directory" is IMPORT: a folder handed to you, or one your existing
        CCP4i2 is still using. Adopting that in place re-roots the snapshot onto
        it and rewrites the absolute paths inside its files — editing work that
        is not ours to edit. So import copies, and only an explicit copy=false
        with CCP4I2_ALLOW_INPLACE_MIGRATION set will adopt in place.
        """
        from django.conf import settings

        from ..db.restore_project import (
            copy_project_directory,
            discover_restorable,
            restore_all,
            restore_from_registry,
        )

        source = request.data.get("source", "registry")
        path = request.data.get("path")
        replace = str(request.data.get("replace", "")).lower() in ("1", "true", "yes")
        dry_run = str(request.data.get("dry_run", "")).lower() in ("1", "true", "yes")

        if source in ("scan", "directory"):
            if not path:
                return api_error(
                    f"A path is required when source is '{source}'", status=400
                )
            from ..config.preferences import is_desktop

            if not is_desktop():
                return api_error(_SERVER_PATH_REFUSAL, status=409)

        try:
            if source == "registry":
                result = restore_from_registry(replace=replace, dry_run=dry_run)
            elif source == "scan":
                directories = discover_restorable(pathlib.Path(path))
                result = restore_all(directories, replace=replace, dry_run=dry_run)
            elif source == "directory":
                target = pathlib.Path(path)
                copy = str(request.data.get("copy", "true")).lower() in (
                    "1",
                    "true",
                    "yes",
                )
                # A directory already in this installation's projects store is
                # one of our own, and rebuilding its rows is RECOVERY, exactly
                # what "scan" over the store would do for it. Copying it into
                # the store it is already in can only fail ("already exists"),
                # which is the 409 the recovery route returned for the one case
                # it exists for. Adopt it where it lies, gate or no gate.
                store = pathlib.Path(settings.CCP4I2_PROJECTS_DIR).expanduser().resolve()
                in_store = target.expanduser().resolve().parent == store
                if in_store:
                    copy = False
                if not in_store and not copy and not getattr(
                    settings, "CCP4I2_ALLOW_INPLACE_MIGRATION", False
                ):
                    return api_error(
                        "Importing a project in place is disabled in this alpha. "
                        "Import a copy instead (the default), which leaves the "
                        "original untouched.",
                        status=403,
                    )
                # A dry run copies nothing: it only reports, and reporting on
                # the original is what the user asked about.
                if copy and not dry_run:
                    try:
                        target = copy_project_directory(
                            target, pathlib.Path(settings.CCP4I2_PROJECTS_DIR)
                        )
                    except FileExistsError as err:
                        return api_error(str(err), status=409)
                    except (FileNotFoundError, ValueError) as err:
                        return api_error(str(err), status=400)
                # A copy made for this import is ours to repair; a directory
                # adopted where it lies is decided by whose it is (None).
                result = restore_all(
                    [target],
                    replace=replace,
                    dry_run=dry_run,
                    repair_paths=True if (copy and not dry_run) else None,
                )
            else:
                return api_error(f"Unknown source '{source}'", status=400)
            return api_success(result)
        except Exception as err:
            logger.exception("Failed to restore projects from %s", source)
            return api_error(str(err), status=500)

    @action(detail=True, methods=["post"])
    def check_files(self, request, pk=None):
        """Check that every file of this project is on disk.

        POST /api/projects/7/check_files/  (body: {"force": true} to insist)
            -> {"checked": 157, "missing": 2, "newly_missing": 2,
                "found_again": 0, "changed": true, "skipped": false,
                "seconds": 0.004}

        Called once when a project is opened, off the interface's critical
        path: on a network mount this is the slow check that the file lists
        are spared (issue #918). Not repeated within a minute unless forced;
        a skipped call answers {"skipped": true, "changed": false}.
        """
        the_project = self.get_object()
        from ..lib.utils.files.existence import refresh_project

        force = str(request.data.get("force", "")).lower() in ("1", "true", "yes")
        return api_success(refresh_project(the_project, force=force))

    @action(
        detail=False,
        methods=["get"],
        url_path="missing_directories",
        serializer_class=serializers.ProjectSerializer,
    )
    def missing_directories(self, request):
        """
        List projects whose recorded directory is no longer on disk.

        A whole storage root going away - a renamed drive, a share that now
        mounts elsewhere - invalidates every project at once, so this is
        reported for the store as a whole rather than project by project.
        """
        from ..db.move_project import directory_is_missing

        broken = [
            {
                "id": project.pk,
                "uuid": str(project.uuid),
                "name": project.name,
                "directory": project.directory,
            }
            for project in models.Project.objects.all().order_by("name")
            if directory_is_missing(project)
        ]
        return api_success(
            {"count": len(broken), "projects": broken}
        )

    @action(
        detail=False,
        methods=["post"],
        url_path="rebase_root",
        serializer_class=serializers.ProjectSerializer,
    )
    def rebase_root(self, request):
        """
        Re-point every project that moved with a change of storage root.

        For the drive-rename case: given where the project store used to be and
        where it is now, map each project onto its counterpart and re-point the
        ones that are actually there. Projects that cannot be found are
        reported and left alone.

        POST body:
            old_root (str): where the projects used to be.
            new_root (str): where they are now.
            dry_run (bool, optional): report the mapping without applying it.
            update_preference (bool, optional): follow the move in
                preferences.json too, so new projects are created in the right
                place. Defaults to true on a real run.
        """
        from ..db.move_project import (
            rebase_projects_root,
            update_projects_dir_preference,
        )

        old_root = request.data.get("old_root")
        new_root = request.data.get("new_root")
        if not old_root or not new_root:
            return api_error("Both old_root and new_root are required", status=400)

        dry_run = str(request.data.get("dry_run", "")).lower() in ("1", "true", "yes")
        update_preference = str(
            request.data.get("update_preference", "true")
        ).lower() in ("1", "true", "yes")

        try:
            summary = rebase_projects_root(old_root, new_root, dry_run=dry_run)
            if not dry_run and update_preference:
                summary["preference_updated"] = update_projects_dir_preference(
                    old_root, new_root
                )
            return api_success(summary)
        except Exception as err:
            logger.exception(
                "Failed to re-point projects from %s to %s", old_root, new_root
            )
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["post"],
        url_path="repair_paths",
        serializer_class=serializers.ProjectSerializer,
    )
    def repair_paths(self, request, pk=None):
        """
        Rewrite stale absolute paths without moving anything.

        For the case where the project directory never moved but its absolute
        path changed underneath the user - a renamed mount point, a
        reorganised share - or where an earlier move or import left references
        to a previous location behind.

        POST body:
            old_directory (str): the root to replace.
            dry_run (bool, optional): report what would change without doing it.
        """
        from ..db.move_project import MoveProjectError, repair_project_paths

        the_project = self.get_object()
        old_directory = request.data.get("old_directory")
        if not old_directory:
            return api_error("No old_directory supplied", status=400)

        dry_run = str(request.data.get("dry_run", "")).lower() in ("1", "true", "yes")

        try:
            return api_success(
                repair_project_paths(the_project, old_directory, dry_run=dry_run)
            )
        except MoveProjectError as err:
            logger.warning("Refused to repair project %s: %s", the_project.name, err)
            return api_error(str(err), status=400)
        except Exception as err:
            logger.exception("Failed to repair paths for project %s", the_project.name)
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["get"],
        url_path="stale_roots",
        serializer_class=serializers.ProjectSerializer,
    )
    def stale_roots(self, request, pk=None):
        """
        List locations other than the project's own that it still refers to.

        Each entry is a candidate ``old_directory`` for ``repair_paths``.
        """
        from ..db.move_project import find_stale_roots

        the_project = self.get_object()
        directory = pathlib.Path(the_project.directory)
        if not directory.is_dir():
            return api_error(
                f"Project directory {directory} does not exist", status=400
            )
        try:
            return api_success(
                {
                    "directory": str(directory),
                    "stale_roots": find_stale_roots(directory, str(directory)),
                }
            )
        except Exception as err:
            logger.exception(
                "Failed to scan for stale roots in project %s", the_project.name
            )
            return api_error(str(err), status=500)

    @action(
        detail=True,
        methods=["post"],
        serializer_class=serializers.ProjectSerializer,
    )
    def export(self, request, pk=None):
        the_project = models.Project.objects.get(pk=pk)

        # Generate unique filepath based on project name, rooted in project.directory
        project_name = slugify(the_project.name or f"project_{the_project.id}")
        project_export = models.ProjectExport.objects.create(
            project=the_project, time=datetime.datetime.now(tz=timezone("UTC"))
        )
        project_export.save()
        timestamp = project_export.time.strftime("%Y%m%d_%H%M%S")
        export_file_name = f"{project_name}_export_{timestamp}.ccp4_project.zip"

        # Use CCP4_EXPORT_FILES directory (excluded from exports to prevent recursive inclusion)
        export_dir = os.path.join(the_project.directory, "CCP4_EXPORT_FILES")
        os.makedirs(export_dir, exist_ok=True)

        export_file_path = os.path.join(export_dir, export_file_name)

        # Ensure the export file path doesn't already exist (add counter if needed)
        counter = 1
        base_name = export_file_name
        while os.path.exists(export_file_path):
            name_without_ext = base_name.rsplit(".", 1)[0]
            export_file_name = f"{name_without_ext}_{counter}.ccp4_project.zip"
            export_file_path = os.path.join(export_dir, export_file_name)
            counter += 1

        # Create log file path with same base name but .export.log extension
        log_file_name = export_file_name.replace(".ccp4_project.zip", ".export.log")
        log_file_path = os.path.join(export_dir, log_file_name)

        # Start subprocess to run export_project management command in background
        ccp4_python = "ccp4-python"
        if platform.system() == "Windows":
            ccp4_python += ".bat"

        try:
            with open(log_file_path, "w") as log_file:
                # Platform-specific flags to detach the subprocess
                popen_kwargs = dict(
                    stdout=log_file,
                    stderr=subprocess.STDOUT,
                )
                if platform.system() == "Windows":
                    popen_kwargs["creationflags"] = (
                        subprocess.CREATE_NEW_PROCESS_GROUP
                    )
                else:
                    popen_kwargs["start_new_session"] = True

                process = subprocess.Popen(
                    [
                        ccp4_python,
                        "-m", "django",
                        "export_project",
                        "-pi",
                        str(the_project.id),
                        "-o",
                        export_file_path,
                        "--export-id",
                        str(project_export.id),
                    ],
                    **popen_kwargs,
                )

            return JsonResponse(
                {
                    "status": "Success",
                    "export_file_name": export_file_name,
                    "log_file_name": log_file_name,
                    "process_id": process.pid,
                }
            )
        except Exception as e:
            project_export.status = models.ProjectExport.STATUS_FAILED
            project_export.save(update_fields=["status"])
            logger.exception(
                "Failed to start export process for project %s",
                the_project.id,
                exc_info=e,
            )
            return api_error(str(e), status=500)

    @action(
        detail=True,
        methods=["get"],
        serializer_class=serializers.ProjectExportSerializer,
    )
    def exports(self, request, pk=None):
        """
        Retrieve a list of project exports for a specific project.

        This action returns all ProjectExport instances associated with the given project,
        ordered by creation time (most recent first). This allows users to see the history
        of exports and their status.

        Args:
            request (HttpRequest): The HTTP request object.
            pk (int, optional): The primary key of the project.

        Returns:
            Response: A Response object containing serialized ProjectExport data,
                     including export file names, creation times, and status information.
        """
        try:
            project = models.Project.objects.get(pk=pk)

            # Get all exports for this project, ordered by most recent first
            project_exports = models.ProjectExport.objects.filter(
                project=project
            ).order_by("-time")

            # Update project last access time
            project.last_access = datetime.datetime.now(tz=timezone("UTC"))
            project.save()

            # Serialize the export data
            serializer = serializers.ProjectExportSerializer(project_exports, many=True)

            return Response(
                serializer.data,
            )

        except models.Project.DoesNotExist:
            return api_error("Project not found", status=404)
        except Exception as e:
            logger.exception(
                "Failed to retrieve exports for project %s", pk, exc_info=e
            )
            return api_error(str(e), status=500)

    @action(
        detail=True,
        methods=["delete"],
        url_path=r"tags/(?P<tag_id>\d+)",
    )
    def remove_tag(self, request, pk=None, tag_id=None):
        """
        Remove a tag from a specific project.
        """
        try:
            project = models.Project.objects.get(pk=pk)
            tag = models.ProjectTag.objects.get(pk=tag_id)
            project.tags.remove(tag)
            project.last_access = datetime.datetime.now(tz=timezone("UTC"))
            project.save()

            return Response(
                {
                    "status": "success",
                    "message": f"Tag '{tag.text}' removed from project",
                },
                status=status.HTTP_200_OK,
            )

        except models.Project.DoesNotExist:
            return Response(
                {"error": "Project not found"},
                status=status.HTTP_404_NOT_FOUND,
            )
        except models.ProjectTag.DoesNotExist:
            return Response(
                {"error": "Tag not found"},
                status=status.HTTP_404_NOT_FOUND,
            )
        except Exception as e:
            logger.exception("Failed to remove tag from project", exc_info=e)
            return Response(
                {"error": str(e)},
                status=status.HTTP_500_INTERNAL_SERVER_ERROR,
            )

    @action(
        detail=True,
        methods=["get", "post"],
        serializer_class=serializers.ProjectSerializer,
    )
    def resolve_fileuse(self, request, pk=None):
        """
        Resolve a fileUse reference to file metadata.

        FileUse syntax allows referencing files from previous jobs:
            [-1].XYZOUT[0]              - First XYZOUT from most recent job
            prosmart_refmac[-1].XYZOUT  - XYZOUT from most recent prosmart_refmac job
            refmac[-2].HKLOUT[0]        - HKLOUT from second-to-last refmac job

        The jobIndex can be negative (counting from end) or positive (from start).

        GET: Query parameter 'fileuse' contains the reference string
        POST: JSON body with 'fileuse' key

        Args:
            request (Request): HTTP request object
            pk (int): Primary key of the project

        Returns:
            JsonResponse: File metadata on success:
                {
                    "success": true,
                    "data": {
                        "project": "uuid-without-hyphens",
                        "baseName": "filename.pdb",
                        "dbFileId": "file-uuid-without-hyphens",
                        "relPath": "CCP4_JOBS/job_001",
                        "fullPath": "/full/path/to/file.pdb"
                    }
                }

        Example:
            GET /api/projects/123/resolve_fileuse/?fileuse=[-1].XYZOUT[0]
            POST /api/projects/123/resolve_fileuse/
                {"fileuse": "prosmart_refmac[-1].XYZOUT"}
        """
        try:
            project = models.Project.objects.get(pk=pk)

            # Get fileuse string from request
            if request.method == "GET":
                fileuse = request.GET.get("fileuse")
            else:
                body = json.loads(request.body.decode("utf-8"))
                fileuse = body.get("fileuse")

            if not fileuse:
                return api_error(
                    "Missing required parameter: 'fileuse'. "
                    "Example: [-1].XYZOUT[0] or task_name[-1].PARAM",
                    status=400
                )

            # Resolve the fileuse reference
            result = resolve_fileuse(project, fileuse)

            if result.success:
                return api_success(result.data)
            else:
                return api_error(result.error, status=400)

        except models.Project.DoesNotExist:
            return api_error("Project not found", status=404)
        except json.JSONDecodeError as e:
            return api_error(f"Invalid JSON in request body: {e}", status=400)
        except Exception as e:
            logger.exception(
                "Failed to resolve fileuse for project %s", pk, exc_info=e
            )
            return api_error(str(e), status=500)
