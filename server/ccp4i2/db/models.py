from getpass import getuser
from socket import gethostname
from uuid import uuid4
from pathlib import Path

from django.db.models import (
    BigIntegerField,
    BooleanField,
    CASCADE,
    CharField,
    DateTimeField,
    FloatField,
    ForeignKey,
    Index,
    IntegerChoices,
    IntegerField,
    JSONField,
    ManyToManyField,
    Model,
    OneToOneField,
    RESTRICT,
    SET_NULL,
    TextField,
    UUIDField,
    TextChoices,
    UniqueConstraint,
    Q,
)
from django.core.exceptions import ValidationError
from django.utils import timezone


class Project(Model):
    uuid = UUIDField(default=uuid4, unique=True)
    name = CharField(max_length=100, unique=True)
    description = TextField(blank=True)
    directory = TextField(unique=True)
    creation_time = DateTimeField(default=timezone.now)
    creation_user = TextField(default=getuser)
    creation_host = TextField(default=gethostname)
    last_access = DateTimeField(default=timezone.now)
    last_job_number = IntegerField(default=0)
    follow_from_job = ForeignKey(
        "Job", SET_NULL, blank=True, null=True, related_name="+"
    )
    i1_project_name = TextField(blank=True)
    i1_project_directory = TextField(blank=True)

    def __str__(self):
        return self.name


class ProjectGroup(Model):
    """A named set of projects that owns type-dependent state and behaviour.

    Use a ProjectGroup when the collection is itself a working object (a
    fragment campaign has sites, a summary scene, a PanDDA export). For pure
    organisation of the project list, use ProjectTag instead — see
    docs/organising-projects.md.
    """

    class GroupType(TextChoices):
        GENERAL_SET = "general_set", "General set"
        FRAGMENT_SET = "fragment_set", "Fragment set"

    # Identity that survives a rebuilt database and a rename. The recovery
    # format keys on uuids (docs/PROJECT_RECOVERY.md); ``name`` is the mutable
    # thing, and unique only within one installation.
    uuid = UUIDField(default=uuid4, unique=True, editable=False)
    name = CharField(max_length=100, unique=True)
    type = CharField(
        max_length=32, choices=GroupType.choices, default=GroupType.GENERAL_SET
    )

    # Convenience relation to access projects in a group
    projects = ManyToManyField(
        Project,
        related_name="groups",
        through="ProjectGroupMembership",
        through_fields=("group", "project"),
    )

    # Sites live in the CampaignSite table (related_name="site_set"), not here.
    # They were a JSONField until migration 0024; see CampaignSite for why.

    def __str__(self):
        return self.name

    @property
    def parent_project(self):
        """The campaign's reference project, or None.

        A fragment campaign's parent is its reference coordinate frame: it is
        what SubstituteLigand/DIMPLE start from, and what sibling datasets are
        compared against. A group has at most one (enforced by a constraint on
        ProjectGroupMembership), so this is single-valued rather than a
        first()-of-many.
        """
        membership = self.memberships.filter(
            type=ProjectGroupMembership.MembershipType.PARENT
        ).first()
        return membership.project if membership else None


class ProjectGroupMembership(Model):
    class MembershipType(TextChoices):
        PARENT = "parent", "Parent"
        MEMBER = "member", "Member"

    group = ForeignKey(ProjectGroup, CASCADE, related_name="memberships")
    project = ForeignKey(Project, CASCADE, related_name="group_memberships")
    type = CharField(max_length=16, choices=MembershipType.choices)

    class Meta:
        unique_together = ["group", "project"]
        constraints = [
            # A campaign's parent is its reference coordinate frame, so "the"
            # parent has to mean one project. Both former call sites took
            # .first() of a filter, which silently picked one of several if the
            # data ever held two.
            UniqueConstraint(
                fields=["group"],
                condition=Q(type="parent"),
                name="one_parent_per_group",
            )
        ]

    def __str__(self):
        return f"{self.project} in {self.group} as {self.type}"


class CampaignSite(Model):
    """A binding site in a fragment campaign: a place, and what is known there.

    Sites were a JSON list on ProjectGroup until migration 0024. That was
    adequate while a site was only a camera bookmark, but not once anything
    refers to one. A site in a list has no identity: it is found by its
    position and its ``name``, so renaming "Site 1" to "Acetyl-lysine" orphans
    every reference to it -- which already happened, since tagging a dataset
    for a site created a tag whose text was the site's name. The whole list was
    also replaced on every edit, so two people editing sites concurrently lost
    one another's work with no conflict and no error.

    ``origin`` is NOT the centre of the site. It is Moorhen's view origin as
    the viewer saved it, which is the *negation* of the point at the centre of
    the screen; the save/restore path stores and hands it back raw, so the
    camera round-trips. The centre, in the campaign's reference frame (that of
    the parent project), is ``position``: anything that measures, selects
    atoms or matches events must use that (``campaign_scene.site_position``
    records how this was found; the dataset x site matrix once measured events
    against the reflection of every site). ``quat`` and ``zoom`` are the saved
    camera, used only for navigation.

    ``uuid`` is what an evaluation, an event record or another installation's
    snapshot refers to. The primary key is meaningless after a database
    rebuild and the name is renameable, so neither can carry a reference.

    Invariant (docs/pandda-campaign-design.md, section 9.1): an automated
    process -- a PanDDA run, a rerun of one -- may propose sites and record
    observations, but it may not delete or move a site that any
    ``SiteEvaluation`` refers to. A site with verdicts belongs to the people
    who recorded them.
    """

    group = ForeignKey(ProjectGroup, CASCADE, related_name="site_set")
    uuid = UUIDField(default=uuid4, unique=True, editable=False)
    name = CharField(max_length=100)
    # Stored as three columns rather than a JSON triple so the database can
    # answer questions about position (nearest site to a point, say).
    origin_x = FloatField()
    origin_y = FloatField()
    origin_z = FloatField()
    # Camera orientation and zoom: navigation only, hence nullable.
    quat = JSONField(null=True, blank=True)
    zoom = FloatField(null=True, blank=True)
    # Display order, so the UI list is stable without depending on insertion id.
    order = IntegerField(default=0)
    # How far from ``origin`` (A) a PanDDA event may lie and still count as
    # "at this site" in the campaign's dataset x site matrix
    # (lib/campaign_matrix.match_events_to_sites). Per site, because pockets
    # differ in size; radii of neighbouring sites may overlap.
    radius = FloatField(default=8.0)

    class Meta:
        unique_together = ["group", "name"]
        ordering = ["order", "id"]

    def __str__(self):
        return f"{self.name} in {self.group}"

    @property
    def origin(self):
        """Moorhen's view origin, as saved: the NEGATED centre."""
        return [self.origin_x, self.origin_y, self.origin_z]

    @property
    def position(self):
        """The site's centre in real space (the parent's frame)."""
        return [-self.origin_x, -self.origin_y, -self.origin_z]


class SiteEvaluation(Model):
    """One person's verdict on one dataset at one site.

    One row per reviewer: several people can score the same cell, and what
    the cell says is derived from their rows (lib/site_verdicts.py,
    docs/site-verdict-reconciliation.md). ``evaluator`` is the reviewer,
    recorded by the server from the authenticated user; empty for verdicts
    recorded before reviewers were tracked.

    Per site, not per project: in fragment screening a dataset is routinely a
    hit at one site and empty at another, so a project-level flag cannot say
    what was found.

    The absence of a row is the "not yet evaluated" state, and that is the
    point of storing verdicts here rather than as a tag. "Empty" is an
    assertion that somebody looked and found nothing; no row means nobody has
    looked. A tag cannot tell those apart -- an untagged project is both.

    There is deliberately no confidence field: the three verdicts already carry
    the uncertainty, with UNCLEAR for the cases that warrant it, and a second
    numeric axis would only invite the question of what 0.6 means.

    Invariant (docs/pandda-campaign-design.md, section 9.1): nothing automated
    ever writes a row here. A program's "interesting" flag or hit probability
    is an opinion and lives with the job that produced it; a verdict is a
    person's decision, and only a person records one.

    A verdict exists only in the database, so it is written into its own
    project's snapshot (docs/PROJECT_RECOVERY.md): the dataset's, because the
    verdict is about that dataset, and a member exported or moved on its own
    carries its verdicts with it.
    """

    class Verdict(TextChoices):
        HIT = "hit", "Ligand present"
        EMPTY = "empty", "No ligand"
        UNCLEAR = "unclear", "Unclear"

    project = ForeignKey(Project, CASCADE, related_name="site_evaluations")
    site = ForeignKey(CampaignSite, CASCADE, related_name="evaluations")
    verdict = CharField(max_length=16, choices=Verdict.choices)
    evaluator = CharField(max_length=150, blank=True, default="")
    evaluated_at = DateTimeField(auto_now=True)
    note = TextField(blank=True, default="")

    class Meta:
        unique_together = ["project", "site", "evaluator"]

    def __str__(self):
        by = f" by {self.evaluator}" if self.evaluator else ""
        return f"{self.project} at {self.site}: {self.verdict}{by}"


class CampaignEvent(Model):
    """One PanDDA event, as one receipt job recorded it: a projection, not a source.

    Every field is derived from a finished ``pandda_events`` receipt's
    ``params.xml`` (``outputData.EVENTS``), which stays the record
    (docs/pandda-campaign-design.md, section 10.2). This table exists so
    campaign-wide questions -- which datasets have an event near site X --
    are a query rather than a parse of every receipt in the campaign. So:

    * it is a cache: ``manage.py backfill_campaign_events`` rebuilds it from
      the receipts, and that is also the path after a project restore;
    * it is written when a receipt's outputs are recorded (a receipt job
      reaching FINISHED or UNSATISFACTORY; ``lib/campaign_events``), and
      re-recording a receipt replaces its rows wholesale;
    * it is never snapshotted, because nothing in it is user-authored.

    Keyed ``(receipt, site_idx, event_idx)`` as section 10.2 plans. Both
    numbers are PanDDA's per-run ordinals: they identify an event within its
    run and nowhere else (section 7.4), which is why a row hangs off the
    receipt that recorded it and never off a ``CampaignSite``. Which curated
    site an event is "at" is computed per request from the centroid
    (``campaign_matrix.match_events_to_sites``), because a site's origin and
    radius are editable and a stored match would go stale.

    Centroids are in the dataset's own frame (section 9.1). ``cell_*`` is the
    dataset's unit cell, read from the receipt's apo model when the row is
    written and repeated on each of the receipt's rows, so the overview can
    tell a dataset that is not near-isomorphous with the parent without
    opening a file per request. A receipt with no events has no rows and so
    no recorded cell -- and nothing to match either.
    """

    receipt = ForeignKey("Job", CASCADE, related_name="campaign_events")
    project = ForeignKey(Project, CASCADE, related_name="campaign_events")
    # The campaign the receipt was made for, when that can be told: the one
    # whose parent ran the PanDDA job and which has this project as a member,
    # else the project's only campaign. Null when ambiguous; readers select
    # by member project and receipt, never by this column alone.
    group = ForeignKey(
        ProjectGroup, SET_NULL, null=True, blank=True, related_name="events"
    )
    # The receipt's RUN_JOB_UUID; null for a run fanned out from a tree
    # produced elsewhere, which has no run job.
    run_job_uuid = UUIDField(null=True, blank=True)
    dtag = CharField(max_length=255, blank=True, default="")
    event_idx = IntegerField()
    site_idx = IntegerField(null=True, blank=True)
    centroid_x = FloatField(null=True, blank=True)
    centroid_y = FloatField(null=True, blank=True)
    centroid_z = FloatField(null=True, blank=True)
    hit_probability = FloatField(null=True, blank=True)
    has_pose = BooleanField(default=False)
    has_map = BooleanField(default=False)
    # The event's gallery picture: the scene_gallery job that rendered it and
    # the output parameter it is under ("PICTURES[3]"); the File row is found
    # by (job, job_param_name) at read time, as a receipt's files are. Null
    # until a gallery has been rendered.
    picture_job = ForeignKey("Job", SET_NULL, null=True, blank=True, related_name="+")
    picture_param = CharField(max_length=64, blank=True, default="")
    # Which composition (pandda_scene.GALLERY_COMPOSITION) the picture was
    # made with. The look of a tile changes; a pass can then tell a picture
    # made the old way from one made the new way and render only those.
    picture_composition = IntegerField(null=True, blank=True)
    cell_a = FloatField(null=True, blank=True)
    cell_b = FloatField(null=True, blank=True)
    cell_c = FloatField(null=True, blank=True)
    cell_alpha = FloatField(null=True, blank=True)
    cell_beta = FloatField(null=True, blank=True)
    cell_gamma = FloatField(null=True, blank=True)

    class Meta:
        constraints = [
            UniqueConstraint(
                fields=["receipt", "site_idx", "event_idx"],
                name="campaign_event_per_receipt",
            )
        ]

    def __str__(self):
        return f"event {self.event_idx} of {self.dtag or self.project} (job {self.receipt_id})"

    @property
    def centroid(self):
        if None in (self.centroid_x, self.centroid_y, self.centroid_z):
            return None
        return [self.centroid_x, self.centroid_y, self.centroid_z]

    @property
    def cell(self):
        values = [self.cell_a, self.cell_b, self.cell_c,
                  self.cell_alpha, self.cell_beta, self.cell_gamma]
        return None if None in values else values


class ProjectTag(Model):
    """A label on a project. Carries no state beyond its text and its place in
    the tag forest (``parent``), which is what makes it safe to apply freely.
    Contrast ProjectGroup — see docs/organising-projects.md.

    ``path`` is the materialised chain of ancestor texts, maintained on save.
    It exists for two reasons: it gives the tree a real database-level
    uniqueness constraint (``unique_together = [parent, text]`` does not
    constrain rows with ``parent = NULL``, because SQL treats NULLs as
    distinct), and it turns descendant lookup — needed whenever a browser rolls
    projects up to an ancestor node — into a prefix query rather than recursive
    descent.

    The separator is an ASCII unit separator rather than "/" so that no
    restriction has to be placed on what a tag may be called: "A/B" as a root
    tag and "B" under a root "A" are distinct nodes and must not collide.
    """

    PATH_SEPARATOR = "\x1f"
    DISPLAY_SEPARATOR = "/"

    parent = ForeignKey("self", CASCADE, blank=True, null=True, related_name="children")
    text = CharField(max_length=50)
    path = CharField(max_length=1024, unique=True, editable=False, default="")
    projects = ManyToManyField(Project, related_name="tags", blank=True)

    class Meta:
        unique_together = ["parent", "text"]

    def __str__(self):
        return self.text

    # -- tree maintenance ------------------------------------------------

    def compute_path(self):
        """The materialised path this tag should have, given its parent."""
        if self.parent_id is None:
            return self.text
        return self.parent.path + self.PATH_SEPARATOR + self.text

    def check_no_cycle(self):
        """Raise if this tag's parent chain would loop back to itself."""
        seen = set()
        ancestor = self.parent
        while ancestor is not None:
            if ancestor.pk == self.pk:
                raise ValidationError(
                    f"Tag '{self.text}' cannot be a descendant of itself."
                )
            if ancestor.pk in seen:
                raise ValidationError("Tag hierarchy contains a cycle.")
            seen.add(ancestor.pk)
            ancestor = ancestor.parent
        return True

    def clean(self):
        super().clean()
        self.check_no_cycle()

    def save(self, *args, **kwargs):
        self.check_no_cycle()
        previous_path = None
        if self.pk is not None:
            previous_path = (
                type(self).objects.filter(pk=self.pk).values_list("path", flat=True).first()
            )
        self.path = self.compute_path()
        super().save(*args, **kwargs)
        # Re-parenting or renaming moves an entire subtree; rewrite it so the
        # descendants' paths stay consistent with their ancestry.
        if previous_path is not None and previous_path != self.path:
            self._rewrite_descendant_paths(previous_path)

    def _rewrite_descendant_paths(self, previous_path):
        prefix = previous_path + self.PATH_SEPARATOR
        descendants = type(self).objects.filter(path__startswith=prefix)
        for descendant in descendants:
            descendant.path = self.path + self.PATH_SEPARATOR + descendant.path[len(prefix):]
            super(ProjectTag, descendant).save(update_fields=["path"])

    # -- tree queries ----------------------------------------------------

    @property
    def display_path(self):
        """The path as a user would read it, e.g. ``SARS-CoV-2/Mpro``."""
        return self.DISPLAY_SEPARATOR.join(self.path.split(self.PATH_SEPARATOR))

    @property
    def depth(self):
        return self.path.count(self.PATH_SEPARATOR)

    def descendants(self):
        """Every tag below this one, at any depth."""
        return type(self).objects.filter(
            path__startswith=self.path + self.PATH_SEPARATOR
        )

    def self_and_descendants(self):
        from django.db.models import Q

        return type(self).objects.filter(
            Q(pk=self.pk) | Q(path__startswith=self.path + self.PATH_SEPARATOR)
        )

    def tagged_projects(self, include_descendants=True):
        """Projects under this node.

        With ``include_descendants`` (the default, and what a nested browser
        wants) a node answers for everything filed beneath it. The stored
        many-to-many is untouched either way: roll-up is a read-time concern,
        never something written back into the database.
        """
        if not include_descendants:
            return self.projects.all()
        return Project.objects.filter(
            tags__in=self.self_and_descendants()
        ).distinct()


class ProjectExport(Model):
    STATUS_PENDING = "pending"
    STATUS_RUNNING = "running"
    STATUS_COMPLETED = "completed"
    STATUS_FAILED = "failed"
    STATUS_CHOICES = [
        (STATUS_PENDING, "Pending"),
        (STATUS_RUNNING, "Running"),
        (STATUS_COMPLETED, "Completed"),
        (STATUS_FAILED, "Failed"),
    ]

    project = ForeignKey(Project, CASCADE, related_name="exports")
    time = DateTimeField(default=timezone.now)
    status = CharField(
        max_length=16, choices=STATUS_CHOICES, default=STATUS_PENDING
    )

    @property
    def file_exists(self):
        """Check if the export file exists on disk"""
        from django.utils.text import slugify
        import os

        project_name = slugify(self.project.name or f"project_{self.project.id}")
        timestamp = self.time.strftime("%Y%m%d_%H%M%S")
        export_file_name = f"{project_name}_export_{timestamp}.ccp4_project.zip"
        export_file_path = os.path.join(
            self.project.directory, "CCP4_EXPORT_FILES", export_file_name
        )
        return os.path.exists(export_file_path)

    def __str__(self):
        return f"{self.project} at {self.time}"


class ProjectImport(Model):
    project = ForeignKey(Project, CASCADE, related_name="imports")
    time = DateTimeField(default=timezone.now)

    def __str__(self):
        return f"{self.project} at {self.time}"


class Job(Model):
    class Status(IntegerChoices):
        UNKNOWN = 0, "Unknown"
        PENDING = 1, "Pending"
        QUEUED = 2, "Queued"
        RUNNING = 3, "Running"
        INTERRUPTED = 4, "Interrupted"
        FAILED = 5, "Failed"
        FINISHED = 6, "Finished"
        RUNNING_REMOTELY = 7, "Running remotely"
        FILE_HOLDER = 8, "File holder"
        TO_DELETE = 9, "To delete"
        UNSATISFACTORY = 10, "Unsatisfactory"

    class Evaluation(IntegerChoices):
        UNKNOWN = 0, "Unknown"
        BEST = 1, "Best"
        GOOD = 2, "Good"
        REJECTED = 3, "Rejected"

    uuid = UUIDField(default=uuid4, unique=True)
    project = ForeignKey(Project, CASCADE, related_name="jobs")
    parent = ForeignKey("self", CASCADE, blank=True, null=True, related_name="children")
    number = CharField(max_length=50)  # 1 or 1.1 etc
    title = CharField(max_length=255)
    status = IntegerField(choices=Status.choices, default=Status.UNKNOWN)
    evaluation = IntegerField(choices=Evaluation.choices, default=Evaluation.UNKNOWN)
    comments = TextField(blank=True)
    creation_time = DateTimeField(default=timezone.now)
    finish_time = DateTimeField(blank=True, null=True)
    task_name = CharField(max_length=100)
    process_id = IntegerField(blank=True, null=True)

    class Meta:
        unique_together = ["project", "number"]

    def __str__(self):
        return f"{self.number} {self.title}"

    @property
    def rel_path(self) -> str:
        path_elements = ["CCP4_JOBS"] + [
            f"job_{element}" for element in self.number.split(".")
        ]
        return "/".join(path_elements)

    @property
    def directory(self):
        path_elements = [f"job_{element}" for element in self.number.split(".")]
        jobs_dir = Path(self.project.directory) / "CCP4_JOBS"
        return jobs_dir.joinpath(*path_elements)


#: Statuses a job does not leave under its own steam. A terminal status is a
#: verdict: whatever wrote it had looked at the outcome, so nothing downstream
#: may overwrite it with a cheerier one. Mirrors TERMINAL_JOB_STATUSES in
#: client/renderer/types/models.ts.
TERMINAL_JOB_STATUSES = frozenset(
    {
        Job.Status.INTERRUPTED,
        Job.Status.FAILED,
        Job.Status.FINISHED,
        Job.Status.UNSATISFACTORY,
    }
)


class JobInteractiveSession(Model):
    """The session of an interactive job: one whose "program" is a window in
    the app (the recorded Moorhen task) rather than a child process.

    The session, not a process, is what is open while the user works. Run
    creates it and sets the job RUNNING without dispatching; finishing it
    dispatches the job so the runner harvests the drop directory. A job
    started from i2run is dispatched first and its plugin waits on this row.
    ``dispatched`` records that a runner owns the job, so finishing then
    only marks the row. See docs/moorhen-task-design.md.
    """

    job = OneToOneField(Job, CASCADE, related_name="interactive_session")
    requested_at = DateTimeField(default=timezone.now)
    last_heartbeat = DateTimeField(blank=True, null=True)
    dispatched = BooleanField(default=False)
    finished = BooleanField(default=False)
    finished_at = DateTimeField(blank=True, null=True)

    def __str__(self):
        return f"session of {self.job}"


class ServerJob(Model):
    job = OneToOneField(Job, CASCADE, primary_key=True)
    server_process_id = IntegerField(blank=True, null=True)
    machine = CharField(max_length=255, blank=True)
    username = CharField(max_length=100, blank=True)
    mechanism = CharField(max_length=32, blank=True)
    remote_path = CharField(max_length=255, blank=True)
    custom_code_file = CharField(max_length=255, blank=True)
    validate = CharField(max_length=32, blank=True)
    key_file_name = CharField(max_length=255, blank=True)
    server_group = CharField(max_length=32, blank=True)

    def __str__(self):
        return str(self.job)


class JobValueKey(Model):
    name = CharField(max_length=50, primary_key=True)
    description = TextField()

    def __str__(self):
        return self.name


class JobFloatValue(Model):
    # If a job is deleted, all its float values should be deleted
    job = ForeignKey(Job, CASCADE, related_name="float_values")
    # Existence of a JobFloatValue should preclude deletion of the corresponding JobValueKey
    key = ForeignKey(JobValueKey, RESTRICT, related_name="+")
    value = FloatField()

    class Meta:
        unique_together = ["job", "key"]

    def __str__(self):
        return f"{self.job} {self.key} = {self.value}"


class JobCharValue(Model):
    # If a job is deleted, all its char values should be deleted
    job = ForeignKey(Job, CASCADE, related_name="char_values")
    # Existence of a JobFloatValue should preclude deletion of the corresponding JobValueKey
    key = ForeignKey(JobValueKey, RESTRICT, related_name="+")
    value = CharField(max_length=255)

    class Meta:
        unique_together = ["job", "key"]

    def __str__(self):
        return f"{self.job} {self.key} = {self.value}"


class FileType(Model):
    name = CharField(max_length=50, primary_key=True)
    description = TextField()

    def __str__(self):
        return self.name


class File(Model):
    class Directory(IntegerChoices):
        JOB_DIR = 1, "Job"
        IMPORT_DIR = 2, "Import"

    uuid = UUIDField(default=uuid4, unique=True)
    name = TextField()
    directory = IntegerField(choices=Directory.choices)
    type = ForeignKey(FileType, RESTRICT, related_name="files")
    sub_type = IntegerField(blank=True, null=True)
    content = IntegerField(blank=True, null=True)
    annotation = TextField(blank=True)
    job = ForeignKey(Job, CASCADE, blank=True, null=True, related_name="files")
    job_param_name = CharField(max_length=255, blank=True)
    # When this file was first found absent from disk; NULL while it is there
    # (or has never been looked for). A cache of the file system, so that the
    # file lists the interface polls need no file-system access: a project on
    # a network mount costs about a millisecond a file to check. Refreshed at
    # defined moments only (lib/utils/files/existence.py), never on a list
    # request.
    missing_since = DateTimeField(blank=True, null=True)

    def __str__(self):
        return self.name

    @property
    def path(self) -> Path:
        if self.directory == File.Directory.JOB_DIR:
            return self.job.directory / self.name
        elif self.directory == File.Directory.IMPORT_DIR:
            return Path(self.job.project.directory) / "CCP4_IMPORTED_FILES" / self.name

    @property
    def rel_path(self) -> str:
        if self.directory == File.Directory.JOB_DIR:
            return self.job.rel_path
        if self.directory == File.Directory.IMPORT_DIR:
            return "CCP4_IMPORTED_FILES"
        return ""


class FileExport(Model):
    file = ForeignKey(File, CASCADE, related_name="exports")
    time = DateTimeField(default=timezone.now)
    name = TextField()

    def __str__(self):
        return f"{self.name} at {self.time}"


class FileImport(Model):
    # MN: Note this has dropped fields lastmodifiedtime importnumber
    file = OneToOneField(File, on_delete=CASCADE, primary_key=True)
    time = DateTimeField(default=timezone.now)
    name = TextField()
    # Free-text provenance narrative the user gives when importing a file
    # ("where did this come from?"). This is the Qt-era ImportFiles.Annotation,
    # named `description` here to keep it clearly distinct from File.annotation
    # -- which is an auto-generated short label ("Imported from data.mtz;
    # Columns: F, SIGF") that the GUI recycles as the file's display name in
    # lists. Blank unless the user opted to describe the source at import time.
    description = TextField(blank=True, default="")
    # `checksum` is the checksum of `file` as it ended up in the project. For
    # anything derived --- an MTZ split down to the columns one parameter
    # wanted --- that is the checksum of the derivative, not of what the user
    # uploaded, so it cannot answer "have I seen this file before?".
    checksum = CharField(max_length=32)
    # `source_checksum` is the checksum of the bytes as uploaded, taken before
    # any splitting or conversion. Blank on rows written before this field
    # existed, and on rows whose source could not be hashed; blank never
    # matches, so those rows simply take no part in duplicate detection.
    source_checksum = CharField(max_length=32, blank=True, default="", db_index=True)
    last_modified = DateTimeField(blank=True, null=True)

    def __str__(self):
        return f"{self.name} at {self.time}"


class FileUse(Model):
    class Role(IntegerChoices):
        OUT = 0, "OUT"
        IN = 1, "IN"

    file = ForeignKey(File, CASCADE, related_name="file_uses")
    job = ForeignKey(Job, CASCADE, related_name="file_uses")
    role = IntegerField(choices=Role.choices)
    job_param_name = CharField(max_length=255, blank=True)

    class Meta:
        unique_together = ["file", "job", "role", "job_param_name"]

    def __str__(self):
        return self.job_param_name


class XData(Model):
    data_class = TextField(db_column="class")
    xml = TextField()
    job = ForeignKey(Job, RESTRICT, blank=True, null=True, related_name="xdatas")

    def __str__(self):
        return self.id


class StagedUpload(Model):
    """A large file being delivered into ``CCP4I2_IMPORT_STAGING_DIR`` in chunks,
    so a cloud/web deployment can import it *by handle* past the body-size caps
    (Next middleware, Django, the ingress) that a direct upload would hit.

    The client never names any part of the path: the directory is this row's
    server-generated ``uuid`` and the filename is sanitised on finish. A row is
    owner-bound (``owner`` is a stable per-user key), so only the user who staged
    a file can import it. State machine: ``staging`` (accepting chunks) ->
    ``ready`` (assembled, verified, importable) -> ``consumed`` (imported; the
    directory is deleted). The sweeper reaps expired and consumed rows.
    """

    class State(TextChoices):
        STAGING = "staging", "staging"
        READY = "ready", "ready"
        CONSUMED = "consumed", "consumed"

    uuid = UUIDField(default=uuid4, unique=True)
    owner = CharField(max_length=255)
    filename = CharField(max_length=255)
    size_bytes = BigIntegerField()
    sha256 = CharField(max_length=64, blank=True)
    state = CharField(max_length=16, choices=State.choices,
                      default=State.STAGING)
    created_at = DateTimeField(default=timezone.now)

    class Meta:
        indexes = [
            Index(fields=["owner", "state"]),
        ]

    def __str__(self):
        return f"{self.uuid} ({self.state})"
