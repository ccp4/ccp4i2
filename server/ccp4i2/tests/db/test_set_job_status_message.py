"""``set_job_status --message`` puts the worker's reason into the job's
diagnostic.xml, so a job killed from outside says why it failed."""
import xml.etree.ElementTree as ET
from pathlib import Path
from shutil import rmtree
from tempfile import mkdtemp

from django.core.management import call_command
from django.test import TestCase

from ...db.models import Job, Project


class SetJobStatusMessageTests(TestCase):
    def setUp(self):
        self.root = Path(mkdtemp(prefix="ccp4i2-set-status-"))
        self.project = Project.objects.create(name="limits", directory=str(self.root / "limits"))
        self.job = Job.objects.create(project=self.project, number="1", title="gallery",
                                      task_name="scene_gallery", status=Job.Status.RUNNING)

    def tearDown(self):
        rmtree(self.root, ignore_errors=True)

    def _entries(self):
        path = self.job.directory / "diagnostic.xml"
        return [(e.findtext("class"), e.findtext("details"), e.findtext("severity"))
                for e in ET.parse(path).getroot().findall("errorReport")]

    def test_message_is_recorded_as_an_error_from_the_worker(self):
        call_command("set_job_status", "-ju", str(self.job.uuid), "-s", "FAILED",
                     "--message", "The worker stopped this job after 3600 s")
        self.job.refresh_from_db()
        self.assertEqual(self.job.status, Job.Status.FAILED)
        self.assertEqual(self._entries(), [("worker", "The worker stopped this job after 3600 s", "4")])

    def test_without_a_message_nothing_is_written(self):
        call_command("set_job_status", "-ju", str(self.job.uuid), "-s", "FAILED")
        self.job.refresh_from_db()
        self.assertEqual(self.job.status, Job.Status.FAILED)
        self.assertFalse((self.job.directory / "diagnostic.xml").exists())

    def test_message_is_appended_to_the_jobs_own_diagnostics(self):
        self.job.directory.mkdir(parents=True)
        (self.job.directory / "diagnostic.xml").write_text(
            "<errorReportList><errorReport><class>scene_gallery</class><code>203</code>"
            "<details>x0001 event 2: no receipt</details><name/><severity>2</severity>"
            "</errorReport></errorReportList>")
        call_command("set_job_status", "-ju", str(self.job.uuid), "-s", "FAILED", "-m", "stopped")
        self.assertEqual([e[0] for e in self._entries()], ["scene_gallery", "worker"])
