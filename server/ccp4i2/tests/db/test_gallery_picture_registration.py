"""scene_gallery registers each picture as a File when it is written, with
the gleaner's own key, so a pass the worker stops keeps what it made and
the gleaner at a normal finish updates rather than doubles the rows."""
from pathlib import Path
from shutil import rmtree
from tempfile import mkdtemp

from django.test import TestCase

from ...db import models
from ...wrappers.scene_gallery.script.scene_gallery import PICTURE_MIME, register_picture


class RegisterPictureTests(TestCase):
    def setUp(self):
        self.root = Path(mkdtemp(prefix="ccp4i2-gallery-reg-"))
        project = models.Project.objects.create(name="camp", directory=str(self.root / "camp"))
        self.job = models.Job.objects.create(project=project, number="7", title="gallery",
                                             task_name="scene_gallery", status=models.Job.Status.RUNNING)

    def tearDown(self):
        rmtree(self.root, ignore_errors=True)

    def test_a_written_picture_has_a_file_row_at_once(self):
        row = register_picture(models, self.job, "PICTURES[0]", "gallery_0000.png", "x0001 event 1")
        self.assertEqual(row.job, self.job)
        self.assertEqual(row.job_param_name, "PICTURES[0]")
        self.assertEqual(row.type.name, PICTURE_MIME)
        self.assertEqual(row.directory, models.File.Directory.JOB_DIR)
        self.assertEqual(row.path, self.job.directory / "gallery_0000.png")

    def test_registering_the_same_parameter_again_updates_the_one_row(self):
        register_picture(models, self.job, "PICTURES[0]", "gallery_0000.png", "first")
        register_picture(models, self.job, "PICTURES[0]", "gallery_0000.png", "second")
        rows = models.File.objects.filter(job=self.job, job_param_name="PICTURES[0]")
        self.assertEqual(rows.count(), 1)
        self.assertEqual(rows.get().annotation, "second")

    def test_the_rows_satisfy_the_next_pass(self):
        """What _pictured looks for: a File with the event's recorded job and parameter."""
        from ...wrappers.scene_gallery.script.scene_gallery import scene_gallery
        register_picture(models, self.job, "PICTURES[3]", "gallery_0003.png", "x0004 event 2")

        class Event:
            id, picture_job_id, picture_param = 42, self.job.id, "PICTURES[3]"

        self.assertEqual(scene_gallery._pictured(models, [Event()]), {42})
