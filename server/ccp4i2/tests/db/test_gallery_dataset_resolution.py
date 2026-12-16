"""The gallery's resolution limit reads each dataset's resolution the way
the PanDDA staging does: from the header of its latest finished
refinement's reflections."""
from pathlib import Path
from shutil import rmtree
from tempfile import mkdtemp

import pytest
from django.test import TestCase

from ...db import models
from ...wrappers.scene_gallery.script.scene_gallery import dataset_resolutions


def write_mtz(path: Path, resolution: float) -> None:
    gemmi = pytest.importorskip("gemmi")
    mtz = gemmi.Mtz(with_base=True)
    mtz.spacegroup = gemmi.find_spacegroup_by_name("P 1")
    mtz.set_cell_for_all(gemmi.UnitCell(20, 20, 20, 90, 90, 90))
    mtz.add_dataset("d")
    mtz.add_column("F", "F")
    # One reflection at the wanted resolution: d = a / h for an orthogonal cell.
    import numpy as np
    h = round(20.0 / resolution)
    mtz.set_data(np.array([[h, 0, 0, 1.0]], dtype=np.float32))
    mtz.write_to_file(str(path))


class DatasetResolutionTests(TestCase):
    def setUp(self):
        self.root = Path(mkdtemp(prefix="ccp4i2-gallery-res-"))
        self.group = models.ProjectGroup.objects.create(name="camp")
        self.projects = {}
        for name, resolution in (("x1", 1.8), ("x2", 2.9), ("x3", None)):
            project = models.Project.objects.create(name=name, directory=str(self.root / name))
            models.ProjectGroupMembership.objects.create(
                group=self.group, project=project, type=models.ProjectGroupMembership.MembershipType.MEMBER)
            self.projects[name] = project
            if resolution is not None:
                job = models.Job.objects.create(project=project, number="2", title="dimple", task_name="dimple",
                                                status=models.Job.Status.FINISHED)
                job.directory.mkdir(parents=True)
                write_mtz(job.directory / "final.mtz", resolution)

    def tearDown(self):
        rmtree(self.root, ignore_errors=True)

    def test_each_dataset_reports_its_refinement_resolution_or_none(self):
        out = dataset_resolutions(models, self.group)
        self.assertAlmostEqual(out[self.projects["x1"].id], 1.8, places=1)
        self.assertAlmostEqual(out[self.projects["x2"].id], 2.9, places=1)
        self.assertIsNone(out[self.projects["x3"].id])
