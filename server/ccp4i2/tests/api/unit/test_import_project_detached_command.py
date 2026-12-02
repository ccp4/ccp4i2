"""The detached zip import must be launchable from an installed ccp4i2.

The import endpoint hands the archive to a child process and returns at once.
That child used to be ``ccp4-python manage.py import_ccp4_project_zip <zip>``,
with ``manage.py`` relative to the working directory. From the source tree's
``server/`` that resolves; in the desktop app ccp4i2 is pip-installed into
ccp4-python and there is no ``manage.py`` anywhere, so the child died at once
("can't open file 'manage.py'") after the upload had reported success: the
project simply never appeared (GitHub #885).
"""

import subprocess

from django.conf import settings
from django.core.management import call_command

from ccp4i2.db.management.commands import import_ccp4_project_zip as command


def test_detached_import_does_not_depend_on_manage_py(monkeypatch):
    launched = []
    monkeypatch.setattr(
        subprocess, "Popen", lambda argv, **kwargs: launched.append((argv, kwargs))
    )

    call_command("import_ccp4_project_zip", "/somewhere/a.zip", "/else/b.zip", "--detach")

    assert len(launched) == 2
    for (argv, kwargs), zip_file in zip(launched, ["/somewhere/a.zip", "/else/b.zip"]):
        assert "manage.py" not in argv
        assert argv[1:] == ["-m", "django", "import_ccp4_project_zip", zip_file]
        # "-m django" supplies no default settings module, so the child is told.
        assert kwargs["env"]["DJANGO_SETTINGS_MODULE"] == settings.SETTINGS_MODULE


def test_detached_import_names_an_interpreter():
    argv = command.detached_import_command("/somewhere/a.zip")
    assert argv[0], "no interpreter to run the import with"
