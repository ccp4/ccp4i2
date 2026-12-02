import os
import subprocess
from django.conf import settings
from django.core.management.base import BaseCommand, CommandError

from ccp4i2.db.import_i2xml import ProjectArchiveError, import_ccp4_project_zip
from ccp4i2.lib.dispatch.local import _find_python_interpreter


def detached_import_command(zip_file) -> list:
    """The argv that imports one archive in a child process.

    ``-m django``, not ``manage.py``: a relative ``manage.py`` only resolves
    when the server's working directory is the source tree's ``server/``. The
    desktop app runs ccp4i2 pip-installed into ccp4-python, where there is no
    ``manage.py`` at all, so every zip import died in the child with "can't
    open file 'manage.py'" while the upload had already reported success.
    """
    python, _ = _find_python_interpreter()
    return [python, "-m", "django", "import_ccp4_project_zip", str(zip_file)]


def detached_import_environment() -> dict:
    """The child's environment: ours, with the settings module spelled out.

    ``manage.py`` used to supply a default settings module; ``-m django`` has
    none, so name the one this process is running on.
    """
    env = os.environ.copy()
    env["DJANGO_SETTINGS_MODULE"] = settings.SETTINGS_MODULE
    return env


class Command(BaseCommand):

    help = "Import a project"
    requires_system_checks = []

    def add_arguments(self, parser):
        parser.add_argument("zip_file", nargs="*")
        parser.add_argument("-d", "--detach", help="Detach job", action="store_true")

    def handle(self, *args, **options):
        zip_files = options["zip_file"]
        if not zip_files:
            raise CommandError("No zip file to import")

        if options["detach"]:
            # One child per archive, each argument passed separately: joining
            # them into a single argv element made every import after the first
            # arrive as part of one unopenable path.
            for zip_file in zip_files:
                _ = subprocess.Popen(
                    detached_import_command(zip_file),
                    env=detached_import_environment(),
                    start_new_session=True,
                )
        else:
            for zip_file in zip_files:
                try:
                    import_ccp4_project_zip(
                        zip_file, relocate_path=settings.CCP4I2_PROJECTS_DIR
                    )
                except ProjectArchiveError as err:
                    # A bad archive is the user's problem to fix, not a
                    # traceback: say what is wrong with it and stop.
                    raise CommandError(f"{zip_file}: {err}") from err
