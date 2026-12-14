from django.db import migrations


def add_picture_file_type(apps, schema_editor):
    FileType = apps.get_model("ccp4i2", "FileType")
    FileType.objects.get_or_create(
        name="image/png",
        defaults={"description": "Picture"},
    )


def remove_picture_file_type(apps, schema_editor):
    FileType = apps.get_model("ccp4i2", "FileType")
    FileType.objects.filter(name="image/png").delete()


class Migration(migrations.Migration):

    dependencies = [
        ("ccp4i2", "0028_site_evaluation_per_reviewer"),
    ]

    operations = [
        migrations.RunPython(add_picture_file_type, remove_picture_file_type),
    ]
