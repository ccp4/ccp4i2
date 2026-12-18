from django.db import migrations, models


class Migration(migrations.Migration):
    """A file's known absence from disk, cached on its record (issue #918)."""

    dependencies = [
        ("ccp4i2", "0031_campaign_event_picture_composition"),
    ]

    operations = [
        migrations.AddField(
            model_name="file",
            name="missing_since",
            field=models.DateTimeField(blank=True, null=True),
        ),
    ]
