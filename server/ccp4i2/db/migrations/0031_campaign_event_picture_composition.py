from django.db import migrations, models


class Migration(migrations.Migration):

    dependencies = [
        ("ccp4i2", "0030_campaign_event_picture"),
    ]

    operations = [
        migrations.AddField(
            model_name="campaignevent",
            name="picture_composition",
            field=models.IntegerField(blank=True, null=True),
        ),
    ]
