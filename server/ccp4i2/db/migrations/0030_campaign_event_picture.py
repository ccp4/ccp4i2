from django.db import migrations, models
import django.db.models.deletion


class Migration(migrations.Migration):

    dependencies = [
        ("ccp4i2", "0029_add_picture_file_type"),
    ]

    operations = [
        migrations.AddField(
            model_name="campaignevent",
            name="picture_job",
            field=models.ForeignKey(
                blank=True, null=True, on_delete=django.db.models.deletion.SET_NULL,
                related_name="+", to="ccp4i2.job",
            ),
        ),
        migrations.AddField(
            model_name="campaignevent",
            name="picture_param",
            field=models.CharField(blank=True, default="", max_length=64),
        ),
    ]
