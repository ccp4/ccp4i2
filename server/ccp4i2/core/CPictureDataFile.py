"""CPictureDataFile - a rendered picture (PNG) a job produced.

A picture of a view: the thumbnail saved beside a Moorhen scene
(wrappers/scene_capture), or a scene rendered to an image without a viewer
open (wrappers/scene_render). Registered as file type ``image/png`` so it is
gleaned, listed and exported like any other file, and shown inline by the
report's file link.

Resolvable by the def.xml class-name lookup via
``ccp4i2.core.CPictureDataFile``.
"""
from ccp4i2.core.base_object.cdata_file import CDataFile


class CPictureDataFile(CDataFile):
    class Meta:
        qualifiers = {
            "mimeTypeName": "image/png",
            "mimeTypeDescription": "Picture",
            "fileExtensions": ["png"],
            "guiLabel": "Picture",
            "toolTip": "A rendered picture of a view (PNG)",
        }
