"""CPictureDataFile: a rendered picture (PNG) as a typed project file, and
its registration as file type 43 (image/png) alongside the other types."""
from ccp4i2.core.CPictureDataFile import CPictureDataFile
from ccp4i2.core.cdata_registry import CORE_MODULES
from ccp4i2.db.ccp4i2_static_data import FILETYPELIST, FILETYPES_CLASS, FILETYPES_TEXT


def test_picture_file_type_qualifiers():
    f = CPictureDataFile(name="pic")
    assert f.qualifiers("mimeTypeName") == "image/png"
    assert f.qualifiers("fileExtensions") == ["png"]
    assert f.qualifiers("guiLabel") == "Picture"


def test_picture_type_is_registered_once_in_every_table():
    rows = [row for row in FILETYPELIST if row[1] == "image/png"]
    assert rows == [(43, "image/png", "Picture")]
    assert FILETYPES_TEXT.count("image/png") == 1
    assert FILETYPES_CLASS.count("PictureDataFile") == 1
    # The three tables are parallel: the mime's index is the class's index.
    assert FILETYPES_TEXT.index("image/png") == FILETYPES_CLASS.index("PictureDataFile") == 43
    assert "ccp4i2.core.CPictureDataFile" in CORE_MODULES
