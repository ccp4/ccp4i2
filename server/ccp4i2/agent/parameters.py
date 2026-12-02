"""A job's parameters as an agent can use them: one line each.

The container's JSON (the ``container`` endpoint) is complete and large —
some 300 KB for a Phaser job, most of it the qualifiers of every sub-field
of every file. An agent needs, per parameter: where it is, what the interface
calls it, its value, whether it must be set, and its choices.
"""
from ..core.base_object.cdata_file import CDataFile
from ..core.base_object.fundamental_types import CList
from ..core.base_object.ccontainer import CContainer

SECTIONS = ("inputData", "controlParameters", "outputData")
_BASIC = (str, int, float, bool, type(None))


def _qualifier(obj, key):
    try:
        value = obj.get_qualifier(key)
    except Exception:  # a class with an unusual qualifier store
        return None
    return value if value not in ("", [], NotImplemented) else None


def _plain(value):
    if isinstance(value, _BASIC):
        return value
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    return str(value)


def _is_set(obj):
    try:
        return bool(obj.isSet())
    except Exception:
        return False


def _value(obj):
    if isinstance(obj, CDataFile):
        if not _is_set(obj):
            return None
        annotation = getattr(obj, "annotation", None)
        out = {"file": str(getattr(obj, "baseName", "") or "")}
        if annotation is not None and str(annotation):
            out["annotation"] = str(annotation)
        db_file_id = getattr(obj, "dbFileId", None)
        if db_file_id is not None and str(db_file_id):
            out["fileId"] = str(db_file_id)
        return out
    if isinstance(obj, CList):
        return [_value(item) for item in obj]
    children = [c for c in obj.children() if c.objectName() and not c.objectName().startswith("_")]
    if children:  # a composite (an ensemble, a cell): its set fields
        fields = {c.objectName(): _value(c) for c in children if _is_set(c)}
        return {k: v for k, v in fields.items() if v not in (None, [], "")} or None
    try:
        value = obj.get()
    except Exception:
        value = str(obj)
    return _plain(value)


def _fields(item, depth=0):
    """What an item of a list holds: each field's class, label, choices and,
    for a list inside it, its own item fields. A file field takes
    {"file": "<reference or file id>"}."""
    out = {}
    for child in item.children():
        name = child.objectName()
        if not name or name.startswith("_"):
            continue
        field = {"class": type(child).__name__}
        label = _qualifier(child, "guiLabel")
        if label:
            field["label"] = str(label)
        if isinstance(child, CDataFile):
            field["value"] = '{"file": "<reference like [3].XYZOUT[0], or a file id>"}'
        enumerators = _qualifier(child, "enumerators")
        if enumerators:
            field["choices"] = _plain(enumerators)
        default = _qualifier(child, "default")
        if default is not None and not isinstance(child, CDataFile):
            field["default"] = _plain(default)
        if isinstance(child, CList) and depth < 3:
            field["item_fields"] = _fields(child.makeItem(), depth + 1)
        elif not isinstance(child, CDataFile) and depth < 3 and any(
                c.objectName() for c in child.children()):
            field["fields"] = _fields(child, depth + 1)
        out[name] = field
    return out


def describe(obj, path):
    entry = {"path": path, "class": type(obj).__name__}
    label = _qualifier(obj, "guiLabel")
    if label:
        entry["label"] = str(label)
    tip = _qualifier(obj, "toolTip")
    if tip:
        entry["tip"] = str(tip)
    entry["set"] = _is_set(obj)
    value = _value(obj)
    if value not in (None, [], ""):
        entry["value"] = value
    if _qualifier(obj, "allowUndefined") is False:
        entry["required"] = True
    enumerators = _qualifier(obj, "enumerators")
    if enumerators:
        entry["choices"] = _plain(enumerators)
        menu = _qualifier(obj, "menuText")
        if menu and len(menu) == len(enumerators):
            entry["choice_labels"] = _plain(menu)
    default = _qualifier(obj, "default")
    if default is not None and not isinstance(obj, CDataFile):
        entry["default"] = _plain(default)
    if isinstance(obj, CDataFile):
        mime = _qualifier(obj, "mimeTypeName")
        if mime:
            entry["file_type"] = str(mime)
        selection = getattr(getattr(obj, "selection", None), "text", None)
        if selection is not None and path.startswith("inputData."):
            # A model's atom selection ("A/" for one chain) is a field of the
            # file, so it was listed nowhere: Haiku looked for it on Phaser and
            # coordinate_selector, whose only purpose it is, found none, and
            # made three selector jobs it never ran (round r3, cdk1 jobs 5-7)
            entry["selection"] = {"path": f"{path}.selection.text",
                                  "value": str(selection) if _is_set(selection) else ""}
    if isinstance(obj, CList):
        # Set a list whole, as the interface does: a JSON array of items
        try:
            entry["item_fields"] = _fields(obj.makeItem())
        except Exception:  # a list whose item cannot be built here
            pass
    return entry


def _walk(container, prefix):
    for child in container.children():
        name = child.objectName()
        if not name or name.startswith("_"):
            continue
        path = f"{prefix}.{name}"
        if isinstance(child, CContainer):
            yield from _walk(child, path)
        else:
            yield child, path


def summarise(container, sections=None, only_set=False, query=None):
    """The parameters of a job's container, one dict each, in def.xml order.

    ``sections`` limits it to some sections by name; by default every
    container the task declares is read -- inputData, controlParameters,
    outputData, and a task's own (slicendice's modelParameters, mrparse's
    options). A fixed list of three hid modelParameters: set_parameter
    on MIN_SPLITS reported "set: false" though it had taken, and a query
    found nothing (an agent run, 2026-10-11). ``only_set`` keeps those with
    a value; ``query`` those whose path or label contains it.
    """
    query = query.lower() if query else None
    out = []
    for section in container.children():
        name = section.objectName()
        if not isinstance(section, CContainer) or not name or name.startswith("_"):
            continue
        if sections is None and name.startswith("gui"):
            continue  # guiAdmin, guiParameters: the app's own state, not the task's inputs
        if sections is not None and name not in sections:
            continue
        for obj, path in _walk(section, name):
            try:
                entry = describe(obj, path)
            except Exception as err:  # never let one odd class hide the rest
                entry = {"path": path, "class": type(obj).__name__, "error": str(err)}
            if only_set and not entry.get("set"):
                continue
            if query and query not in path.lower() and query not in entry.get("label", "").lower():
                continue
            out.append(entry)
    return out
