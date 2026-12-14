from ccp4i2.report import Report


class scene_capture_report(Report):
    TASKNAME = "scene_capture"
    RUNNING = False

    def __init__(self, xmlnode=None, jobInfo={}, jobStatus=None, **kw):
        Report.__init__(self, xmlnode=xmlnode, jobInfo=jobInfo, jobStatus=jobStatus, **kw)
        node = None
        if xmlnode is not None:
            # program.xml's root is the SceneCapture element; find() searches
            # descendants only, so look at the root first.
            node = xmlnode if xmlnode.tag == "SceneCapture" else xmlnode.find(".//SceneCapture")
        if node is None:
            self.addText(text="No scene was recorded.")
            return

        name = node.findtext("Name") or ""
        title = node.findtext("Title") or name
        fold = self.addFold(label=title, brief="Scene", initiallyOpen=True)
        fold.addMoorhenLink(label="Open this scene in Moorhen", method="capturedScene")
        thumbnail = node.findtext("Thumbnail")
        if thumbnail:
            fold.addFileLink(label=title, relativePath=thumbnail, fileType="image")

        counts = {
            key: int(node.find(key.capitalize()).get("count", "0"))
            for key in ("elements", "maps", "domains", "superpose")
            if node.find(key.capitalize()) is not None
        }
        summary = [f"Scene '{name}', format version {node.findtext('Version') or '?'}."]
        parts = [f"{n} {k}" for k, n in counts.items() if n]
        if parts:
            summary.append("Draws " + ", ".join(parts) + ".")
        view = node.findtext("View")
        if view:
            summary.append(f"Records the view's {view}.")
        fold.addText(text=" ".join(summary))

        refs = node.findall("Files/File")
        if refs:
            table = fold.addTable(title="Files the scene loads")
            table.addData(title="Name", data=[r.get("name", "") for r in refs])
            table.addData(title="Kind", data=[r.get("kind", "") for r in refs])
            table.addData(title="From", data=[r.get("source", "") for r in refs])
        else:
            fold.addText(text="The scene names no files of its own: it applies to whatever is loaded.")
