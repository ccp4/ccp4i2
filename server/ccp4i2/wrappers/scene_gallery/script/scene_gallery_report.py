from ccp4i2.report import Report


class scene_gallery_report(Report):
    TASKNAME = "scene_gallery"
    RUNNING = False

    def __init__(self, xmlnode=None, jobInfo={}, jobStatus=None, **kw):
        Report.__init__(self, xmlnode=xmlnode, jobInfo=jobInfo, jobStatus=jobStatus, **kw)
        node = None
        if xmlnode is not None:
            node = xmlnode if xmlnode.tag == "SceneGallery" else xmlnode.find(".//SceneGallery")
        if node is None:
            self.addText(text="No pictures were rendered.")
            return
        total, planned = node.get("total", "0"), node.get("planned", "0")
        rendered, failed = node.get("rendered", "0"), node.get("failed", "0")
        summary = f"{rendered} of {planned} events pictured"
        if total != planned:
            summary += f" ({total} in the campaign; the rest already had pictures)"
        if failed != "0":
            summary += f"; {failed} failed"
        if node.get("maxResolution"):
            summary += (f"; {node.get('skippedResolution', '0')} events in {node.get('datasetsSkipped', '0')} datasets "
                        f"beyond {node.get('maxResolution')} A left out")
        if node.get("sites"):
            summary += (f"; only events in {node.get('sites')} "
                        f"({node.get('skippedSites', '0')} elsewhere left out)")
        self.addText(text=summary + ". The campaign overview shows them beside the verdicts.")

        pictures = node.findall("Picture")
        if pictures:
            # A grid of thumbnails, loaded as they scroll into view, each a
            # click from its full picture: a pass of several hundred events
            # as one page rather than a list as long as the pass.
            fold = self.addFold(label="Pictures", brief="Pictures", initiallyOpen=True)
            fold.addPictureGrid([{"label": pic.get("label", ""), "relativePath": pic.get("file", "")}
                                 for pic in pictures], thumbWidth=240)
        failures = [f.text for f in node.findall("Failure") if f.text]
        if failures:
            fold = self.addFold(label="Not pictured", brief="Failures", initiallyOpen=False)
            for failure in failures:
                fold.addText(text=failure)
