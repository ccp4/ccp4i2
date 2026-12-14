from ccp4i2.report import Report


class scene_render_report(Report):
    TASKNAME = "scene_render"
    RUNNING = False

    def __init__(self, xmlnode=None, jobInfo={}, jobStatus=None, **kw):
        Report.__init__(self, xmlnode=xmlnode, jobInfo=jobInfo, jobStatus=jobStatus, **kw)
        node = None
        if xmlnode is not None:
            node = xmlnode if xmlnode.tag == "SceneRender" else xmlnode.find(".//SceneRender")
        if node is None:
            self.addText(text="No picture was rendered.")
            return
        scene = node.findtext("Scene") or ""
        width, height = node.findtext("Width") or "?", node.findtext("Height") or "?"
        title = scene or "Rendered scene"
        fold = self.addFold(label=title, brief="Picture", initiallyOpen=True)
        fold.addText(text=f"{width} by {height} pixels, rendered from the scene without a viewer open.")
        fold.addFileLink(label=title, relativePath=node.findtext("Picture") or "IMAGEOUT.png", fileType="image")
