"""scene_render asks the deployment's scene renderer for a picture and writes
what comes back as its output. The renderer is a local HTTP contract; these
tests stand one up in a thread, so the task is exercised end to end with no
browser and no CCP4."""
import json
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer

import pytest

from ccp4i2.core.tasks import get_plugin_class
from ccp4i2.wrappers.scene_render.script.scene_render import (
    DESKTOP_TOKEN_ENV,
    RENDERER_URL_ENV,
    TOKEN_ENV,
    render_scene,
    renderer_token,
    renderer_url,
)

PNG = b"\x89PNG\r\n\x1a\n" + b"\x00" * 32  # enough to be recognised as one
SCENE = "scene: the pocket\nversion: 1\nview:\n  origin: [1, 2, 3]\n"


class FakeRenderer:
    """A renderer that records what it was asked and answers as told."""

    def __init__(self, status=200, body=PNG, content_type="image/png"):
        self.requests = []
        outer = self

        class Handler(BaseHTTPRequestHandler):
            def do_POST(self):
                length = int(self.headers.get("Content-Length", "0"))
                outer.requests.append({
                    "path": self.path,
                    "auth": self.headers.get("Authorization"),
                    "body": json.loads(self.rfile.read(length) or b"{}"),
                })
                self.send_response(status)
                self.send_header("Content-Type", content_type)
                self.end_headers()
                self.wfile.write(body)

            def log_message(self, *args):
                pass

        self.server = HTTPServer(("127.0.0.1", 0), Handler)
        self.thread = threading.Thread(target=self.server.serve_forever, daemon=True)
        self.thread.start()

    @property
    def url(self):
        return f"http://127.0.0.1:{self.server.server_address[1]}"

    def close(self):
        self.server.shutdown()
        self.server.server_close()


@pytest.fixture
def renderer():
    fake = FakeRenderer()
    yield fake
    fake.close()


def _plugin(tmp_path, width=None):
    scene = tmp_path / "in.scene.yaml"
    scene.write_text(SCENE, encoding="utf-8")
    work = tmp_path / "job"
    work.mkdir()
    plugin = get_plugin_class("scene_render")(workDirectory=str(work), name="sr")
    plugin.container.inputData.SCENEIN.setFullPath(str(scene))
    if width is not None:
        plugin.container.controlParameters.WIDTH.set(width)
    return plugin, work


def test_renders_through_the_registered_renderer(tmp_path, monkeypatch, renderer):
    monkeypatch.setenv(RENDERER_URL_ENV, renderer.url + "/")
    monkeypatch.setenv(TOKEN_ENV, "s3cret")
    plugin, work = _plugin(tmp_path, width=800)
    assert plugin.startProcess() == plugin.SUCCEEDED
    assert (work / "IMAGEOUT.png").read_bytes() == PNG
    assert plugin.postProcessCheck()[0] == plugin.SUCCEEDED
    assert plugin.processOutputFiles() == plugin.SUCCEEDED
    assert str(plugin.container.outputData.IMAGEOUT.annotation) == "the pocket (800x1000)"
    program_xml = (work / "program.xml").read_text(encoding="utf-8")
    assert "<Scene>the pocket</Scene>" in program_xml and "<Width>800</Width>" in program_xml
    [request] = renderer.requests
    assert request["path"] == "/render"
    assert request["auth"] == "Bearer s3cret"
    assert request["body"]["yaml"] == SCENE
    assert request["body"]["width"] == 800 and request["body"]["height"] == 1000


def test_the_token_is_its_own_variable_with_the_desktop_as_fallback(monkeypatch):
    monkeypatch.delenv(TOKEN_ENV, raising=False)
    monkeypatch.delenv(DESKTOP_TOKEN_ENV, raising=False)
    assert renderer_token() is None
    monkeypatch.setenv(DESKTOP_TOKEN_ENV, "desktop")       # the desktop app sets both; this is the fallback
    assert renderer_token() == "desktop"
    monkeypatch.setenv(TOKEN_ENV, "server-secret")         # a server deployment sets only this one
    assert renderer_token() == "server-secret"


def test_no_renderer_blocks_at_validation_and_fails_at_run(tmp_path, monkeypatch):
    monkeypatch.delenv(RENDERER_URL_ENV, raising=False)
    assert renderer_url() == ""
    plugin, work = _plugin(tmp_path)
    report = plugin.validity()
    assert report.maxSeverity() >= 4
    assert "No scene renderer" in report.report()
    assert plugin.startProcess() == plugin.FAILED
    assert not (work / "IMAGEOUT.png").exists()


def test_renderer_error_is_reported_in_its_own_words(tmp_path, monkeypatch):
    fake = FakeRenderer(status=500, body=json.dumps({"error": "the scene names file 999, which this project lacks"}).encode(),
                        content_type="application/json")
    try:
        monkeypatch.setenv(RENDERER_URL_ENV, fake.url)
        plugin, work = _plugin(tmp_path)
        assert plugin.startProcess() == plugin.FAILED
        assert "file 999" in plugin.errorReport.report()
        assert not (work / "IMAGEOUT.png").exists()
    finally:
        fake.close()


def test_a_non_png_answer_is_refused(tmp_path, monkeypatch):
    fake = FakeRenderer(status=200, body=b"<html>login</html>", content_type="text/html")
    try:
        with pytest.raises(RuntimeError, match="did not return a PNG"):
            render_scene(fake.url, SCENE)
    finally:
        fake.close()


def test_unreachable_renderer(tmp_path):
    with pytest.raises(RuntimeError, match="could not be reached"):
        render_scene("http://127.0.0.1:9", SCENE, timeout=2)
