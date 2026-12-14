"""scene_render end to end through i2run, against a renderer that is a
thread in this process: the job asks it for a picture and gleans what
comes back. No browser and no CCP4 program is involved."""
import json
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer

import pytest

from .utils import i2run

PNG = b"\x89PNG\r\n\x1a\n" + bytes(range(64))
SCENE = "scene: gamma, from the side\nversion: 1\nview:\n  origin: [0, 0, 0]\n"


@pytest.fixture
def renderer(monkeypatch):
    seen = []

    class Handler(BaseHTTPRequestHandler):
        def do_POST(self):
            length = int(self.headers.get("Content-Length", "0"))
            seen.append(json.loads(self.rfile.read(length)))
            self.send_response(200)
            self.send_header("Content-Type", "image/png")
            self.end_headers()
            self.wfile.write(PNG)

        def log_message(self, *args):
            pass

    server = HTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    monkeypatch.setenv("CCP4I2_SCENE_RENDERER_URL", f"http://127.0.0.1:{server.server_address[1]}")
    yield seen
    server.shutdown()
    server.server_close()


def test_scene_render_round_trips(tmp_path, renderer):
    scene = tmp_path / "side.scene.yaml"
    scene.write_text(SCENE, encoding="utf-8")
    args = ["scene_render", "--SCENEIN", f"fullPath={scene}", "--WIDTH", "640", "--HEIGHT", "480"]
    with i2run(args) as job:
        assert (job / "IMAGEOUT.png").read_bytes() == PNG
        program_xml = (job / "program.xml").read_text()
        assert "<Width>640</Width>" in program_xml and "<Scene>gamma, from the side</Scene>" in program_xml
    [request] = renderer
    assert request["yaml"] == SCENE and request["width"] == 640 and request["height"] == 480
