#!/usr/bin/env node
// A scene renderer for deployments without the desktop app: a scene in, a
// PNG out, from headless Chrome on the app's own render page.
//
//   node scripts/scene-renderer-headless.mjs --base http://localhost:3420 [--port 3422]
//        [--token <secret>] [--page-header "Authorization: Bearer <...>"] [--chrome <path>]
//
// Implements the scene-renderer contract the scene_render task speaks
// (docs/scene-capture.md): POST /render with {"yaml", "project", "width",
// "height"}, answered with image/png, or a JSON {"error"} with another
// status. Register it with the server by setting CCP4I2_SCENE_RENDERER_URL to
// this service's URL before the server starts; with --token, the task's
// CCP4I2_LOCAL_SESSION_TOKEN must match.
//
// The desktop app has its own implementation of the same contract
// (client/main/ccp4i2-scene-renderer.ts: a hidden Electron window). This one
// is the reference for everything else: a dev server, a container in a
// server deployment, CI. It is Moorhen in a browser with no display, so a
// render takes tens of seconds on a software GPU and renders are serialised.
//
// Authentication to the APP (as opposed to this service) is the deployment's
// business: pass --page-header to add a header to every request the render
// page makes, for a deployment whose API needs one. The dev server needs none.
//
// Needs Node 22+ (global fetch and WebSocket) and Google Chrome.
import { spawn } from "node:child_process";
import fs from "node:fs";
import http from "node:http";
import os from "node:os";
import path from "node:path";

const args = process.argv.slice(2);
const opt = (name, fallback) => {
  const i = args.indexOf(name);
  return i >= 0 ? args[i + 1] : fallback;
};
const BASE = opt("--base", "http://localhost:3420").replace(/\/$/, "");
const PORT = Number(opt("--port", "3422"));
const TOKEN = opt("--token", process.env.CCP4I2_LOCAL_SESSION_TOKEN || "");
const PAGE_HEADER = opt("--page-header", "");
const CHROME =
  opt("--chrome", process.env.CHROME) ||
  "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome";
const READY_TIMEOUT_MS = 180_000;
const RENDER_TIMEOUT_MS = 240_000;

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
const clamp = (v, fallback, min = 200, max = 4096) => {
  const n = Number(v);
  return Number.isFinite(n) ? Math.min(max, Math.max(min, Math.round(n))) : fallback;
};

// ---- one Chrome, a fresh tab per render ---------------------------------------
const profile = fs.mkdtempSync(path.join(os.tmpdir(), "scene-renderer-chrome-"));
const chrome = spawn(CHROME, [
  "--headless=new", "--remote-debugging-port=0", `--user-data-dir=${profile}`,
  "--hide-scrollbars", "--use-angle=swiftshader", "--enable-unsafe-swiftshader",
  "--ignore-gpu-blocklist", "about:blank",
], { stdio: "ignore" });
let devtoolsPort;
for (let i = 0; i < 100 && !devtoolsPort; i++) {
  await sleep(100);
  try {
    devtoolsPort = fs.readFileSync(path.join(profile, "DevToolsActivePort"), "utf-8").split("\n")[0];
  } catch {}
}
if (!devtoolsPort) throw new Error("Chrome did not start");

async function connect(wsUrl) {
  const ws = new WebSocket(wsUrl);
  await new Promise((r, e) => { ws.onopen = r; ws.onerror = e; });
  let id = 0;
  const pending = new Map();
  ws.onmessage = (ev) => {
    const m = JSON.parse(ev.data);
    if (m.id && pending.has(m.id)) { pending.get(m.id)(m); pending.delete(m.id); }
  };
  const send = (method, params = {}) => new Promise((r) => {
    const i = ++id;
    pending.set(i, r);
    ws.send(JSON.stringify({ id: i, method, params }));
  });
  const evaluate = async (expression, timeoutMs = 60_000) => {
    const m = await Promise.race([
      send("Runtime.evaluate", { expression, awaitPromise: true, returnByValue: true }),
      sleep(timeoutMs).then(() => { throw new Error("page step timed out"); }),
    ]);
    if (m.result?.exceptionDetails) {
      throw new Error(m.result.exceptionDetails.exception?.description || "page error");
    }
    return m.result?.result?.value;
  };
  return { ws, send, evaluate };
}
const browser = await connect((await (await fetch(`http://127.0.0.1:${devtoolsPort}/json/version`)).json()).webSocketDebuggerUrl);

async function renderInTab({ yaml, project, width, height }) {
  const { targetId } = (await browser.send("Target.createTarget", { url: "about:blank" })).result;
  const target = (await (await fetch(`http://127.0.0.1:${devtoolsPort}/json/list`)).json())
    .find((t) => t.id === targetId);
  const page = await connect(target.webSocketDebuggerUrl);
  try {
    await page.send("Emulation.setDeviceMetricsOverride", { width, height, deviceScaleFactor: 1, mobile: false });
    await page.send("Page.enable");
    await page.send("Runtime.enable");
    if (PAGE_HEADER) {
      const [name, ...rest] = PAGE_HEADER.split(":");
      await page.send("Network.enable");
      await page.send("Network.setExtraHTTPHeaders", { headers: { [name.trim()]: rest.join(":").trim() } });
    }
    const query = project ? `?project=${encodeURIComponent(project)}` : "";
    await page.send("Page.navigate", { url: `${BASE}/ccp4i2/moorhen-page/render${query}` });
    const started = Date.now();
    for (;;) {
      const ready = await page.evaluate("Boolean(window.__ccp4i2Render && window.__ccp4i2Render.ready)").catch(() => false);
      if (ready) break;
      if (Date.now() - started > READY_TIMEOUT_MS) throw new Error("the viewer did not come up in time");
      await sleep(1000);
    }
    const result = await page.evaluate(
      `window.__ccp4i2Render.render(${JSON.stringify(yaml)}, ${width})`,
      RENDER_TIMEOUT_MS,
    );
    if (!result?.dataUrl) throw new Error(result?.error || "the viewer returned no picture");
    const png = Buffer.from(result.dataUrl.split(",", 2)[1] ?? "", "base64");
    if (png.length < 8 || png.subarray(0, 4).toString("binary") !== "\x89PNG") {
      throw new Error("the viewer returned something that is not a PNG");
    }
    return png;
  } finally {
    page.ws.close();
    await browser.send("Target.closeTarget", { targetId }).catch(() => undefined);
  }
}

// ---- the service -------------------------------------------------------------------
let queue = Promise.resolve();
const server = http.createServer((req, res) => {
  const reply = (status, body, type) => {
    res.writeHead(status, { "Content-Type": type, "Content-Length": Buffer.byteLength(body) });
    res.end(body);
  };
  const fail = (status, error) => reply(status, JSON.stringify({ error }), "application/json");
  if (req.method === "GET" && req.url === "/health") return reply(200, JSON.stringify({ ok: true, base: BASE }), "application/json");
  if (req.method !== "POST" || req.url !== "/render") return fail(404, "not found");
  if (TOKEN && req.headers.authorization !== `Bearer ${TOKEN}`) return fail(401, "unauthorised");
  const chunks = [];
  req.on("data", (c) => chunks.push(c));
  req.on("end", () => {
    let request;
    try { request = JSON.parse(Buffer.concat(chunks).toString("utf-8")); }
    catch { return fail(400, "the request body is not JSON"); }
    if (typeof request?.yaml !== "string" || !request.yaml.trim()) return fail(400, "the request carries no scene");
    const job = {
      yaml: request.yaml, project: request.project || "",
      width: clamp(request.width, 1600), height: clamp(request.height, 1000),
    };
    queue = queue.catch(() => undefined).then(() => renderInTab(job)).then(
      (png) => { reply(200, png, "image/png"); console.log(`rendered ${job.width}x${job.height}, ${png.length} bytes`); },
      (err) => { fail(500, err instanceof Error ? err.message : String(err)); console.error("render failed:", err?.message || err); },
    );
  });
});
server.listen(PORT, "127.0.0.1", () => {
  console.log(`Scene renderer listening on http://127.0.0.1:${PORT} for ${BASE}`);
  console.log(`Register it: export CCP4I2_SCENE_RENDERER_URL=http://127.0.0.1:${PORT}`);
});
const shutdown = () => { try { chrome.kill(); } catch {} fs.rmSync(profile, { recursive: true, force: true }); process.exit(0); };
process.on("SIGINT", shutdown);
process.on("SIGTERM", shutdown);
