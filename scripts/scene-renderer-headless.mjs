#!/usr/bin/env node
// A scene renderer for deployments without the desktop app: a scene in, a
// PNG out, from headless Chrome on the app's own render page.
//
//   node scripts/scene-renderer-headless.mjs --base http://localhost:3420
//        [--host 127.0.0.1] [--port 3422] [--token <secret>]
//        [--page-header "Name: value"]...  [--page-header-file <path>]
//        [--page-header-command "<command printing header lines>"]
//        [--renders-per-page 50] [--chrome <path>] [--verbose]
//
// Implements the scene-renderer contract the scene_render task speaks
// (docs/scene-capture.md): POST /render with {"yaml", "project", "width",
// "height"}, answered with image/png, or a JSON {"error"} with another
// status; GET /health. Register it with the server by setting
// CCP4I2_SCENE_RENDERER_URL to this service's URL before the server starts.
// With a token (--token, or CCP4I2_SCENE_RENDERER_TOKEN in the environment)
// callers must send it as a bearer; the task reads the same variable.
//
// The desktop app has its own implementation of the same contract
// (client/main/ccp4i2-scene-renderer.ts: a hidden Electron window). This one
// is the reference for everything else: a dev server, a container in a
// server deployment, CI. It is Moorhen in a browser with no display, so a
// render takes tens of seconds on a software GPU and renders are serialised.
//
// Listening: --host 127.0.0.1 by default. A service in its own container
// listens on 0.0.0.0 and relies on the network (and the token) to decide who
// may ask.
//
// Authentication to the APP, as opposed to this service, is the deployment's
// business. The render page lives outside the app's login gate
// (/ccp4i2/render) and its API calls carry whatever headers you give here:
//   --page-header "Authorization: Bearer <token>"   fixed for the service's life
//   --page-header-file <path>     one "Name: value" per line, re-read before every render
//   --page-header-command "<cmd>" run before every render; its stdout is header lines
// The last two exist because a deployment's tokens expire: a managed identity
// or a token refresher writes the file (or answers the command) and a
// five-hour gallery pass keeps working. If the file cannot be read or the
// command fails, that render fails at once with the error (the command's
// stderr), rather than waiting out the page timeout without a credential.
// The dev server needs none of this.
//
// Timing: a render answers within ~220 s at worst (120 s for the page to come
// up, 100 s for the scene), which stays under the 240 s request limit some
// ingresses impose. The scene_render task waits 300 s.
//
// The page is kept warm. Most of a picture's cost is Moorhen starting
// (loading its WebAssembly, on a software GPU), not the scene; so once a
// render page is up it is reused for the next render of the same project at
// the same size, cleared between scenes by the page itself. A page is
// replaced after --renders-per-page renders (the WebAssembly heap grows), on
// a change of project or size, or when a render fails. 0 renders a fresh
// page every time.
//
// Needs Node 22+ (global fetch and WebSocket) and Google Chrome.
import { execSync, spawn } from "node:child_process";
import fs from "node:fs";
import http from "node:http";
import os from "node:os";
import path from "node:path";

const args = process.argv.slice(2);
const opt = (name, fallback) => {
  const i = args.indexOf(name);
  return i >= 0 ? args[i + 1] : fallback;
};
const opts = (name) => args.flatMap((a, i) => (a === name && args[i + 1] != null ? [args[i + 1]] : []));
const BASE = opt("--base", "http://localhost:3420").replace(/\/$/, "");
const HOST = opt("--host", "127.0.0.1");
const PORT = Number(opt("--port", "3422"));
const TOKEN = opt("--token", process.env.CCP4I2_SCENE_RENDERER_TOKEN || "");
const PAGE_HEADERS = opts("--page-header");
const PAGE_HEADER_FILE = opt("--page-header-file", "");
const PAGE_HEADER_COMMAND = opt("--page-header-command", "");
const CHROME =
  opt("--chrome", process.env.CHROME) ||
  "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome";
const RENDERS_PER_PAGE = Number(opt("--renders-per-page", "50"));
// --verbose: print the page's console and what the scene resolver noted
// (files it could not resolve, masks that failed) for every render.
const VERBOSE = args.includes("--verbose");
const READY_TIMEOUT_MS = 120_000;
const RENDER_TIMEOUT_MS = 100_000;
const RENDER_PATH = "/ccp4i2/render";

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
const clamp = (v, fallback, min = 200, max = 4096) => {
  const n = Number(v);
  return Number.isFinite(n) ? Math.min(max, Math.max(min, Math.round(n))) : fallback;
};

/** "Name: value" lines -> an object; blank lines and malformed ones skipped. */
function parseHeaderLines(lines) {
  const out = {};
  for (const raw of lines) {
    const line = String(raw).trim();
    const i = line.indexOf(":");
    if (i <= 0) continue;
    out[line.slice(0, i).trim()] = line.slice(i + 1).trim();
  }
  return out;
}

/**
 * The headers the render page's requests carry, gathered afresh for a render.
 * A header source that fails ends the render at once with that failure. The
 * alternative, going on without the credential, costs the full page timeout
 * for a page that will never load and reports a timeout instead of the cause.
 */
function pageHeaders() {
  const lines = [...PAGE_HEADERS];
  if (PAGE_HEADER_FILE) {
    try { lines.push(...fs.readFileSync(PAGE_HEADER_FILE, "utf-8").split("\n")); }
    catch (e) { throw new Error(`page-header-file ${PAGE_HEADER_FILE}: ${e.message}`); }
  }
  if (PAGE_HEADER_COMMAND) {
    try {
      lines.push(...execSync(PAGE_HEADER_COMMAND, { encoding: "utf-8", timeout: 30_000, stdio: ["ignore", "pipe", "pipe"] }).split("\n"));
    } catch (e) {
      const stderr = String(e.stderr || "").trim();
      throw new Error(`page-header-command failed: ${stderr || e.message}`);
    }
  }
  return parseHeaderLines(lines);
}

// ---- one Chrome, a fresh tab per render ---------------------------------------
const profile = fs.mkdtempSync(path.join(os.tmpdir(), "scene-renderer-chrome-"));
const chrome = spawn(CHROME, [
  "--headless=new", "--remote-debugging-port=0", `--user-data-dir=${profile}`,
  "--hide-scrollbars", "--use-angle=swiftshader", "--enable-unsafe-swiftshader",
  "--ignore-gpu-blocklist", "--no-sandbox", "about:blank",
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
    else if (VERBOSE && m.method === "Runtime.consoleAPICalled") {
      const text = (m.params?.args ?? []).map((a) => a.value ?? a.description ?? "").join(" ");
      if (text && !/^\[(HMR|Fast Refresh)\]/.test(text)) console.error(`page ${m.params.type}: ${text.slice(0, 400)}`);
    } else if (VERBOSE && m.method === "Runtime.exceptionThrown") {
      const d = m.params?.exceptionDetails ?? {};
      console.error(`page exception: ${d.text ?? ""} ${d.exception?.description ?? d.exception?.value ?? ""} at ${d.url ?? "?"}:${d.lineNumber ?? "?"}`.slice(0, 500));
    }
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

/** A render page that is up and ready, kept for the next render like it. */
let warm = null; // { project, width, height, page, targetId, renders }

async function openPage({ project, width, height }, headers) {
  const { targetId } = (await browser.send("Target.createTarget", { url: "about:blank" })).result;
  const target = (await (await fetch(`http://127.0.0.1:${devtoolsPort}/json/list`)).json())
    .find((t) => t.id === targetId);
  const page = await connect(target.webSocketDebuggerUrl);
  try {
    await page.send("Emulation.setDeviceMetricsOverride", { width, height, deviceScaleFactor: 1, mobile: false });
    await page.send("Page.enable");
    await page.send("Runtime.enable");
    await page.send("Network.enable");
    if (Object.keys(headers).length) await page.send("Network.setExtraHTTPHeaders", { headers });
    const query = project ? `?project=${encodeURIComponent(project)}` : "";
    await page.send("Page.navigate", { url: `${BASE}${RENDER_PATH}${query}` });
    const started = Date.now();
    for (;;) {
      const ready = await page.evaluate("Boolean(window.__ccp4i2Render && window.__ccp4i2Render.ready)").catch(() => false);
      if (ready) break;
      if (Date.now() - started > READY_TIMEOUT_MS) throw new Error("the viewer did not come up in time");
      await sleep(1000);
    }
    return { project, width, height, page, targetId, renders: 0 };
  } catch (e) {
    page.ws.close();
    await browser.send("Target.closeTarget", { targetId }).catch(() => undefined);
    throw e;
  }
}

async function closePage(w) {
  if (!w) return;
  try { w.page.ws.close(); } catch {}
  await browser.send("Target.closeTarget", { targetId: w.targetId }).catch(() => undefined);
}

function reusable(w, { project, width, height }) {
  return Boolean(w) && RENDERS_PER_PAGE > 0 && w.renders < RENDERS_PER_PAGE
    && w.project === project && w.width === width && w.height === height;
}

async function renderInTab(job) {
  const headers = pageHeaders(); // before a page is touched: no credential, no render
  let w = warm;
  warm = null;
  if (!reusable(w, job)) {
    await closePage(w);
    w = await openPage(job, headers);
  } else if (Object.keys(headers).length) {
    await w.page.send("Network.setExtraHTTPHeaders", { headers }); // a renewed token
  }
  try {
    const result = await w.page.evaluate(
      `window.__ccp4i2Render.render(${JSON.stringify(job.yaml)}, ${job.width})`,
      RENDER_TIMEOUT_MS,
    );
    if (VERBOSE) for (const line of result?.log ?? []) console.error(`scene: ${line}`);
    if (!result?.dataUrl) throw new Error(result?.error || "the viewer returned no picture");
    const png = Buffer.from(result.dataUrl.split(",", 2)[1] ?? "", "base64");
    if (png.length < 8 || png.subarray(0, 4).toString("binary") !== "\x89PNG") {
      throw new Error("the viewer returned something that is not a PNG");
    }
    w.renders += 1;
    if (RENDERS_PER_PAGE > 0) warm = w; else await closePage(w);
    return png;
  } catch (e) {
    await closePage(w); // a page that failed is not trusted with the next render
    throw e;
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
  if (req.method === "GET" && req.url === "/health") {
    return reply(200, JSON.stringify({
      ok: true, base: BASE, renderPath: RENDER_PATH, tokenRequired: Boolean(TOKEN),
      rendersPerPage: RENDERS_PER_PAGE, warmPage: warm ? { project: warm.project, renders: warm.renders } : null,
    }), "application/json");
  }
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
server.listen(PORT, HOST, () => {
  console.log(`Scene renderer listening on http://${HOST}:${PORT} for ${BASE}${RENDER_PATH}`);
  console.log(`Register it: export CCP4I2_SCENE_RENDERER_URL=http://${HOST === "0.0.0.0" ? "<this host>" : HOST}:${PORT}`);
});
const shutdown = () => { try { chrome.kill(); } catch {} fs.rmSync(profile, { recursive: true, force: true }); process.exit(0); };
// A warm page's requests (progress polling, say) say "rendered N times" in the
// log only through /health; nothing else is needed to keep it alive.
process.on("SIGINT", shutdown);
process.on("SIGTERM", shutdown);
