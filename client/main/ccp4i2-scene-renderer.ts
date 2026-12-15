/**
 * The desktop app's scene renderer: a scene in, a PNG out, no window shown.
 *
 * CCP4i2's ``scene_render`` task renders a Moorhen scene to a picture with no
 * viewer open. Moorhen needs a browser engine, which the server does not
 * carry; a deployment that has one registers it by setting
 * ``CCP4I2_SCENE_RENDERER_URL``. The desktop app *is* a browser engine, so it
 * registers this: a loopback HTTP service that answers
 *
 *     POST /render   Authorization: Bearer <local session token>
 *     {"yaml": "...", "project": "<project uuid>", "width": 1600, "height": 1000}
 *
 * by opening a hidden window on the app's own render page
 * (``/ccp4i2/render``), applying the scene there with the same
 * loaders every viewer uses, and reading the picture back. One render at a
 * time: the page is a whole Moorhen, and two of them would fight for the GPU.
 *
 * The URL is installed in ``process.env`` before the Django server is spawned,
 * so the task's validation can see whether a renderer exists, and the token
 * is the one every request to the local server already carries.
 */
import { BrowserWindow } from "electron";
import http from "node:http";
import path from "path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));

export const SCENE_RENDERER_URL_ENV = "CCP4I2_SCENE_RENDERER_URL";
/** The token the task sends; the desktop uses its per-launch session token.
 *  A separate variable because the session token is also the desktop
 *  marker, which a server deployment must never set. */
export const SCENE_RENDERER_TOKEN_ENV = "CCP4I2_SCENE_RENDERER_TOKEN";

/** How long a page gets to come up and to apply a scene. Moorhen's
 *  WebAssembly takes tens of seconds on a cold start. */
const READY_TIMEOUT_MS = 120_000;
const RENDER_TIMEOUT_MS = 180_000;

export interface SceneRenderRequest {
  yaml: string;
  project?: string;
  width?: number;
  height?: number;
}

export interface SceneRendererOptions {
  /** The app's own origin, known once the Next port is chosen. */
  nextUrl: () => string;
  /** The per-launch local session token the request must carry. */
  token: string;
  /** The preload every app window uses (it hands the page its token). */
  preload?: string;
}

export interface SceneRendererHandle {
  url: string;
  close: () => void;
}

const clamp = (value: unknown, fallback: number, min = 200, max = 4096): number => {
  const n = Number(value);
  if (!Number.isFinite(n)) return fallback;
  return Math.min(max, Math.max(min, Math.round(n)));
};

const sleep = (ms: number) => new Promise<void>((resolve) => setTimeout(resolve, ms));

/** Render one scene in a hidden window and return the PNG bytes. */
export async function renderSceneInWindow(
  request: SceneRenderRequest,
  options: SceneRendererOptions,
): Promise<Buffer> {
  const width = clamp(request.width, 1600);
  const height = clamp(request.height, 1000);
  const win = new BrowserWindow({
    show: false,
    width,
    height,
    webPreferences: {
      preload: options.preload ?? path.join(__dirname, "preload.js"),
      contextIsolation: true,
      nodeIntegration: false,
      // A hidden window's timers and animation frames are throttled by
      // default; Moorhen draws on them.
      backgroundThrottling: false,
    },
  });
  try {
    const project = request.project ? `?project=${encodeURIComponent(request.project)}` : "";
    await win.loadURL(`${options.nextUrl()}/ccp4i2/render${project}`);
    const started = Date.now();
    for (;;) {
      const ready = await win.webContents
        .executeJavaScript("Boolean(window.__ccp4i2Render && window.__ccp4i2Render.ready)", true)
        .catch(() => false);
      if (ready) break;
      if (Date.now() - started > READY_TIMEOUT_MS) {
        throw new Error("the viewer did not come up in time");
      }
      await sleep(500);
    }
    const result: { dataUrl?: string; error?: string } | null = await Promise.race([
      win.webContents.executeJavaScript(
        `window.__ccp4i2Render.render(${JSON.stringify(request.yaml)}, ${width})`,
        true,
      ),
      sleep(RENDER_TIMEOUT_MS).then(() => {
        throw new Error("the scene did not render in time");
      }),
    ]);
    if (!result?.dataUrl) {
      throw new Error(result?.error || "the viewer returned no picture");
    }
    const payload = result.dataUrl.split(",", 2)[1] ?? "";
    const png = Buffer.from(payload, "base64");
    if (png.length < 8 || png.subarray(0, 4).toString("binary") !== "\x89PNG") {
      throw new Error("the viewer returned something that is not a PNG");
    }
    return png;
  } finally {
    if (!win.isDestroyed()) win.destroy();
  }
}

/**
 * Start the service on a loopback port and register it in the environment.
 * Resolves once it is listening.
 */
export async function installSceneRenderer(options: SceneRendererOptions): Promise<SceneRendererHandle> {
  // Renders are serialised: each is a whole Moorhen in a hidden window.
  let queue: Promise<unknown> = Promise.resolve();
  const server = http.createServer((req, res) => {
    const reply = (status: number, body: Buffer | string, type: string) => {
      res.writeHead(status, { "Content-Type": type, "Content-Length": Buffer.byteLength(body) });
      res.end(body);
    };
    const fail = (status: number, error: string) =>
      reply(status, JSON.stringify({ error }), "application/json");
    if (req.method !== "POST" || req.url !== "/render") return fail(404, "not found");
    if (req.headers.authorization !== `Bearer ${options.token}`) return fail(401, "unauthorised");
    const chunks: Buffer[] = [];
    req.on("data", (chunk: Buffer) => chunks.push(chunk));
    req.on("end", () => {
      let request: SceneRenderRequest;
      try {
        request = JSON.parse(Buffer.concat(chunks).toString("utf-8"));
      } catch {
        return fail(400, "the request body is not JSON");
      }
      if (typeof request?.yaml !== "string" || !request.yaml.trim()) {
        return fail(400, "the request carries no scene");
      }
      queue = queue
        .catch(() => undefined)
        .then(() => renderSceneInWindow(request, options))
        .then(
          (png) => reply(200, png, "image/png"),
          (err: unknown) => fail(500, err instanceof Error ? err.message : String(err)),
        );
    });
  });
  await new Promise<void>((resolve, reject) => {
    server.once("error", reject);
    server.listen(0, "127.0.0.1", () => resolve());
  });
  const address = server.address();
  const port = typeof address === "object" && address ? address.port : 0;
  const url = `http://127.0.0.1:${port}`;
  process.env[SCENE_RENDERER_URL_ENV] = url;
  process.env[SCENE_RENDERER_TOKEN_ENV] = options.token;
  console.log(`Scene renderer listening on ${url}`);
  return {
    url,
    close: () => {
      delete process.env[SCENE_RENDERER_URL_ENV];
      delete process.env[SCENE_RENDERER_TOKEN_ENV];
      server.close();
    },
  };
}
