/**
 * A picture of the Moorhen view, as a PNG data URL.
 *
 * Draws the scene and copies the canvas in the same task: a WebGL drawing
 * buffer is cleared once the browser composites it, so a copy taken later
 * comes out blank (Moorhen's own keyframe thumbnails work the same way).
 * The copy is scaled to at most `maxWidth` across, keeping the canvas's
 * shape, which is what a thumbnail and a rendered figure both want.
 */

/** Only what this needs of Moorhen's renderer, so its type does not leak in. */
export interface ViewRenderer {
  drawScene(): void;
  getCanvasRef(): { current: HTMLCanvasElement | null } | null | undefined;
}

export function captureViewPng(gl: ViewRenderer | null | undefined, maxWidth = 1200): string | null {
  const canvas = gl?.getCanvasRef?.()?.current;
  if (!gl || !canvas || !canvas.width || !canvas.height) return null;
  gl.drawScene();
  const scale = Math.min(1, maxWidth / canvas.width);
  const width = Math.max(1, Math.round(canvas.width * scale));
  const height = Math.max(1, Math.round(canvas.height * scale));
  const out = document.createElement("canvas");
  out.width = width;
  out.height = height;
  const ctx = out.getContext("2d");
  if (!ctx) return null;
  ctx.drawImage(canvas, 0, 0, width, height);
  return out.toDataURL("image/png");
}

/** The bytes of a data URL, for uploading. */
export function dataUrlToBlob(dataUrl: string): Blob {
  const [header, payload] = dataUrl.split(",", 2);
  const mime = /data:([^;]+)/.exec(header)?.[1] ?? "application/octet-stream";
  const bytes = atob(payload ?? "");
  const buffer = new Uint8Array(bytes.length);
  for (let i = 0; i < bytes.length; i++) buffer[i] = bytes.charCodeAt(i);
  return new Blob([buffer], { type: mime });
}
