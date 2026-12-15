"use client";

import dynamic from "next/dynamic";

const RenderClient = dynamic(() => import("./render-client"), { ssr: false });

/**
 * The page a scene renderer drives with no person at it: the desktop app's
 * hidden window (client/main/ccp4i2-scene-renderer.ts) or the headless
 * service (scripts/scene-renderer-headless.mjs). A Moorhen with the
 * project's context and nothing loaded, which publishes
 * ``window.__ccp4i2Render`` so the renderer can hand it a scene and take
 * the picture back. Outside the (authed) group: see layout.tsx here.
 */
export default function RenderPage() {
  return <RenderClient />;
}
