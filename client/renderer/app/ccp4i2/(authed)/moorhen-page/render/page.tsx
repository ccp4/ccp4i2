"use client";

import dynamic from "next/dynamic";

const RenderClient = dynamic(() => import("./render-client"), { ssr: false });

/**
 * The page the desktop app's scene renderer drives in a hidden window
 * (client/main/ccp4i2-scene-renderer.ts): a Moorhen with the project's
 * context and nothing loaded, which publishes ``window.__ccp4i2Render`` so
 * the main process can hand it a scene and take the picture back.
 */
export default function RenderPage() {
  return <RenderClient />;
}
