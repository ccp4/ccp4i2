"use client";
import { Suspense, useCallback, useEffect, useRef, useState } from "react";
import { useSearchParams } from "next/navigation";
import MoorhenLoader from "@/components/moorhen/client-side-moorhen-loader";
import type { RenderViewerApi } from "@/components/moorhen/moorhen-wrapper";
import { ClientStoreProvider } from "@/providers/client-store-provider";
import { apiGet } from "@/api-fetch";

/** What the page publishes for the main process (ccp4i2-scene-renderer.ts). */
interface Ccp4i2RenderBridge {
  ready: boolean;
  /** `log` is what the scene resolver could not do or chose to note (a
   *  missing file, a mask that failed), so a renderer can print it. */
  render: (yaml: string, maxWidth?: number) => Promise<{ dataUrl?: string; error?: string; log?: string[] }>;
}

declare global {
  interface Window {
    __ccp4i2Render?: Ccp4i2RenderBridge;
  }
}

/** Frames to let Moorhen finish drawing what a scene asked for before the
 *  picture is taken: maps contour in Coot's worker and land asynchronously. */
const SETTLE_MS = 2000;
/** How long to wait, after clearing, for the viewer handle that knows the
 *  view is empty. Its applyScene closes over the loaded lists; the one from
 *  before the clear would hand the scene to molecules that no longer exist
 *  and the picture would be blank (seen on the second render of a warm page). */
const HANDLE_REFRESH_MS = 3000;

function RenderPageContent() {
  const searchParams = useSearchParams();
  const projectUuid = searchParams?.get("project") ?? "";
  const [projectPk, setProjectPk] = useState<number | null | undefined>(undefined);

  // The scene's refs resolve against a project; the renderer names it by uuid.
  useEffect(() => {
    let cancelled = false;
    (async () => {
      if (!projectUuid) {
        setProjectPk(null);
        return;
      }
      try {
        const resp: any = await apiGet(`projects/?uuid=${encodeURIComponent(projectUuid)}`);
        const list = Array.isArray(resp) ? resp : (resp?.results ?? []);
        if (!cancelled) setProjectPk(list.length === 1 ? list[0].id : null);
      } catch {
        if (!cancelled) setProjectPk(null);
      }
    })();
    return () => {
      cancelled = true;
    };
  }, [projectUuid]);

  // The viewer hands out a new handle whenever what it has loaded changes.
  // The bridge is installed once and always acts through the latest one.
  const viewerRef = useRef<RenderViewerApi | null>(null);
  const handleViewerReady = useCallback((viewer: RenderViewerApi) => {
    viewerRef.current = viewer;
    if (window.__ccp4i2Render) return;
    window.__ccp4i2Render = {
      ready: true,
      render: async (yaml: string, maxWidth?: number) => {
        try {
          // The page is reused between renders (scripts/scene-renderer-headless.mjs
          // keeps it warm), so the last scene's content goes before the next,
          // and the scene is applied through the handle that knows it has gone.
          const before = viewerRef.current as RenderViewerApi;
          const hadContent = await before.clear();
          if (hadContent) {
            const until = Date.now() + HANDLE_REFRESH_MS;
            while (viewerRef.current === before && Date.now() < until) {
              await new Promise((resolve) => setTimeout(resolve, 25));
            }
          }
          const viewer = viewerRef.current as RenderViewerApi;
          const applied = (await viewer.applyScene(yaml)) as
            | { log?: { domain?: string; file?: string; message?: string }[]; unresolvedFiles?: string[] }
            | undefined;
          await new Promise((resolve) => setTimeout(resolve, SETTLE_MS));
          const dataUrl = viewer.capture(maxWidth);
          const log = [
            ...(applied?.unresolvedFiles ?? []).map((f) => `unresolved file: ${f}`),
            ...(applied?.log ?? []).map((l) => `${l.domain ?? ""}${l.file ? ` (${l.file})` : ""}: ${l.message ?? ""}`),
          ];
          return dataUrl ? { dataUrl, log } : { error: "the view could not be captured", log };
        } catch (e) {
          return { error: e instanceof Error ? e.message : String(e) };
        }
      },
    };
  }, []);

  if (projectPk === undefined) return <div>Resolving project…</div>;
  return (
    <ClientStoreProvider>
      <MoorhenLoader fileIds={[]} projectId={projectPk} onViewerReady={handleViewerReady} sidePanelClosed />
    </ClientStoreProvider>
  );
}

export default function RenderClient() {
  return (
    <Suspense fallback={<div>Loading…</div>}>
      <RenderPageContent />
    </Suspense>
  );
}
