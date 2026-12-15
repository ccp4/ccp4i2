"use client";
import { Suspense, useCallback, useEffect, useState } from "react";
import { useSearchParams } from "next/navigation";
import MoorhenLoader from "@/components/moorhen/client-side-moorhen-loader";
import type { RenderViewerApi } from "@/components/moorhen/moorhen-wrapper";
import { ClientStoreProvider } from "@/providers/client-store-provider";
import { apiGet } from "@/api-fetch";

/** What the page publishes for the main process (ccp4i2-scene-renderer.ts). */
interface Ccp4i2RenderBridge {
  ready: boolean;
  render: (yaml: string, maxWidth?: number) => Promise<{ dataUrl?: string; error?: string }>;
}

declare global {
  interface Window {
    __ccp4i2Render?: Ccp4i2RenderBridge;
  }
}

/** Frames to let Moorhen finish drawing what a scene asked for before the
 *  picture is taken: maps contour in Coot's worker and land asynchronously. */
const SETTLE_MS = 2000;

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

  const handleViewerReady = useCallback((viewer: RenderViewerApi) => {
    window.__ccp4i2Render = {
      ready: true,
      render: async (yaml: string, maxWidth?: number) => {
        try {
          await viewer.applyScene(yaml);
          await new Promise((resolve) => setTimeout(resolve, SETTLE_MS));
          const dataUrl = viewer.capture(maxWidth);
          return dataUrl ? { dataUrl } : { error: "the view could not be captured" };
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
