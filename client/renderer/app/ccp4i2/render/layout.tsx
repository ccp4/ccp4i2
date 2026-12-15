"use client";
/**
 * The render page's own layout: the providers a Moorhen viewer needs, and
 * no login gate.
 *
 * The scene renderers (the desktop app's hidden window, the headless
 * service) drive this page with no person at it. In a server deployment
 * the (authed) group's RequireAuth is an interactive login (MSAL), which a
 * headless browser cannot complete, so the page sits outside that group and
 * its API requests carry the credential the renderer injects (a bearer for
 * a service identity). The Next middleware admits /ccp4i2/render with a
 * bearer for the same reason. On the desktop, where RequireAuth is off, this
 * changes nothing.
 */
import { PropsWithChildren } from "react";
import { CCP4i2App } from "@/providers/ccp4i2-app";
import { PopcornProvider } from "@/providers/popcorn-provider";
import { TopBarProvider } from "@/providers/top-bar-context";
import { RunningProcessesProvider } from "@/providers/running-processes";
import { RecentlyStartedJobsProvider } from "@/providers/recently-started-jobs-context";
import { DeleteDialogProvider } from "@/providers/delete-dialog";
import { ImportProvenanceProvider } from "@/providers/import-provenance-provider";
import { FindInPageProvider } from "@/providers/find-in-page-provider";

export default function RenderLayout(props: PropsWithChildren) {
  return (
    <PopcornProvider>
      <FindInPageProvider>
        <RecentlyStartedJobsProvider>
          <DeleteDialogProvider>
            <ImportProvenanceProvider>
              <CCP4i2App>
                <RunningProcessesProvider>
                  <TopBarProvider>{props.children}</TopBarProvider>
                </RunningProcessesProvider>
              </CCP4i2App>
            </ImportProvenanceProvider>
          </DeleteDialogProvider>
        </RecentlyStartedJobsProvider>
      </FindInPageProvider>
    </PopcornProvider>
  );
}
