/**
 * The contact sheet: one site at a time, every dataset's event there as a
 * tile, ordered so the work comes first. Pure functions over what the
 * campaign overview already serves (`member_projects` and `sites`), tested
 * on their own; the page renders what they return.
 */
import {
  CampaignEventSummary,
  CampaignSite,
  CurrentModelJob,
  MemberProjectWithSummary,
  SiteCell,
  SiteVerdict,
} from "../types/campaigns";
import { eventParam, tileViewUrl } from "./event-evidence";
import { cellFor, siteCellUrl } from "./site-matrix";

/**
 * The two tabs every sheet has besides its sites. A fresh campaign has no
 * annotated sites, and that is when the sheet is most wanted: every event
 * is then "unassigned", and that tab is the one it opens on. Negative ids,
 * so they never collide with a site's.
 */
export const UNASSIGNED_TAB = -1;
export const ALL_TAB = -2;
export type SheetTab = number;

export function isSyntheticTab(tab: SheetTab | null): boolean {
  return tab === UNASSIGNED_TAB || tab === ALL_TAB;
}

/** One tile: a dataset's event at the chosen site, with everything the
 *  tile shows and does. */
export interface SheetTile {
  project: MemberProjectWithSummary;
  /** The site's cell for a site tab; a cell built from the event alone on
   *  the Unassigned and All tabs, where there is no site and no verdict. */
  cell: SiteCell;
  /** The viewer's own verdict here, or null. */
  mine: SiteVerdict | null;
  /** The cell's effective verdict across reviewers, or null. */
  verdict: SiteVerdict | null;
  /** Reviewers differ. */
  disputed: boolean;
  pictureFileId: number | null;
  hitProbability: number | null;
  /** Where a click goes: Moorhen on this event, or null when it cannot open. */
  url: string | null;
  modelJob: CurrentModelJob | null | undefined;
}

export type SheetFilter = "undecided" | "disputed" | "all";

export const SHEET_FILTERS: { key: SheetFilter; label: string }[] = [
  { key: "undecided", label: "Mine to decide" },
  { key: "disputed", label: "Disputed" },
  { key: "all", label: "All" },
];

/** The tiles for one site: every dataset with an event there. Datasets
 *  without an event at the site are the matrix's business, not the sheet's. */
export function tilesForSite(
  projects: MemberProjectWithSummary[] | undefined,
  site: CampaignSite | undefined,
  campaignId: number,
): SheetTile[] {
  if (!projects || !site) return [];
  const tiles: SheetTile[] = [];
  for (const project of projects) {
    const cell = cellFor(project, site);
    if (!cell?.event) continue;
    tiles.push({
      project,
      cell,
      mine: cell.mine ?? null,
      verdict: cell.verdict ?? null,
      disputed: cell.state === "to_reconcile",
      pictureFileId: cell.event.picture_file_id ?? null,
      hitProbability: cell.event.hit_probability ?? null,
      url: tileViewUrl(siteCellUrl(campaignId, project.current_model_job, site, cell)),
      modelJob: project.current_model_job,
    });
  }
  return tiles;
}

/** A tile for an event outside the site matrix: no site, so no verdict to
 *  give here, but a picture to look at and Moorhen to open. */
function eventTile(project: MemberProjectWithSummary, ev: CampaignEventSummary, campaignId: number): SheetTile {
  const jobId = project.current_model_job?.id;
  const param = eventParam(ev.receipt_job_id, ev.event_idx);
  const url = campaignId && jobId && param
    ? tileViewUrl(`/ccp4i2/moorhen-page/campaign/${campaignId}?job=${jobId}&event=${param}`)
    : null;
  return {
    project,
    cell: {
      event: { event_idx: ev.event_idx, hit_probability: ev.hit_probability, distance: 0, has_pose: ev.has_pose,
               receipt_job_id: ev.receipt_job_id, picture_file_id: ev.picture_file_id },
      verdict: null,
    },
    mine: null,
    verdict: null,
    disputed: false,
    pictureFileId: ev.picture_file_id ?? null,
    hitProbability: ev.hit_probability ?? null,
    url,
    modelJob: project.current_model_job,
  };
}

/** The tiles of the Unassigned tab: every event in no annotated site. */
export function tilesForUnassigned(projects: MemberProjectWithSummary[] | undefined, campaignId: number): SheetTile[] {
  const tiles: SheetTile[] = [];
  for (const project of projects ?? []) {
    for (const ev of project.events ?? []) {
      if (ev.sites.length === 0) tiles.push(eventTile(project, ev, campaignId));
    }
  }
  return tiles;
}

/** The tiles of the All tab: every event of every dataset. An event in a
 *  site is shown as that site's cell, so its verdict is there to give; one in
 *  two sites appears once, under the first. */
export function tilesForAll(
  projects: MemberProjectWithSummary[] | undefined,
  sites: CampaignSite[] | undefined,
  campaignId: number,
): SheetTile[] {
  const byUuid = new Map((sites ?? []).map((s) => [s.uuid, s]));
  const tiles: SheetTile[] = [];
  for (const project of projects ?? []) {
    for (const ev of project.events ?? []) {
      const site = ev.sites.map((u) => byUuid.get(u)).find(Boolean);
      const cell = site ? cellFor(project, site) : null;
      if (site && cell?.event && cell.event.event_idx === ev.event_idx) {
        tiles.push(...tilesForSite([project], site, campaignId));
      } else {
        tiles.push(eventTile(project, ev, campaignId));
      }
    }
  }
  return tiles;
}

/** Open a tile's Moorhen page as its own document, never by a route
 *  change. Moorhen needs a cross-origin isolated page for its threads, and
 *  the headers that isolate a page arrive with the page's own response: a
 *  client-side route change from the sheet keeps the sheet's document, which
 *  is not isolated, and Moorhen then waits for its workers for ever. */
export function openTileUrl(url: string): void {
  // A new tab (a new window in the desktop app, through its window-open
  // handler): the sheet stays where it was, with its focus and filter, and
  // several events can be open at once while they are compared.
  window.open(url, "_blank", "noopener");
}

/** The tiles of any tab. */
export function tilesForTab(
  projects: MemberProjectWithSummary[] | undefined,
  sites: CampaignSite[] | undefined,
  tab: SheetTab | null,
  campaignId: number,
): SheetTile[] {
  if (tab == null) return [];
  if (tab === UNASSIGNED_TAB) return tilesForUnassigned(projects, campaignId);
  if (tab === ALL_TAB) return tilesForAll(projects, sites, campaignId);
  return tilesForSite(projects, sites?.find((s) => s.id === tab), campaignId);
}

/** Where a sheet opens: the first site with something of mine to decide,
 *  else Unassigned when there are unassigned events or no sites at all,
 *  else the first site. */
export function initialTab(
  sites: CampaignSite[],
  workload: Map<number, { undecided: number }>,
  unassigned: number,
): SheetTab {
  const busy = sites.find((s) => (workload.get(s.id)?.undecided ?? 0) > 0);
  if (busy) return busy.id;
  if (sites.length === 0 || unassigned > 0) return UNASSIGNED_TAB;
  return sites[0].id;
}

/** Undecided (by me) first, disputed next, then by hit probability, highest
 *  first; ties by dataset name so the order is stable between refreshes. */
export function orderTiles(tiles: SheetTile[]): SheetTile[] {
  const rank = (t: SheetTile) => (t.mine == null ? 0 : t.disputed ? 1 : 2);
  return [...tiles].sort((a, b) => {
    const r = rank(a) - rank(b);
    if (r !== 0) return r;
    const p = (b.hitProbability ?? -1) - (a.hitProbability ?? -1);
    if (p !== 0) return p;
    return a.project.name.localeCompare(b.project.name);
  });
}

export function filterTiles(tiles: SheetTile[], filter: SheetFilter): SheetTile[] {
  switch (filter) {
    case "undecided":
      return tiles.filter((t) => t.mine == null);
    case "disputed":
      return tiles.filter((t) => t.disputed);
    default:
      return tiles;
  }
}

/** Per site: how many tiles, and how many still wait for my verdict. The
 *  site selector shows these so a triager can see where the work is. */
export function siteWorkload(
  projects: MemberProjectWithSummary[] | undefined,
  sites: CampaignSite[] | undefined,
  campaignId: number,
): Map<number, { tiles: number; undecided: number; disputed: number }> {
  const out = new Map<number, { tiles: number; undecided: number; disputed: number }>();
  for (const site of sites ?? []) {
    const tiles = tilesForSite(projects, site, campaignId);
    out.set(site.id, {
      tiles: tiles.length,
      undecided: tiles.filter((t) => t.mine == null).length,
      disputed: tiles.filter((t) => t.disputed).length,
    });
  }
  return out;
}

/** The keys a triager uses on a focused tile. */
export const VERDICT_KEYS: Record<string, SiteVerdict> = { h: "hit", u: "unclear", e: "empty" };

/** Where focus moves for an arrow key in a grid `columns` wide; null for keys
 *  that are not navigation. Clamped to the tiles that exist. */
export function moveFocus(index: number, key: string, count: number, columns: number): number | null {
  if (count === 0) return null;
  let next: number;
  switch (key) {
    case "ArrowRight": next = index + 1; break;
    case "ArrowLeft": next = index - 1; break;
    case "ArrowDown": next = index + columns; break;
    case "ArrowUp": next = index - columns; break;
    case "Home": next = 0; break;
    case "End": next = count - 1; break;
    default: return null;
  }
  return Math.min(count - 1, Math.max(0, next));
}
