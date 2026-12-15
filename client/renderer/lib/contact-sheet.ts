/**
 * The contact sheet: one site at a time, every dataset's event there as a
 * tile, ordered so the work comes first. Pure functions over what the
 * campaign overview already serves (`member_projects` and `sites`), tested
 * on their own; the page renders what they return.
 */
import {
  CampaignSite,
  CurrentModelJob,
  MemberProjectWithSummary,
  SiteCell,
  SiteVerdict,
} from "../types/campaigns";
import { cellFor, siteCellUrl } from "./site-matrix";

/** One tile: a dataset's event at the chosen site, with everything the
 *  tile shows and does. */
export interface SheetTile {
  project: MemberProjectWithSummary;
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
      url: siteCellUrl(campaignId, project.current_model_job, site, cell),
      modelJob: project.current_model_job,
    });
  }
  return tiles;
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
