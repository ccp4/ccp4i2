// @vitest-environment node
/**
 * The contact sheet's rules: which datasets make a tile at a site, the
 * order the tiles come in, the filters, the per-site workload, and where the
 * keyboard moves focus.
 */
import { describe, it, expect } from "vitest";
import {
  filterTiles,
  moveFocus,
  orderTiles,
  siteWorkload,
  tilesForSite,
} from "../lib/contact-sheet";
import type { CampaignSite, MemberProjectWithSummary, SiteCell } from "../types/campaigns";

const site: CampaignSite = { id: 7, uuid: "s-7", name: "Pocket", origin: [0, 0, 0], radius: 8 } as unknown as CampaignSite;
const other: CampaignSite = { id: 8, uuid: "s-8", name: "Other", origin: [0, 0, 0], radius: 8 } as unknown as CampaignSite;

function project(name: string, cell: Partial<SiteCell> | null, modelJob = true): MemberProjectWithSummary {
  return {
    id: name.length,
    name,
    current_model_job: modelJob ? { id: 1, uuid: "j", number: "3", task_name: "servalcat_pipe" } : null,
    site_cells: cell ? { "s-7": { event: null, verdict: null, ...cell } as SiteCell } : {},
  } as unknown as MemberProjectWithSummary;
}

const event = (idx: number, p: number | null, picture: number | null = null) => ({
  event_idx: idx, hit_probability: p, distance: 1, has_pose: true, picture_file_id: picture,
});

describe("tilesForSite", () => {
  it("makes a tile only where the dataset has an event at the site", () => {
    const tiles = tilesForSite(
      [project("x1", { event: event(1, 0.9) }), project("x2", { event: null, verdict: "empty" }), project("x3", null)],
      site, 42,
    );
    expect(tiles.map((t) => t.project.name)).toEqual(["x1"]);
    expect(tiles[0].url).toContain("42");
  });

  it("carries the picture, the verdicts and the dispute", () => {
    const [tile] = tilesForSite(
      [project("x1", { event: event(1, 0.5, 99), verdict: "unclear", mine: "hit", state: "to_reconcile" })],
      site, 1,
    );
    expect(tile.pictureFileId).toBe(99);
    expect(tile.mine).toBe("hit");
    expect(tile.verdict).toBe("unclear");
    expect(tile.disputed).toBe(true);
  });

  it("is empty with no site or no projects", () => {
    expect(tilesForSite(undefined, site, 1)).toEqual([]);
    expect(tilesForSite([project("x1", { event: event(1, 0.9) })], undefined, 1)).toEqual([]);
  });
});

describe("orderTiles and filterTiles", () => {
  const tiles = tilesForSite(
    [
      project("b-decided", { event: event(1, 0.9), mine: "hit", verdict: "hit" }),
      project("c-undecided-low", { event: event(1, 0.2) }),
      project("a-undecided-high", { event: event(1, 0.8) }),
      project("d-disputed", { event: event(1, 0.95), mine: "hit", verdict: "unclear", state: "to_reconcile" }),
    ],
    site, 1,
  );

  it("puts my undecided first (high probability first), then disputed, then decided", () => {
    expect(orderTiles(tiles).map((t) => t.project.name)).toEqual([
      "a-undecided-high", "c-undecided-low", "d-disputed", "b-decided",
    ]);
  });

  it("filters to mine-to-decide, disputed, or all", () => {
    expect(filterTiles(tiles, "undecided").map((t) => t.project.name).sort()).toEqual(["a-undecided-high", "c-undecided-low"]);
    expect(filterTiles(tiles, "disputed").map((t) => t.project.name)).toEqual(["d-disputed"]);
    expect(filterTiles(tiles, "all")).toHaveLength(4);
  });
});

describe("siteWorkload", () => {
  it("counts tiles, undecided and disputed per site", () => {
    const projects = [
      project("x1", { event: event(1, 0.9) }),
      project("x2", { event: event(2, 0.4), mine: "empty", verdict: "hit", state: "to_reconcile" }),
    ];
    const load = siteWorkload(projects, [site, other], 1);
    expect(load.get(7)).toEqual({ tiles: 2, undecided: 1, disputed: 1 });
    expect(load.get(8)).toEqual({ tiles: 0, undecided: 0, disputed: 0 });
  });
});

describe("moveFocus", () => {
  it("moves within the grid and clamps at the edges", () => {
    expect(moveFocus(0, "ArrowRight", 10, 4)).toBe(1);
    expect(moveFocus(0, "ArrowDown", 10, 4)).toBe(4);
    expect(moveFocus(9, "ArrowDown", 10, 4)).toBe(9);
    expect(moveFocus(0, "ArrowUp", 10, 4)).toBe(0);
    expect(moveFocus(3, "End", 10, 4)).toBe(9);
    expect(moveFocus(3, "Home", 10, 4)).toBe(0);
  });
  it("ignores keys that are not navigation, and an empty grid", () => {
    expect(moveFocus(0, "h", 10, 4)).toBeNull();
    expect(moveFocus(0, "ArrowRight", 0, 4)).toBeNull();
  });
});

describe("the Unassigned and All tabs", async () => {
  const { tilesForUnassigned, tilesForAll, tilesForTab, initialTab, UNASSIGNED_TAB, ALL_TAB } = await import("../lib/contact-sheet");

  const withEvents = (name: string, events: { idx: number; sites: string[]; picture?: number | null }[], cell: Partial<SiteCell> | null = null) => {
    const p = project(name, cell);
    (p as any).events = events.map((e) => ({
      event_idx: e.idx, hit_probability: 0.5, has_pose: true, receipt_job_id: 9, picture_file_id: e.picture ?? null, sites: e.sites,
    }));
    return p;
  };

  it("Unassigned holds every event in no annotated site, with a picture and a Moorhen link but no verdict", () => {
    const tiles = tilesForUnassigned([withEvents("x1", [{ idx: 1, sites: ["s-7"] }, { idx: 2, sites: [], picture: 55 }])], 42);
    expect(tiles.map((t) => t.cell.event?.event_idx)).toEqual([2]);
    expect(tiles[0].pictureFileId).toBe(55);
    expect(tiles[0].mine).toBeNull();
    // The tile view: the event as the scene its picture was made from.
    expect(tiles[0].url).toBe("/ccp4i2/moorhen-page/campaign/42?job=1&event=9:2&tile=1");
  });

  it("All holds every event once, as its site's cell where it has one", () => {
    const p = withEvents("x1", [{ idx: 1, sites: ["s-7"] }, { idx: 2, sites: [] }], { event: event(1, 0.9), mine: "hit" });
    const tiles = tilesForAll([p], [site], 42);
    expect(tiles.map((t) => t.cell.event?.event_idx)).toEqual([1, 2]);
    expect(tiles[0].mine).toBe("hit");          // the site's cell, so its verdict
    expect(tiles[1].mine).toBeNull();           // no site, no verdict
  });

  it("tilesForTab routes to the right set", () => {
    const p = withEvents("x1", [{ idx: 1, sites: ["s-7"] }, { idx: 2, sites: [] }], { event: event(1, 0.9) });
    expect(tilesForTab([p], [site], UNASSIGNED_TAB, 1).length).toBe(1);
    expect(tilesForTab([p], [site], ALL_TAB, 1).length).toBe(2);
    expect(tilesForTab([p], [site], site.id, 1).length).toBe(1);
    expect(tilesForTab([p], [site], null, 1)).toEqual([]);
  });

  it("opens on the site with work, else Unassigned when there are no sites or unassigned events", () => {
    const work = new Map([[7, { undecided: 2 }], [8, { undecided: 0 }]]);
    expect(initialTab([site, other], work, 5)).toBe(7);
    expect(initialTab([site, other], new Map([[7, { undecided: 0 }], [8, { undecided: 0 }]]), 5)).toBe(UNASSIGNED_TAB);
    expect(initialTab([], new Map(), 0)).toBe(UNASSIGNED_TAB);
    expect(initialTab([site], new Map([[7, { undecided: 0 }]]), 0)).toBe(7);
  });
});
