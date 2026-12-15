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
