import { describe, expect, it, vi } from "vitest";
import { primeXtalMapContourStats } from "../lib/moorhen-map-file";

// Moorhen's map card reads map.levelRange[1] unguarded; a map built outside
// Moorhen's own loaders (a scene's masked map) must leave the primer with one.
describe("primeXtalMapContourStats level range", () => {
  it("takes the range Moorhen derives from the histogram", async () => {
    const map: any = {
      levelRange: null,
      fetchMapRmsd: vi.fn(async () => 0.3),
      fetchSuggestedLevelXtal: vi.fn(async () => 0.4),
      guessMapRangeAndLevel: vi.fn(async function (this: any) {
        this.levelRange = [0.01, 2.5];
      }),
    };
    await primeXtalMapContourStats(map);
    expect(map.levelRange).toEqual([0.01, 2.5]);
  });

  it("falls back to a usable range when the histogram call fails", async () => {
    const map: any = {
      levelRange: null,
      mapRmsd: 0.25,
      fetchMapRmsd: vi.fn(async () => 0.25),
      fetchSuggestedLevelXtal: vi.fn(async () => 0.4),
      guessMapRangeAndLevel: vi.fn(async () => {
        throw new Error("no histogram");
      }),
    };
    await primeXtalMapContourStats(map);
    expect(map.levelRange).toEqual([0.01, 5]);
  });

  it("still sets a range when the rmsd call throws", async () => {
    const map: any = {
      levelRange: null,
      fetchMapRmsd: vi.fn(async () => {
        throw new Error("no rmsd");
      }),
    };
    await primeXtalMapContourStats(map);
    expect(map.levelRange).toEqual([0.01, 20]);
  });

  it("leaves a range Moorhen already set alone", async () => {
    const guess = vi.fn();
    const map: any = { levelRange: [0.001, 7], guessMapRangeAndLevel: guess };
    await primeXtalMapContourStats(map);
    expect(guess).not.toHaveBeenCalled();
    expect(map.levelRange).toEqual([0.001, 7]);
  });
});
