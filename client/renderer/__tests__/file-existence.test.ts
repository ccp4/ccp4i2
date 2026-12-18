/**
 * Files recorded but not on disk (issue #918): said in the label, a job's
 * own lost output cannot be chosen, a lost import still can (the server can
 * copy it back).
 */
import { describe, it, expect } from "vitest";
import { isMissing, isSelectable, withMissingNote } from "../lib/file-existence";

const JOB_DIR = 1;
const IMPORT_DIR = 2;

describe("file existence", () => {
  it("reads absence from missing_since", () => {
    expect(isMissing({ missing_since: "2026-12-18T10:00:00Z" })).toBe(true);
    expect(isMissing({ missing_since: null })).toBe(false);
    // A record from before the field existed, or the null file.
    expect(isMissing({})).toBe(false);
    expect(isMissing(null)).toBe(false);
  });

  it("says so in the label, and only then", () => {
    expect(withMissingNote("3: Refined model", { missing_since: "x" })).toBe(
      "3: Refined model (not on disk)"
    );
    expect(withMissingNote("3: Refined model", { missing_since: null })).toBe(
      "3: Refined model"
    );
  });

  it("a job's lost output cannot be chosen; a lost import can", () => {
    expect(isSelectable({ missing_since: "x", directory: JOB_DIR })).toBe(false);
    expect(isSelectable({ missing_since: "x", directory: IMPORT_DIR })).toBe(true);
    expect(isSelectable({ missing_since: null, directory: JOB_DIR })).toBe(true);
  });
});
