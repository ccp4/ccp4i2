/**
 * The folder import's wording follows the mode (issue #884: it said "in
 * place" while copying), and anomalies are a calm footnote to a success
 * (issue #921).
 */
import { describe, it, expect } from "vitest";
import {
  importAnomalies,
  importButtonLabel,
  importDoneMessage,
  relocatedNote,
} from "../lib/import-directory-messages";

describe("wording by mode", () => {
  it("a copy is never described as in place", () => {
    for (const text of [
      importButtonLabel(1, "copy"),
      importButtonLabel(3, "copy"),
      importDoneMessage(["toxd"], "copy"),
      importDoneMessage(["toxd", "gamma"], "copy"),
      relocatedNote("/old/toxd", "copy"),
    ]) {
      expect(text).not.toMatch(/in place|stays? where|repointed here/i);
    }
    expect(importDoneMessage(["toxd"], "copy")).toContain("original folder was left untouched");
    expect(importDoneMessage(["a", "b"], "copy")).toContain("original folders were left untouched");
    expect(importButtonLabel(3, "copy")).toBe("Import copies of 3 projects");
  });

  it("in place says so", () => {
    expect(importButtonLabel(1, "in_place")).toBe("Import project in place");
    expect(importButtonLabel(2, "in_place")).toBe("Import 2 projects in place");
    expect(importDoneMessage(["toxd"], "in_place")).toBe(
      "Imported toxd. It stays where it is on disk."
    );
    expect(importDoneMessage(["a", "b"], "in_place")).toContain("They stay where they are");
  });
});

describe("importAnomalies", () => {
  it("is empty for a clean import", () => {
    expect(
      importAnomalies([{ project_name: "toxd", directory: "/p/toxd", missing_job_directories: [], warnings: [] }])
    ).toEqual([]);
  });

  it("names the missing jobs once, capped, and keeps other warnings", () => {
    const missing = Array.from({ length: 11 }, (_, i) => String(i + 1));
    const lines = importAnomalies([
      {
        project_name: "toxd",
        directory: "/p/toxd",
        missing_job_directories: missing,
        warnings: [
          "11 job directories are recorded but not present on disk",
          "1 campaign row could not be placed",
        ],
      },
      { project_name: null, directory: "/p/gamma", missing_job_directories: ["4"] },
    ]);
    expect(lines).toEqual([
      "toxd: 11 job folders are recorded but not on disk (jobs 1, 2, 3, 4, 5, 6, 7, 8, and 3 more).",
      "toxd: 1 campaign row could not be placed",
      "/p/gamma: 1 job folder is recorded but not on disk (job 4).",
    ]);
  });
});
