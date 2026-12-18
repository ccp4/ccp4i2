/**
 * What the folder import says, by what it actually did.
 *
 * The button, the success message and the note on a moved project all claimed
 * "in place" whichever mode was chosen (issue #884), when the default, and the
 * only mode enabled in the alpha, copies. Kept here, apart from the component,
 * so the wording is tested against the mode.
 */
export type ImportMode = "copy" | "in_place";

/** The fields of a restore report (RestoreReport.as_dict) the summary reads. */
export interface ImportedReport {
  project_name: string | null;
  directory: string;
  missing_job_directories?: string[];
  warnings?: string[];
}

export function importButtonLabel(count: number, mode: ImportMode): string {
  const many = count > 1;
  if (mode === "copy") {
    return many ? `Import copies of ${count} projects` : "Import a copy of the project";
  }
  return many ? `Import ${count} projects in place` : "Import project in place";
}

export function importDoneMessage(names: string[], mode: ImportMode): string {
  const one = names.length === 1;
  const what = `Imported ${names.join(", ")}.`;
  if (mode === "copy") {
    return `${what} ${one ? "A copy is" : "Copies are"} now in your project store; the original ${
      one ? "folder was" : "folders were"
    } left untouched.`;
  }
  return `${what} ${one ? "It stays where it is" : "They stay where they are"} on disk.`;
}

/** The note under a project whose records name another location. */
export function relocatedNote(recorded: string, mode: ImportMode): string {
  return mode === "copy"
    ? `Last recorded at ${recorded}; paths inside the copy will point at its new place.`
    : `Last recorded at ${recorded}; paths inside its files will be repointed here.`;
}

const LISTED_JOBS = 8;

/**
 * What the imported projects record that is not on disk, one line a project.
 *
 * Reported after the success, not instead of it (issue #921): these gaps were
 * in the project as it was handed over, and an import that brought in every
 * job that exists has succeeded.
 */
export function importAnomalies(reports: ImportedReport[]): string[] {
  const lines: string[] = [];
  for (const report of reports) {
    const name = report.project_name ?? report.directory;
    const missing = report.missing_job_directories ?? [];
    if (missing.length > 0) {
      const listed = missing.slice(0, LISTED_JOBS).join(", ");
      const more = missing.length > LISTED_JOBS ? `, and ${missing.length - LISTED_JOBS} more` : "";
      lines.push(
        `${name}: ${missing.length} job folder${missing.length === 1 ? " is" : "s are"} ` +
          `recorded but not on disk (job${missing.length === 1 ? "" : "s"} ${listed}${more}).`
      );
    }
    for (const warning of report.warnings ?? []) {
      // The server words the missing folders as a warning too; said once above.
      if (/recorded but not present on disk/.test(warning)) continue;
      lines.push(`${name}: ${warning}`);
    }
  }
  return lines;
}
