/**
 * Files the project records but which are not on disk (issue #918).
 *
 * The server keeps the answer on the file record (`missing_since`) so that
 * the file lists this interface polls cost no file-system access; on a
 * network mount a check is about a millisecond a file. It is brought back
 * into line with the disk when a project is opened and when a job is opened,
 * which are the two calls made from here, and when a download fails.
 */
import { useEffect } from "react";
import { apiPost } from "../api-fetch";

/** The fields of a file record this module reads. */
export interface MaybeMissingFile {
  missing_since?: string | null;
  directory?: number;
}

/** File.Directory.IMPORT_DIR on the server. */
const IMPORT_DIR = 2;

export const NOT_ON_DISK = "not on disk";

export function isMissing(file: MaybeMissingFile | null | undefined): boolean {
  return Boolean(file?.missing_since);
}

/** A file's label, saying so when the file is absent. */
export function withMissingNote(label: string, file: MaybeMissingFile): string {
  return isMissing(file) ? `${label} (${NOT_ON_DISK})` : label;
}

/**
 * Whether an absent file may still be chosen as a job's input.
 *
 * A job's own output that has gone cannot come back, so choosing it can only
 * fail: it is shown, and disabled. An imported file is different: the server
 * copies it back from where it was imported when the job runs, if that
 * source is unchanged, and the task's validation says which case applies. So
 * it stays selectable, and is only marked.
 */
export function isSelectable(file: MaybeMissingFile): boolean {
  return !isMissing(file) || file.directory === IMPORT_DIR;
}

interface CheckResult {
  changed?: boolean;
}

async function check(path: string): Promise<boolean> {
  try {
    const response: any = await apiPost(path, {});
    const result: CheckResult = response?.data ?? response ?? {};
    return Boolean(result.changed);
  } catch {
    // A check that cannot be made changes nothing; the lists stay as they are.
    return false;
  }
}

/**
 * Check a project's files against the disk once when it is opened.
 *
 * Not awaited by anything that draws: the project is usable at once, and the
 * lists are refreshed only if the check found something to change.
 */
export function useProjectFileCheck(
  projectId: number | null | undefined,
  onChanged: () => void
): void {
  useEffect(() => {
    if (!projectId) return;
    let cancelled = false;
    void check(`projects/${projectId}/check_files/`).then((changed) => {
      if (changed && !cancelled) onChanged();
    });
    return () => {
      cancelled = true;
    };
    // onChanged is deliberately not a dependency: one check per project opened.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [projectId]);
}

/** Check one job's files (and its steps') when the job is opened. */
export function useJobFileCheck(
  jobId: number | null | undefined,
  onChanged: () => void
): void {
  useEffect(() => {
    if (!jobId) return;
    let cancelled = false;
    void check(`jobs/${jobId}/check_files/`).then((changed) => {
      if (changed && !cancelled) onChanged();
    });
    return () => {
      cancelled = true;
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [jobId]);
}
