/**
 * A job's errors as plain text a user can paste into an email or a bug report.
 *
 * The Diagnostics panel draws a traceback folded inside an accordion, which is
 * readable but not copyable: a user who hit a UnicodeEncodeError in freerflag
 * (2026-10-22) had no easy way to send it on, and what they could select
 * lacked the versions and platform needed to make sense of it. This puts the
 * whole report, with the environment first, in one string.
 */
import { ErrorReport, HeaderInfo, describeReport } from "./diagnostic-parse";
import { PROXY_BASE, authHeaders } from "./staged-upload";

/** The fields of GET version/ a report names (VersionInfo in ccp4i2-api). */
export interface ServerEnvironment {
  version?: string;
  ccp4_version?: string | null;
  python_version?: string;
  platform?: string;
}

let serverEnvironment: Promise<ServerEnvironment | null> | null = null;

/** The server's versions and platform, fetched once per session. */
export function fetchServerEnvironment(): Promise<ServerEnvironment | null> {
  if (!serverEnvironment) {
    serverEnvironment = authHeaders()
      .then((headers) => fetch(`${PROXY_BASE}version/`, { headers }))
      .then((r) => (r.ok ? r.json() : null))
      .catch(() => null);
  }
  return serverEnvironment;
}

/** Where a user is asked to send a report (issue #922). */
export const REPORT_EMAIL = "ccp4@ccp4.ac.uk";

/** One entry of GET jobs/{id}/log_tails/: a job or failed step's log endings. */
export interface JobLogTail {
  job: string;
  task: string;
  status: string;
  files: Record<string, string>;
}

/**
 * The ends of the logs of a job and its failed steps. Null when they cannot
 * be had: the report is still worth sending without them.
 */
export function fetchJobLogTails(jobId: number): Promise<JobLogTail[] | null> {
  return authHeaders()
    .then((headers) => fetch(`${PROXY_BASE}jobs/${jobId}/log_tails/`, { headers }))
    .then((r) => (r.ok ? r.json() : null))
    .then((body) => body?.data?.log_tails ?? body?.log_tails ?? null)
    .catch(() => null);
}

/**
 * A mailto: link for the report. The report itself is NOT put in the link:
 * mail clients truncate or refuse long mailto bodies (Outlook on Windows at
 * about 2000 characters), so the body only says where to paste it.
 */
export function reportMailto(header: Partial<HeaderInfo>): string {
  const what = [header.pluginName, header.jobNumber && `job ${header.jobNumber}`]
    .filter(Boolean)
    .join(", ");
  const subject = `CCP4i2 error report${what ? `: ${what}` : ""}`;
  const body =
    "(Paste the copied error report here, and say briefly what you were doing.)\n";
  return `mailto:${REPORT_EMAIL}?subject=${encodeURIComponent(subject)}&body=${encodeURIComponent(body)}`;
}

const HEADER_LABELS: [keyof HeaderInfo, string][] = [
  ["pluginName", "Task"],
  ["projectName", "Project"],
  ["jobNumber", "Job"],
  ["creationTime", "Created"],
  ["hostName", "Host"],
];

export function formatErrorReport(
  header: Partial<HeaderInfo>,
  errorReports: ErrorReport[],
  server: ServerEnvironment | null,
  userAgent: string,
  logTails?: JobLogTail[] | null
): string {
  const lines: string[] = ["CCP4i2 error report", ""];
  const field = (label: string, value?: string | null) => {
    if (value) lines.push(`${label}: ${value}`);
  };

  field("CCP4i2", server?.version);
  field("CCP4", server?.ccp4_version);
  field("Python", server?.python_version);
  field("Server OS", server?.platform);
  if (!server) lines.push("Server: version information unavailable");
  field("Client", userAgent);
  HEADER_LABELS.forEach(([key, label]) => field(label, header[key]));

  errorReports.forEach((report, index) => {
    lines.push("", `--- ${index + 1}. ${report.severity || "?"}: ${describeReport(report)}`);
    if (report.description) lines.push(report.description);
    if (report.details) lines.push("", report.details);
    if (report.stack) lines.push("", report.stack);
  });

  (logTails ?? []).forEach((tail) => {
    Object.entries(tail.files).forEach(([name, text]) => {
      lines.push(
        "",
        `=== End of ${name}, job ${tail.job} (${tail.task}, ${tail.status})`,
        text
      );
    });
  });

  return lines.join("\n") + "\n";
}
