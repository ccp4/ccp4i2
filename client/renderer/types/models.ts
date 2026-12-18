export class Project {
  constructor(
    public tags: number[] | ProjectTag[],
    public exports: number[],
    public imports: number[],
    public jobs: number[],
    public id: number,
    public uuid: string,
    public name: string,
    public description: string,
    public directory: string,
    public creation_time: string,
    public creation_user: string,
    public creation_host: string,
    public last_access: string,
    public last_job_number: number,
    public follow_from_job: number,
    public i1_project_name: string,
    public i1_project_directory: string
  ) {}
}
export class ProjectTag {
  constructor(
    public children: number[],
    public id: number,
    public parent: number,
    public text: string,
    public projects: number[],
    // Materialised ancestry, maintained server-side. `path` is separated by an
    // ASCII unit separator and is what descendant checks compare against;
    // `display_path` is the same thing rendered with slashes for a user.
    public path?: string,
    public display_path?: string
  ) {}
}

/** One node of `GET projecttags/tree/`. */
export interface ProjectTagNode {
  id: number;
  text: string;
  parent: number | null;
  path: string;
  display_path: string;
  depth: number;
  /** Projects filed directly on this tag. */
  project_count: number;
  /** Distinct projects anywhere in this subtree — deduplicated, not summed. */
  total_project_count: number;
  children: ProjectTagNode[];
}

export interface ProjectTagTree {
  tags: ProjectTagNode[];
  untagged_project_count: number;
}

/** Which node of the tag tree the project list is showing. */
export type TagFilter =
  | { kind: "all" }
  | { kind: "untagged" }
  | { kind: "tag"; id: number; path: string; label: string };
export type ProjectExportStatus = "pending" | "running" | "completed" | "failed";

export class ProjectExport {
  constructor(
    public id: number,
    public project: Project | number,
    public time: string,
    public status: ProjectExportStatus,
    public file_exists?: boolean
  ) {}
}
export class ProjectImport {
  constructor(
    public id: number,
    public project: number,
    public time: string
  ) {}
}
// Mirrors server/ccp4i2/db/models.py Job.Status (IntegerChoices).
export enum JobStatus {
  UNKNOWN = 0,
  PENDING = 1,
  QUEUED = 2,
  RUNNING = 3,
  INTERRUPTED = 4,
  FAILED = 5,
  FINISHED = 6,
  RUNNING_REMOTELY = 7,
  FILE_HOLDER = 8,
  TO_DELETE = 9,
  UNSATISFACTORY = 10,
}

const TERMINAL_JOB_STATUSES: ReadonlySet<JobStatus> = new Set([
  JobStatus.INTERRUPTED,
  JobStatus.FAILED,
  JobStatus.FINISHED,
  JobStatus.UNSATISFACTORY,
]);

export const isTerminalJobStatus = (status: number): boolean =>
  TERMINAL_JOB_STATUSES.has(status as JobStatus);

/** Queued or running, here or on a remote target: what "Stop job" can act on
 *  (the server's jobs/<id>/cancel). */
const STOPPABLE_JOB_STATUSES: ReadonlySet<JobStatus> = new Set([
  JobStatus.QUEUED,
  JobStatus.RUNNING,
  JobStatus.RUNNING_REMOTELY,
]);

export const isStoppableJobStatus = (status: number): boolean =>
  STOPPABLE_JOB_STATUSES.has(status as JobStatus);

export class Job {
  constructor(
    //public children: number[],
    public serverjob: number,
    public float_values: number[],
    public char_values: number[],
    public files: number[],
    public file_uses: number[],
    public xdatas: number[],
    public id: number,
    public uuid: string,
    public project: number,
    public parent: number,
    public number: string,
    public title: string,
    public status: number,
    public evaluation: number,
    public comments: string,
    public creation_time: string,
    public finish_time: string,
    public task_name: string,
    public process_id: number,
    public directory?: string
  ) {}
}
export class ServerJob {
  constructor(
    public job: number,
    public server_process_id: number,
    public machine: string,
    public username: string,
    public mechanism: string,
    public remote_path: string,
    public custom_code_file: string,
    public validate: string,
    public key_file_name: string,
    public server_group: string
  ) {}
}
export class JobValueKey {
  constructor(
    public name: string,
    public description: string
  ) {}
}
export class JobFloatValue {
  constructor(
    public id: number,
    public job: number,
    public key: number,
    public value: number
  ) {}
}
export class JobCharValue {
  constructor(
    public id: number,
    public job: number,
    public key: number,
    public value: string
  ) {}
}
export class FileType {
  constructor(
    public files: number[],
    public name: string,
    public description: string
  ) {}
}
export class File {
  constructor(
    public exports: number[],
    public fileimport: number,
    public file_uses: number[],
    public id: number,
    public uuid: string,
    public name: string,
    public directory: number,
    public type: string,
    public sub_type: number,
    public content: number,
    public annotation: string,
    public job: number,
    public job_param_name: string,
    public path?: string,
    /** When the file was first found absent from disk; null while present. */
    public missing_since?: string | null,
  ) {}
}
export class FileExport {
  constructor(
    public id: number,
    public file: number,
    public time: string,
    public name: string
  ) {}
}
export class FileImport {
  constructor(
    public file: number,
    public time: string,
    public name: string,
    public checksum: string,
    public last_modified: string
  ) {}
}
export class FileUse {
  constructor(
    public id: number,
    public file: number,
    public job: number,
    public role: number,
    public job_param_name: string
  ) {}
}
export class XData {
  constructor(
    public id: number,
    public data_class: string,
    public xml: string,
    public job: number
  ) {}
}

/** Job node with embedded files and KPIs from job_tree endpoint.
 * Extends Job but overrides files from number[] (IDs) to full File objects.
 */
export interface JobTreeNode extends Omit<Job, 'files'> {
  files: File[];
  kpis: {
    float_values: Record<string, number>;
    char_values: Record<string, string>;
    /** On-screen label for each key above; keys are field names (#596). */
    labels?: Record<string, string>;
  };
  children: JobTreeNode[];
}

/** Response from projects/{id}/job_tree endpoint */
export interface JobTreeResponse {
  job_tree: JobTreeNode[];
  total_jobs: number;
  total_files: number;
}

export const nullFile = {
  exports: [],
  fileimport: -1,
  file_uses: [],
  id: -1,
  uuid: "",
  name: "",
  directory: -1,
  type: "",
  sub_type: -1,
  content: -1,
  annotation: "",
  job: -1,
  job_param_name: "",
};

/**
 * Standard Django REST Framework paginated response.
 */
export interface PaginatedResponse<T> {
  count: number;
  next: string | null;
  previous: string | null;
  results: T[];
}
