/**
 * Campaign (Fragment Screening) type definitions — *renderer-internal*.
 *
 * The corresponding *contract* types live in `@ccp4/ccp4i2-api`'s
 * `contracts/ccp4i2.ts` and represent the narrow, externally-promised
 * shape. The renderer's types here are intentionally RICHER — they
 * include Django reverse-relation fields (e.g. `exports`, `fileimport`,
 * tag `children`) that the API exposes today but that aren't part of
 * the v0 contract. Materia and other external consumers should import
 * the narrow shapes from `@ccp4/ccp4i2-api`.
 */

import { Project, File as DbFile, Job } from "./models";

/**
 * Browser native File type (for uploads).
 * Aliased to avoid confusion with the DbFile model type.
 */
export type NativeFile = globalThis.File;

// =============================================================================
// Core Models
// =============================================================================

export type ProjectGroupType = "general_set" | "fragment_set";

export type MembershipType = "parent" | "member";

/**
 * A saved view state for quick navigation in the Moorhen viewer.
 * Used for storing binding site locations in fragment campaigns.
 */
export interface CampaignSite {
  /**
   * Stable identifier. Everything else refers to a site by this: a site used
   * to be identified by its name and its position in a JSON list, so renaming
   * one orphaned every reference to it.
   */
  id: number;
  /**
   * The site's uuid. The overview's per-dataset `site_cells` are keyed by
   * this rather than by `id`; optional because an older server omits it.
   */
  uuid?: string;
  /** Display name for the site */
  name: string;
  /** View origin coordinates [x, y, z] */
  origin: [number, number, number];
  /** View orientation quaternion [x, y, z, w] (optional) */
  quat?: [number, number, number, number];
  /** Zoom level (optional) */
  zoom?: number;
  /** Position in the campaign's site list */
  order?: number;
  /**
   * How many verdicts are recorded at this site, across every dataset in the
   * campaign. Sent by the list endpoint only, so the delete confirmation can
   * say what deleting the site would actually destroy.
   */
  evaluation_count?: number;
  /**
   * How far from the site's origin (in Angstrom) a PanDDA event still counts
   * as being at this site. The server defaults it to 8.
   */
  radius?: number;
}

/** A site's fields as supplied when creating one — the id comes back. */
export type NewCampaignSite = Omit<CampaignSite, "id" | "order" | "uuid">;

/**
 * What was found at one site in one dataset.
 *
 * There is deliberately no "confidence" — the three verdicts carry the
 * uncertainty. The *absence* of an evaluation is a fourth state and a
 * meaningful one: `empty` asserts that somebody looked and found nothing,
 * where no evaluation means nobody has looked yet.
 */
export type SiteVerdict = "hit" | "empty" | "unclear";

/** One verdict as the campaign overview receives it. */
export interface SiteEvaluationSummary {
  site_id: number;
  site_name: string;
  verdict: SiteVerdict;
}

/** One verdict in full, as the per-dataset view receives it. */
export interface SiteEvaluation extends SiteEvaluationSummary {
  project_id: number;
  evaluator: string;
  note: string;
}

export interface ProjectGroup {
  id: number;
  name: string;
  type: ProjectGroupType;
  /**
   * Member projects, excluding the parent. Annotated by the list endpoint,
   * so it costs nothing per row; optional because a group that did not come
   * from that endpoint may not carry it.
   */
  member_count?: number;
  /** Saved binding sites for Moorhen viewer navigation */
  sites?: CampaignSite[];
}

export interface ProjectGroupMembership {
  id: number;
  group: number;
  project: number;
  type: MembershipType;
}

// =============================================================================
// Extended Types for API Responses
// =============================================================================

/**
 * ProjectGroup with nested memberships (from retrieve endpoint)
 */
export interface ProjectGroupDetail extends ProjectGroup {
  memberships: ProjectGroupMembership[];
}

/**
 * Job summary for a project in a campaign
 */
export interface JobSummary {
  total: number;
  finished: number;
  failed: number;
  running: number;
  pending: number;
}

/**
 * Key Performance Indicators from job results
 */
export interface ProjectKPIs {
  RFactor?: number;
  RFree?: number;
  highResLimit?: number;
  [key: string]: string | number | undefined;
}

/**
 * Minimal job info for display in campaign view
 */
export interface CampaignJobInfo {
  id: number;
  uuid: string;
  number: string;
  task_name: string;
  status: number;
  title: string;
}

/**
 * Member project with job summary, jobs list, and KPIs (from member_projects endpoint)
 * Note: We use Omit to exclude the base Project.jobs (number[]) as the API returns
 * detailed job info (CampaignJobInfo[]) for campaign views.
 */
export interface MemberProjectWithSummary extends Omit<Project, "jobs"> {
  job_summary: JobSummary;
  /** Detailed job info for campaign display (replaces base Project.jobs: number[]) */
  jobs: CampaignJobInfo[];
  kpis: ProjectKPIs;
  /**
   * Only the `hit` and `unclear` verdicts, hits first. A rich campaign has
   * 30-40 sites and most are empty for most datasets, so the overview is not
   * sent every verdict to render a cell showing two chips.
   */
  site_evaluations?: SiteEvaluationSummary[];
  /** How many of the campaign's sites have been looked at in this dataset. */
  sites_evaluated?: number;
  /** The campaign's current site count — the same denominator for every row. */
  sites_total?: number;
  /**
   * One entry for every campaign site, keyed by the site's uuid: the PanDDA
   * event found there in this dataset (if any) and the verdict recorded there
   * (if any). Absent from an older server, in which case the overview falls
   * back to the verdict chips.
   */
  site_cells?: Record<string, SiteCell>;
  /**
   * Every PanDDA event of this dataset's latest receipt, with the sites it
   * falls in (by uuid; empty for an event in no annotated site). The
   * contact sheet's Unassigned and All tabs. Absent from an older server.
   */
  events?: CampaignEventSummary[];
  /**
   * Why this dataset's PanDDA events cannot be placed against the campaign's
   * sites (its model is in a different frame), or null when they can.
   */
  frame_mismatch?: string | null;
  /** The job whose model is this dataset's current refined result. */
  current_model_job?: CurrentModelJob | null;
}

/** A PanDDA event found at a campaign site in one dataset. */
export interface SiteCellEvent {
  event_idx: number;
  hit_probability: number | null;
  /** Distance of the event from the site's origin, in Angstrom. */
  distance: number;
  has_pose: boolean;
  /**
   * The `pandda_events` receipt job the event comes from, whose
   * `eventEvidence` gives its event map and pose. Absent from an older server.
   */
  receipt_job_id?: number | null;
  /**
   * The event's gallery picture (a scene_gallery job's output), as a file id
   * to download, or null until a gallery has been rendered. Absent from an
   * older server.
   */
  picture_file_id?: number | null;
}

/** One PanDDA event of a dataset, wherever it falls. */
export interface CampaignEventSummary {
  event_idx: number;
  hit_probability: number | null;
  has_pose: boolean;
  receipt_job_id?: number | null;
  picture_file_id?: number | null;
  /** The uuids of the campaign sites whose radius holds this event. */
  sites: string[];
}

/** What one dataset holds at one campaign site. */
export interface SiteCell {
  event: SiteCellEvent | null;
  /**
   * The cell's effective verdict across reviewers: null when nobody has
   * looked, "unclear" when reviewers disagree (docs/site-verdict-reconciliation.md).
   */
  verdict: SiteVerdict | null;
  /** "to_reconcile" when reviewers differ. Absent from an older server. */
  state?: "agreed" | "to_reconcile" | null;
  /** Every reviewer's verdict; evaluator "" for one recorded before reviewers were tracked. */
  verdicts?: { evaluator: string; verdict: SiteVerdict }[];
  /** The viewer's own verdict here, or null. Absent from an older server. */
  mine?: SiteVerdict | null;
}

/** The job whose model the campaign views should open for a dataset. */
export interface CurrentModelJob {
  id: number;
  uuid: string;
  number: string;
  task_name: string;
}

/**
 * Parent files response (from parent_files endpoint)
 */
export interface ParentFilesResponse {
  coordinates: DbFile[];
  freer: DbFile[];
}

// =============================================================================
// Batch Import Types
// =============================================================================

export type BatchFileStatus =
  | "idle"
  | "creating_project"
  | "creating_job"
  | "uploading_coords"
  | "uploading_reflections"
  | "fetching_smiles"
  | "setting_params"
  | "queuing"
  | "done"
  | "error";

/**
 * Represents a file in the batch import queue with extracted metadata
 */
export interface BatchFileItem {
  /** The browser File object for upload */
  file: NativeFile;
  /** Visit code extracted from filename */
  visit?: string;
  /** Crystal name extracted from filename */
  crystal?: string;
  /** Registry ID (NCL ID) extracted from filename */
  nclId?: string;
  /** Processing method extracted from filename */
  processing?: string;
  /** Current processing status */
  status: BatchFileStatus;
  /** Error message if status is 'error' */
  error?: string;
  /**
   * Bytes sent so far for the upload currently in flight, if any.
   * Unmerged reflection files run to hundreds of megabytes, so an upload
   * with no visible progress is indistinguishable from a hang.
   */
  progress?: { loaded: number; total: number };
  /** SMILES string if compound was found */
  smiles?: string;
  /** Created project ID after successful import */
  projectId?: number;
  /** Created job ID after successful import */
  jobId?: number;
}

/**
 * Regex pattern for extracting NCL ID from dataset filenames.
 * Case-insensitive, matches NCL-XXXXX or NCL_XXXXX anywhere in the string.
 * Accepts variable-length numbers (1-8 digits), with or without zero-padding.
 *
 * Examples that match:
 * - dls01012024_x0001_NCL-00012345_xia_3dii
 * - dls041225_target_12_NCL-00023456_AutoProcST
 * - mx12345-1_xtal1_ncl-28921_autoproc.mtz
 * - test_NCL_12345_data
 */
export const NCL_ID_PATTERN = /ncl[-_](\d{1,8})/i;

/**
 * Parse a filename to extract campaign metadata.
 * The NCL ID is the critical piece - extracted case-insensitively from anywhere in the filename.
 * Other fields (visit, crystal, processing) are extracted on a best-effort basis.
 */
export function parseDatasetFilename(filename: string): {
  visit?: string;
  crystal?: string;
  nclId?: string;
  processing?: string;
} {
  // Remove extension
  const baseName = filename.replace(/\.[^.]+$/, "");

  // Extract NCL ID - this is the critical piece (case-insensitive, anywhere in string)
  const nclMatch = NCL_ID_PATTERN.exec(baseName);
  const nclId = nclMatch ? nclMatch[1] : undefined;

  if (!nclId) {
    return {};
  }

  // Try to extract other metadata by splitting around the NCL pattern
  const nclStart = baseName.toLowerCase().indexOf("ncl");
  const beforeNcl = baseName.substring(0, nclStart).replace(/_$/, ""); // Remove trailing underscore
  // Remove the NCL-XXXXX part and any following underscore
  const afterNclMatch = baseName.substring(nclStart).match(/^ncl[-_]\d+_?(.*)/i);
  const afterNcl = afterNclMatch ? afterNclMatch[1] : "";

  // Before NCL: split by underscore, first is visit, rest is crystal
  const beforeParts = beforeNcl.split("_").filter(Boolean);
  const visit = beforeParts[0] || undefined;
  const crystal = beforeParts.slice(1).join("_") || undefined;

  // After NCL: everything remaining is processing
  const processing = afterNcl || undefined;

  return {
    visit,
    crystal,
    nclId,
    processing,
  };
}

// =============================================================================
// PANDDA Export Types
// =============================================================================

export interface PanddaExportProject {
  projectName: string;
  dimpleJobId: number | null;
  acedrgJobId: number | null;
}

export interface PanddaExportRequest {
  projects: string[];
  dimples: string[];
  acedrgs: string[];
}

export interface PanddaExportStatus {
  Done: boolean;
  Result?: {
    size: number;
  };
}

// =============================================================================
// Form/Dialog Types
// =============================================================================

export interface CreateCampaignFormData {
  name: string;
  parentProjectId?: number;
}

export interface ImportCoordsFormData {
  file: NativeFile;
}

export interface ImportFreeRFormData {
  fSigFFile: NativeFile;
  freeRFile?: NativeFile;
  maxResolution?: number;
}
