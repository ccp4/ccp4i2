"use client";

import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { getStatusColour } from "../../lib/job-status-colour";
import { useRouter } from "next/navigation";
import {
  Alert,
  Avatar,
  Box,
  Chip,
  Collapse,
  IconButton,
  ListItemIcon,
  ListItemText,
  Menu,
  MenuItem,
  Skeleton,
  Stack,
  Table,
  TableBody,
  TableCell,
  TableContainer,
  TableHead,
  TableRow,
  TableSortLabel,
  Theme,
  Tooltip,
  Typography,
  FormControlLabel,
  Switch,
} from "@mui/material";
import {
  MoreHoriz as MoreIcon,
  Delete as DeleteIcon,
  PlayArrow as RerunIcon,
  OpenInNew as OpenInNewIcon,
  Science as MoorhenIcon,
  Close as CloseIcon,
  Info as InfoIcon,
  ChevronLeft as ChevronLeftIcon,
  ChevronRight as ChevronRightIcon,
  ArrowUpward as ArrowUpwardIcon,
  ArrowDownward as ArrowDownwardIcon,
} from "@mui/icons-material";
import { useVirtualizer } from "@tanstack/react-virtual";
import { apiPost, apiDelete } from "../../api-fetch";
import {
  CampaignSite,
  MemberProjectWithSummary,
  CampaignJobInfo,
  parseDatasetFilename,
} from "../../types/campaigns";
import { SmilesView } from "./smiles-view";
import { estimateRowHeight, hasSmiles } from "../../lib/campaign-row-height";
import { ProjectTagChips } from "../project-tag-chips";
import { SiteVerdictChips } from "./site-verdict-chips";
import {
  SITE_COLUMN_WIDTH,
  SiteColumnHeaderContent,
  SiteMatrixCellContent,
  SiteMatrixLegend,
} from "./site-matrix";
import { PICTURE_COLUMN_WIDTH, SitePictureCell } from "./site-picture-cell";
import {
  canShowMatrix,
  evaluatedCount,
  matrixSites,
} from "../../lib/site-matrix";
import { evaluationNote } from "../../lib/site-verdicts";
import {
  SortColumn,
  SortState,
  nextSort,
  sameColumn,
  sortProjects,
} from "../../lib/campaign-table-sort";

// Status ID to color mapping (matching legacy CCP4i2)

interface VirtualizedMemberProjectsTableProps {
  projects: MemberProjectWithSummary[];
  smilesMap: Record<number, string>;
  showSubJobs: boolean;
  latestCoordsFileId?: number;
  /** Campaign ID for opening jobs in campaign Moorhen view */
  campaignId?: number;
  onRefresh: () => void;
  onDelete: (project: MemberProjectWithSummary) => void;
  onProjectClick: (project: MemberProjectWithSummary) => void;
  /**
   * A maximum height for the table's scroll box. Left out, the table fills
   * the height its parent gives it, which is what keeps the header in view:
   * the header sticks within this box, so the box must be the only thing
   * that scrolls (see the campaign page).
   */
  maxHeight?: number | string;
  /**
   * The campaign's sites. With them, and a server that sends per-site cells,
   * the table has one column per site; otherwise a single Sites chips column.
   */
  sites?: CampaignSite[];
}

/** Columns that are always there: actions, name, ligand, three KPIs, jobs. */
const FIXED_COLUMN_COUNT = 7;
/** Width of the evaluated-count column that accompanies the site columns. */
const EVALUATED_COLUMN_WIDTH = 56;
/**
 * The narrowest the table may be without its site columns. The project name
 * and jobs columns have no fixed width, so without a floor a wide matrix
 * would squeeze them to nothing instead of scrolling.
 */
const BASE_MIN_WIDTH = 60 + 180 + 120 + 3 * 96 + 180;

const HINT_DISMISSED_KEY = "campaign-job-icons-hint-dismissed";
/** Whether this viewer folded the Jobs column (localStorage). */
const JOBS_COLLAPSED_KEY = "campaign-jobs-column-collapsed";
/** The folded Jobs column: a count and the unfold button. */
const JOBS_COLLAPSED_WIDTH = 72;
/** Width of the Actions column, and so where the sticky name column starts. */
const ACTIONS_COLUMN_WIDTH = 60;

/**
 * A viewport too short for sticky headers to pay their way: a phone held
 * landscape. The site names are written upwards and the header is ~120 px
 * tall, so pinning it there would leave a sliver for the rows.
 */
export const HEIGHT_CONSTRAINED = "@media (max-height: 480px)";
/** Too narrow to keep the name column pinned while the sites scroll past. */
const WIDTH_CONSTRAINED = "@media (max-width: 600px)";

/**
 * The header row sticks to the top of the table's scroll box.
 *
 * Done here rather than with MUI's `stickyHeader`, because that never reaches
 * the cells in this app: the theme gives MuiTableCell a default `variant` of
 * "body" (theme/variants.ts), which overrides the "head" a cell would take
 * from TableHead, and MUI only makes head cells sticky.
 *
 * `top: auto` rather than `position: static` where the viewport is too short:
 * the cells stay sticky, so the pinned ones still hold their column, but no
 * longer stick vertically.
 */
const STICKY_HEAD_SX = {
  "& th": {
    position: "sticky",
    top: 0,
    zIndex: 2,
    bgcolor: "background.paper",
    [HEIGHT_CONSTRAINED]: { top: "auto" },
  },
} as const;

/**
 * The Actions and Project Name columns stay put while a wide matrix scrolls
 * sideways, so a box is always readable against its dataset as well as its
 * site. A pinned cell needs its own background, or the cells scrolling under
 * it show through; the row's hover tint is layered back on as an image.
 */
function pinnedColumnSx(left: number, header = false) {
  if (header) {
    return {
      left,
      // Above the other header cells, which scroll under it at the corner.
      // Doubled to outrank STICKY_HEAD_SX's selector.
      "&&": { zIndex: 3 },
      // Too narrow: not pinned, but still part of the sticky header row.
      [WIDTH_CONSTRAINED]: { left: "auto" },
    } as const;
  }
  return {
    position: "sticky",
    left,
    zIndex: 1,
    bgcolor: "background.paper",
    ".MuiTableRow-hover:hover &": {
      backgroundImage: (theme: Theme) =>
        `linear-gradient(${theme.palette.action.hover}, ${theme.palette.action.hover})`,
    },
    [WIDTH_CONSTRAINED]: { position: "static" },
  } as const;
}

export function VirtualizedMemberProjectsTable({
  projects,
  smilesMap,
  showSubJobs,
  latestCoordsFileId,
  campaignId,
  onRefresh,
  onDelete,
  onProjectClick,
  maxHeight,
  sites,
}: VirtualizedMemberProjectsTableProps) {
  const parentRef = useRef<HTMLDivElement>(null);
  const [showHint, setShowHint] = useState(false);
  // The site matrix as pictures: each cell the event's gallery tile
  // (scene_gallery) instead of a box, for triage by eye.
  const [pictures, setPictures] = useState(false);
  const siteColumnWidth = pictures ? PICTURE_COLUMN_WIDTH : SITE_COLUMN_WIDTH;

  // Check localStorage on mount to see if hint was dismissed
  useEffect(() => {
    const dismissed = localStorage.getItem(HINT_DISMISSED_KEY);
    if (!dismissed) {
      setShowHint(true);
    }
  }, []);

  const handleDismissHint = useCallback(() => {
    setShowHint(false);
    localStorage.setItem(HINT_DISMISSED_KEY, "true");
  }, []);

  // The Jobs column can be folded to a count, leaving the width to the site
  // columns; remembered per viewer.
  const [jobsCollapsed, setJobsCollapsed] = useState<boolean>(() => {
    try {
      return localStorage.getItem(JOBS_COLLAPSED_KEY) === "true";
    } catch {
      return false;
    }
  });
  const toggleJobs = useCallback(() => {
    setJobsCollapsed((was) => {
      try {
        localStorage.setItem(JOBS_COLLAPSED_KEY, String(!was));
      } catch {
        /* a private window: not remembered, still works */
      }
      return !was;
    });
  }, []);
  // Sorting by a column (lib/campaign-table-sort): null keeps the order the
  // page gives. Rows are sorted before the virtualiser sees them.
  const [sort, setSort] = useState<SortState | null>(null);
  const sortSites = useMemo(() => matrixSites(sites), [sites]);
  const rows = useMemo(
    () => sortProjects(projects, sort, sortSites),
    [projects, sort, sortSites]
  );
  const sortBy = useCallback(
    (column: SortColumn) => setSort((current) => nextSort(current, column)),
    []
  );
  const sortedBy = (column: SortColumn) =>
    sort && sameColumn(sort.column, column) ? sort.direction : null;

  // Keyed by project, so a measured row height follows its row when the
  // order changes rather than staying with the position. Stable across
  // renders: the virtualiser recomputes every measurement when it changes.
  const getItemKey = useCallback((index: number) => rows[index]?.id ?? index, [rows]);
  // Set up virtualizer for windowed rendering
  const rowVirtualizer = useVirtualizer({
    count: rows.length,
    getItemKey,
    getScrollElement: () => parentRef.current,
    // A guess per row from what it will show, so the space kept for rows not
    // yet drawn is close to the truth: a flat 85 px left gaps (or overlaps)
    // that jumped as rows were measured, folded rows being ~56 px and a row
    // of fifteen jobs three lines tall.
    estimateSize: (index) =>
      estimateRowHeight(rows[index], {
        jobsCollapsed,
        showSubJobs,
        hasSmiles: hasSmiles(rows[index], smilesMap),
      }),
    overscan: 5, // Render 5 extra rows above/below viewport
  });

  const virtualItems = rowVirtualizer.getVirtualItems();

  // Row heights change with the jobs shown; measure them again.
  useEffect(() => {
    rowVirtualizer.measure();
  }, [jobsCollapsed, rowVirtualizer]);

  // A new order starts at the top: the rows in view a moment ago are elsewhere.
  useEffect(() => {
    rowVirtualizer.scrollToIndex(0);
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [sort]);

  // One column per site when the server sends per-site cells; the chips
  // column otherwise (an older server).
  const siteColumns = useMemo(
    () => (canShowMatrix(sites, projects) ? matrixSites(sites) : null),
    [sites, projects]
  );
  const columnCount =
    FIXED_COLUMN_COUNT + (siteColumns ? 1 + siteColumns.length : 1);

  if (projects.length === 0) {
    return (
      <Box sx={{ textAlign: "center", py: 4 }}>
        <Typography color="text.secondary">
          No member projects yet. Use Batch Import to add datasets.
        </Typography>
      </Box>
    );
  }

  return (
    <Box
      sx={{
        display: "flex",
        flexDirection: "column",
        flex: 1,
        minHeight: 0,
      }}
    >
      {/* First-time hint banner */}
      <Collapse in={showHint}>
        <Alert
          severity="info"
          icon={<InfoIcon />}
          action={
            <IconButton
              aria-label="close"
              color="inherit"
              size="small"
              onClick={handleDismissHint}
            >
              <CloseIcon fontSize="inherit" />
            </IconButton>
          }
          sx={{ mb: 1 }}
        >
          <Typography variant="body2">
            <strong>Tip:</strong> Click job icons to open in Moorhen, or{" "}
            <strong>Ctrl/Cmd+click</strong> to view in CCP4i2. Right-click for more options.
          </Typography>
        </Alert>
      </Collapse>
      {siteColumns && (
        <Stack direction="row" alignItems="center" spacing={2} flexWrap="wrap" useFlexGap>
          <SiteMatrixLegend />
          <FormControlLabel
            control={<Switch size="small" checked={pictures} onChange={(e) => setPictures(e.target.checked)} />}
            label={<Typography variant="caption">Pictures</Typography>}
            sx={{ ml: "auto", mr: 0 }}
          />
        </Stack>
      )}
      <TableContainer
      ref={parentRef}
      sx={{
        ...(maxHeight !== undefined ? { maxHeight } : { flex: 1, minHeight: 0 }),
        overflow: "auto",
      }}
    >
      <Table
        stickyHeader
        size="small"
        sx={{
          tableLayout: "fixed",
          // Wide matrices scroll inside the container rather than squeezing
          // the name and jobs columns or widening the page.
          minWidth: siteColumns
            ? BASE_MIN_WIDTH +
              EVALUATED_COLUMN_WIDTH +
              siteColumns.length * siteColumnWidth
            : undefined,
        }}
      >
        <TableHead sx={STICKY_HEAD_SX}>
          <TableRow>
            <TableCell
              width={ACTIONS_COLUMN_WIDTH}
              sx={pinnedColumnSx(0, true)}
            >
              Actions
            </TableCell>
            <TableCell
              sx={pinnedColumnSx(ACTIONS_COLUMN_WIDTH, true)}
              sortDirection={sortedBy({ kind: "name" }) ?? false}
            >
              <SortHeading column={{ kind: "name" }} sortedBy={sortedBy} sortBy={sortBy}>
                Project Name
              </SortHeading>
            </TableCell>
            <TableCell width={120}>Ligand</TableCell>
            {(
              [
                ["highResLimit", "Resolution"],
                ["RFactor", "R-Factor"],
                ["RFree", "R-Free"],
              ] as const
            ).map(([key, label]) => (
              <TableCell
                key={key}
                align="center"
                width={96}
                sortDirection={sortedBy({ kind: "kpi", key }) ?? false}
              >
                <SortHeading column={{ kind: "kpi", key }} sortedBy={sortedBy} sortBy={sortBy}>
                  {label}
                </SortHeading>
              </TableCell>
            ))}
            {siteColumns ? (
              <>
                <TableCell
                  align="center"
                  width={EVALUATED_COLUMN_WIDTH}
                  sx={{ verticalAlign: "bottom", px: 0.5 }}
                  sortDirection={sortedBy({ kind: "evaluated" }) ?? false}
                >
                  <Tooltip title="Sites with a verdict in this dataset, of the campaign's sites; click to sort, most judged first">
                    <span>
                      <SortHeading column={{ kind: "evaluated" }} sortedBy={sortedBy} sortBy={sortBy}>
                        Eval.
                      </SortHeading>
                    </span>
                  </Tooltip>
                </TableCell>
                {siteColumns.map((site) => {
                  const column: SortColumn = { kind: "site", siteUuid: site.uuid ?? "" };
                  const direction = sortedBy(column);
                  return (
                    <TableCell
                      key={site.id}
                      align="center"
                      width={siteColumnWidth}
                      sortDirection={direction ?? false}
                      onClick={() => sortBy(column)}
                      sx={{ verticalAlign: "bottom", px: 0, py: 0.5, cursor: "pointer" }}
                    >
                      <SiteColumnHeaderContent site={site} />
                      {/* The heading is vertical text in a narrow column, so
                          the arrow goes under it rather than beside it. */}
                      <Box sx={{ height: 16, lineHeight: 0 }}>
                        {/* As MUI's TableSortLabel: up for ascending (best first) */}
                        {direction === "asc" && <ArrowUpwardIcon sx={{ fontSize: 14 }} />}
                        {direction === "desc" && <ArrowDownwardIcon sx={{ fontSize: 14 }} />}
                      </Box>
                    </TableCell>
                  );
                })}
              </>
            ) : (
              <TableCell width={190}>Sites</TableCell>
            )}
            <TableCell width={jobsCollapsed ? JOBS_COLLAPSED_WIDTH : undefined}>
              <Stack direction="row" alignItems="center" spacing={0.25}>
                <span>Jobs</span>
                <Tooltip title={jobsCollapsed ? "Show the jobs" : "Fold the jobs to a count"}>
                  <IconButton
                    size="small"
                    aria-label={jobsCollapsed ? "Show the jobs" : "Fold the jobs column"}
                    onClick={toggleJobs}
                  >
                    {jobsCollapsed ? (
                      <ChevronRightIcon fontSize="small" />
                    ) : (
                      <ChevronLeftIcon fontSize="small" />
                    )}
                  </IconButton>
                </Tooltip>
              </Stack>
            </TableCell>
          </TableRow>
        </TableHead>
        <TableBody>
          {/* Spacer for rows above viewport */}
          {virtualItems.length > 0 && virtualItems[0].start > 0 && (
            <TableRow>
              <TableCell
                colSpan={columnCount}
                sx={{
                  height: virtualItems[0].start,
                  padding: 0,
                  border: "none",
                }}
              />
            </TableRow>
          )}

          {/* Virtualized rows */}
          {virtualItems.map((virtualRow) => {
            const project = rows[virtualRow.index];
            return (
              <MemberProjectRow
                key={project.id}
                project={project}
                smilesMap={smilesMap}
                showSubJobs={showSubJobs}
                latestCoordsFileId={latestCoordsFileId}
                campaignId={campaignId}
                onRefresh={onRefresh}
                onDelete={() => onDelete(project)}
                onProjectClick={() => onProjectClick(project)}
                virtualIndex={virtualRow.index}
                measureElement={rowVirtualizer.measureElement}
                siteColumns={siteColumns}
                jobsCollapsed={jobsCollapsed}
                pictures={pictures}
              />
            );
          })}

          {/* Spacer for rows below viewport */}
          {virtualItems.length > 0 && (
            <TableRow>
              <TableCell
                colSpan={columnCount}
                sx={{
                  height:
                    rowVirtualizer.getTotalSize() -
                    (virtualItems[virtualItems.length - 1]?.end ?? 0),
                  padding: 0,
                  border: "none",
                }}
              />
            </TableRow>
          )}
        </TableBody>
      </Table>
    </TableContainer>
    </Box>
  );
}

/** A column heading that sorts the table: best first, then the other way,
 *  then back to the table's own order. */
function SortHeading({
  column,
  sortedBy,
  sortBy,
  children,
}: {
  column: SortColumn;
  sortedBy: (column: SortColumn) => "asc" | "desc" | null;
  sortBy: (column: SortColumn) => void;
  children: React.ReactNode;
}) {
  const direction = sortedBy(column);
  return (
    <TableSortLabel
      active={direction !== null}
      direction={direction ?? "asc"}
      onClick={() => sortBy(column)}
    >
      {children}
    </TableSortLabel>
  );
}

// Member project row component
interface MemberProjectRowProps {
  project: MemberProjectWithSummary;
  smilesMap: Record<number, string>;
  showSubJobs: boolean;
  latestCoordsFileId?: number;
  campaignId?: number;
  onRefresh: () => void;
  onDelete: () => void;
  onProjectClick: () => void;
  virtualIndex: number;
  measureElement: (element: HTMLElement | null) => void;
  /** The site columns, or null when the chips column is shown instead. */
  siteColumns: CampaignSite[] | null;
  /** Show the job count instead of the job icons. */
  jobsCollapsed: boolean;
  /** Site cells as gallery pictures rather than boxes. */
  pictures?: boolean;
}

function MemberProjectRow({
  project,
  smilesMap,
  showSubJobs,
  latestCoordsFileId,
  campaignId,
  onRefresh,
  onDelete,
  onProjectClick,
  virtualIndex,
  measureElement,
  siteColumns,
  jobsCollapsed,
  pictures = false,
}: MemberProjectRowProps) {
  const router = useRouter();
  const [menuAnchor, setMenuAnchor] = useState<HTMLElement | null>(null);

  // State for job context menu (right-click)
  const [jobContextMenu, setJobContextMenu] = useState<{
    anchor: { top: number; left: number } | null;
    job: CampaignJobInfo | null;
  }>({ anchor: null, job: null });

  const handleJobContextMenu = useCallback(
    (event: React.MouseEvent, job: CampaignJobInfo) => {
      event.preventDefault();
      event.stopPropagation();
      setJobContextMenu({
        anchor: { top: event.clientY, left: event.clientX },
        job,
      });
    },
    []
  );

  const handleCloseJobContextMenu = useCallback(
    (event?: {}, reason?: "backdropClick" | "escapeKeyDown") => {
      // Prevent backdrop click from propagating to row
      if (event && "stopPropagation" in event) {
        (event as React.SyntheticEvent).stopPropagation?.();
      }
      setJobContextMenu({ anchor: null, job: null });
    },
    []
  );

  const handleOpenInCCP4i2 = useCallback(
    (event: React.MouseEvent) => {
      event.stopPropagation();
      event.preventDefault();
      if (jobContextMenu.job) {
        router.push(`/ccp4i2/project/${project.id}/job/${jobContextMenu.job.id}`);
      }
      handleCloseJobContextMenu();
    },
    [router, project.id, jobContextMenu.job, handleCloseJobContextMenu]
  );

  const handleOpenInMoorhen = useCallback(
    (event: React.MouseEvent) => {
      event.stopPropagation();
      event.preventDefault();
      if (jobContextMenu.job) {
        // Use campaign Moorhen if campaignId is available
        const moorhenUrl = campaignId
          ? `/ccp4i2/moorhen-page/campaign/${campaignId}?job=${jobContextMenu.job.id}`
          : `/ccp4i2/moorhen-page/job-by-id/${jobContextMenu.job.id}`;
        window.open(moorhenUrl, "_blank");
      }
      handleCloseJobContextMenu();
    },
    [jobContextMenu.job, campaignId, handleCloseJobContextMenu]
  );

  const handleDeleteJob = useCallback(
    async (event: React.MouseEvent) => {
      event.stopPropagation();
      event.preventDefault();
      const job = jobContextMenu.job;
      handleCloseJobContextMenu();
      if (job) {
        const confirmed = window.confirm(
          `Delete job ${job.number}: ${job.task_name}?\n\nThis will also delete any dependent sub-jobs.`
        );
        if (confirmed) {
          try {
            await apiDelete(`jobs/${job.id}/`);
            onRefresh();
          } catch (err) {
            console.error("Failed to delete job:", err);
          }
        }
      }
    },
    [jobContextMenu.job, onRefresh, handleCloseJobContextMenu]
  );

  // Parse project name for metadata
  const parsed = parseDatasetFilename(project.name);
  const regId = parsed.nclId ? parseInt(parsed.nclId) : null;
  const smiles = regId && regId !== 0 ? smilesMap[regId] : null;

  // Filter jobs - show only top-level unless showSubJobs is true
  const visibleJobs = useMemo(() => {
    if (!project.jobs) return [];
    const filtered = showSubJobs
      ? project.jobs
      : project.jobs.filter((j) => !j.number.includes("."));
    // Sort by job number (natural order)
    return [...filtered].sort((a, b) => {
      const aParts = a.number.split(".").map(Number);
      const bParts = b.number.split(".").map(Number);
      for (let i = 0; i < Math.max(aParts.length, bParts.length); i++) {
        const aVal = aParts[i] || 0;
        const bVal = bParts[i] || 0;
        if (aVal !== bVal) return aVal - bVal;
      }
      return 0;
    });
  }, [project.jobs, showSubJobs]);

  // Handle job click - open in Moorhen by default, Ctrl/Cmd+click for job detail
  const handleJobClick = useCallback(
    (job: CampaignJobInfo, event: React.MouseEvent) => {
      event.stopPropagation();
      event.preventDefault();
      if (event.ctrlKey || event.metaKey) {
        // Ctrl/Cmd+click opens job in project view
        router.push(`/ccp4i2/project/${project.id}/job/${job.id}`);
      } else {
        // Regular click opens Moorhen in new tab
        // Use campaign Moorhen if campaignId is available
        const moorhenUrl = campaignId
          ? `/ccp4i2/moorhen-page/campaign/${campaignId}?job=${job.id}`
          : `/ccp4i2/moorhen-page/job-by-id/${job.id}`;
        window.open(moorhenUrl, "_blank");
      }
    },
    [router, project.id, campaignId]
  );

  // Handle rerun initial job
  const handleRerun = useCallback(async () => {
    setMenuAnchor(null);
    try {
      const slJob = project.jobs?.find((j) => j.task_name === "SubstituteLigand");
      if (!slJob) return;
      const cloneResult = await apiPost<{ new_job: { id: number } }>(
        `jobs/${slJob.id}/clone/`,
        {}
      );
      await apiPost(`jobs/${cloneResult.new_job.id}/run/`, { queue: "batch" });
      onRefresh();
    } catch (err) {
      console.error("Failed to rerun job:", err);
    }
  }, [project.jobs, onRefresh]);

  return (
    <TableRow
      hover
      data-index={virtualIndex}
      ref={(el) => measureElement(el)}
      sx={{ cursor: "pointer" }}
      onClick={onProjectClick}
    >
      {/* Actions menu */}
      <TableCell
        onClick={(e) => e.stopPropagation()}
        sx={pinnedColumnSx(0)}
      >
        <IconButton size="small" onClick={(e) => setMenuAnchor(e.currentTarget)}>
          <MoreIcon fontSize="small" />
        </IconButton>
        <Menu
          anchorEl={menuAnchor}
          open={Boolean(menuAnchor)}
          onClose={() => setMenuAnchor(null)}
        >
          <MenuItem
            onClick={() => {
              setMenuAnchor(null);
              onDelete();
            }}
          >
            <ListItemIcon>
              <DeleteIcon fontSize="small" />
            </ListItemIcon>
            <ListItemText>Delete project</ListItemText>
          </MenuItem>
          <MenuItem onClick={handleRerun}>
            <ListItemIcon>
              <RerunIcon fontSize="small" />
            </ListItemIcon>
            <ListItemText>Rerun initial job</ListItemText>
          </MenuItem>
        </Menu>
      </TableCell>

      {/* Project name with tags */}
      <TableCell sx={pinnedColumnSx(ACTIONS_COLUMN_WIDTH)}>
        <Stack spacing={0.5}>
          <Typography variant="body2">{project.name}</Typography>
          <ProjectTagChips tags={project.tags} maxVisible={4} size="small" hideEmpty />
        </Stack>
      </TableCell>

      {/* Ligand */}
      <TableCell>
        {regId === 0 ? (
          <Typography variant="body2" color="text.secondary">
            Presumed Apo
          </Typography>
        ) : smiles ? (
          <Tooltip title={`NCL-${parsed.nclId} (reg#${regId})`} placement="bottom">
            <Box>
              <SmilesView smiles={smiles} width={100} height={75} />
            </Box>
          </Tooltip>
        ) : parsed.nclId ? (
          <Box
            sx={{
              display: "flex",
              flexDirection: "column",
              alignItems: "center",
            }}
          >
            <Skeleton variant="rectangular" width={100} height={55} />
            <Chip
              label={`NCL-${parsed.nclId}`}
              size="small"
              color="primary"
              variant="outlined"
              sx={{ mt: 0.5 }}
            />
          </Box>
        ) : (
          <Typography color="text.secondary">-</Typography>
        )}
      </TableCell>

      {/* Resolution */}
      <TableCell align="center">
        <Chip
          label={
            project.kpis.highResLimit !== undefined
              ? Number(project.kpis.highResLimit).toFixed(2)
              : "-"
          }
          size="small"
          variant="outlined"
        />
      </TableCell>

      {/* R-Factor */}
      <TableCell align="center">
        <Chip
          label={
            project.kpis.RFactor !== undefined
              ? Number(project.kpis.RFactor).toFixed(3)
              : "-"
          }
          size="small"
          variant="outlined"
        />
      </TableCell>

      {/* R-Free */}
      <TableCell align="center">
        <Chip
          label={
            project.kpis.RFree !== undefined
              ? Number(project.kpis.RFree).toFixed(3)
              : "-"
          }
          size="small"
          variant="outlined"
        />
      </TableCell>

      {siteColumns ? (
        <>
          <EvaluatedCountCell project={project} sites={siteColumns} />
          {siteColumns.map((site) => (
            <TableCell
              key={site.id}
              align="center"
              sx={{ px: 0 }}
              onClick={(e) => e.stopPropagation()}
            >
              {pictures ? (
                <SitePictureCell project={project} site={site} campaignId={campaignId} />
              ) : (
                <SiteMatrixCellContent
                  project={project}
                  site={site}
                  campaignId={campaignId}
                />
              )}
            </TableCell>
          ))}
        </>
      ) : (
        /* Sites - where something was found in this dataset */
        <TableCell onClick={(e) => e.stopPropagation()}>
          <SiteVerdictChips project={project} campaignId={campaignId} />
        </TableCell>
      )}

      {/* Jobs - clickable icons matching legacy style, or folded to a count */}
      {jobsCollapsed ? (
        <TableCell>
          <Tooltip title={`${visibleJobs.length} job(s); unfold the Jobs column to see them`}>
            <Typography variant="body2" color="text.secondary">
              {visibleJobs.length}
            </Typography>
          </Tooltip>
        </TableCell>
      ) : (
        <TableCell onClick={(e) => e.stopPropagation()}>
          <Stack direction="row" spacing={0.5} flexWrap="wrap" useFlexGap>
            {visibleJobs.map((job) => (
              <Tooltip
                key={job.id}
                title={
                  <Box>
                    <Typography variant="body2" fontWeight="bold">
                      {job.task_name}
                    </Typography>
                    <Typography variant="caption" display="block">
                      Job {job.number}
                    </Typography>
                    <Typography
                      variant="caption"
                      sx={{ mt: 0.5, display: "block", color: "grey.400" }}
                    >
                      Click → {campaignId ? "Campaign " : ""}Moorhen • Ctrl/Cmd+click → CCP4i2
                    </Typography>
                  </Box>
                }
              >
                <Box
                  sx={{
                    display: "flex",
                    flexDirection: "column",
                    alignItems: "center",
                    cursor: "pointer",
                    "&:hover": { opacity: 0.8 },
                  }}
                  onClick={(e) => handleJobClick(job, e)}
                  onContextMenu={(e) => handleJobContextMenu(e, job)}
                >
                  <Avatar
                    sx={{
                      width: 32,
                      height: 32,
                      bgcolor: getStatusColour(job.status),
                      border: "1px solid rgba(0,0,0,0.1)",
                    }}
                    src={`/svgicons/${job.task_name}.svg`}
                  >
                    {job.task_name?.[0]?.toUpperCase()}
                  </Avatar>
                  <Typography variant="caption" sx={{ fontSize: "0.65rem" }}>
                    {job.number}
                  </Typography>
                </Box>
              </Tooltip>
            ))}
            {visibleJobs.length === 0 && (
              <Typography color="text.secondary" variant="body2">
                No jobs
              </Typography>
            )}
          </Stack>
        </TableCell>
      )}

      {/* Job context menu (right-click) */}
      <Menu
        open={Boolean(jobContextMenu.anchor)}
        onClose={handleCloseJobContextMenu}
        anchorReference="anchorPosition"
        anchorPosition={
          jobContextMenu.anchor
            ? { top: jobContextMenu.anchor.top, left: jobContextMenu.anchor.left }
            : undefined
        }
        onClick={(e) => e.stopPropagation()}
      >
        <MenuItem onClick={handleOpenInCCP4i2}>
          <ListItemIcon>
            <OpenInNewIcon fontSize="small" />
          </ListItemIcon>
          <ListItemText>Open in CCP4i2</ListItemText>
        </MenuItem>
        <MenuItem onClick={handleOpenInMoorhen}>
          <ListItemIcon>
            <MoorhenIcon fontSize="small" />
          </ListItemIcon>
          <ListItemText>Open in {campaignId ? "Campaign " : ""}Moorhen</ListItemText>
        </MenuItem>
        <MenuItem onClick={handleDeleteJob}>
          <ListItemIcon>
            <DeleteIcon fontSize="small" />
          </ListItemIcon>
          <ListItemText>Delete job</ListItemText>
        </MenuItem>
      </Menu>
    </TableRow>
  );
}

/**
 * How far through this dataset the evaluation has got, beside its site boxes.
 * The boxes show which sites have verdicts; this says how many, so a row
 * nobody has opened stands out without counting colours.
 */
function EvaluatedCountCell({
  project,
  sites,
}: {
  project: MemberProjectWithSummary;
  sites: CampaignSite[];
}) {
  const { done, anyone, total, findings } = evaluatedCount(project, sites);
  const note = evaluationNote(done, total, findings > 0);
  // The count is the viewer's own scoring; say so once anybody else's
  // differs from it, so a rescorer can tell their progress from the cell's.
  const detail =
    anyone !== done
      ? `You have scored ${done} of ${total} sites here; ${anyone} have been scored by anyone.`
      : (note?.detail ?? `All ${total} sites evaluated in this dataset.`);
  return (
    <TableCell align="center" sx={{ px: 0.5 }}>
      <Tooltip title={detail}>
        <Typography
          variant="caption"
          color={done === 0 ? "text.disabled" : "text.secondary"}
        >
          {done}/{total}
        </Typography>
      </Tooltip>
    </TableCell>
  );
}
