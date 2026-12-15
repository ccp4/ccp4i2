"use client";

import { use, useMemo, useState } from "react";
import { useRouter } from "next/navigation";
import {
  Alert,
  Box,
  Button,
  CircularProgress,
  Collapse,
  Container,
  Dialog,
  DialogActions,
  DialogContent,
  DialogTitle,
  Divider,
  FormControlLabel,
  Grid,
  IconButton,
  Paper,
  Skeleton,
  Stack,
  Switch,
  Table,
  TableBody,
  TableCell,
  TableContainer,
  TableRow,
  InputAdornment,
  TextField,
  Tooltip,
  Typography,
  Link,
} from "@mui/material";
import {
  Add as AddIcon,
  Download as DownloadIcon,
  Edit as EditIcon,
  ExpandMore as ExpandMoreIcon,
  ExpandLess as ExpandLessIcon,
  Preview as PreviewIcon,
  Refresh as RefreshIcon,
  Upload as UploadIcon,
  Search as SearchIcon,
  Close as CloseIcon,
  Science as ScienceIcon,
  FolderOpen as FolderIcon,
} from "@mui/icons-material";
import { useTopBar } from "@/providers/top-bar-context";
import {
  SelectParentDialog,
  BatchImportDialog,
  CoordsImportDialog,
  FreeRImportDialog,
  PanddaExportDialog,
  VirtualizedMemberProjectsTable,
} from "@/components/campaigns";
import { HEIGHT_CONSTRAINED } from "@/components/campaigns/virtualized-member-projects-table";
import { useCampaignsApi, useSmilesLookup } from "@/lib/campaigns-api";
import { DeleteProjectFilesOption } from "@/components/delete-project-files-option";
import { doDownload } from "@/api";
import { apiDelete } from "@/api-fetch";
import { PhotoCamera as CameraIcon, GridView as GridViewIcon } from "@mui/icons-material";
import {
  MemberProjectWithSummary,
  parseDatasetFilename,
} from "@/types/campaigns";
import { File as CCP4File, ProjectTag } from "@/types/models";
import { apiPatch, apiPost } from "@/api-fetch";

/**
 * Get a display label for a file.
 * Priority: annotation > "Job X: PARAM_NAME" > filename
 */
function getFileDisplayLabel(file: CCP4File): string {
  if (file.annotation && file.annotation.trim()) {
    return file.annotation;
  }
  // Fallback to job number and param name if available
  if (file.job && file.job_param_name) {
    return `Job ${file.job}: ${file.job_param_name}`;
  }
  return file.name;
}

// Fallback for a server that sends no current_model_job: the tasks whose
// finished jobs carry a model to show. The server's rule (latest refinement,
// else DIMPLE) is lib/campaign_matrix.py choose_current_model.
const REFINEMENT_TASK_NAMES = ["refmac", "i2Refmac", "i2Dimple", "dimple"];

/**
 * The least height the member table's panel keeps when the campaign details
 * are unfolded: its toolbar, search box, legend and site header, and a
 * handful of rows. Below that the page scrolls rather than the table shrink.
 */
const MEMBER_TABLE_MIN_HEIGHT = 420;

const PANDDA_EXPORT_HINT =
  "Download the datasets as a ZIP, to run PanDDA elsewhere. To run PanDDA " +
  "in CCP4i2, configure a \u201cPanDDA over a set of datasets\u201d job in " +
  "the campaign's parent project.";

interface CampaignDetailPageProps {
  params: Promise<{ id: string }>;
}

export default function CampaignDetailPage({ params }: CampaignDetailPageProps) {
  const { id } = use(params);
  const campaignId = parseInt(id);
  const router = useRouter();
  const campaignsApi = useCampaignsApi();

  // Data fetching
  const { data: campaign, isLoading: campaignLoading } =
    campaignsApi.useCampaign(campaignId, 5000);
  const { data: parentProject } =
    campaignsApi.useParentProject(campaignId, 5000);
  const { data: parentFiles, mutate: mutateParentFiles } =
    campaignsApi.useParentFiles(campaignId, 5000);
  const {
    data: memberProjects,
    isLoading: membersLoading,
    mutate: mutateMemberProjects,
  } = campaignsApi.useMemberProjects(campaignId, 5000);
  // The sites give the overview table its per-site columns.
  const { data: sites } = campaignsApi.useSites(campaignId, 5000);

  // Extract reg_ids from member project names for SMILES lookup
  const regIds =
    memberProjects
      ?.map((p) => {
        const parsed = parseDatasetFilename(p.name);
        return parsed.nclId ? parseInt(parsed.nclId) : null;
      })
      .filter((id): id is number => id !== null && id !== 0) || [];
  const { smilesMap } = useSmilesLookup(regIds);

  // Dialog states
  const [showSelectParent, setShowSelectParent] = useState(false);
  const [showImportCoords, setShowImportCoords] = useState(false);
  const [showImportFreeR, setShowImportFreeR] = useState(false);
  const [showBatchImport, setShowBatchImport] = useState(false);
  const [showPanddaExport, setShowPanddaExport] = useState(false);
  const [showSubJobs, setShowSubJobs] = useState(false);
  const [deleteProject, setDeleteProject] = useState<MemberProjectWithSummary | null>(null);
  const [deleteProjectFiles, setDeleteProjectFiles] = useState(false);

  // Search/filter state for member projects table
  const [searchQuery, setSearchQuery] = useState("");
  const filteredMemberProjects = useMemo(() => {
    if (!memberProjects || !searchQuery.trim()) return memberProjects;
    const q = searchQuery.trim().toLowerCase();
    return memberProjects.filter((p) => {
      if (p.name.toLowerCase().includes(q)) return true;
      if (Array.isArray(p.tags)) {
        return p.tags.some(
          (tag) => typeof tag === "object" && (tag as ProjectTag).text?.toLowerCase().includes(q)
        );
      }
      return false;
    });
  }, [memberProjects, searchQuery]);

  // Campaign info collapse state - expand by default when configuration is needed
  const needsConfiguration = !parentProject || !parentFiles?.coordinates?.length || !parentFiles?.freer?.length;
  const [infoExpanded, setInfoExpanded] = useState(false);
  const showExpanded = infoExpanded || needsConfiguration;

  // File annotation editing state
  const [editingFile, setEditingFile] = useState<CCP4File | null>(null);
  const [editAnnotation, setEditAnnotation] = useState("");
  const [savingAnnotation, setSavingAnnotation] = useState(false);

  const handleEditAnnotation = (file: CCP4File) => {
    setEditingFile(file);
    setEditAnnotation(file.annotation || "");
  };

  const handleSaveAnnotation = async () => {
    if (!editingFile) return;
    setSavingAnnotation(true);
    try {
      await apiPatch(`files/${editingFile.id}/`, { annotation: editAnnotation });
      mutateParentFiles();
      setEditingFile(null);
    } catch (err) {
      console.error("Failed to save annotation:", err);
    } finally {
      setSavingAnnotation(false);
    }
  };

  const handleRefresh = () => {
    mutateParentFiles();
    mutateMemberProjects();
  };

  const handleProjectClick = (project: MemberProjectWithSummary) => {
    router.push(`/ccp4i2/project/${project.id}`);
  };

  const closeDeleteDialog = () => {
    setDeleteProject(null);
    setDeleteProjectFiles(false);
  };

  const handleDeleteProject = async () => {
    if (!deleteProject) return;
    try {
      await apiDelete(
        `projects/${deleteProject.id}/?delete_files=${deleteProjectFiles}`
      );
      // Also remove from campaign
      await campaignsApi.removeMember(campaignId, deleteProject.id);
      mutateMemberProjects();
    } catch (err) {
      console.error("Failed to delete project:", err);
    }
    closeDeleteDialog();
  };

  useTopBar({ title: campaign?.name ?? "Campaign" });

  const handleDownloadFile = (file: CCP4File) => {
    doDownload(
      `/api/proxy/ccp4i2/files_by_uuid/${file.uuid}/download/`,
      file.name
    );
  };

  if (campaignLoading) {
    return (
      <Container sx={{ my: 3 }}>
        <Skeleton variant="rectangular" width="100%" height={600} />
      </Container>
    );
  }

  if (!campaign) {
    return (
      <Container sx={{ my: 3 }}>
        <Alert severity="error">Campaign not found</Alert>
      </Container>
    );
  }

  return (
    <Box
      sx={{
        flex: 1,
        minHeight: 0,
        overflow: "auto",
        display: "flex",
        flexDirection: "column",
      }}
    >
      {/* The full window width, not the "lg" cap: a campaign with a dozen
          annotated sites needs a column for each beside the dataset's own.

          The page fills the window and the member table takes whatever height
          is left, so the table is the one thing that scrolls and its header
          (the site names) stays in view. Only when the campaign details are
          unfolded on a short window does the page scroll as well, because
          the table keeps a usable minimum. */}
      <Container
        maxWidth={false}
        sx={{ py: 3, flex: "1 0 auto", display: "flex", flexDirection: "column" }}
      >
        <Stack spacing={3} sx={{ flex: 1, minHeight: 0 }}>
          {/* Header with actions and collapsible campaign info */}
          <Paper sx={{ p: 2 }}>
            <Stack direction="row" spacing={2} alignItems="center">
              <ScienceIcon color="primary" fontSize="large" />
              <Box sx={{ flexGrow: 1, minWidth: 0 }}>
                <Typography variant="h5">
                  {campaign.name}
                </Typography>
                {/* Collapsed summary */}
                {!showExpanded && (
                  <Stack direction="row" spacing={2} sx={{ mt: 0.5 }}>
                    <Typography variant="body2" color="text.secondary">
                      <strong>Parent:</strong>{" "}
                      {parentProject ? (
                        <Link
                          component="button"
                          variant="body2"
                          onClick={() => router.push(`/ccp4i2/project/${parentProject.id}`)}
                          sx={{ verticalAlign: "baseline" }}
                        >
                          {parentProject.name}
                        </Link>
                      ) : (
                        "None"
                      )}
                    </Typography>
                    <Typography variant="body2" color="text.secondary">
                      <strong>Coords:</strong>{" "}
                      {parentFiles?.coordinates?.length || 0} file{parentFiles?.coordinates?.length !== 1 ? "s" : ""}
                    </Typography>
                    <Typography variant="body2" color="text.secondary">
                      <strong>FreeR:</strong>{" "}
                      {parentFiles?.freer?.length || 0} file{parentFiles?.freer?.length !== 1 ? "s" : ""}
                    </Typography>
                  </Stack>
                )}
              </Box>
              {parentProject && (
                <Tooltip title={`Open the parent project, ${parentProject.name}`}>
                  <IconButton
                    aria-label="Open the parent project"
                    onClick={() => router.push(`/ccp4i2/project/${parentProject.id}`)}
                  >
                    <FolderIcon />
                  </IconButton>
                </Tooltip>
              )}
              <Tooltip title="Refresh">
                <IconButton onClick={handleRefresh}>
                  <RefreshIcon />
                </IconButton>
              </Tooltip>
              <Tooltip title={showExpanded ? "Hide details" : "Show details"}>
                <IconButton onClick={() => setInfoExpanded(!infoExpanded)}>
                  {showExpanded ? <ExpandLessIcon /> : <ExpandMoreIcon />}
                </IconButton>
              </Tooltip>
            </Stack>

            <Collapse in={showExpanded} timeout={250}>
              <Divider sx={{ my: 2 }} />

              {/* Parent Project Section */}
              <Stack spacing={2}>
                <Box>
                  <Typography variant="h6" gutterBottom>
                    Parent Project
                  </Typography>
                  {parentProject ? (
                    <Stack direction="row" spacing={1} alignItems="center">
                      <FolderIcon color="primary" />
                      <Typography
                        sx={{ cursor: "pointer", "&:hover": { textDecoration: "underline" } }}
                        onClick={() => router.push(`/ccp4i2/project/${parentProject.id}`)}
                      >
                        {parentProject.name}
                      </Typography>
                    </Stack>
                  ) : (
                    <Alert severity="warning">
                      Parent project not found. This campaign may have been created
                      with an older version. Use the button below to associate an
                      existing project.
                      <Button
                        size="small"
                        sx={{ ml: 2 }}
                        onClick={() => setShowSelectParent(true)}
                      >
                        Select Parent
                      </Button>
                    </Alert>
                  )}
                </Box>

                {/* Reference Files Section */}
                <Grid container spacing={2}>
                  {/* Coordinates */}
                  <Grid item xs={12} md={6}>
                    <Paper variant="outlined" sx={{ p: 2, height: "100%" }}>
                      <Stack
                        direction="row"
                        justifyContent="space-between"
                        alignItems="center"
                        mb={2}
                      >
                        <Typography variant="h6">Starting Coordinates</Typography>
                        {parentProject && (
                          <Button
                            size="small"
                            startIcon={<UploadIcon />}
                            onClick={() => setShowImportCoords(true)}
                            disabled={!parentProject}
                          >
                            Import
                          </Button>
                        )}
                      </Stack>
                      {parentFiles?.coordinates && parentFiles.coordinates.length > 0 ? (
                        <TableContainer>
                          <Table size="small">
                            <TableBody>
                              {parentFiles.coordinates.map((file) => (
                                <TableRow key={file.id}>
                                  <TableCell>
                                    <Tooltip title={file.name}>
                                      <Typography variant="body2" noWrap>
                                        {getFileDisplayLabel(file)}
                                      </Typography>
                                    </Tooltip>
                                  </TableCell>
                                  <TableCell align="right" sx={{ whiteSpace: "nowrap" }}>
                                    <Tooltip title="Edit annotation">
                                      <IconButton
                                        size="small"
                                        onClick={() => handleEditAnnotation(file)}
                                      >
                                        <EditIcon fontSize="small" />
                                      </IconButton>
                                    </Tooltip>
                                    <Tooltip title="Download">
                                      <IconButton
                                        size="small"
                                        onClick={() => handleDownloadFile(file)}
                                      >
                                        <DownloadIcon fontSize="small" />
                                      </IconButton>
                                    </Tooltip>
                                  </TableCell>
                                </TableRow>
                              ))}
                            </TableBody>
                          </Table>
                        </TableContainer>
                      ) : (
                        <Typography color="text.secondary" variant="body2">
                          No coordinates imported yet
                        </Typography>
                      )}
                    </Paper>
                  </Grid>

                  {/* FreeR */}
                  <Grid item xs={12} md={6}>
                    <Paper variant="outlined" sx={{ p: 2, height: "100%" }}>
                      <Stack
                        direction="row"
                        justifyContent="space-between"
                        alignItems="center"
                        mb={2}
                      >
                        <Typography variant="h6">Collective FreeR Set</Typography>
                        {parentProject && (
                          <Button
                            size="small"
                            startIcon={<UploadIcon />}
                            onClick={() => setShowImportFreeR(true)}
                            disabled={!parentProject}
                          >
                            Import
                          </Button>
                        )}
                      </Stack>
                      {parentFiles?.freer && parentFiles.freer.length > 0 ? (
                        <TableContainer>
                          <Table size="small">
                            <TableBody>
                              {parentFiles.freer.map((file) => (
                                <TableRow key={file.id}>
                                  <TableCell>
                                    <Tooltip title={file.name}>
                                      <Typography variant="body2" noWrap>
                                        {getFileDisplayLabel(file)}
                                      </Typography>
                                    </Tooltip>
                                  </TableCell>
                                  <TableCell align="right" sx={{ whiteSpace: "nowrap" }}>
                                    <Tooltip title="Edit annotation">
                                      <IconButton
                                        size="small"
                                        onClick={() => handleEditAnnotation(file)}
                                      >
                                        <EditIcon fontSize="small" />
                                      </IconButton>
                                    </Tooltip>
                                    <Tooltip title="Download">
                                      <IconButton
                                        size="small"
                                        onClick={() => handleDownloadFile(file)}
                                      >
                                        <DownloadIcon fontSize="small" />
                                      </IconButton>
                                    </Tooltip>
                                  </TableCell>
                                </TableRow>
                              ))}
                            </TableBody>
                          </Table>
                        </TableContainer>
                      ) : (
                        <Typography color="text.secondary" variant="body2">
                          No FreeR set imported yet
                        </Typography>
                      )}
                    </Paper>
                  </Grid>
                </Grid>
              </Stack>
            </Collapse>
          </Paper>

          {/* Member Projects Section */}
          <Paper
            sx={{
              p: 2,
              flex: "1 1 0",
              minHeight: MEMBER_TABLE_MIN_HEIGHT,
              display: "flex",
              flexDirection: "column",
              // A phone held landscape: the header no longer sticks (see the
              // table), and the table takes the whole screen once scrolled to.
              [HEIGHT_CONSTRAINED]: { minHeight: "calc(100dvh - 32px)" },
            }}
          >
            <Stack
              direction="row"
              justifyContent="space-between"
              alignItems="center"
              mb={2}
            >
              <Stack direction="row" spacing={2} alignItems="center">
                <Typography variant="h6">
                  Child Projects ({memberProjects?.length || 0})
                </Typography>
                <FormControlLabel
                  control={
                    <Switch
                      checked={showSubJobs}
                      onChange={(e) => setShowSubJobs(e.target.checked)}
                      size="small"
                    />
                  }
                  label="Show subjobs"
                />
              </Stack>
              <Stack direction="row" spacing={1}>
                <Button
                  variant="contained"
                  startIcon={<AddIcon />}
                  onClick={() => setShowBatchImport(true)}
                  disabled={
                    !parentFiles?.coordinates?.length ||
                    !parentFiles?.freer?.length
                  }
                >
                  Batch Import
                </Button>
                {/* An export, not a run: PanDDA runs are configured, on
                    purpose, as a job in the parent project. The tooltip
                    says so, and so does the dialog. */}
                <Tooltip title={PANDDA_EXPORT_HINT}>
                  <span>
                    <Button
                      variant="outlined"
                      startIcon={<DownloadIcon />}
                      onClick={() => setShowPanddaExport(true)}
                      disabled={!memberProjects?.length}
                    >
                      Export for PanDDA
                    </Button>
                  </span>
                </Tooltip>
                <Tooltip title="Triage by eye: one site at a time, every dataset's event as a picture, with the verdict buttons on each tile">
                  <span>
                    <Button
                      variant="outlined"
                      startIcon={<GridViewIcon />}
                      disabled={!memberProjects?.length}
                      onClick={() => router.push(`/ccp4i2/campaigns/${campaignId}/sheet`)}
                    >
                      Contact sheet
                    </Button>
                  </span>
                </Tooltip>
                <Tooltip title="Picture every PanDDA event of this campaign the same way, for triage: a job in the parent project that uses the app's scene renderer. Then turn on Pictures above the site matrix, or open the contact sheet.">
                  <span>
                    <Button
                      variant="outlined"
                      startIcon={<CameraIcon />}
                      disabled={!parentProject || !memberProjects?.length}
                      onClick={async () => {
                        if (!parentProject) return;
                        const created: any = await apiPost(`projects/${parentProject.id}/create_task`, {
                          task_name: "scene_gallery",
                          title: `Gallery: ${campaign?.name ?? "campaign"}`,
                        });
                        const job = created?.data?.new_job;
                        if (!job?.id) return;
                        await apiPost(`jobs/${job.id}/set_parameter`, {
                          object_path: "scene_gallery.container.controlParameters.CAMPAIGN",
                          value: String(campaignId),
                        });
                        await apiPost(`jobs/${job.id}/run`, {});
                        router.push(`/ccp4i2/project/${parentProject.id}/job/${job.id}`);
                      }}
                    >
                      Render gallery
                    </Button>
                  </span>
                </Tooltip>
                <Button
                  variant="outlined"
                  startIcon={<PreviewIcon />}
                  onClick={() => {
                    // Open the campaign Summary View: a Moorhen scene showing
                    // the parent ribbon with every discovered fragment overlaid
                    // (built server-side; see lib/campaign_scene.py).
                    window.open(
                      `/ccp4i2/moorhen-page/campaign/${campaignId}?summary=1`,
                      "_blank"
                    );
                  }}
                  disabled={!memberProjects?.some(p =>
                    p.current_model_job !== undefined
                      ? p.current_model_job !== null
                      : p.jobs?.some(j =>
                          REFINEMENT_TASK_NAMES.includes(j.task_name) && j.status === 6
                        )
                  )}
                >
                  Summary View
                </Button>
              </Stack>
            </Stack>

            {!parentFiles?.coordinates?.length || !parentFiles?.freer?.length ? (
              <Alert severity="warning" sx={{ mb: 2 }}>
                Import coordinates and FreeR set before adding member projects.
              </Alert>
            ) : null}

            <TextField
              size="small"
              placeholder="Search projects and tags..."
              value={searchQuery}
              onChange={(e) => setSearchQuery(e.target.value)}
              sx={{ mb: 1 }}
              fullWidth
              InputProps={{
                startAdornment: (
                  <InputAdornment position="start">
                    <SearchIcon fontSize="small" color="action" />
                  </InputAdornment>
                ),
                endAdornment: searchQuery ? (
                  <InputAdornment position="end">
                    <IconButton size="small" onClick={() => setSearchQuery("")}>
                      <CloseIcon fontSize="small" />
                    </IconButton>
                  </InputAdornment>
                ) : undefined,
              }}
            />

            {membersLoading ? (
              <Skeleton variant="rectangular" width="100%" height={300} />
            ) : (
              <VirtualizedMemberProjectsTable
                projects={filteredMemberProjects || []}
                smilesMap={smilesMap}
                showSubJobs={showSubJobs}
                latestCoordsFileId={parentFiles?.coordinates?.[parentFiles.coordinates.length - 1]?.id}
                campaignId={campaignId}
                onRefresh={mutateMemberProjects}
                onDelete={setDeleteProject}
                onProjectClick={handleProjectClick}
                sites={sites}
              />
            )}
          </Paper>
        </Stack>
      </Container>

      {/* Select Parent Dialog */}
      <SelectParentDialog
        open={showSelectParent}
        onClose={() => setShowSelectParent(false)}
        campaignId={campaignId}
      />

      {/* Batch Import Dialog */}
      {parentProject && parentFiles?.coordinates?.[0] && (
        <BatchImportDialog
          open={showBatchImport}
          onClose={() => setShowBatchImport(false)}
          onSuccess={() => mutateMemberProjects()}
          campaignId={campaignId}
          parentProjectId={parentProject.id}
          latestCoordsFileId={parentFiles.coordinates[parentFiles.coordinates.length - 1].id}
        />
      )}

      {/* Coords Import Dialog */}
      {parentProject && (
        <CoordsImportDialog
          open={showImportCoords}
          onClose={() => {
            setShowImportCoords(false);
            mutateParentFiles();
          }}
          parentProjectId={parentProject.id}
          parentProjectName={parentProject.name}
        />
      )}

      {/* FreeR Import Dialog */}
      {parentProject && (
        <FreeRImportDialog
          open={showImportFreeR}
          onClose={() => {
            setShowImportFreeR(false);
            mutateParentFiles();
          }}
          parentProjectId={parentProject.id}
          parentProjectName={parentProject.name}
        />
      )}

      {/* Delete Project Dialog */}
      <Dialog open={!!deleteProject} onClose={closeDeleteDialog}>
        <DialogTitle>Delete Project</DialogTitle>
        <DialogContent>
          <Typography>
            Delete project &quot;{deleteProject?.name}&quot; and all associated jobs?
          </Typography>
          <Typography variant="body2" color="error" sx={{ mt: 1 }}>
            This action cannot be undone.
          </Typography>
          {deleteProject && (
            <DeleteProjectFilesOption
              key={deleteProject.id}
              onChange={setDeleteProjectFiles}
            />
          )}
        </DialogContent>
        <DialogActions>
          <Button onClick={closeDeleteDialog}>Cancel</Button>
          <Button onClick={handleDeleteProject} color="error" variant="contained">
            Delete
          </Button>
        </DialogActions>
      </Dialog>

      {/* PANDDA Export Dialog */}
      <PanddaExportDialog
        open={showPanddaExport}
        onClose={() => setShowPanddaExport(false)}
        campaignId={campaignId}
        campaignName={campaign.name}
        parentProject={parentProject ? { id: parentProject.id, name: parentProject.name } : undefined}
      />

      {/* Edit File Annotation Dialog */}
      <Dialog
        open={!!editingFile}
        onClose={() => setEditingFile(null)}
        maxWidth="sm"
        fullWidth
      >
        <DialogTitle>Edit File Annotation</DialogTitle>
        <DialogContent>
          <Typography variant="body2" color="text.secondary" sx={{ mb: 2 }}>
            File: {editingFile?.name}
          </Typography>
          <TextField
            autoFocus
            fullWidth
            label="Annotation"
            placeholder="Enter a descriptive label for this file"
            value={editAnnotation}
            onChange={(e) => setEditAnnotation(e.target.value)}
            helperText="This label will be displayed instead of the filename"
          />
        </DialogContent>
        <DialogActions>
          <Button onClick={() => setEditingFile(null)} disabled={savingAnnotation}>
            Cancel
          </Button>
          <Button
            onClick={handleSaveAnnotation}
            variant="contained"
            disabled={savingAnnotation}
            startIcon={savingAnnotation ? <CircularProgress size={16} /> : null}
          >
            {savingAnnotation ? "Saving..." : "Save"}
          </Button>
        </DialogActions>
      </Dialog>
    </Box>
  );
}

