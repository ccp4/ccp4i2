"use client";
/**
 * The contact sheet of a fragment campaign: one site at a time, every
 * dataset's event there as a tile large enough to judge, the verdict
 * buttons on each, the undecided first. The triage surface; the matrix on
 * the campaign page is the map.
 */
import { use, useCallback, useEffect, useMemo, useRef, useState } from "react";
import { useRouter } from "next/navigation";
import {
  Alert,
  Box,
  Button,
  Chip,
  Stack,
  Tab,
  Tabs,
  ToggleButton,
  ToggleButtonGroup,
  Tooltip,
  Typography,
} from "@mui/material";
import { ArrowBack as BackIcon, PhotoCamera as CameraIcon } from "@mui/icons-material";
import { useTopBar } from "@/providers/top-bar-context";
import { useCampaignsApi } from "@/lib/campaigns-api";
import { apiPost } from "@/api-fetch";
import {
  ALL_TAB,
  SHEET_FILTERS,
  SheetFilter,
  UNASSIGNED_TAB,
  VERDICT_KEYS,
  filterTiles,
  initialTab,
  isSyntheticTab,
  moveFocus,
  orderTiles,
  siteWorkload,
  tilesForTab,
  tilesForUnassigned,
  openTileUrl,
} from "@/lib/contact-sheet";
import { sortSites } from "@/lib/site-matrix";
import { SheetTile, TILE_WIDTH } from "@/components/campaigns/sheet-tile";
import type { SiteVerdict } from "@/types/campaigns";

const GAP = 16;

export default function ContactSheetPage({ params }: { params: Promise<{ id: string }> }) {
  const { id } = use(params);
  const campaignId = parseInt(id);
  const router = useRouter();
  const campaignsApi = useCampaignsApi();
  const { data: campaign } = campaignsApi.useCampaign(campaignId, 10000);
  const { data: parentProject } = campaignsApi.useParentProject(campaignId, 0);
  const { data: memberProjects, mutate: mutateMembers } = campaignsApi.useMemberProjects(campaignId, 5000);
  const { data: sites } = campaignsApi.useSites(campaignId, 10000);
  useTopBar({ title: campaign ? `${campaign.name}: contact sheet` : "Contact sheet" });

  const orderedSites = useMemo(() => sortSites(sites ?? []), [sites]);
  const workload = useMemo(() => siteWorkload(memberProjects, orderedSites, campaignId), [memberProjects, orderedSites, campaignId]);
  const unassignedCount = useMemo(() => tilesForUnassigned(memberProjects, campaignId).length, [memberProjects, campaignId]);
  const [siteId, setSiteId] = useState<number | null>(null);
  useEffect(() => {
    // Start where the work is: the first site with something of mine to
    // decide; a campaign with no sites yet opens on Unassigned, which is
    // every event it has.
    if (siteId == null && (sites !== undefined) && (memberProjects !== undefined)) {
      setSiteId(initialTab(orderedSites, workload, unassignedCount));
    }
  }, [orderedSites, workload, siteId, sites, memberProjects, unassignedCount]);
  const site = orderedSites.find((s) => s.id === siteId);
  const synthetic = isSyntheticTab(siteId);
  const tabName = siteId === UNASSIGNED_TAB ? "Unassigned" : siteId === ALL_TAB ? "All" : site?.name ?? "";

  const [filter, setFilter] = useState<SheetFilter>("undecided");
  const allTiles = useMemo(() => tilesForTab(memberProjects, orderedSites, siteId, campaignId), [memberProjects, orderedSites, siteId, campaignId]);
  // On the synthetic tabs "mine to decide" is not a filter that applies to
  // tiles with no site, so they show everything.
  const tiles = useMemo(
    () => (synthetic ? orderTiles(allTiles) : filterTiles(orderTiles(allTiles), filter)),
    [allTiles, filter, synthetic],
  );
  const allAtSite = allTiles.length;

  // Keyboard: arrows move, h/u/e vote, Enter opens Moorhen.
  const [focus, setFocus] = useState(0);
  const tileRefs = useRef<(HTMLDivElement | null)[]>([]);
  const gridRef = useRef<HTMLDivElement | null>(null);
  const columns = () => Math.max(1, Math.floor(((gridRef.current?.clientWidth ?? TILE_WIDTH) + GAP) / (TILE_WIDTH + GAP)));
  useEffect(() => {
    if (focus >= tiles.length) setFocus(Math.max(0, tiles.length - 1));
  }, [tiles.length, focus]);

  const setVerdict = useCallback(
    async (index: number, verdict: SiteVerdict) => {
      const tile = tiles[index];
      if (!tile || !site) return;
      await campaignsApi.setSiteEvaluation(campaignId, site.id, tile.project.id, verdict);
      await mutateMembers();
    },
    [tiles, site, campaignId, campaignsApi, mutateMembers],
  );
  const clearVerdict = useCallback(
    async (index: number) => {
      const tile = tiles[index];
      if (!tile || !site) return;
      await campaignsApi.clearSiteEvaluation(campaignId, site.id, tile.project.id);
      await mutateMembers();
    },
    [tiles, site, campaignId, campaignsApi, mutateMembers],
  );

  const onKeyDown = (e: React.KeyboardEvent) => {
    const next = moveFocus(focus, e.key, tiles.length, columns());
    if (next != null) {
      e.preventDefault();
      setFocus(next);
      tileRefs.current[next]?.focus();
      return;
    }
    const verdict = VERDICT_KEYS[e.key.toLowerCase()];
    if (verdict && tiles[focus] && !synthetic) {
      e.preventDefault();
      void setVerdict(focus, verdict);
    } else if (e.key === "Enter" && tiles[focus]?.url) {
      e.preventDefault();
      openTileUrl(tiles[focus].url as string);
    }
  };

  // Render the missing pictures from here: this is where their absence is noticed.
  const [rendering, setRendering] = useState<string | null>(null);
  const renderMissing = async () => {
    if (!parentProject) return;
    setRendering("Creating the gallery job…");
    try {
      const created: any = await apiPost(`projects/${parentProject.id}/create_task`, {
        task_name: "scene_gallery",
        title: `Gallery: ${campaign?.name ?? "campaign"}`,
      });
      const job = created?.data?.new_job ?? created?.new_job;
      if (!job?.id) throw new Error(created?.error || "the gallery job could not be created");
      await apiPost(`jobs/${job.id}/set_parameter`, {
        object_path: "scene_gallery.container.controlParameters.CAMPAIGN",
        value: String(campaignId),
      });
      await apiPost(`jobs/${job.id}/run`, {});
      setRendering(`Rendering as job ${job.number} in ${parentProject.name}; the tiles fill in as it goes.`);
    } catch (e) {
      setRendering(`Could not start the gallery: ${e instanceof Error ? e.message : String(e)}`);
    }
  };

  const missing = tiles.filter((t) => !t.pictureFileId).length;

  return (
    <Box sx={{ p: 2, display: "flex", flexDirection: "column", gap: 2, flex: 1, minHeight: 0 }}>
      <Stack direction="row" alignItems="center" spacing={1} flexWrap="wrap" useFlexGap>
        <Button startIcon={<BackIcon />} onClick={() => router.push(`/ccp4i2/campaigns/${campaignId}`)} sx={{ textTransform: "none" }}>
          Campaign
        </Button>
        <Typography variant="h6" sx={{ flex: 1 }}>
          {campaign?.name ?? "Campaign"}: contact sheet
        </Typography>
        <ToggleButtonGroup
          size="small"
          exclusive
          value={synthetic ? "all" : filter}
          disabled={synthetic}
          onChange={(_e, v) => v && setFilter(v)}
          aria-label="Which tiles to show"
        >
          {SHEET_FILTERS.map((f) => (
            <ToggleButton key={f.key} value={f.key} sx={{ textTransform: "none" }}>
              {f.label}
            </ToggleButton>
          ))}
        </ToggleButtonGroup>
        <Tooltip title={missing ? `${missing} of these tiles have no picture yet; render them with the campaign gallery` : "Every tile here has a picture"}>
          <span>
            <Button
              variant="outlined"
              size="small"
              startIcon={<CameraIcon />}
              disabled={!parentProject || !missing || Boolean(rendering)}
              onClick={renderMissing}
              sx={{ textTransform: "none" }}
            >
              Render missing pictures
            </Button>
          </span>
        </Tooltip>
      </Stack>
      {rendering && <Alert severity="info" onClose={() => setRendering(null)}>{rendering}</Alert>}

      {orderedSites.length === 0 && (
        <Alert severity="info">This campaign has no annotated sites yet, so every event is unassigned. Verdicts are given per site: adopt sites from the PanDDA run to record them.</Alert>
      )}
      {
        <Tabs
          value={siteId ?? false}
          onChange={(_e, v) => { setSiteId(v); setFocus(0); }}
          variant="scrollable"
          scrollButtons="auto"
          aria-label="Site"
        >
          <Tab
            value={UNASSIGNED_TAB}
            sx={{ textTransform: "none" }}
            label={
              <Stack direction="row" spacing={0.75} alignItems="center">
                <span>Unassigned</span>
                {unassignedCount > 0 && <Chip size="small" variant="outlined" label={unassignedCount} title="events in no annotated site" />}
              </Stack>
            }
          />
          <Tab value={ALL_TAB} sx={{ textTransform: "none" }} label="All" />
          {orderedSites.map((s) => {
            const w = workload.get(s.id);
            return (
              <Tab
                key={s.id}
                value={s.id}
                sx={{ textTransform: "none" }}
                label={
                  <Stack direction="row" spacing={0.75} alignItems="center">
                    <span>{s.name}</span>
                    {w && w.undecided > 0 && <Chip size="small" color="primary" label={w.undecided} title="still to decide" />}
                    {w && w.disputed > 0 && <Chip size="small" color="warning" label={w.disputed} title="reviewers disagree" />}
                    {w && w.tiles === 0 && <Chip size="small" variant="outlined" label="no events" />}
                  </Stack>
                }
              />
            );
          })}
        </Tabs>
      }

      <Typography variant="caption" color="text.secondary">
        {site ? `${tiles.length} of ${allAtSite} datasets with an event at ${site.name}` : ""}
        {siteId === UNASSIGNED_TAB ? `${tiles.length} events in no annotated site; a verdict needs a site, so these tiles have none to give` : ""}
        {siteId === ALL_TAB ? `${tiles.length} events across every dataset` : ""}
        {tiles.length ? " · arrows move, Enter opens Moorhen, double-click too" : ""}
        {tiles.length && !synthetic ? "; h / u / e record hit, unclear, empty" : ""}
      </Typography>

      <Box
        ref={gridRef}
        onKeyDown={onKeyDown}
        sx={{ display: "flex", flexWrap: "wrap", gap: `${GAP}px`, alignContent: "flex-start", overflow: "auto", flex: 1, minHeight: 0, pb: 2 }}
      >
        {tiles.map((tile, index) => (
          <SheetTile
            key={tile.project.id}
            ref={(el) => { tileRefs.current[index] = el; }}
            tile={tile}
            focused={index === focus}
            onFocus={() => setFocus(index)}
            onSetVerdict={(v) => setVerdict(index, v)}
            onClearVerdict={() => clearVerdict(index)}
            verdictDisabledReason={synthetic ? `${tabName}: a verdict is given at a site; open the event in Moorhen and adopt its site first` : undefined}
          />
        ))}
        {siteId != null && tiles.length === 0 && (
          <Typography variant="body2" color="text.secondary">
            {siteId === UNASSIGNED_TAB ? "Every event falls in an annotated site."
              : siteId === ALL_TAB ? "No dataset has a PanDDA event yet."
              : allAtSite === 0 ? "No dataset has a PanDDA event at this site." : "Nothing left in this filter."}
          </Typography>
        )}
      </Box>
    </Box>
  );
}
