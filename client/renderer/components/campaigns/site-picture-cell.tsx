"use client";
/**
 * A site cell as a picture: the event's gallery tile (scene_gallery) with the
 * verdict swatch in its corner, where the matrix would show a box. The
 * picture is fetched through the authenticated client and kept as an object
 * URL for the page's life, so scrolling a long table does not refetch it.
 */
import { useEffect, useState } from "react";
import { Box, Theme, Tooltip, Typography } from "@mui/material";
import { apiBlob } from "../../api-fetch";
import { CampaignSite, MemberProjectWithSummary } from "../../types/campaigns";
import {
  VerdictColourKey,
  cellFor,
  siteCellKind,
  siteCellTooltip,
  siteCellUrl,
  verdictColourKey,
  verdictGlyph,
} from "../../lib/site-matrix";
import { useRouter } from "next/navigation";

export const PICTURE_COLUMN_WIDTH = 136;
const PICTURE_WIDTH = 128;
const PICTURE_HEIGHT = 96;
/** The hover preview: the rendered picture near its own size. */
const PREVIEW_WIDTH = 480;

const urlCache = new Map<number, Promise<string>>();

/** The object URL of a picture file, fetched once per page. */
export function usePictureUrl(fileId: number | null | undefined): string | null {
  const [url, setUrl] = useState<string | null>(null);
  useEffect(() => {
    if (fileId == null) {
      setUrl(null);
      return;
    }
    let live = true;
    let promise = urlCache.get(fileId);
    if (!promise) {
      promise = apiBlob(`files/${fileId}/download`).then((blob: Blob) => URL.createObjectURL(blob));
      urlCache.set(fileId, promise);
      promise.catch(() => urlCache.delete(fileId));
    }
    promise.then((u) => live && setUrl(u)).catch(() => live && setUrl(null));
    return () => {
      live = false;
    };
  }, [fileId]);
  return url;
}

interface SitePictureCellProps {
  project: MemberProjectWithSummary;
  site: CampaignSite;
  campaignId?: number;
}

/** The verdict's colour from the theme; grey for "nobody has looked". */
function verdictColour(theme: Theme, key: VerdictColourKey): string {
  return key === "grey" ? theme.palette.grey[500] : theme.palette[key].main;
}
function verdictContrast(theme: Theme, key: VerdictColourKey): string {
  return key === "grey" ? theme.palette.text.primary : theme.palette[key].contrastText;
}

export function SitePictureCell({ project, site, campaignId }: SitePictureCellProps) {
  const router = useRouter();
  const cell = cellFor(project, site);
  const kind = siteCellKind(cell, project.frame_mismatch);
  const fileId = cell?.event?.picture_file_id ?? null;
  const url = usePictureUrl(fileId);
  const href = siteCellUrl(campaignId, project.current_model_job, site, cell);
  const lines = siteCellTooltip(site.name, cell, project.frame_mismatch, Boolean(project.current_model_job));
  const verdict = cell?.verdict ?? null;
  const colourKey = verdictColourKey(verdict);
  const title = (
    <Box>
      {lines.map((line, i) => (
        <Typography key={i} variant={i === 0 ? "body2" : "caption"} fontWeight={i === 0 ? "bold" : undefined} display="block">
          {line}
        </Typography>
      ))}
      {kind === "filled" && !fileId && (
        <Typography variant="caption" display="block" color="text.secondary">
          No picture yet: run the campaign gallery.
        </Typography>
      )}
      {url && (
        // The picture at a size the eye can judge, on hover; the click still
        // opens Moorhen. Triage by eye should not need a click per tile.
        <Box component="img" src={url} alt="" sx={{ display: "block", mt: 1, width: PREVIEW_WIDTH, borderRadius: 1 }} />
      )}
    </Box>
  );
  return (
    <Tooltip
      title={title}
      placement="left"
      enterDelay={300}
      slotProps={{ tooltip: { sx: { maxWidth: PREVIEW_WIDTH + 24 } } }}
    >
      <Box
        role={href ? "link" : undefined}
        aria-label={lines.join(". ")}
        onClick={() => href && router.push(href)}
        sx={(theme) => ({
          position: "relative",
          width: PICTURE_WIDTH,
          height: PICTURE_HEIGHT,
          mx: "auto",
          borderRadius: 1,
          overflow: "hidden",
          cursor: href ? "pointer" : "default",
          bgcolor: theme.palette.action.hover,
          border: `2px solid ${colourKey === "grey" ? theme.palette.divider : verdictColour(theme, colourKey)}`,
          display: "flex",
          alignItems: "center",
          justifyContent: "center",
        })}
      >
        {url ? (
          <img src={url} alt="" style={{ width: "100%", height: "100%", objectFit: "cover" }} />
        ) : (
          <Typography variant="caption" color="text.secondary" sx={{ textAlign: "center", px: 0.5 }}>
            {kind === "filled"
              ? fileId
                ? "…"
                : "no picture yet"
              : kind === "mismatch"
                ? "other frame"
                : "no event"}
          </Typography>
        )}
        {verdict && (
          <Box
            aria-hidden
            sx={(theme) => ({
              position: "absolute",
              right: 4,
              bottom: 4,
              px: 0.5,
              borderRadius: "3px",
              fontSize: 11,
              lineHeight: "16px",
              bgcolor: verdictColour(theme, colourKey),
              color: verdictContrast(theme, colourKey),
            })}
          >
            {verdictGlyph(verdict)}
          </Box>
        )}
      </Box>
    </Tooltip>
  );
}
