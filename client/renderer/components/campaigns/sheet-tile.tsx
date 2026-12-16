"use client";
/**
 * One tile of the contact sheet: a dataset's event at the chosen site, its
 * picture large enough to judge, the verdict buttons, and the other
 * reviewers' badges. Click or Enter opens the event in Moorhen; h, u and e
 * record a verdict without leaving the sheet.
 */
import { forwardRef } from "react";
import { Box, Chip, Stack, Tooltip, Typography } from "@mui/material";
import { useRouter } from "next/navigation";
import type { SiteVerdict } from "../../types/campaigns";
import type { SheetTile as SheetTileData } from "../../lib/contact-sheet";
import { reviewerName, verdictColourKey, verdictGlyph, verdictWords } from "../../lib/site-matrix";
import { usePictureUrl } from "./site-picture-cell";
import { SiteVerdictControl } from "./site-verdict-control";

export const TILE_WIDTH = 320;
const PICTURE_HEIGHT = 240;

interface SheetTileProps {
  tile: SheetTileData;
  focused: boolean;
  onFocus: () => void;
  onSetVerdict: (verdict: SiteVerdict) => Promise<void>;
  onClearVerdict: () => Promise<void>;
  /** When set, the verdict buttons are shown disabled with this as their
   *  tooltip: the Unassigned and All tabs' site-less tiles. */
  verdictDisabledReason?: string;
}

export const SheetTile = forwardRef<HTMLDivElement, SheetTileProps>(function SheetTile(
  { tile, focused, onFocus, onSetVerdict, onClearVerdict, verdictDisabledReason },
  ref,
) {
  const router = useRouter();
  const url = usePictureUrl(tile.pictureFileId);
  const others = (tile.cell.verdicts ?? []).filter((v) => v.verdict !== tile.mine || tile.disputed);
  const colourKey = verdictColourKey(tile.verdict);
  const open = () => tile.url && router.push(tile.url);
  return (
    <Box
      ref={ref}
      tabIndex={0}
      role="group"
      data-testid="sheet-tile"
      aria-label={`${tile.project.name}: ${verdictWords(tile.verdict)}`}
      onFocus={onFocus}
      onDoubleClick={open}
      sx={(theme) => ({
        width: TILE_WIDTH,
        borderRadius: 1,
        overflow: "hidden",
        bgcolor: theme.palette.background.paper,
        border: `2px solid ${
          colourKey === "grey" ? theme.palette.divider : theme.palette[colourKey].main
        }`,
        outline: focused ? `3px solid ${theme.palette.primary.main}` : "none",
        outlineOffset: 2,
        "&:focus-visible": { outline: `3px solid ${theme.palette.primary.main}` },
      })}
    >
      <Tooltip title={tile.url ? "Open this event in Moorhen (Enter)" : "No model job to open"}>
        <Box
          onClick={open}
          sx={(theme) => ({
            height: PICTURE_HEIGHT,
            bgcolor: theme.palette.action.hover,
            display: "flex",
            alignItems: "center",
            justifyContent: "center",
            cursor: tile.url ? "pointer" : "default",
          })}
        >
          {url ? (
            <img src={url} alt="" style={{ width: "100%", height: "100%", objectFit: "cover" }} />
          ) : (
            <Typography variant="caption" color="text.secondary">
              {tile.pictureFileId ? "…" : "no picture yet"}
            </Typography>
          )}
        </Box>
      </Tooltip>
      <Stack direction="row" alignItems="center" spacing={1} sx={{ px: 1, py: 0.5 }}>
        <Box sx={{ flex: 1, minWidth: 0 }}>
          <Typography variant="body2" noWrap title={tile.project.name}>
            {tile.project.name}
          </Typography>
          <Typography variant="caption" color="text.secondary">
            event {tile.cell.event?.event_idx}
            {tile.hitProbability != null ? ` · p ${tile.hitProbability.toFixed(2)}` : ""}
            {tile.disputed ? " · disputed" : ""}
          </Typography>
        </Box>
        {verdictDisabledReason ? (
          <Tooltip title={verdictDisabledReason}>
            <span style={{ opacity: 0.35, pointerEvents: "auto" }}>
              <SiteVerdictControl verdict={undefined} onSet={async () => undefined} disabled />
            </span>
          </Tooltip>
        ) : (
          <SiteVerdictControl verdict={tile.mine ?? undefined} onSet={onSetVerdict} onClear={onClearVerdict} />
        )}
      </Stack>
      {others.length > 0 && (
        <Stack direction="row" spacing={0.5} useFlexGap flexWrap="wrap" sx={{ px: 1, pb: 0.75 }}>
          {others.map((v, i) => (
            <Chip
              key={`${v.evaluator}-${i}`}
              size="small"
              variant="outlined"
              label={`${verdictGlyph(v.verdict)} ${reviewerName(v.evaluator)}`}
              title={`${reviewerName(v.evaluator)}: ${verdictWords(v.verdict)}`}
            />
          ))}
        </Stack>
      )}
    </Box>
  );
});
