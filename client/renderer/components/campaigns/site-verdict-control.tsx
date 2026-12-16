"use client";
/**
 * Record what was found at one site in one dataset.
 *
 * This replaces tagging the project with the site's name. A tag carried one
 * bit where three are needed: an untagged project was indistinguishable from
 * one somebody had examined and found nothing in, and the association broke
 * whenever a site was renamed.
 *
 * Clicking the verdict already recorded withdraws it, which is how "nobody has
 * looked" is reachable again without a fourth button. Withdrawing is not the
 * same as recording "nothing there".
 *
 * Shared by the campaign viewer's site drawer and the contact sheet's tiles,
 * so a verdict looks and behaves the same wherever it is given.
 */
import React, { useCallback, useState } from "react";
import { IconButton, Tooltip } from "@mui/material";
import {
  CheckCircle as HitIcon,
  HelpOutline as UnclearIcon,
  DoDisturbOn as NothingThereIcon,
} from "@mui/icons-material";
import type { SiteVerdict } from "../../types/campaigns";

export const VERDICT_OPTIONS: {
  verdict: SiteVerdict;
  label: string;
  colour: "success" | "warning" | "standard";
  Icon: typeof HitIcon;
}[] = [
  { verdict: "hit", label: "Ligand present", colour: "success", Icon: HitIcon },
  { verdict: "unclear", label: "Unclear", colour: "warning", Icon: UnclearIcon },
  { verdict: "empty", label: "Looked, nothing there", colour: "standard", Icon: NothingThereIcon },
];

export const SiteVerdictControl: React.FC<{
  verdict: SiteVerdict | undefined;
  onSet: (verdict: SiteVerdict) => Promise<void>;
  onClear?: () => Promise<void>;
  /** Shown but inert: the caller says why (a tile with no site). */
  disabled?: boolean;
}> = ({ verdict, onSet, onClear, disabled = false }) => {
  const [busy, setBusy] = useState(false);
  // Why the last click failed, as the server says it. Shown until the
  // pointer leaves, so a failure is never silent.
  const [refusal, setRefusal] = useState<string | null>(null);

  const handle = useCallback(
    async (choice: SiteVerdict) => {
      setBusy(true);
      setRefusal(null);
      try {
        if (choice === verdict && onClear) {
          await onClear();
        } else {
          await onSet(choice);
        }
      } catch (err) {
        setRefusal(err instanceof Error ? err.message : String(err));
      } finally {
        setBusy(false);
      }
    },
    [verdict, onSet, onClear]
  );

  return (
    <Tooltip
      open={Boolean(refusal)}
      title={refusal ?? ""}
      onClose={() => setRefusal(null)}
      disableHoverListener
    >
      <span onMouseLeave={() => setRefusal(null)}>
        {VERDICT_OPTIONS.map(({ verdict: choice, label, colour, Icon }) => {
          const active = verdict === choice;
          return (
            <Tooltip
              key={choice}
              title={active ? `${label} — click to withdraw` : label}
            >
              <span>
                <IconButton
                  edge="end"
                  size="small"
                  disabled={busy || disabled}
                  onClick={() => handle(choice)}
                  color={active && colour !== "standard" ? colour : "default"}
                  sx={{
                    opacity: active ? 1 : 0.35,
                    p: 0.25,
                  }}
                >
                  <Icon fontSize="small" />
                </IconButton>
              </span>
            </Tooltip>
          );
        })}
      </span>
    </Tooltip>
  );
};
