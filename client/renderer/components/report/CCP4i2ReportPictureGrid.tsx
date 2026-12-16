"use client";
/**
 * Many pictures from a job directory as a grid of thumbnails: the gallery
 * job's report. The grid reflows with the page, each image is fetched only
 * when its tile scrolls into view, and a click opens the full-size picture.
 *
 * Expected XML:
 *   <CCP4i2ReportPictureGrid thumbWidth="240" projectId="3">
 *     <picture label="x0001 event 1" relativePath="gallery_0000.png"/>
 *   </CCP4i2ReportPictureGrid>
 */
import { useEffect, useMemo, useRef, useState } from "react";
import $ from "jquery";
import { Box, Dialog, DialogContent, DialogTitle, IconButton, Typography } from "@mui/material";
import { Close as CloseIcon } from "@mui/icons-material";
import { CCP4i2ReportElementProps } from "./CCP4i2ReportElement";
import { apiBlob } from "../../api-fetch";

interface PictureEntry {
  label: string;
  relativePath: string;
}

/** The job-directory file URL the report's file links use. */
function pictureUrl(projectId: string, jobNumber: string, relativePath: string): string {
  const jobDir = jobNumber.split(".").map((n) => `job_${n}`).join("/");
  const fullPath = `CCP4_JOBS/${jobDir}/${relativePath}`;
  return `/api/proxy/ccp4i2/projects/${projectId}/project_file?path=${encodeURIComponent(fullPath)}`;
}

/** An authenticated image that loads once it is near the viewport. */
function LazyPicture({ url, alt, onOpen }: { url: string; alt: string; onOpen: (blobUrl: string) => void }) {
  const ref = useRef<HTMLDivElement | null>(null);
  const [wanted, setWanted] = useState(false);
  const [blobUrl, setBlobUrl] = useState<string | null>(null);

  useEffect(() => {
    const node = ref.current;
    if (!node || wanted) return;
    if (typeof IntersectionObserver === "undefined") {
      setWanted(true);
      return;
    }
    const observer = new IntersectionObserver(
      (entries) => {
        if (entries.some((e) => e.isIntersecting)) setWanted(true);
      },
      { rootMargin: "400px" },
    );
    observer.observe(node);
    return () => observer.disconnect();
  }, [wanted]);

  useEffect(() => {
    if (!wanted) return;
    let revoked = false;
    let created: string | null = null;
    apiBlob(url)
      .then((blob) => {
        if (revoked) return;
        created = URL.createObjectURL(blob);
        setBlobUrl(created);
      })
      .catch(() => {});
    return () => {
      revoked = true;
      if (created) URL.revokeObjectURL(created);
    };
  }, [wanted, url]);

  return (
    <Box
      ref={ref}
      onClick={() => blobUrl && onOpen(blobUrl)}
      sx={(theme) => ({
        aspectRatio: "4 / 3",
        bgcolor: theme.palette.action.hover,
        borderRadius: 1,
        overflow: "hidden",
        cursor: blobUrl ? "pointer" : "default",
        display: "flex",
        alignItems: "center",
        justifyContent: "center",
      })}
      title={blobUrl ? "Click for the full-size picture" : undefined}
    >
      {blobUrl ? (
        <img src={blobUrl} alt={alt} style={{ width: "100%", height: "100%", objectFit: "cover" }} />
      ) : (
        <Typography variant="caption" color="text.secondary">…</Typography>
      )}
    </Box>
  );
}

export const CCP4i2ReportPictureGrid: React.FC<CCP4i2ReportElementProps> = (props) => {
  const { pictures, thumbWidth, projectId } = useMemo(() => {
    const el = $(props.item);
    const entries: PictureEntry[] = [];
    el.children("picture").each((_i, node) => {
      const p = $(node);
      entries.push({ label: p.attr("label") || "", relativePath: p.attr("relativePath") || "" });
    });
    return {
      pictures: entries,
      thumbWidth: parseInt(el.attr("thumbWidth") || "240", 10) || 240,
      projectId: el.attr("projectId") || "",
    };
  }, [props.item]);
  const [open, setOpen] = useState<{ label: string; blobUrl: string } | null>(null);

  if (!projectId || pictures.length === 0) return null;
  return (
    <>
      <Box
        data-testid="picture-grid"
        sx={{
          display: "grid",
          gridTemplateColumns: `repeat(auto-fill, minmax(${thumbWidth}px, 1fr))`,
          gap: 1.5,
          my: 1,
        }}
      >
        {pictures.map((picture, i) => (
          <Box key={`${i}-${picture.relativePath}`}>
            <LazyPicture
              url={pictureUrl(projectId, props.job.number, picture.relativePath)}
              alt={picture.label}
              onOpen={(blobUrl) => setOpen({ label: picture.label, blobUrl })}
            />
            <Typography variant="caption" noWrap title={picture.label} sx={{ display: "block", mt: 0.25 }}>
              {picture.label}
            </Typography>
          </Box>
        ))}
      </Box>
      <Dialog open={Boolean(open)} onClose={() => setOpen(null)} maxWidth="lg">
        {open && (
          <>
            <DialogTitle sx={{ pr: 6 }}>
              {open.label}
              <IconButton onClick={() => setOpen(null)} sx={{ position: "absolute", right: 8, top: 8 }} aria-label="Close">
                <CloseIcon />
              </IconButton>
            </DialogTitle>
            <DialogContent>
              <img src={open.blobUrl} alt={open.label} style={{ maxWidth: "100%", display: "block" }} />
            </DialogContent>
          </>
        )}
      </Dialog>
    </>
  );
};
