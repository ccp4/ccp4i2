/**
 * Moorhen Scenes side-panel.
 *
 * One home for all yaml-scene operations:
 *   - Live YAML editor (Monaco) with syntax highlighting
 *   - Capture current view → editor (lifter)
 *   - Open a .scene.yaml from disk → editor
 *   - Save current editor contents → browser download
 *   - Apply now (parse + resolve + render)
 *   - Live apply (debounced, silent on parse errors)
 *   - Validation/log panel below the editor (parse errors, resolver log)
 *
 * The Apply / Download / Open actions previously lived inline next to
 * Copy View Link; they've been consolidated here so there's one place
 * for everything yaml-scene-related.
 */

import React, {
  useCallback,
  useEffect,
  useMemo,
  useRef,
  useState,
} from "react";
import {
  Box,
  Button,
  ButtonGroup,
  Checkbox,
  Dialog,
  DialogActions,
  DialogContent,
  DialogContentText,
  DialogTitle,
  FormControlLabel,
  Menu,
  MenuItem,
  Stack,
  TextField,
  Tooltip,
  Typography,
} from "@mui/material";
import {
  Camera as CaptureIcon,
  FileOpen as OpenIcon,
  Save as SaveIcon,
  PlayArrow as ApplyIcon,
  ArrowDropDown as DropDownIcon,
  AutoAwesome as PromptIcon,
  AutoFixHigh as GenerateIcon,
  CloudUpload as SaveToProjectIcon,
} from "@mui/icons-material";
import { Editor } from "@monaco-editor/react";
import JSZip from "jszip";
import Link from "next/link";

import { parseScene, SceneParseError, normaliseGeneratedScene } from "../../lib/scene";
import { SceneGenerateError } from "./use-scene-nl-capability";
import { sceneMarkers } from "../../lib/scene/yaml-markers";
import { serialiseSceneWithComments } from "../../lib/moorhen-scene";
import type { MoorhenScene } from "../../types/moorhen-scene";
import {
  describeSceneProgress,
  type SceneProgress,
  type SceneResolveResult,
  type SceneResolveLogEntry,
} from "../../lib/moorhen-scene-resolver";
import type { SceneLiftHints } from "../../lib/moorhen-scene-lifter";

const DEFAULT_PLACEHOLDER = `# Type or paste a scene YAML here, or click "Capture" to
# initialise from the current Moorhen view.
#
# scene: my-scheme
# version: 1
# files:
#   - name: thing
#     fileId: 123
#     projectId: <project-uuid>
# domains:
#   - { name: domain-A, chain: A, range: 1-100, color: "#4b8bbe" }
# elements:
#   - file: thing
#     representations:
#       - { style: CRs, selection: "//A", colour: by-domain }
# resolver:
#   onMissingResidues: clamp-and-log
`;

const LIVE_APPLY_DEBOUNCE_MS = 750;

/**
 * Bundle asset map — keys are paths inside the .scene.zip (e.g.
 * "assets/complex.pdb"); values are the raw bytes. The Scenes panel
 * builds this when a .zip is opened and hands it to the apply callback
 * so the resolver's bundle: fetcher can look entries up. Lifter
 * populates a fresh map when capturing a scene that has bundle: refs.
 */
export type SceneBundleAssets = Map<string, ArrayBuffer>;

interface MoorhenScenesPanelProps {
  /** Apply YAML text to the current view. The second argument is the
   *  bundle-asset map (empty when not opened from a .scene.zip). */
  onApplyScene: (
    yamlText: string,
    assets: SceneBundleAssets,
    onProgress?: (progress: SceneProgress) => void,
  ) => Promise<SceneResolveResult>;
  /** Capture the current view as a scene + lift hints + bundle assets.
   *  The lifter may inline non-portable molecule coords/dicts into the
   *  assets map; the panel will save as .scene.zip when assets are
   *  present, plain .scene.yaml otherwise. Optional — when omitted the
   *  Capture button is hidden (e.g. the campaign viewer, which applies
   *  scenes but doesn't lift them). */
  onCaptureScene?: () => Promise<{
    scene: MoorhenScene;
    hints: SceneLiftHints;
    assets: SceneBundleAssets;
  }>;
  /** Promote the editor YAML to a fully self-contained scene: every
   *  URL-resolvable ref is fetched, library-dict comp_ids are re-
   *  collected, and everything lands in the returned asset map under
   *  bundle: paths. Used by Save (self-contained). Optional — when
   *  omitted the "Save self-contained" menu item is hidden. */
  onPromoteSceneToPortable?: (
    yamlText: string,
    currentAssets: SceneBundleAssets,
  ) => Promise<{
    yamlText: string;
    assets: SceneBundleAssets;
    warnings: string[];
  }>;
  /** Assemble the LLM authoring prompt (embedded grammar + project manifest +
   *  loaded-structure contents) wrapped around the user's natural-language
   *  request. Optional — when omitted the "Generate prompt" button is hidden
   *  (e.g. the campaign viewer). */
  onBuildAuthoringPrompt?: (request: string) => Promise<string>;
  /** Generate a scene from a natural-language request via an integrated LLM
   *  endpoint, returning the raw scene text. Optional — passed only when the
   *  deployment reports the capability. When present, the authoring modal
   *  offers an in-app "Generate" (result lands in the editor for review, not
   *  auto-applied); copy-paste stays as a secondary action. */
  onGenerateScene?: (request: string) => Promise<string>;
  /** Save the editor's YAML into the project, as a scene_capture job whose
   *  output is the scene: it then sits in the job list under the scene's
   *  name, with its provenance, like any other file. Optional — hidden when
   *  there is no project to save into (the campaign viewer). Resolves with
   *  the job to link to. */
  onSaveSceneToProject?: (
    yamlText: string,
    sceneName: string,
  ) => Promise<{ jobId: number; jobNumber: string; url: string }>;
  /** True once Moorhen / Coot is ready. Disables apply until then. */
  enabled: boolean;
  /** Optional initial YAML to seed the editor with (e.g. the campaign
   *  summary scene). Applied only while the editor is still untouched, so
   *  it never clobbers what the user has typed. */
  initialYaml?: string;
  /** When true, `initialYaml` is not just shown in the editor but also
   *  applied automatically (once, as soon as Coot is ready) through this
   *  panel's own parse/apply path — so the summary view and hand-edited
   *  scenes share exactly one rendering/orienting pathway. */
  autoApplyInitial?: boolean;
}

type Severity = "info" | "success" | "warning" | "error";

interface PanelMessage {
  severity: Severity;
  text: string;
  log?: SceneResolveLogEntry[];
}

export const MoorhenScenesPanel: React.FC<MoorhenScenesPanelProps> = ({
  onApplyScene,
  onCaptureScene,
  onPromoteSceneToPortable,
  onBuildAuthoringPrompt,
  onGenerateScene,
  onSaveSceneToProject,
  enabled,
  initialYaml,
  autoApplyInitial,
}) => {
  const [yamlText, setYamlText] = useState<string>("");
  // Monaco refs + live conformance markers (red squiggles) from the Zod
  // contract — see lib/scene/yaml-markers. No monaco-yaml/worker setup needed.
  // Loosely typed: monaco-editor is CDN-loaded, not a typed dependency here.
  // eslint-disable-next-line @typescript-eslint/no-explicit-any
  const monacoRef = useRef<any>(null);
  // eslint-disable-next-line @typescript-eslint/no-explicit-any
  const editorRef = useRef<any>(null);
  const refreshMarkers = useCallback(() => {
    const monaco = monacoRef.current;
    const editor = editorRef.current;
    if (!monaco || !editor) return;
    const model = editor.getModel();
    if (!model) return;
    monaco.editor.setModelMarkers(
      model,
      "moorhen-scene",
      sceneMarkers(yamlText, monaco.MarkerSeverity.Error),
    );
  }, [yamlText]);
  useEffect(() => {
    refreshMarkers();
  }, [refreshMarkers]);

  // Seed the editor with a supplied scene (e.g. the campaign summary) the
  // first time it arrives, but only while the editor is still empty so we
  // never overwrite the user's own edits.
  useEffect(() => {
    if (initialYaml && !yamlText.trim()) {
      setYamlText(initialYaml);
    }
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [initialYaml]);
  // Live apply is opt-in. Loading / capturing a scene populates the editor
  // but does not touch the viewer until the user clicks Apply (or enables
  // Live apply). This lets the user inspect/edit a YAML before committing.
  const [liveApply, setLiveApply] = useState<boolean>(false);
  const [message, setMessage] = useState<PanelMessage | null>(null);
  const [savedJob, setSavedJob] = useState<{ jobNumber: string; url: string } | null>(null);
  const [savingToProject, setSavingToProject] = useState(false);
  const fileInputRef = useRef<HTMLInputElement | null>(null);
  // Bundle assets keyed by their path inside the .scene.zip. Populated
  // by Open when the user picks a .zip; consumed by Apply to satisfy
  // bundle: refs without any network or filesystem access.
  const assetsRef = useRef<SceneBundleAssets>(new Map());

  // --- actions ------------------------------------------------------------

  const handleCapture = useCallback(async () => {
    if (!onCaptureScene) return;
    try {
      const { scene, hints, assets } = await onCaptureScene();
      const yaml = serialiseSceneWithComments(scene, hints.fileComments);
      setYamlText(yaml);
      // Take ownership of any bundle assets the lifter produced — Save
      // will bundle them up if the YAML actually references them.
      assetsRef.current = assets;
      const n = assets.size;
      setMessage({
        severity: "info",
        text:
          n > 0
            ? `Captured current view (${n} asset${n === 1 ? "" : "s"} ready for bundling)`
            : "Captured current view",
      });
    } catch (err) {
      console.error("Failed to capture scene:", err);
      setMessage({
        severity: "error",
        text: `Capture failed: ${err instanceof Error ? err.message : "unknown error"}`,
      });
    }
  }, [onCaptureScene]);

  // Generate an LLM authoring prompt: the user types a natural-language scene
  // description in a modal, and we wrap it with the grammar + project manifest +
  // structure contents and copy the whole thing to the clipboard. One paste into
  // a chatbot then returns YAML to drop back into this editor.
  const [promptModalOpen, setPromptModalOpen] = useState<boolean>(false);
  const [promptRequest, setPromptRequest] = useState<string>("");
  const [promptBusy, setPromptBusy] = useState<boolean>(false);
  const handleCopyAsPrompt = useCallback(async () => {
    if (!onBuildAuthoringPrompt) return;
    setPromptBusy(true);
    try {
      const prompt = await onBuildAuthoringPrompt(promptRequest);
      await navigator.clipboard.writeText(prompt);
      setPromptModalOpen(false);
      setMessage({
        severity: "success",
        text: "Prompt copied — paste it into a chatbot, then paste the returned YAML back here and Apply.",
      });
    } catch (err) {
      setMessage({
        severity: "error",
        text: `Could not build prompt: ${err instanceof Error ? err.message : "unknown error"}`,
      });
    } finally {
      setPromptBusy(false);
    }
  }, [onBuildAuthoringPrompt, promptRequest]);

  // Integrated Generate: call the endpoint, normalise the raw output (strip
  // fence + strict-mode nulls, tidy to YAML), drop it in the editor for REVIEW
  // (never auto-applied — generation can be imperfect and the markers show
  // validity). On failure, keep the modal open so the user can fall back to
  // copy-paste, with a kind-specific message.
  const handleGenerateScene = useCallback(async () => {
    if (!onGenerateScene) return;
    setPromptBusy(true);
    try {
      const raw = await onGenerateScene(promptRequest);
      setYamlText(normaliseGeneratedScene(raw));
      setPromptModalOpen(false);
      setMessage({
        severity: "success",
        text: "Scene generated into the editor — review it (check the messages below), then Apply.",
      });
    } catch (err) {
      const fallback = onBuildAuthoringPrompt
        ? " You can still use Copy as prompt to try another model."
        : "";
      const text =
        err instanceof SceneGenerateError && err.kind === "rate_limited"
          ? `Daily generation limit reached.${fallback}`
          : err instanceof SceneGenerateError && err.kind === "disabled"
            ? `Scene generation is disabled on this deployment.${fallback}`
            : `Could not generate scene: ${err instanceof Error ? err.message : "unknown error"}.${fallback}`;
      setMessage({ severity: "error", text });
    } finally {
      setPromptBusy(false);
    }
  }, [onGenerateScene, onBuildAuthoringPrompt, promptRequest]);

  const handleOpenClick = useCallback(() => {
    fileInputRef.current?.click();
  }, []);

  const handleOpenFile = useCallback(
    async (e: React.ChangeEvent<HTMLInputElement>) => {
      const file = e.target.files?.[0];
      e.target.value = "";
      if (!file) return;
      const isZip =
        file.name.endsWith(".zip") ||
        file.name.endsWith(".scene.zip") ||
        file.type === "application/zip";
      try {
        if (isZip) {
          // Unpack: scene.yaml at the root (required), everything else
          // becomes an asset keyed by its relative path.
          const buffer = await file.arrayBuffer();
          const zip = await JSZip.loadAsync(buffer);
          const yamlEntry = zip.file("scene.yaml") || zip.file("scene.yml");
          if (!yamlEntry) {
            setMessage({
              severity: "error",
              text: `${file.name} is missing scene.yaml at the root`,
            });
            return;
          }
          const yaml = await yamlEntry.async("string");
          const assets: SceneBundleAssets = new Map();
          // Iterate every entry; skip directories and the scene.yaml itself.
          const promises: Promise<void>[] = [];
          zip.forEach((relPath, entry) => {
            if (entry.dir) return;
            if (relPath === "scene.yaml" || relPath === "scene.yml") return;
            promises.push(
              entry.async("arraybuffer").then((buf) => {
                assets.set(relPath, buf);
              }),
            );
          });
          await Promise.all(promises);
          assetsRef.current = assets;
          setYamlText(yaml);
          setMessage({
            severity: "info",
            text: `Loaded ${file.name} (${assets.size} bundled asset${assets.size === 1 ? "" : "s"})`,
          });
        } else {
          const text = await file.text();
          // Opening a plain yaml clears any previously-loaded bundle
          // assets — they're tied to the zip they came from.
          assetsRef.current = new Map();
          setYamlText(text);
          setMessage({ severity: "info", text: `Loaded ${file.name}` });
        }
      } catch (err) {
        setMessage({
          severity: "error",
          text: `Could not read ${file.name}: ${(err as Error).message}`,
        });
      }
    },
    [],
  );

  const applyNow = useCallback(
    async (text: string, opts: { silentOnParseError: boolean }) => {
      try {
        parseScene(text); // validate first for a clean error
      } catch (err) {
        if (opts.silentOnParseError) return;
        if (err instanceof SceneParseError) {
          const first = err.errors[0];
          setMessage({
            severity: "error",
            text: `Invalid scene${first.path ? ` at ${first.path}` : ""}: ${first.message}`,
          });
        } else {
          setMessage({
            severity: "error",
            text: `Invalid scene: ${(err as Error).message}`,
          });
        }
        return;
      }

      try {
        // Say what is loading as it loads: a campaign scene brings in many
        // structures and the panel would otherwise sit silent for the duration.
        const result = await onApplyScene(text, assetsRef.current, (p) => {
          setMessage({ severity: "info", text: describeSceneProgress(p) });
        });
        const repTotal = result.applied.reduce((sum, a) => sum + a.representations, 0);
        const severity: Severity =
          result.unresolvedFiles.length > 0 || repTotal === 0 ? "warning" : "success";
        const parts: string[] = [
          `Applied ${repTotal} representation${repTotal === 1 ? "" : "s"} across ${result.applied.length} file${result.applied.length === 1 ? "" : "s"}`,
        ];
        if (result.unresolvedFiles.length > 0) {
          parts.push(`unresolved: ${result.unresolvedFiles.join(", ")}`);
        }
        setMessage({ severity, text: parts.join(" — "), log: result.log });
      } catch (err) {
        console.error("Failed to apply scene:", err);
        setMessage({
          severity: "error",
          text: `Apply failed: ${err instanceof Error ? err.message : "unknown error"}`,
        });
      }
    },
    [onApplyScene],
  );

  const handleApplyNow = useCallback(() => {
    if (!yamlText.trim()) {
      setMessage({ severity: "warning", text: "Editor is empty" });
      return;
    }
    void applyNow(yamlText, { silentOnParseError: false });
  }, [applyNow, yamlText]);

  // Auto-apply a supplied scene (the campaign summary) through this panel's
  // own apply path, once, as soon as Coot is ready. Keyed on the YAML value
  // so a different summary re-applies but the user's own edits never do.
  const autoAppliedRef = useRef<string | null>(null);
  useEffect(() => {
    if (!autoApplyInitial || !enabled || !initialYaml) return;
    if (autoAppliedRef.current === initialYaml) return;
    autoAppliedRef.current = initialYaml;
    void applyNow(initialYaml, { silentOnParseError: false });
  }, [autoApplyInitial, enabled, initialYaml, applyNow]);

  // --- save (light vs self-contained) ------------------------------------
  //
  // Light: write whatever the editor holds. If any ref already uses a
  // bundle: path AND we have bytes for it, emit a .scene.zip carrying
  // only the referenced assets (orphan assets from a previously-opened
  // zip are dropped — they're not the saved scene's concern). Otherwise
  // emit a plain .scene.yaml.
  //
  // Self-contained: hand the YAML to the wrapper's promoter, which
  // fetches every URL-resolvable ref into bundle assets and re-collects
  // library-resolvable ligand dicts. Always emits a .scene.zip.

  const triggerDownload = useCallback((blob: Blob, filename: string) => {
    const a = document.createElement("a");
    document.body.appendChild(a);
    const url = URL.createObjectURL(blob);
    a.href = url;
    a.download = filename;
    a.click();
    URL.revokeObjectURL(url);
    document.body.removeChild(a);
  }, []);

  // Save to project: the scene becomes a job's output (wrappers/scene_capture),
  // which is how every file gets into a project. The job validates the YAML
  // too, so parse here only to refuse an obviously broken editor buffer and
  // to name the job after the scene.
  // The lifter names a scene after the clock ("scene-2026-12-11-13-53-11"),
  // which is no name for a job list. Ask for one first; the answer replaces
  // the YAML's own `scene:` line, so the saved file carries it too.
  const [nameDialogOpen, setNameDialogOpen] = useState(false);
  const [proposedName, setProposedName] = useState("");

  const handleSaveToProject = useCallback(() => {
    if (!onSaveSceneToProject) return;
    if (!yamlText.trim()) {
      setMessage({ severity: "warning", text: "Nothing to save" });
      return;
    }
    let sceneName = "";
    try {
      sceneName = parseScene(yamlText).scene || "";
    } catch (e) {
      setMessage({
        severity: "error",
        text: `Fix the scene before saving it to the project: ${e instanceof Error ? e.message : String(e)}`,
      });
      return;
    }
    setProposedName(sceneName);
    setNameDialogOpen(true);
  }, [onSaveSceneToProject, yamlText]);

  const handleConfirmSaveToProject = useCallback(async () => {
    if (!onSaveSceneToProject) return;
    setNameDialogOpen(false);
    const sceneName = proposedName.trim();
    // Rename in place: the first top-level `scene:` line. YAML needs the
    // quotes only when the name holds a character that would read as syntax.
    const quoted = /[:#"'{}\[\],&*!|>%@`]/.test(sceneName) || sceneName !== sceneName.trim()
      ? JSON.stringify(sceneName)
      : sceneName;
    const renamed = sceneName
      ? yamlText.replace(/^scene:[^\n]*$/m, `scene: ${quoted}`)
      : yamlText;
    if (renamed !== yamlText) setYamlText(renamed);
    setSavingToProject(true);
    setSavedJob(null);
    try {
      const job = await onSaveSceneToProject(renamed, sceneName);
      setSavedJob({ jobNumber: job.jobNumber, url: job.url });
      setMessage({
        severity: "success",
        text: `Saved as job ${job.jobNumber}, listed in the project as "${sceneName || "Moorhen scene"}"`,
      });
    } catch (e) {
      setMessage({
        severity: "error",
        text: `Could not save to the project: ${e instanceof Error ? e.message : String(e)}`,
      });
    } finally {
      setSavingToProject(false);
    }
  }, [onSaveSceneToProject, proposedName, yamlText]);

  const handleSaveLight = useCallback(async () => {
    if (!yamlText.trim()) {
      setMessage({ severity: "warning", text: "Nothing to save" });
      return;
    }
    let sceneName = "scene";
    let referencedBundlePaths: Set<string> | null = null;
    try {
      const parsed = parseScene(yamlText);
      sceneName = parsed.scene || "scene";
      referencedBundlePaths = new Set(
        (parsed.files ?? []).filter((f) => !!f.bundle).map((f) => f.bundle as string),
      );
    } catch {
      // Save the raw text anyway so the user doesn't lose work in progress.
    }

    const safe = sceneName.replace(/[^A-Za-z0-9._-]+/g, "_");
    const shouldBundle =
      referencedBundlePaths !== null &&
      referencedBundlePaths.size > 0 &&
      [...referencedBundlePaths].some((p) => assetsRef.current.has(p));

    if (shouldBundle) {
      const zip = new JSZip();
      zip.file("scene.yaml", yamlText);
      // Only include assets the YAML actually references; orphans from
      // a previous-opened zip are noise and bloat the save.
      let kept = 0;
      for (const [relPath, buf] of assetsRef.current.entries()) {
        if (referencedBundlePaths!.has(relPath)) {
          zip.file(relPath, buf);
          kept++;
        }
      }
      const blob = await zip.generateAsync({ type: "blob" });
      triggerDownload(blob, `${safe}.scene.zip`);
      setMessage({
        severity: "info",
        text: `Saved ${safe}.scene.zip (${kept} bundled asset${kept === 1 ? "" : "s"})`,
      });
    } else {
      const blob = new Blob([yamlText], { type: "application/x-yaml;charset=utf-8" });
      triggerDownload(blob, `${safe}.scene.yaml`);
      setMessage({ severity: "info", text: `Saved ${safe}.scene.yaml` });
    }
  }, [yamlText, triggerDownload]);

  const handleSaveSelfContained = useCallback(async () => {
    if (!onPromoteSceneToPortable) return;
    if (!yamlText.trim()) {
      setMessage({ severity: "warning", text: "Nothing to save" });
      return;
    }
    setMessage({ severity: "info", text: "Gathering assets…" });
    try {
      const { yamlText: portableYaml, assets, warnings } =
        await onPromoteSceneToPortable(yamlText, assetsRef.current);
      let sceneName = "scene";
      try {
        sceneName = parseScene(portableYaml).scene || "scene";
      } catch {
        /* fall back to "scene" */
      }
      const safe = sceneName.replace(/[^A-Za-z0-9._-]+/g, "_");
      const zip = new JSZip();
      zip.file("scene.yaml", portableYaml);
      for (const [relPath, buf] of assets.entries()) {
        zip.file(relPath, buf);
      }
      const blob = await zip.generateAsync({ type: "blob" });
      triggerDownload(blob, `${safe}.scene.zip`);
      // Adopt the promoted YAML + assets into the editor so subsequent
      // Apply / Save use the now-self-contained scene without a re-promote.
      setYamlText(portableYaml);
      assetsRef.current = assets;
      setMessage({
        severity: warnings.length > 0 ? "warning" : "success",
        text:
          `Saved ${safe}.scene.zip (${assets.size} asset${assets.size === 1 ? "" : "s"})` +
          (warnings.length > 0 ? ` — ${warnings.length} warning${warnings.length === 1 ? "" : "s"}` : ""),
        log: warnings.map((w) => ({ file: "", domain: "promote", message: w })),
      });
    } catch (err) {
      setMessage({
        severity: "error",
        text: `Self-contained save failed: ${err instanceof Error ? err.message : "unknown error"}`,
      });
    }
  }, [yamlText, onPromoteSceneToPortable, triggerDownload]);

  // Split-button state for the Save dropdown.
  const [saveMenuAnchor, setSaveMenuAnchor] = useState<HTMLElement | null>(null);

  // --- live apply ---------------------------------------------------------

  // Re-apply on edit when liveApply is on. Silent on parse errors so
  // intermediate broken yaml doesn't spam the message panel; the user's
  // next valid keystroke will re-apply cleanly.
  useEffect(() => {
    if (!liveApply || !enabled || !yamlText.trim()) return;
    const handle = setTimeout(() => {
      void applyNow(yamlText, { silentOnParseError: true });
    }, LIVE_APPLY_DEBOUNCE_MS);
    return () => clearTimeout(handle);
  }, [liveApply, enabled, yamlText, applyNow]);

  // --- rendering ----------------------------------------------------------

  const messageColor = useMemo(() => {
    if (!message) return "transparent";
    return ({
      info: "#e3f2fd",
      success: "#e8f5e9",
      warning: "#fff8e1",
      error: "#ffebee",
    } as const)[message.severity];
  }, [message]);

  return (
    <Stack
      direction="column"
      spacing={1}
      sx={{ p: 1, height: "100%", overflow: "hidden" }}
    >
      {/* Toolbar */}
      <Stack direction="row" spacing={0.5} sx={{ flexWrap: "wrap", alignItems: "center" }}>
        {onCaptureScene && (
          <Tooltip title="Capture the current view into the editor (lifter)">
            <span>
              <Button
                size="small"
                variant="outlined"
                startIcon={<CaptureIcon />}
                onClick={handleCapture}
                sx={{ fontSize: "0.75rem", textTransform: "none" }}
              >
                Capture
              </Button>
            </span>
          </Tooltip>
        )}

        {(onGenerateScene || onBuildAuthoringPrompt) && (
          <Tooltip
            title={
              onGenerateScene
                ? "Describe a view in words and generate the scene in-app (into the editor for review before you Apply)"
                : "Describe a view in words; we bundle it with the scene grammar, this project's files, and the loaded structure's chains & ligands into one prompt for any chatbot"
            }
          >
            <span>
              <Button
                size="small"
                variant="outlined"
                startIcon={onGenerateScene ? <GenerateIcon /> : <PromptIcon />}
                onClick={() => setPromptModalOpen(true)}
                sx={{ fontSize: "0.75rem", textTransform: "none" }}
              >
                {onGenerateScene ? "Generate scene…" : "Generate prompt…"}
              </Button>
            </span>
          </Tooltip>
        )}

        <Tooltip title="Open a .scene.yaml or .scene.zip from disk (zips bring their bundled assets along)">
          <span>
            <Button
              size="small"
              variant="outlined"
              startIcon={<OpenIcon />}
              onClick={handleOpenClick}
              sx={{ fontSize: "0.75rem", textTransform: "none" }}
            >
              Open…
            </Button>
          </span>
        </Tooltip>

        <Tooltip title="Apply the editor's current YAML now">
          <span>
            <Button
              size="small"
              variant="contained"
              startIcon={<ApplyIcon />}
              onClick={handleApplyNow}
              disabled={!enabled}
              sx={{ fontSize: "0.75rem", textTransform: "none" }}
            >
              Apply
            </Button>
          </span>
        </Tooltip>

        <ButtonGroup variant="outlined" size="small" sx={{ "& .MuiButton-root": { fontSize: "0.75rem", textTransform: "none" } }}>
          <Tooltip title="Save the editor's YAML (zips only the assets the YAML references)">
            <Button startIcon={<SaveIcon />} onClick={handleSaveLight}>
              Save
            </Button>
          </Tooltip>
          {onPromoteSceneToPortable && (
            <Tooltip title="More save options">
              <Button
                size="small"
                onClick={(e) => setSaveMenuAnchor(e.currentTarget)}
                sx={{ px: 0.5, minWidth: 0 }}
              >
                <DropDownIcon fontSize="small" />
              </Button>
            </Tooltip>
          )}
        </ButtonGroup>
        {onSaveSceneToProject && (
          <Tooltip title="Save the editor's YAML into the project, as a job whose output is this scene">
            <span>
              <Button
                size="small"
                variant="outlined"
                startIcon={<SaveToProjectIcon />}
                onClick={handleSaveToProject}
                disabled={!enabled || savingToProject}
                sx={{ fontSize: "0.75rem", textTransform: "none" }}
              >
                {savingToProject ? "Saving…" : "Save to project"}
              </Button>
            </span>
          </Tooltip>
        )}
        {savedJob && (
          <Typography variant="caption">
            <Link href={savedJob.url}>Open job {savedJob.jobNumber}</Link>
          </Typography>
        )}
        <Dialog open={nameDialogOpen} onClose={() => setNameDialogOpen(false)} maxWidth="xs" fullWidth>
          <DialogTitle>Save this scene to the project</DialogTitle>
          <DialogContent>
            <DialogContentText sx={{ mb: 1.5 }}>
              The scene becomes a job in the project's job list, under this name, and can be opened in Moorhen from there.
            </DialogContentText>
            <TextField
              autoFocus
              fullWidth
              size="small"
              label="Scene name"
              value={proposedName}
              onChange={(e) => setProposedName(e.target.value)}
              onKeyDown={(e) => {
                if (e.key === "Enter" && proposedName.trim()) void handleConfirmSaveToProject();
              }}
            />
          </DialogContent>
          <DialogActions>
            <Button onClick={() => setNameDialogOpen(false)} sx={{ textTransform: "none" }}>
              Cancel
            </Button>
            <Button
              variant="contained"
              disabled={!proposedName.trim()}
              onClick={() => void handleConfirmSaveToProject()}
              sx={{ textTransform: "none" }}
            >
              Save to project
            </Button>
          </DialogActions>
        </Dialog>
        {onPromoteSceneToPortable && (
          <Menu
            anchorEl={saveMenuAnchor}
            open={Boolean(saveMenuAnchor)}
            onClose={() => setSaveMenuAnchor(null)}
          >
            <MenuItem
              onClick={() => {
                setSaveMenuAnchor(null);
                void handleSaveSelfContained();
              }}
            >
              <Stack>
                <Typography variant="body2">Save self-contained…</Typography>
                <Typography variant="caption" sx={{ color: "#666" }}>
                  Fetch every URL-resolvable ref and bundle into one .scene.zip
                </Typography>
              </Stack>
            </MenuItem>
          </Menu>
        )}

        <FormControlLabel
          control={
            <Checkbox
              size="small"
              checked={liveApply}
              onChange={(e) => setLiveApply(e.target.checked)}
            />
          }
          label={<Typography variant="caption">Live apply</Typography>}
          sx={{ ml: "auto", mr: 0 }}
        />
      </Stack>

      {/* Editor */}
      <Box sx={{ flex: "1 1 auto", minHeight: 200, border: "1px solid #ddd" }}>
        <Editor
          height="100%"
          value={yamlText}
          language="yaml"
          theme="vs"
          options={{
            minimap: { enabled: false },
            scrollBeyondLastLine: false,
            fontSize: 12,
            wordWrap: "on",
            tabSize: 2,
            renderLineHighlight: "none",
            scrollbar: { vertical: "auto", horizontal: "auto" },
            placeholder: DEFAULT_PLACEHOLDER,
          }}
          onChange={(v) => setYamlText(v ?? "")}
          // eslint-disable-next-line @typescript-eslint/no-explicit-any
          onMount={(editor: any, monaco: any) => {
            editorRef.current = editor;
            monacoRef.current = monaco;
            refreshMarkers();
          }}
        />
      </Box>

      {/* Message + resolver log */}
      <Box
        sx={{
          flex: "0 0 auto",
          maxHeight: 160,
          overflow: "auto",
          p: 1,
          fontSize: "0.75rem",
          backgroundColor: messageColor,
          border: "1px solid #eee",
          borderRadius: 1,
        }}
      >
        {message ? (
          <>
            <Typography variant="caption" sx={{ display: "block", fontWeight: 600 }}>
              {message.text}
            </Typography>
            {message.log && message.log.length > 0 && (
              <Box component="ul" sx={{ m: 0, pl: 2, mt: 0.5 }}>
                {message.log.map((entry, i) => (
                  <Typography
                    key={i}
                    component="li"
                    variant="caption"
                    sx={{ display: "list-item" }}
                  >
                    <strong>{entry.domain}</strong> ({entry.file}): {entry.message}
                  </Typography>
                ))}
              </Box>
            )}
          </>
        ) : (
          <Typography variant="caption" sx={{ color: "#666" }}>
            No messages — edit YAML above and (with Live apply on) the view
            will update automatically when it parses.
          </Typography>
        )}
      </Box>

      <input
        ref={fileInputRef}
        type="file"
        accept=".yaml,.yml,.scene.yaml,.zip,.scene.zip,text/yaml,application/x-yaml,application/zip"
        style={{ display: "none" }}
        onChange={handleOpenFile}
      />

      {/* Authoring modal: the user describes a view in words. When an integrated
          endpoint is available (onGenerateScene) the primary action generates the
          scene in-app into the editor; otherwise (copy-paste path) we bundle the
          request with the grammar + project files + contents to the clipboard.
          Copy-paste stays as a secondary action even when Generate is available —
          the better-model / offline / quota escape hatch. */}
      <Dialog
        open={promptModalOpen}
        onClose={() => setPromptModalOpen(false)}
        maxWidth="sm"
        fullWidth
      >
        <DialogTitle>
          {onGenerateScene ? "Generate a scene" : "Generate a scene-authoring prompt"}
        </DialogTitle>
        <DialogContent>
          <DialogContentText sx={{ mb: 1.5, fontSize: "0.85rem" }}>
            {onGenerateScene ? (
              <>
                Describe the view you want in plain language. We ground the request
                with this project&apos;s files and the loaded structure&apos;s
                chains &amp; ligands and generate the scene into the editor —
                review it (see the messages below), then Apply.
              </>
            ) : (
              <>
                Describe the view you want in plain language. We bundle your
                description with the scene grammar, this project&apos;s files, and
                the loaded structure&apos;s chains &amp; ligands into one prompt.
                Paste it into any chatbot, then paste the returned YAML back here
                and Apply.
              </>
            )}
          </DialogContentText>
          <TextField
            autoFocus
            multiline
            minRows={4}
            fullWidth
            placeholder={
              "e.g. Chains A and B as ribbon coloured by domain; the ATP ligand as " +
              "ball-and-stick; centre on the dimer and slab to it."
            }
            value={promptRequest}
            onChange={(e) => setPromptRequest(e.target.value)}
          />
        </DialogContent>
        <DialogActions>
          <Button onClick={() => setPromptModalOpen(false)} sx={{ textTransform: "none" }}>
            Cancel
          </Button>
          {/* Copy-as-prompt is primary when there's no endpoint, secondary when
              there is (kept as the better-model / offline fallback). */}
          {onBuildAuthoringPrompt && (
            <Button
              variant={onGenerateScene ? "outlined" : "contained"}
              startIcon={<PromptIcon />}
              onClick={handleCopyAsPrompt}
              disabled={promptBusy || !promptRequest.trim()}
              sx={{ textTransform: "none" }}
            >
              Copy as prompt
            </Button>
          )}
          {onGenerateScene && (
            <Button
              variant="contained"
              startIcon={<GenerateIcon />}
              onClick={handleGenerateScene}
              disabled={promptBusy || !promptRequest.trim()}
              sx={{ textTransform: "none" }}
            >
              {promptBusy ? "Generating…" : "Generate"}
            </Button>
          )}
        </DialogActions>
      </Dialog>
    </Stack>
  );
};
