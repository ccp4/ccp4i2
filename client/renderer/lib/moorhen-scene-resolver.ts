/**
 * Moorhen Scene resolver.
 *
 * Takes a parsed MoorhenScene plus the molecules currently loaded in
 * Moorhen and applies the scene: clears existing representations on each
 * targeted molecule, adds new ones per the scene, with colour rules
 * compiled from the scene's domain definitions.
 *
 * v0 scope: only the simplest path. Files in the scene must match
 * structures already loaded in Moorhen (matched by file id extracted
 * from the molecule's uniqueId). Fetching new structures from `files:`
 * entries (url/path/job+param) is deferred — drop the file on Moorhen
 * first, then apply the scene.
 *
 * Camera (view block) is applied by dispatching the same Redux actions
 * the existing PasteViewLinkField uses.
 */

import { hexToRgb255 } from "./event-evidence";
import type { Dispatch } from "redux";
import {
  setOrigin,
  setQuat,
  setZoom,
  setClipStart,
  setClipEnd,
  setFogStart,
  setFogEnd,
  setAutoClip,
  setAutoFog,
  setDoClip,
  setDoFog,
  setBackgroundColor,
  setLightPosition,
  setAmbient,
  setDiffuse,
  setSpecular,
  setSpecularPower,
  setDoSSAO,
  setSsaoRadius,
  setSsaoBias,
  setDoEdgeDetect,
  setEdgeDetectDepthThreshold,
  setEdgeDetectNormalThreshold,
  setEdgeDetectDepthScale,
  setEdgeDetectNormalScale,
  setUseOffScreenBuffers,
  setDoShadow,
  setDepthBlurRadius,
  setDepthBlurDepth,
  setDoPerspectiveProjection,
  setRequestDrawScene,
  addCustomRepresentation,
  removeCustomRepresentation,
  setContourLevel,
  setMapRadius,
  setMapAlpha,
  setMapStyle,
  setMapColours,
  setPositiveMapColours,
  setNegativeMapColours,
  showMap,
  hideMap,
  setActiveMap,
  addVectors,
  removeVectorsMatchingIDString,
  addObject,
  removeObjectsByTag,
  ColourRule,
  getMultiColourRuleArgs,
} from "moorhen/react-lib";
import type { moorhen } from "moorhen/types/moorhen";
import type { CylinderObject, SphereObject } from "moorhen/types/src/store/threeDObjectsSlice";

// The colour-rule class is exported at runtime as `ColourRule`. The package's
// types also name it `MoorhenColourRule`, but the bundle does not export that
// name (importing it gives "is not a constructor").

import { extractFileIdFromUniqueId } from "./moorhen-view-state";
import { extractProjectPathFromUniqueId } from "./scene-project-path";
import {
  MoorhenScene,
  SceneAnnotation,
  ScenePoint,
  SceneColour,
  SceneColourSelection,
  SceneDomain,
  SceneFileRef,
  SceneGeometry,
  SceneHints,
  SceneMap,
  SceneRepresentation,
  SceneLsqMatch,
  SceneSuperpose,
  SceneSuperposeMatrix,
  SceneView,
  isSceneHexColour,
  isSceneNamedColour,
  isSceneRawColour,
} from "../types/moorhen-scene";

// --------------------------------------------------------------------------
// Result + log entries
// --------------------------------------------------------------------------

/** One modification noted by the clamp-and-log resolver policy. */
export interface SceneResolveLogEntry {
  file: string;            // SceneFileRef.name
  domain: string;          // SceneDomain.name
  message: string;         // human-readable
}

export interface SceneResolveResult {
  /** Files in the scene that couldn't be matched to a loaded molecule. */
  unresolvedFiles: string[];
  /** Modifications made by clamp-and-log (or anything else worth noting). */
  log: SceneResolveLogEntry[];
  /** Per-file representation counts actually applied. */
  applied: { file: string; molNo: number; representations: number }[];
}

// --------------------------------------------------------------------------
// Entry point
// --------------------------------------------------------------------------

/**
 * Loads a structure described by a SceneFileRef and returns the
 * MoorhenMolecule that ends up in the store, or null if the ref is not
 * fetchable on its own (e.g. a bare `path:` with no matching loaded mol).
 *
 * The resolver doesn't know how to talk to Coot or the store directly —
 * it just calls this. The wrapper provides the implementation in terms
 * of its existing fetchMolecule / fetchFile / apiText machinery.
 */
export type SceneFileFetcher = (
  ref: SceneFileRef,
  opts?: {
    /** The dictionaries this file's element lists, to attach to the
     *  molecule as it loads (text plus the project file it came from, so a
     *  re-captured scene keeps the association). */
    dictionaries?: { text: string; fileId?: number; projectId?: string }[];
    /** Whether the loader should draw its default look (ribbon + ligands)
     *  as the molecule arrives. The resolver passes false for every file
     *  the scene styles through an element: the scene draws what it wants
     *  and would only hide the defaults again, so computing them is wasted
     *  Coot and GPU work, and over a campaign of a hundred structures it is
     *  most of the load time. A file with no element keeps the default look,
     *  as it always did, or it would arrive invisible. */
    defaultRepresentations?: boolean;
  },
) => Promise<moorhen.Molecule | null>;

/**
 * How a scene's dictionaries are scoped. A dictionary named by an element is
 * that molecule's and is never loaded into Coot's global store: a global
 * entry is inherited by every molecule that has none of its own, so another
 * file's ligand of the same residue name (LIG, DRG) would be drawn with this
 * chemistry. Only `globalDictionaries`, and a dictionary listed in `files`
 * but attached nowhere (older hand-written scenes relied on that), go global.
 */
export function planDictionaryScopes(scene: {
  files?: { name: string; kind?: string }[];
  globalDictionaries?: string[];
  elements?: { file: string; dictionaries?: string[] }[];
}): { global: Set<string>; byFile: Map<string, string[]> } {
  const byFile = new Map<string, string[]>();
  const scoped = new Set<string>();
  for (const element of scene.elements ?? []) {
    for (const name of element.dictionaries ?? []) {
      scoped.add(name);
      byFile.set(element.file, [...(byFile.get(element.file) ?? []), name]);
    }
  }
  const global = new Set<string>(scene.globalDictionaries ?? []);
  for (const f of scene.files ?? []) {
    if (f.kind === "dictionary" && !scoped.has(f.name)) global.add(f.name);
  }
  return { global, byFile };
}

/**
 * Fetches the raw text of a dictionary CIF and returns it. The resolver
 * is then responsible for loading it into Coot (globally and/or scoped
 * to specific molecule molNos). A single dictionary file may contain
 * multiple `data_comp_*` blocks — Coot loads them all in one call, so
 * the resolver doesn't need to split.
 */
export type SceneDictionaryFetcher = (
  ref: SceneFileRef,
) => Promise<string | null>;

/**
 * Loads a dictionary CIF string into Coot's dictionary store for a
 * specific molecule (or globally, when molNo is -999999). Mirrors the
 * existing wrapper pattern: load globally first so coords containing the
 * monomers parse, then re-associate per-molecule so structures using
 * differently-defined ligands with the same residue name don't collide.
 */
export type SceneDictionaryLoader = (
  dictText: string,
  molNo: number,
) => Promise<void>;

/**
 * Fetch an MTZ file ref's bytes and load it into Coot as a Moorhen map
 * with the given column spec. Owned by the wrapper because it
 * instantiates MoorhenMap and dispatches addMap — neither of which
 * belong in the resolver.
 *
 * Returns the resulting moorhen.Map (so the resolver can pick up its
 * molNo for redux state updates), or null on fetch / parse failure.
 */
export type SceneMapFetcher = (
  ref: SceneFileRef,
  sceneMap: SceneMap,
) => Promise<moorhen.Map | null>;

/**
 * Mask a source map by a model's atom selection, producing a NEW Moorhen map.
 * Owned by the wrapper (it holds commandCentre + store): it issues
 * `mask_map_by_atom_selection` (source map molNo, model molNo, CID, radius,
 * invert), instantiates the resulting MoorhenMap and dispatches addMap.
 *
 * `radius` omitted → Moorhen's default (the wrapper passes -1). Returns the
 * new map (so the resolver can bind + style it) or null on failure.
 */
export type SceneMapMasker = (args: {
  sourceMap: moorhen.Map;
  model: moorhen.Molecule;
  selection: string;
  radius?: number;
  invert: boolean;
  name: string;
}) => Promise<moorhen.Map | null>;

/**
 * A step of applying a scene, reported through `ResolveCtx.onProgress` as
 * the resolver reaches it, so the UI can say what is loading while a large
 * scene (a campaign of many structures) comes in. `done` counts the items
 * of the phase finished so far; `name` is the scene-file (or element) name
 * about to be worked on.
 */
export interface SceneProgress {
  phase: "dictionaries" | "structures" | "maps" | "representations";
  done: number;
  total: number;
  name?: string;
}

/** One line for a status bar: "Loading structures 12/100: 7xyz". */
export function describeSceneProgress(p: SceneProgress): string {
  const verb = p.phase === "representations" ? "Styling" : "Loading";
  const what = p.phase === "representations" ? "structures" : p.phase;
  const tail = p.name ? `: ${p.name}` : "";
  return `${verb} ${what} ${Math.min(p.done + 1, p.total)}/${p.total}${tail}`;
}

interface ResolveCtx {
  scene: MoorhenScene;
  molecules: moorhen.Molecule[];
  /** Maps currently loaded in Moorhen. Used to match scene.maps entries
   *  to existing maps before falling back to mapFetcher. */
  maps?: moorhen.Map[];
  dispatch: Dispatch;
  /** Optional. When provided, the resolver fetches structures that aren't
   *  already loaded but whose file ref carries enough info (pdb, url,
   *  fileId+projectId). Without it, unmatched files just go to
   *  unresolvedFiles. */
  fetcher?: SceneFileFetcher;
  /** Optional. When provided alongside `dictionaryLoader`, dict file
   *  refs (`kind: dictionary`) are fetched into raw CIF text. */
  dictionaryFetcher?: SceneDictionaryFetcher;
  /** Optional. Required for any dictionary scoping to take effect. The
   *  resolver calls this once per (dict, molecule) pair. */
  dictionaryLoader?: SceneDictionaryLoader;
  /** Optional. Required for scene.maps[] to be applied. Without it,
   *  map entries are dropped with a log entry. */
  mapFetcher?: SceneMapFetcher;
  /** Optional. Required for scene.maskMaps[] to be applied. Without it,
   *  mask recipes are dropped (and any maps[] entry that renders one via
   *  `from:` is dropped too) with a log entry. */
  mapMasker?: SceneMapMasker;
  /** Optional. Called as each file or element is reached so the caller can
   *  show what is loading. The resolver does the work regardless. */
  onProgress?: (progress: SceneProgress) => void;
  /** Live glRef snapshot (zoom, fogClipOffset). Used by `view.clip:
   *  { front, back }` to derive clip/fog the way coot does (clip = zoom*depth,
   *  fog offset by fogClipOffset). Falls back to sane defaults if absent. */
  glRef?: { zoom: number; fogClipOffset: number };
}

// --------------------------------------------------------------------------
// Geometry: bounding sphere of a selection (for view.slab)
// --------------------------------------------------------------------------

interface GemmiVec<T> { size(): number; get(i: number): T; delete(): void; }
interface GemmiAtom { pos: { x: number; y: number; z: number }; }
interface CCP4GemmiModule {
  Selection: new (cid: string) => { delete: () => void };
  selection_get_models(sel: unknown, struct: unknown): GemmiVec<unknown>;
  selection_get_chains(sel: unknown, model: unknown): GemmiVec<unknown>;
  selection_get_residues(sel: unknown, chain: unknown): GemmiVec<unknown>;
  selection_get_atoms(sel: unknown, residue: unknown): GemmiVec<GemmiAtom>;
}

/**
 * Centroid + bounding radius (Å) of a CID selection, walked over the molecule's
 * cached gemmi structure via the gemmi WASM module Moorhen exposes as
 * `window.gemmiModule` (`CCP4Module` before 1.0). Orientation-independent. Returns null if gemmi / the
 * structure is unavailable or the selection matched no atoms. emscripten objects
 * are .delete()d so the WASM heap doesn't grow on repeated applies.
 */
function selectionBoundingSphere(
  mol: moorhen.Molecule,
  cid: string,
): { centre: [number, number, number]; radius: number } | null {
  const M =
    typeof window !== "undefined"
      ? // Moorhen 1.0 exposes gemmi as window.gemmiModule; older builds as CCP4Module.
        ((window as unknown as { gemmiModule?: CCP4GemmiModule }).gemmiModule ??
        (window as unknown as { CCP4Module?: CCP4GemmiModule }).CCP4Module)
      : undefined;
  const struct = (mol as unknown as { gemmiStructure?: unknown }).gemmiStructure;
  if (!M || !struct || typeof M.Selection !== "function") return null;

  const del = (x: unknown) => {
    try { (x as { delete?: () => void } | null)?.delete?.(); } catch { /* ignore */ }
  };
  const xs: number[] = [], ys: number[] = [], zs: number[] = [];
  // Accept "||"-separated CIDs (the representation-path union operator) as well
  // as primitive gemmi CIDs, so one selection syntax works everywhere — a scene
  // author shouldn't have to know that view directives feed gemmi directly while
  // representations split on "||". Walk each sub-selection and union its atoms; a
  // malformed part is skipped, not fatal.
  const parts = cid.split("||").map((s) => s.trim()).filter(Boolean);
  for (const part of parts.length ? parts : [cid]) {
    let sel: { delete: () => void } | null = null;
    try {
      sel = new M.Selection(part);
      const models = M.selection_get_models(sel, struct);
      for (let i = 0; i < models.size(); i++) {
        const model = models.get(i);
        const chains = M.selection_get_chains(sel, model);
        for (let j = 0; j < chains.size(); j++) {
          const chain = chains.get(j);
          const residues = M.selection_get_residues(sel, chain);
          for (let k = 0; k < residues.size(); k++) {
            const res = residues.get(k);
            const atoms = M.selection_get_atoms(sel, res);
            for (let l = 0; l < atoms.size(); l++) {
              const a = atoms.get(l);
              xs.push(a.pos.x); ys.push(a.pos.y); zs.push(a.pos.z);
              del(a);
            }
            atoms.delete(); del(res);
          }
          residues.delete(); del(chain);
        }
        chains.delete(); del(model);
      }
      models.delete();
    } catch {
      // skip this sub-selection; other parts may still contribute atoms
    } finally {
      del(sel);
    }
  }

  const n = xs.length;
  if (n === 0) return null;
  const cx = xs.reduce((s, v) => s + v, 0) / n;
  const cy = ys.reduce((s, v) => s + v, 0) / n;
  const cz = zs.reduce((s, v) => s + v, 0) / n;
  let r = 0;
  for (let i = 0; i < n; i++) {
    const d = Math.hypot(xs[i] - cx, ys[i] - cy, zs[i] - cz);
    if (d > r) r = d;
  }
  return { centre: [cx, cy, cz], radius: r };
}

/**
 * Resolve the molecule a view directive (centre/slab) acts on. With an explicit
 * `file`, look it up. Without one, default to the sole loaded molecule — the
 * common "only one structure open" case — and report an error otherwise (none
 * loaded, or ambiguous with several). `ref` is a display string for logging.
 */
function resolveViewMolecule(
  file: string | undefined,
  fileBindings: Map<string, moorhen.Molecule>,
): { mol?: moorhen.Molecule; ref: string; error?: string } {
  if (file !== undefined) {
    const mol = fileBindings.get(file);
    return mol
      ? { mol, ref: file }
      : { ref: file, error: `file "${file}" not bound to a loaded molecule` };
  }
  if (fileBindings.size === 1) {
    return { mol: [...fileBindings.values()][0], ref: "(sole molecule)" };
  }
  return {
    ref: "(unspecified)",
    error:
      fileBindings.size === 0
        ? "no file specified and no molecule loaded"
        : `no file specified but ${fileBindings.size} molecules loaded — add a file:`,
  };
}

/**
 * Apply a scene to the currently-loaded molecules.
 *
 * Returns a SceneResolveResult describing what was applied and what
 * couldn't be resolved. Throws only on programmer errors; missing
 * structures and domain clamping are reported in the result, not raised.
 */
export async function applyScene(ctx: ResolveCtx): Promise<SceneResolveResult> {
  const { scene, molecules, dispatch, fetcher, dictionaryFetcher, dictionaryLoader, mapFetcher, mapMasker } = ctx;
  const progress = (p: SceneProgress) => {
    try {
      ctx.onProgress?.(p);
    } catch (e) {
      console.warn("[scene] progress callback failed:", e);
    }
  };
  const maps = ctx.maps ?? [];
  const result: SceneResolveResult = {
    unresolvedFiles: [],
    log: [],
    applied: [],
  };

  const policy = scene.resolver?.onMissingResidues ?? "clamp-and-log";

  // Split file refs by kind. Dictionaries are fetched and loaded
  // GLOBALLY first, so coords containing those monomers parse correctly
  // when they're loaded immediately after. Per-element re-association
  // (the scoping step) happens later, once coord molNos are known.
  const allFiles = scene.files ?? [];
  const dictRefs = allFiles.filter((f) => f.kind === "dictionary");
  // Coordinate files only. mtz/map files are reflection/density data with no
  // atoms — they're loaded by the map path (2.4a/b), NOT as molecules, so they
  // must be excluded here or they'd get a spurious molecule card. `kind`
  // defaults to "coordinates" when omitted.
  const coordRefs = allFiles.filter(
    (f) => f.kind !== "dictionary" && f.kind !== "mtz" && f.kind !== "map",
  );

  // 1a. Fetch dictionary text, keyed by name. Only unscoped dictionaries are
  //     loaded globally; an element's own are attached to its molecule (at
  //     load in 1b, or in 1c for a molecule that was already loaded).
  const dictScopes = planDictionaryScopes(scene);
  const dictTexts = new Map<string, string>();
  for (const [i, fr] of dictRefs.entries()) {
    progress({ phase: "dictionaries", done: i, total: dictRefs.length, name: fr.name });
    if (!dictionaryFetcher || !dictionaryLoader) {
      result.unresolvedFiles.push(fr.name);
      continue;
    }
    if (!isFetchable(fr)) {
      result.unresolvedFiles.push(fr.name);
      continue;
    }
    try {
      const text = await dictionaryFetcher(fr);
      if (!text) {
        result.unresolvedFiles.push(fr.name);
        continue;
      }
      dictTexts.set(fr.name, text);
      // Global association: imol = -999999 (Coot's "any" sentinel).
      // Coots parses every `data_comp_*` block in a single call, so
      // multi-comp dicts are handled in one shot.
      if (dictScopes.global.has(fr.name)) await dictionaryLoader(text, -999999);
    } catch (e) {
      console.warn(`[scene] dictionary fetch failed for ${fr.name}:`, e);
      result.unresolvedFiles.push(fr.name);
    }
  }

  // 1b. Match coord scene files to loaded molecules. For any file that
  //     doesn't match, fall back to the fetcher (if provided + ref is
  //     fetchable). Newly-fetched molecules are accumulated into a
  //     local list so later files can also bind against them.
  const livePool: moorhen.Molecule[] = [...molecules];
  const fileBindings = new Map<string, moorhen.Molecule>();
  // Files the scene styles itself. Their loader-default ribbon + ligands
  // would be hidden again in step 3, so the fetcher is told not to draw
  // them at all (see SceneFileFetcher).
  const styledFiles = new Set((scene.elements ?? []).map((e) => e.file));
  for (const [i, fr] of coordRefs.entries()) {
    progress({ phase: "structures", done: i, total: coordRefs.length, name: fr.name });
    const existing = matchOneFile(fr, livePool);
    if (existing) {
      fileBindings.set(fr.name, existing);
      continue;
    }
    if (fetcher && isFetchable(fr)) {
      try {
        const dictRefByName = new Map(dictRefs.map((d) => [d.name, d]));
        const fetched = await fetcher(fr, {
          defaultRepresentations: !styledFiles.has(fr.name),
          dictionaries: (dictScopes.byFile.get(fr.name) ?? [])
            .filter((name) => dictTexts.has(name))
            .map((name) => ({
              text: dictTexts.get(name) as string,
              fileId: dictRefByName.get(name)?.fileId,
              projectId: dictRefByName.get(name)?.projectId,
            })),
        });
        if (fetched) {
          livePool.push(fetched);
          fileBindings.set(fr.name, fetched);
          continue;
        }
      } catch (e) {
        console.warn(`[scene] fetch failed for ${fr.name}:`, e);
      }
    }
    result.unresolvedFiles.push(fr.name);
  }

  // 1c. Scope dictionaries to specific molecules. Re-association overrides
  //     the earlier global load for the named molecule, so two molecules
  //     with same-named ligands can carry different chemistry. Order:
  //     globalDictionaries first (apply to every coord molecule), then
  //     per-element dictionaries (which take precedence on their molecule
  //     because they're loaded last).
  if (dictionaryLoader) {
    const globalDictNames = scene.globalDictionaries ?? [];
    for (const dictName of globalDictNames) {
      const text = dictTexts.get(dictName);
      if (!text) continue; // unresolved noted above
      for (const mol of fileBindings.values()) {
        if (mol.molNo === undefined || mol.molNo === null) continue;
        try {
          await dictionaryLoader(text, mol.molNo);
        } catch (e) {
          console.warn(`[scene] global dict ${dictName} failed on molNo ${mol.molNo}:`, e);
        }
      }
    }
    const moleculesNeedingRedraw = new Set<moorhen.Molecule>();
    for (const element of scene.elements ?? []) {
      const elDicts = element.dictionaries ?? [];
      if (elDicts.length === 0) continue;
      const mol = fileBindings.get(element.file);
      if (!mol || mol.molNo === undefined || mol.molNo === null) continue;
      for (const dictName of elDicts) {
        const text = dictTexts.get(dictName);
        if (!text) continue;
        try {
          await dictionaryLoader(text, mol.molNo);
          moleculesNeedingRedraw.add(mol);
        } catch (e) {
          console.warn(`[scene] dict ${dictName} failed on ${element.file}:`, e);
        }
      }
    }
    // Redraw molecules that got per-element dict re-associations, so
    // bond rendering picks up the new geometry before reps are applied.
    for (const mol of moleculesNeedingRedraw) {
      try {
        mol.setAtomsDirty(true);
        await mol.redraw();
      } catch (e) {
        console.warn(`[scene] redraw after dict scope failed on ${mol.name}:`, e);
      }
    }
  }

  // 2. Run superpositions before rendering. The view's camera is meaningless
  //    against un-aligned coords, so any saved quaternion expects this
  //    step to have happened. Each entry mutates the *moving* molecule's
  //    display transform in place; the reference is untouched.
  for (const sp of scene.superpose ?? []) {
    const target = sp.method === "matrix" ? sp.fitted?.onto ?? "(matrix)" : sp.onto;
    const domain = `superpose ${sp.move}→${target}`;
    const mov = fileBindings.get(sp.move);
    if (!mov) {
      result.log.push({
        file: sp.move,
        domain,
        message: `cannot superpose: file "${sp.move}" not bound`,
      });
      continue;
    }
    // A matrix carries its own transform, so only the moving molecule need
    // be loaded; ssm and lsq ask coot to derive one and need the reference.
    let ref: moorhen.Molecule | undefined;
    if (sp.method !== "matrix") {
      ref = fileBindings.get(sp.onto);
      if (!ref) {
        result.log.push({
          file: sp.onto,
          domain,
          message: `cannot superpose: file "${sp.onto}" not bound`,
        });
        continue;
      }
      if (ref.molNo === undefined || ref.molNo === null) {
        result.log.push({
          file: sp.onto,
          domain,
          message: `reference molecule has no molNo yet; skipped`,
        });
        continue;
      }
    }
    try {
      const note = await runSuperpose(sp, mov, ref);
      if (note) result.log.push({ file: sp.move, domain, message: note });
    } catch (e) {
      console.warn(`[scene] superpose failed (${sp.method} ${sp.move}→${target}):`, e);
      result.log.push({
        file: sp.move,
        domain,
        message: `${sp.method} superpose failed: ${e instanceof Error ? e.message : "unknown error"}`,
      });
    }
  }

  // 3. Apply each element to its bound molecule.
  const elements = scene.elements ?? [];
  for (const [i, element] of elements.entries()) {
    progress({ phase: "representations", done: i, total: elements.length, name: element.file });
    const mol = fileBindings.get(element.file);
    if (!mol) continue; // already noted in unresolvedFiles

    // Clear all existing custom representations on this molecule so the
    // scene fully controls the look. Built-in style toggles aren't custom
    // reps so this is non-destructive for things like default ribbons
    // added by the loader. Symmetrically tell the Redux store so the
    // Moorhen Models drawer drops them from its "Custom representations"
    // list.
    try {
      for (const rep of mol.representations ?? []) {
        if (rep.isCustom) {
          await mol.removeRepresentation(rep.uniqueId);
          dispatch(removeCustomRepresentation(rep));
        }
      }
    } catch (e) {
      console.warn(`[scene] failed to clear representations on ${mol.name}:`, e);
    }

    const reps = element.representations ?? [];

    // The scene fully owns the look of any molecule it touches: hide
    // every loader-default (non-custom) representation so only what the
    // scene asks for is drawn. Without this, every molecule that has a
    // scene element but no CRs/MolecularSurface in it (e.g. a fragment
    // showing only `style: ligands`) keeps its loader-default ribbon
    // visible — producing one ghost ribbon per loaded molecule.
    //
    // A molecule the scene itself fetched (step 1b) arrives with no
    // defaults, so this only does work for molecules that were already in
    // the view. We hide rather than remove so the panel's built-in B/R/S
    // toggles can bring them back if the user wants (Moorhen's show()
    // creates the representation when none exists, so the toggles work on
    // a default-free molecule too).
    try {
      for (const rep of mol.representations ?? []) {
        if (!rep.isCustom && rep.visible) {
          rep.hide();
        }
      }
    } catch (e) {
      console.warn(`[scene] failed to hide overshadowed defaults on ${mol.name}:`, e);
    }

    let added = 0;
    for (const rep of reps) {
      const ok = await applyRepresentation({
        molecule: mol,
        rep,
        domains: scene.domains ?? [],
        fileName: element.file,
        log: result.log,
        policy,
        dispatch,
        elementColour: element.colour,
      });
      if (ok) added++;
    }
    result.applied.push({
      file: element.file,
      molNo: mol.molNo ?? -1,
      representations: added,
    });
  }

  // 2.5 Maps. For each scene.maps entry: bind to a loaded map if one
  //     matches the file ref; otherwise fetch+load via mapFetcher.
  //     Then dispatch contour/colour/style/visibility updates, and
  //     promote the named activeMap (if any).
  const liveMapPool: moorhen.Map[] = [...maps];
  const mapBindings = new Map<string, moorhen.Map>();
  // Outputs of maskMaps[] recipes, keyed by their `name`. Referenced by
  // maps[].from (to render) and by later maskMaps[].map (to chain).
  const maskOutputs = new Map<string, moorhen.Map>();

  // Load (or match) the map backing a files[] map/mtz entry. `sceneMap` is
  // passed to the fetcher for column hints when the render entry is known;
  // mask sources have none, so it's optional. Logs + returns null on failure.
  const loadMapForFile = async (
    fileName: string,
    domain: string,
    sceneMap?: SceneMap,
  ): Promise<moorhen.Map | null> => {
    const fileRef = (scene.files ?? []).find((f) => f.name === fileName);
    if (!fileRef) {
      result.log.push({ file: fileName, domain, message: `references unknown file "${fileName}"` });
      return null;
    }
    const existing = matchOneMap(fileRef, liveMapPool);
    if (existing) return existing;
    if (mapFetcher && isFetchable(fileRef)) {
      try {
        const fetched = await mapFetcher(fileRef, sceneMap ?? { name: fileName, file: fileName });
        if (fetched) {
          liveMapPool.push(fetched);
          return fetched;
        }
        // Fetch was attempted (ref IS fetchable) but the fetcher returned null —
        // the download itself failed (e.g. the file endpoint 404'd). Distinct
        // from "not fetchable"; say so, or this reads as a ref-shape problem.
        result.log.push({
          file: fileName, domain,
          message: "map fetch returned null — the file download failed (missing file, proxy, or auth?)",
        });
        return null;
      } catch (e) {
        result.log.push({
          file: fileName, domain,
          message: `MTZ fetch failed: ${e instanceof Error ? e.message : "unknown"}`,
        });
        return null;
      }
    }
    result.log.push({
      file: fileName, domain,
      message: mapFetcher
        ? "no matching loaded map and ref carries no fetchable source (need fileId, url, pdb, job+param, or bundle)"
        : "no matching loaded map (no mapFetcher provided)",
    });
    return null;
  };

  // The map steps run in dependency order:
  //   (a) bind + style file-backed maps[]  — a mask source may be one of these
  //   (b) apply maskMaps[]                  — source resolves against (a), prior
  //                                           masks, or a files[] fallback
  //   (c) bind + style from: maps[]         — these render a mask output
  // Splitting maps[] into (a) and (c) lets `maskMaps.map` name a maps[] entry
  // (which carries the mtz column spec) rather than only a bare files[] name.

  // 2.4a File-backed maps.
  const fileMaps = (scene.maps ?? []).filter((m) => m.file != null);
  for (const [i, sceneMap] of fileMaps.entries()) {
    if (sceneMap.file == null) continue; // from: maps handled in 2.4c
    progress({ phase: "maps", done: i, total: fileMaps.length, name: sceneMap.name });
    const domain = `map ${sceneMap.name}`;
    const map = await loadMapForFile(sceneMap.file, domain, sceneMap);
    if (!map) continue; // loadMapForFile logged the reason
    mapBindings.set(sceneMap.name, map);
    await settleNewMap();
    applyMapState(map, sceneMap, dispatch);
    await redrawMap(map, sceneMap, domain, result);
  }

  // 2.4b maskMaps. Source resolves against, in order: a bound maps[] entry (by
  //     name — carries columns), an earlier mask output (chaining), or a bare
  //     files[] map/mtz (loaded columnless as a fallback). The schema keeps mask
  //     chains earlier-only, so this forward pass resolves every chain.
  for (const mm of scene.maskMaps ?? []) {
    const domain = `maskMaps ${mm.name}`;
    if (!mapMasker) {
      result.log.push({ file: "", domain, message: "mask dropped: no mapMasker provided" });
      continue;
    }
    const sourceMap =
      mapBindings.get(mm.map) ??
      maskOutputs.get(mm.map) ??
      (await loadMapForFile(mm.map, domain));
    if (!sourceMap) {
      // loadMapForFile logs the files[] case; add context for the common
      // mistake of naming something that isn't a resolvable source at all.
      if (!(scene.files ?? []).some((f) => f.name === mm.map)) {
        result.log.push({
          file: "", domain,
          message: `mask source "${mm.map}" is not a bound map, an earlier mask, or a files[] entry`,
        });
      }
      continue;
    }
    const model = fileBindings.get(mm.model);
    if (!model) {
      result.log.push({ file: mm.model, domain, message: `mask model "${mm.model}" not bound to a molecule` });
      continue;
    }
    try {
      // Translate scene intent → Coot's `invert` (mask_map_by_atom_selection):
      // Coot invert=true zeros density WHERE ATOMS ARE NOT → keeps density near
      // the selection. invert=false zeros density AT the atoms → carves a hole.
      // Our `keep` names the intent; default "inside" = the usual "density for
      // my selection" figure. See MaskMap.keep in lib/scene/core.ts.
      const keep = mm.keep ?? "inside";
      const masked = await mapMasker({
        sourceMap,
        model,
        selection: mm.selection ?? "/*/*/*/*",
        radius: mm.radius,
        invert: keep === "inside",
        name: mm.name,
      });
      if (!masked) {
        result.log.push({ file: "", domain, message: "masking returned no map (Coot failure)" });
        continue;
      }
      liveMapPool.push(masked);
      maskOutputs.set(mm.name, masked);
    } catch (e) {
      result.log.push({
        file: "", domain,
        message: `masking failed: ${e instanceof Error ? e.message : "unknown error"}`,
      });
    }
  }

  // 2.4c from: maps — render a mask output.
  for (const sceneMap of scene.maps ?? []) {
    if (sceneMap.from == null) continue; // file: maps handled in 2.4a
    const domain = `map ${sceneMap.name}`;
    const map = maskOutputs.get(sceneMap.from) ?? null;
    if (!map) {
      result.log.push({
        file: "", domain,
        message: `from: mask output "${sceneMap.from}" was not produced (its recipe failed or was dropped)`,
      });
      continue;
    }
    mapBindings.set(sceneMap.name, map);
    await settleNewMap();
    applyMapState(map, sceneMap, dispatch);
    await redrawMap(map, sceneMap, domain, result);
  }
  if (scene.activeMap) {
    const active = mapBindings.get(scene.activeMap);
    if (active) {
      dispatch(setActiveMap(active));
    } else {
      result.log.push({
        file: "",
        domain: `activeMap ${scene.activeMap}`,
        message: `activeMap "${scene.activeMap}" not bound to any loaded map`,
      });
    }
  }

  // 3. Camera. Mirror PasteViewLinkField exactly so behaviour matches.
  if (scene.view) {
    // Camera target — where the view points. `centre` centres on a selection's
    // centroid; `origin` is an explicit point. This is the ONLY thing that moves
    // the camera; the slab below is independent (z-depth only).
    if (scene.view.centre) {
      const { selection } = scene.view.centre;
      const cid = selection ?? "/*/*/*/*";
      const { mol, ref, error } = resolveViewMolecule(scene.view.centre.file, fileBindings);
      if (error || !mol) {
        result.log.push({
          file: ref,
          domain: "view.centre",
          message: `cannot centre: ${error}`,
        });
      } else if (cid.includes("||")) {
        // mol.centreOn feeds gemmi a single CID; for a "||"-union compute the
        // centroid ourselves and set the origin to it. Moorhen's origin is the
        // translation that brings a point to screen centre — i.e. the NEGATIVE of
        // the coordinates (see centreOnGemmiAtoms, which returns -centroid). Our
        // sphere.centre is the raw centroid, so negate it; otherwise the camera
        // jumps to the point reflected through the molecule origin.
        const sphere = selectionBoundingSphere(mol, cid);
        if (sphere) {
          const [cx, cy, cz] = sphere.centre;
          dispatch(setOrigin([-cx, -cy, -cz]));
        } else {
          result.log.push({
            file: ref,
            domain: "view.centre",
            message: `centre: selection "${cid}" matched no atoms (or gemmi unavailable)`,
          });
        }
      } else {
        try {
          await mol.centreOn(cid, false, false); // no animate, don't touch zoom
        } catch (e) {
          result.log.push({
            file: ref,
            domain: "view.centre",
            message: `centre on "${cid}" failed: ${e instanceof Error ? e.message : "unknown error"}`,
          });
        }
      }
    } else if (scene.view.origin) {
      dispatch(setOrigin(scene.view.origin));
    }

    // Slab: a z-depth clip/fog window ONLY (see the clip block below). It sizes
    // the depth to the selection's bounding radius but does NOT move the camera —
    // the clip brackets the current origin in depth, so a slab only "contains"
    // its selection when `centre` has put the origin on that selection. centre
    // and slab are independent and both settable; pair them to frame a selection.
    let slabDepth: number | undefined;
    if (scene.view.slab) {
      const { selection, pad } = scene.view.slab;
      const cid = selection ?? "/*/*/*/*";
      const { mol, ref, error } = resolveViewMolecule(scene.view.slab.file, fileBindings);
      if (error || !mol) {
        result.log.push({
          file: ref, domain: "view.slab",
          message: `cannot slab: ${error}`,
        });
      } else {
        const sphere = selectionBoundingSphere(mol, cid);
        if (!sphere) {
          result.log.push({
            file: ref, domain: "view.slab",
            message: `slab: selection "${cid}" matched no atoms (or gemmi unavailable)`,
          });
        } else {
          slabDepth = sphere.radius + (pad ?? 0);
        }
      }
    }
    if (scene.view.quat) dispatch(setQuat(scene.view.quat));
    if (scene.view.zoom !== undefined) dispatch(setZoom(scene.view.zoom));

    // Clip & fog. Coot derives both from zoom and a shared pair of field depths
    // (Å in front of / behind the centre, default 8/21) and recomputes them on
    // zoom UNLESS auto-clip / auto-fog are off (one flag, `resetClippingFogging`,
    // until Moorhen 1.2 split it in two; a scene still treats them as one). So a
    // scene that sets clip/fog also pins both flags, and `clip` gives
    // intent-level control over the depths.
    // Clip/fog precedence (broad → fine, design doc §11): a `slab` (absolute
    // world-Å bounding-sphere bracket) or `clip: {front,back}` (zoom-scaled field
    // depths) sets the broad bracket; explicit clipStart/End/fogStart/End then
    // override per-plane (finest wins). So `slab` + an explicit `fogEnd` keeps the
    // slab's other three planes and overrides only the back fog plane.
    const zoom = scene.view.zoom ?? ctx.glRef?.zoom ?? 1;
    const fco = ctx.glRef?.fogClipOffset ?? 250;
    const planes = resolveClipFogPlanes(scene.view, slabDepth, zoom, fco);
    if (planes.clipStart !== undefined) dispatch(setClipStart(planes.clipStart));
    if (planes.clipEnd !== undefined) dispatch(setClipEnd(planes.clipEnd));
    if (planes.fogStart !== undefined) dispatch(setFogStart(planes.fogStart));
    if (planes.fogEnd !== undefined) dispatch(setFogEnd(planes.fogEnd));
    // Moorhen keeps a switch beside each pair of planes (doClip, doFog), and
    // its "General" preset ships with clipping off: planes set while the
    // switch is off change nothing on screen (applySlabToRenderer reads the
    // switch first). A scene that asks for a depth window means it, so the
    // switch goes on with the planes; the auto flags go off so Moorhen does
    // not recompute them from the zoom a moment later.
    if (planes.clipStart !== undefined || planes.clipEnd !== undefined) dispatch(setDoClip(true));
    if (planes.fogStart !== undefined || planes.fogEnd !== undefined) dispatch(setDoFog(true));
    if (planes.reset !== undefined) {
      dispatch(setAutoClip(planes.reset));
      dispatch(setAutoFog(planes.reset));
    }

    if (scene.view.background) {
      const rgba = hexToRgba01(scene.view.background);
      if (rgba) dispatch(setBackgroundColor(rgba));
    }
  }

  // 4. Annotations: labels and lines drawn through Moorhen's vectors store,
  //    spheres and discs through its 3D objects store. The previous scene's
  //    are replaced, never accumulated: they are scene-level, like the
  //    camera, and a stale banner over a new scene would read as a statement
  //    about it. Vectors and objects Moorhen or the user made are not touched
  //    (the id prefix and the tag are ours alone). Anchored points resolve
  //    after the superposition above, so a label follows the molecule it
  //    names.
  dispatch(removeVectorsMatchingIDString(ANNOTATION_VECTOR_PREFIX));
  dispatch(removeObjectsByTag(ANNOTATION_OBJECT_TAGS));
  if (scene.annotations?.length) {
    const resolvePoint = (pt: ScenePoint, path: string): [number, number, number] | null => {
      if (Array.isArray(pt)) return pt;
      const { mol, error } = resolveViewMolecule(pt.file, fileBindings);
      if (error || !mol) {
        result.log.push({ file: pt.file ?? "", domain: path, message: `cannot anchor: ${error}` });
        return null;
      }
      const cid = pt.selection ?? "/*/*/*/*";
      const sphere = selectionBoundingSphere(mol, cid);
      if (!sphere) {
        result.log.push({
          file: pt.file ?? "", domain: path,
          message: `anchor: selection "${cid}" matched no atoms (or gemmi unavailable)`,
        });
        return null;
      }
      return sphere.centre;
    };
    const { vectors, objects } = annotationsToDrawables(scene.annotations, resolvePoint);
    if (vectors.length) dispatch(addVectors(vectors));
    objects.forEach((obj) => dispatch(addObject(obj)));
  }

  // Scene-level render hints (lighting + effects). Advisory; applied once.
  if (scene.hints) applyHints(scene.hints, dispatch);

  dispatch(setRequestDrawScene(true));

  return result;
}

// --------------------------------------------------------------------------
// Annotations → Moorhen vectors and 3D objects
// --------------------------------------------------------------------------

/**
 * uniqueId prefix stamped on every vector and 3D object the resolver makes
 * from a scene's `annotations`: `<prefix>:<index>` for the drawable that
 * carries the annotation, `<prefix>:<index>#label` for a sphere's or disc's
 * banner. A re-apply replaces them and the lifter orders by the index. It
 * contains `__TAG`, which Moorhen's own Vectors dialog filters out of the
 * list it offers for editing: these belong to the scene, not to the user.
 */
export const ANNOTATION_VECTOR_PREFIX = "__TAG_SCENE_ANNOTATION";

/** First customTags entry on a scene-made vector. The second is
 *  `JSON.stringify({ authored, lowered })`: the annotation as written and the
 *  same with every point lowered to [x, y, z], for the lifter. */
export const ANNOTATION_TAG = "ccp4i2-scene-annotation";

/** Tags on every 3D object the resolver makes. `source` is what a re-apply
 *  and the campaign page clear by (`removeObjectsByTag`); the lifter reads
 *  the same `{ authored, lowered }` stamp from the `annotation` tag. */
export const ANNOTATION_OBJECT_TAGS: Record<string, string> = { source: ANNOTATION_TAG };
const ANNOTATION_STAMP_TAG = "annotation";

const ANNOTATION_DEFAULT_COLOUR = "#f2c14e";
const LINE_DEFAULT_RADIUS = 0.1;
const DISC_DEFAULT_THICKNESS = 0.3;
/** A label is a zero-length vector: nothing drawn but its banner. The radius
 *  must be truthy or Moorhen substitutes its 0.07 default. */
const LABEL_STEM_RADIUS = 0.001;

/** The subset of Moorhen's MoorhenVector (store/vectorsSlice) the resolver
 *  fills. Spelled out here because the package exports the slice's actions,
 *  not its types, under a stable path. */
export interface SceneVector {
  coordsMode: "points";
  labelMode: "none" | "start" | "end" | "middle";
  labelText: string;
  drawMode: "cylinder" | "dashedcylinder";
  arrowMode: "none" | "start" | "end" | "both";
  xFrom: number; yFrom: number; zFrom: number;
  xTo: number; yTo: number; zTo: number;
  cidFrom: string; cidTo: string;
  molFromUniqueId: string; molToUniqueId: string;
  uniqueId: string;
  vectorColour: { r: number; g: number; b: number };
  textColour: { r: number; g: number; b: number };
  radius?: number;
  labelFontSize?: number;
  customTags?: string[];
}

/** The 3D objects (store/threeDObjectsSlice) the resolver makes: a sphere
 *  for a sphere, a cylinder for a disc (a coin of the authored thickness). */
export type SceneObject = SphereObject | CylinderObject;

export interface SceneDrawables {
  vectors: SceneVector[];
  objects: SceneObject[];
}

/** Parse #rrggbb / #rrggbbaa into the {r,g,b} 0-1 shape Moorhen's vectors
 *  and 3D objects want (maps are different: hexToRgb255). */
function hexToRgb01(hex: string): { r: number; g: number; b: number } | null {
  const m = /^#([0-9a-fA-F]{2})([0-9a-fA-F]{2})([0-9a-fA-F]{2})(?:[0-9a-fA-F]{2})?$/.exec(hex);
  if (!m) return null;
  return { r: parseInt(m[1], 16) / 255, g: parseInt(m[2], 16) / 255, b: parseInt(m[3], 16) / 255 };
}

function hexToRgb01Or(hex: string | undefined, fallback: string): { r: number; g: number; b: number } {
  const rgb = hexToRgb01(hex ?? fallback) ?? hexToRgb01(fallback)!;
  return { r: Math.round(rgb.r * 255), g: Math.round(rgb.g * 255), b: Math.round(rgb.b * 255) };
}

/** An object colour is `#rrggbbaa`; a scene colour is `#rrggbb`, opaque. */
function objectColour(hex: string | undefined, fallback: string): string {
  const valid = hex !== undefined && hexToRgb01(hex) !== null ? hex : fallback;
  return `${valid.toLowerCase()}ff`;
}

type Xyz = [number, number, number];

/** `annotation` with every point lowered to coordinates: what the lifter
 *  falls back to when the anchors' files are not in the lifted scene. */
function lowerAnnotation(a: SceneAnnotation, points: Record<string, Xyz>): SceneAnnotation {
  if (a.kind === "line") return { ...a, from: points.from, to: points.to };
  return { ...a, at: points.at };
}

/**
 * Turn a scene's `annotations` into Moorhen vectors (points mode) and 3D
 * objects. `resolvePoint` lowers a point to coordinates, or returns null
 * (having logged why) to drop the annotation. Pure apart from that callback,
 * so it is unit-testable: the geometry rules live here, the store and gemmi
 * do not.
 *
 *  - label:  a zero-length vector whose banner sits at the point.
 *  - line:   a cylinder (dashed if asked) with optional arrowheads and banner.
 *  - sphere: a sphere object at the point. A banner is a zero-length vector
 *            at its centre.
 *  - disc:   a cylinder object of the disc's radius, `thickness` long,
 *            centred on the point along `normal`. A banner is a zero-length
 *            vector on its +normal face.
 *
 * The drawable that carries the annotation (the vector, the sphere, the
 * cylinder) is stamped for the lifter; a banner vector is not, so a sphere
 * or disc lifts once. Both carry the index in their uniqueId, so the lifter
 * can restore the authored order across the two stores.
 */
export function annotationsToDrawables(
  annotations: SceneAnnotation[],
  resolvePoint: (pt: ScenePoint, path: string) => Xyz | null,
): SceneDrawables {
  const vectors: SceneVector[] = [];
  const objects: SceneObject[] = [];
  annotations.forEach((a, i) => {
    const path = `annotations[${i}]`;
    const uniqueId = `${ANNOTATION_VECTOR_PREFIX}:${i}`;
    const colour = hexToRgb01Or(a.colour, ANNOTATION_DEFAULT_COLOUR);
    const textColour = hexToRgb01Or(
      a.kind === "label" ? a.colour : a.textColour ?? a.colour,
      ANNOTATION_DEFAULT_COLOUR,
    );
    const base = {
      coordsMode: "points" as const,
      cidFrom: "", cidTo: "", molFromUniqueId: "", molToUniqueId: "",
      uniqueId,
      vectorColour: colour,
      textColour,
      ...(a.fontSize !== undefined ? { labelFontSize: a.fontSize } : {}),
    };
    const stamp = (points: Record<string, Xyz>) =>
      JSON.stringify({ authored: a, lowered: lowerAnnotation(a, points) });
    /** A banner at a point: the label vector a sphere or disc hangs its text on. */
    const banner = (at: Xyz, text: string): SceneVector => ({
      ...base,
      uniqueId: `${uniqueId}#label`,
      labelMode: "end", labelText: text,
      drawMode: "cylinder", arrowMode: "none", radius: LABEL_STEM_RADIUS,
      xFrom: at[0], yFrom: at[1], zFrom: at[2], xTo: at[0], yTo: at[1], zTo: at[2],
    });
    const objectBase = {
      uniqueId,
      colour: objectColour(a.colour, ANNOTATION_DEFAULT_COLOUR),
      wireframe: false,
      // The geometry follows from the scene: editing it in place would only
      // put the two out of step. Deleting stays allowed.
      locked: true,
    };

    if (a.kind === "label") {
      const at = resolvePoint(a.at, `${path}.at`);
      if (!at) return;
      vectors.push({
        ...base,
        labelMode: "end", labelText: a.text,
        drawMode: "cylinder", arrowMode: "none", radius: LABEL_STEM_RADIUS,
        xFrom: at[0], yFrom: at[1], zFrom: at[2], xTo: at[0], yTo: at[1], zTo: at[2],
        customTags: [ANNOTATION_TAG, stamp({ at })],
      });
      return;
    }

    if (a.kind === "line") {
      const from = resolvePoint(a.from, `${path}.from`);
      const to = resolvePoint(a.to, `${path}.to`);
      if (!from || !to) return;
      vectors.push({
        ...base,
        labelMode: a.text ? a.textAt ?? "middle" : "none",
        labelText: a.text ?? "",
        drawMode: a.dashed ? "dashedcylinder" : "cylinder",
        arrowMode: a.arrows ?? "none",
        radius: a.radius ?? LINE_DEFAULT_RADIUS,
        xFrom: from[0], yFrom: from[1], zFrom: from[2], xTo: to[0], yTo: to[1], zTo: to[2],
        customTags: [ANNOTATION_TAG, stamp({ from, to })],
      });
      return;
    }

    if (a.kind === "sphere") {
      const at = resolvePoint(a.at, `${path}.at`);
      if (!at) return;
      objects.push({
        ...objectBase,
        type: "sphere",
        origin: at,
        radius: a.radius,
        tags: { ...ANNOTATION_OBJECT_TAGS, [ANNOTATION_STAMP_TAG]: stamp({ at }) },
      });
      if (a.text) vectors.push(banner(at, a.text));
      return;
    }

    // disc
    const at = resolvePoint(a.at, `${path}.at`);
    if (!at) return;
    const n0 = a.normal ?? [0, 0, 1];
    const len = Math.hypot(n0[0], n0[1], n0[2]);
    const n: Xyz = len > 0 ? [n0[0] / len, n0[1] / len, n0[2] / len] : [0, 0, 1];
    const half = (a.thickness ?? DISC_DEFAULT_THICKNESS) / 2;
    const face: Xyz = [at[0] + n[0] * half, at[1] + n[1] * half, at[2] + n[2] * half];
    objects.push({
      ...objectBase,
      type: "cylinder",
      origin: [at[0] - n[0] * half, at[1] - n[1] * half, at[2] - n[2] * half],
      end: face,
      radius: a.radius,
      tags: { ...ANNOTATION_OBJECT_TAGS, [ANNOTATION_STAMP_TAG]: stamp({ at }) },
    });
    if (a.text) vectors.push(banner(face, a.text));
  });
  return { vectors, objects };
}

/** The index in a scene-made drawable's uniqueId (`<prefix>:<i>` or
 *  `<prefix>:<i>#label`), or null for an id that is not the scene's. */
export function annotationIndexOf(uniqueId: string | undefined): number | null {
  if (!uniqueId?.startsWith(`${ANNOTATION_VECTOR_PREFIX}:`)) return null;
  const n = Number.parseInt(uniqueId.slice(ANNOTATION_VECTOR_PREFIX.length + 1), 10);
  return Number.isFinite(n) ? n : null;
}

function parseStamp(text: string | undefined): { authored: SceneAnnotation; lowered: SceneAnnotation } | null {
  if (!text) return null;
  try {
    const parsed = JSON.parse(text) as { authored?: SceneAnnotation; lowered?: SceneAnnotation };
    if (!parsed.authored || !parsed.lowered) return null;
    return { authored: parsed.authored, lowered: parsed.lowered };
  } catch {
    return null;
  }
}

/**
 * Read the annotation a scene-made vector was built from. Returns null for a
 * vector that is not ours (no stamp), a banner vector (which belongs to an
 * object's annotation), or one whose stamp does not parse.
 */
export function annotationFromVector(vec: {
  uniqueId?: string;
  customTags?: string[];
}): { authored: SceneAnnotation; lowered: SceneAnnotation } | null {
  if (!vec.uniqueId?.startsWith(ANNOTATION_VECTOR_PREFIX)) return null;
  const tags = vec.customTags ?? [];
  if (tags[0] !== ANNOTATION_TAG) return null;
  return parseStamp(tags[1]);
}

/**
 * Read the annotation a scene-made 3D object was built from. Returns null
 * for an object that is not ours (no `source` tag) or whose stamp does not
 * parse.
 */
export function annotationFromObject(obj: {
  uniqueId?: string;
  tags?: Record<string, string>;
}): { authored: SceneAnnotation; lowered: SceneAnnotation } | null {
  if (obj.tags?.source !== ANNOTATION_TAG) return null;
  return parseStamp(obj.tags[ANNOTATION_STAMP_TAG]);
}

// --------------------------------------------------------------------------
// File matching
// --------------------------------------------------------------------------

/**
 * True iff the resolver could ask the fetcher to load this ref on its
 * own — i.e. the ref carries enough info to know where to fetch from.
 * `relativeUrl:` alone is not fetchable here (it's an origin-relative loader
 * URL used for matching already-loaded molecules, not for standalone fetch).
 * `job+param` IS fetchable: the host fetcher resolves
 * the job number + output param to a project file via the ccp4i2 REST API
 * (jobs → files) and loads it through the same proxy URL as fileId refs.
 */
export function isFetchable(fr: SceneFileRef): boolean {
  if (fr.pdb) return true;
  if (fr.url) return true;
  // A fileId is globally unique in the ccp4i2 DB and the download URL keys on
  // it alone (/files/<fileId>/download/), so a project qualifier is NOT needed
  // to fetch. projectId/projectName are advisory context here.
  if (fr.fileId !== undefined) return true;
  if (fr.job !== undefined && fr.param) return true;
  // A path in the project: the host fetcher loads it through the project's
  // file endpoint, the project resolved as for job+param.
  if (fr.projectPath) return true;
  // Inline dict text: trivially "fetchable" — the fetcher just returns
  // the text. Only valid on dictionary refs (validator enforces this).
  if (fr.cifText && fr.kind === "dictionary") return true;
  // Bundle ref: fetcher looks up bytes/text in an in-memory asset map.
  // Always considered fetchable; if the map doesn't have the key the
  // fetcher returns null and the resolver records it as unresolved.
  if (fr.bundle) return true;
  return false;
}

/** Match a file ref against the currently-loaded molecules. */
function matchOneFile(
  fr: SceneFileRef,
  molecules: moorhen.Molecule[],
): moorhen.Molecule | null {
  // 1. Match by ccp4i2 fileId extracted from uniqueId.
  if (fr.fileId !== undefined) {
    for (const mol of molecules) {
      const fid = extractFileIdFromUniqueId(mol.uniqueId || "");
      if (fid === fr.fileId) return mol;
    }
  }

  // 1b. Match a file loaded by its path in the project.
  if (fr.projectPath) {
    for (const mol of molecules) {
      if (extractProjectPathFromUniqueId(mol.uniqueId || "") === fr.projectPath) return mol;
    }
  }

  // 2. Match by PDB id embedded in the proxied download URL.
  //    Fetched PDB structures get uniqueId =
  //    /api/proxy/pdbe/entry-files/download/<pdbid>.cif
  if (fr.pdb) {
    const pdbLower = fr.pdb.toLowerCase();
    for (const mol of molecules) {
      const u = (mol.uniqueId || "").toLowerCase();
      if (u.includes(`/pdbe/entry-files/download/${pdbLower}`)) return mol;
    }
  }

  // 3. Match a previously-fetched bundle ref. The wrapper sets the
  //    molecule's uniqueId to `bundle:<assetPath>` so re-applying the
  //    same scene against the same loaded bundle skips the re-fetch.
  if (fr.bundle) {
    const sentinel = `bundle:${fr.bundle}`;
    for (const mol of molecules) {
      if (mol.uniqueId === sentinel) return mol;
    }
  }

  // 4. Match by URL (uniqueId is set to the loader's absolute or origin-relative URL).
  const candidates = [fr.url, fr.relativeUrl].filter(Boolean) as string[];
  for (const c of candidates) {
    for (const mol of molecules) {
      if (mol.uniqueId === c) return mol;
    }
  }

  return null;
}

/**
 * Same shape as matchOneFile but for maps. Maps are keyed by molNo via
 * extractFileIdFromUniqueId (when loaded from a ccp4i2 file), by URL,
 * or by the bundle: sentinel for re-applied bundle scenes.
 */
function matchOneMap(fr: SceneFileRef, maps: moorhen.Map[]): moorhen.Map | null {
  if (fr.fileId !== undefined) {
    for (const m of maps) {
      const fid = extractFileIdFromUniqueId(m.uniqueId || "");
      if (fid === fr.fileId) return m;
    }
  }
  if (fr.projectPath) {
    for (const m of maps) {
      if (extractProjectPathFromUniqueId(m.uniqueId || "") === fr.projectPath) return m;
    }
  }
  if (fr.bundle) {
    const sentinel = `bundle:${fr.bundle}`;
    for (const m of maps) {
      if (m.uniqueId === sentinel) return m;
    }
  }
  const candidates = [fr.url, fr.relativeUrl].filter(Boolean) as string[];
  for (const c of candidates) {
    for (const m of maps) {
      if (m.uniqueId === c) return m;
    }
  }
  return null;
}

/**
 * Apply a SceneMap's render state to a loaded map by dispatching the
 * relevant Moorhen actions. Difference maps split colour into positive
 * + negative lobes; non-difference use the single mapColours slot.
 *
 * No-op when a field is undefined — Moorhen defaults stand.
 */
/**
 * Let Moorhen's managers initialise a map that was just added. They set up
 * its contour entry in a React effect, after the add is reduced; state
 * dispatched before that effect runs is overwritten by it, which left a
 * masked map at Coot's own level and a file map without its colour in a
 * headless render. One frame is enough; a little longer costs nothing.
 */
function settleNewMap(): Promise<void> {
  return new Promise((resolve) => setTimeout(resolve, 500));
}

/**
 * Draw a map as the store now says it should look. applyMapState changes
 * the store; in the app Moorhen's managers notice and redraw, but a
 * headless render captures the frame a moment later and got the map as it
 * was first drawn: a file-backed map at its loader's level with no colour,
 * a map the masker just made at Coot's own level in black. Contouring it
 * again, then fetching its colour, is what applyMaskDefaults does for a
 * mask file; done here for every map a scene names.
 */
async function redrawMap(map: moorhen.Map, sceneMap: SceneMap, domain: string, result: SceneResolveResult): Promise<void> {
  const m = map as unknown as {
    drawMapContour?: () => Promise<void>; fetchColourAndRedraw?: () => Promise<void>; hideMapContour?: () => void;
  };
  try {
    if (sceneMap.visible === false) {
      // A hidden map (a mask's source, say) must not be contoured again:
      // drawMapContour draws whatever the visibility says.
      m.hideMapContour?.();
      return;
    }
    console.info(`[scene] redrawing map ${map.molNo} (${domain})`);
    await m.drawMapContour?.();
    await m.fetchColourAndRedraw?.();
  } catch (e) {
    result.log.push({ file: "", domain, message: `map could not be redrawn: ${e instanceof Error ? e.message : "unknown error"}` });
  }
}

function applyMapState(
  map: moorhen.Map,
  sceneMap: SceneMap,
  dispatch: Dispatch,
): void {
  const molNo = map.molNo;
  // Mask styling (incl. Coot's suggested contour level/radius) is applied by
  // applyMaskDefaults at load time in the wrapper's map fetcher; here we apply
  // only the scene's explicit overrides, for masks and ordinary maps alike.
  if (sceneMap.contourLevel !== undefined) {
    // setContourLevel's typings have drifted across Moorhen versions;
    // cast keeps the resolver compatible with the installed shape.
    dispatch(setContourLevel({ molNo, contourLevel: sceneMap.contourLevel } as never));
  }
  if (sceneMap.radius !== undefined) {
    dispatch(setMapRadius({ molNo, radius: sceneMap.radius } as never));
  }
  if (sceneMap.alpha !== undefined) {
    dispatch(setMapAlpha({ molNo, alpha: sceneMap.alpha } as never));
  }
  if (sceneMap.style) {
    dispatch(setMapStyle({ molNo, style: sceneMap.style } as never));
  }
  if (sceneMap.isDifference) {
    if (sceneMap.positiveColour) {
      const rgb = hexToRgb255(sceneMap.positiveColour);
      if (rgb) dispatch(setPositiveMapColours({ molNo, rgb } as never));
    }
    if (sceneMap.negativeColour) {
      const rgb = hexToRgb255(sceneMap.negativeColour);
      if (rgb) dispatch(setNegativeMapColours({ molNo, rgb } as never));
    }
  } else if (sceneMap.colour) {
    const rgb = hexToRgb255(sceneMap.colour);
    if (rgb) dispatch(setMapColours({ molNo, rgb } as never));
  }
  if (sceneMap.visible === false) {
    dispatch(hideMap(map as never));
  } else if (sceneMap.visible === true) {
    dispatch(showMap(map as never));
  }
}


// --------------------------------------------------------------------------
// Superposition
// --------------------------------------------------------------------------

/**
 * Apply one SceneSuperpose entry to an already-loaded molecule. Mutates
 * `mov` in place; `ref` is untouched, and not needed for a `matrix` entry.
 * Throws on coot-side errors so the caller can record them in the
 * resolver log.
 *
 * Exported for unit testing — the matrix path's argument layout is the bit
 * that must not drift (see applyMatrix).
 */
export async function runSuperpose(
  sp: SceneSuperpose,
  mov: moorhen.Molecule,
  ref?: moorhen.Molecule,
): Promise<string | void> {
  if (sp.method === "matrix") {
    return await applyMatrix(sp, mov);
  }
  if (!ref) throw new Error(`${sp.method} superpose needs the reference molecule`);
  if (sp.method === "ssm") {
    await mov.SSMSuperpose(sp.movChain, ref.molNo as number, sp.refChain, true);
    return;
  }
  // LSQ: translate the scene's matches (or chain+range shorthand) into
  // Moorhen's lskqbResidueRangeMatch shape.
  const matches = expandLsqMatches(sp);
  const residueMatches: moorhen.lskqbResidueRangeMatch[] = [];
  for (const m of matches) {
    const refMatch = RANGE_RE.exec(m.refRange);
    const movMatch = RANGE_RE.exec(m.movRange);
    if (!refMatch || !movMatch) continue; // validator caught it; defensive skip
    residueMatches.push({
      refChainId: m.refChain,
      movChainId: m.movChain,
      refResidueRange: [parseInt(refMatch[1], 10), parseInt(refMatch[2], 10)],
      movResidueRange: [parseInt(movMatch[1], 10), parseInt(movMatch[2], 10)],
    });
  }
  const matchTypeMap = { all: 0, main: 1, ca: 2 } as const;
  const matchType = matchTypeMap[sp.matchType ?? "main"];
  await mov.lsqkbSuperpose(ref.molNo as number, residueMatches, matchType, true);
}

/**
 * Apply a scene-carried transform to every atom of `mov` through coot's
 * `apply_transformation_to_atom_selection`. Two things about that call are
 * easy to get wrong:
 *
 * - Its rotation centre is separate from its translation. The scene's
 *   transform is `x' = mat.x + vec` about the origin, so the centre is
 *   (0,0,0) and the translation is `vec`. Passing a centroid as the centre
 *   and `vec` as the translation would shift the molecule twice (and coot's
 *   implementation subtracts the centre on both sides of the rotation, so a
 *   non-zero centre is wrong in a second way).
 *
 * - `n_atoms` is a validation count and coot moves NOTHING unless it equals
 *   the size of its mmdb `Select`. What that size is, we do not reliably
 *   know: `get_number_of_atoms` walks model 1 and is not it, and two
 *   hypotheses (TER pseudo-atoms raising it by one per chain; alternate
 *   conformers lowering it) each failed against real data -- a 1124-atom,
 *   one-chain, one-TER structure with five A and five B altlocs rejected
 *   both 1124 and 1125.
 *
 *   Coot's own two tests pass a single residue and a copied fragment, so the
 *   parameter has never been exercised on anything with a TER or an altloc,
 *   and its ERROR message naming the real count goes to stdout where the
 *   browser cannot read it.
 *
 *   So rather than guess a third time, probe: a small bounded set of CIDs
 *   and counts around the honest one, most likely first. Every rejected
 *   attempt is a true no-op -- coot returns 0 having touched nothing -- so
 *   this cannot double-apply, and the accepted pair is logged so the rule
 *   can be derived from one real run and this replaced by arithmetic.
 */
async function applyMatrix(
  sp: SceneSuperposeMatrix,
  mov: moorhen.Molecule,
): Promise<string | void> {
  const molNo = mov.molNo as number;
  const nAtoms = await mov.getNumberOfAtoms();
  const nChains = Math.max(1, mov.getChainNames?.().length ?? 1);

  // "//" is the whole-molecule CID coot's own test uses; "/*/*/*/*" is the
  // explicit form. Try both, because which one mmdb agrees with is part of
  // what is unknown here.
  const cids = ["//", "/*/*/*/*"];
  // Most likely first: the honest count, then one TER per chain, then the
  // altloc-suppressed counts below it. Bounded either way.
  const deltas = [0, 1, nChains, ...range(2, nChains + 2), ...range(-1, -17, -1)];

  for (const cid of cids) {
    for (const delta of dedupe(deltas)) {
      const count = nAtoms + delta;
      if (count <= 0) continue;
      const response = await mov.commandCentre.cootCommand(
        {
          command: "apply_transformation_to_atom_selection",
          returnType: "int",
          commandArgs: [molNo, cid, count, ...sp.mat, 0, 0, 0, ...sp.vec],
          changesMolecules: [molNo],
        },
        true,
      );
      const moved = response?.data?.result?.result ?? 0;
      if (moved > 0) {
        mov.setAtomsDirty(true);
        await mov.redraw();
        // Report only the surprising case: the first candidate is the one we
        // believe is right, so a note here means the belief is wrong and the
        // probe earned its keep. Goes to the resolver log, which the Scenes
        // panel shows -- the browser console is awkward to reach in Electron.
        if (delta !== 0 || cid !== cids[0]) {
          const note =
            `coot accepted cid "${cid}" with ${count} atoms ` +
            `(get_number_of_atoms said ${nAtoms}, delta ${delta >= 0 ? "+" : ""}${delta}); ` +
            `moved ${moved}`;
          console.info(`[scene] ${sp.move}: ${note}`);
          return note;
        }
        return;
      }
    }
  }
  throw new Error(
    `coot moved no atoms for ${sp.move}: no cid/count combination around ` +
    `${nAtoms} matched its atom selection`,
  );
}

/** Inclusive-exclusive integer range, for building the probe order. */
function range(from: number, to: number, step = 1): number[] {
  const out: number[] = [];
  for (let i = from; step > 0 ? i < to : i > to; i += step) out.push(i);
  return out;
}

function dedupe(xs: number[]): number[] {
  return [...new Set(xs)];
}

/**
 * Resolve an LSQ entry's matches: if the scene used the `chain`+`range`
 * shorthand, expand it into a single SceneLsqMatch with the same chain
 * and range on both sides. Otherwise use the explicit `matches` block.
 *
 * Exported for unit testing — the schema validation accepts the
 * shorthand, but the expansion logic is the bit most likely to drift.
 */
export function expandLsqMatches(sp: {
  matches?: SceneLsqMatch[];
  chain?: string;
  range?: string;
}): SceneLsqMatch[] {
  if (sp.chain && sp.range) {
    return [{
      refChain: sp.chain,
      movChain: sp.chain,
      refRange: sp.range,
      movRange: sp.range,
    }];
  }
  return sp.matches ?? [];
}

const RANGE_RE = /^(-?\d+)-(-?\d+)$/;

/**
 * Split a Coot-style multi-CID selection into single CIDs. Coot uses
 * "||" as the multi-CID separator in some APIs (rigid_body_fit,
 * copy_fragment_using_cid, etc.) — but MoorhenMoleculeRepresentation
 * does *not* split them, so the resolver has to do it before calling
 * addRepresentation, otherwise the whole "||"-joined string is treated
 * as a single (invalid) CID and silently selects nothing.
 *
 * Empty chunks (from leading/trailing/repeated "||") are dropped, and
 * each chunk is trimmed. A string with no "||" comes back as a single-
 * element array.
 */
export function splitMultiCid(cid: string): string[] {
  if (!cid.includes("||")) return [cid];
  return cid
    .split("||")
    .map((s) => s.trim())
    .filter((s) => s.length > 0);
}

/**
 * Honoured-geometry → Moorhen m2tParameters key map. Every SceneGeometry field
 * has a direct m2tParameters counterpart (all are world-space Å except vdwScale,
 * a multiplier). See MoorhenMoleculeRepresentation.m2tParameters.
 */
const GEOMETRY_TO_M2T: Record<keyof SceneGeometry, string> = {
  bondRadius: "cylindersStyleCylinderRadius",
  ballRadius: "cylindersStyleBallRadius",
  vdwScale: "ballsStyleRadiusMultiplier",
  probeRadius: "surfaceStyleProbeRadius",
  ribbonCoilThickness: "ribbonStyleCoilThickness",
  ribbonHelixWidth: "ribbonStyleHelixWidth",
  ribbonStrandWidth: "ribbonStyleStrandWidth",
  ribbonArrowWidth: "ribbonStyleArrowWidth",
  ribbonDNARNAWidth: "ribbonStyleDNARNAWidth",
};

/**
 * Merge a scene's honoured geometry onto a representation's existing
 * m2tParameters. Pure (no Moorhen instance) so it is unit-testable; the caller
 * applies the result via representation.setM2tParams + useDefaultM2tParams=false.
 */
export function geometryToM2tParams(
  geom: SceneGeometry,
  base: Record<string, unknown> = {},
): Record<string, unknown> {
  const out: Record<string, unknown> = { ...base };
  for (const key of Object.keys(GEOMETRY_TO_M2T) as (keyof SceneGeometry)[]) {
    const v = geom[key];
    if (typeof v === "number") out[GEOMETRY_TO_M2T[key]] = v;
  }
  return out;
}

/**
 * The styles Moorhen draws through coot's bond mesh rather than
 * MolecularsToTriangles (MoorhenMoleculeRepresentation.getCootSelectionBondBuffers).
 * Their dimensions come from per-representation cootBondOptions, not
 * m2tParameters, so honoured geometry has to be mapped differently for them;
 * mapped as m2tParameters it is silently ignored.
 */
const COOT_BOND_STYLES = new Set(["CBs", "CAs", "ligands", "VdwSpheres"]);

/**
 * Honoured geometry → Moorhen cootBondOptions, for COOT_BOND_STYLES. Coot's
 * `width` is the bond cylinder radius; the atom ball is `width *
 * atomRadiusBondRatio` (Moorhen's defaults: 0.1 and 2). Pure, for the same
 * reason as geometryToM2tParams; the caller applies the result with
 * representation.setBondOptions, which also turns useDefaultBondOptions off.
 */
export function geometryToBondOptions(
  geom: SceneGeometry,
  base: moorhen.cootBondOptions,
): moorhen.cootBondOptions {
  const out = { ...base };
  if (typeof geom.bondRadius === "number") out.width = geom.bondRadius;
  if (typeof geom.ballRadius === "number" && out.width > 0) {
    out.atomRadiusBondRatio = geom.ballRadius / out.width;
  }
  return out;
}

/** True iff a SceneGeometry carries at least one numeric override. */
function hasGeometry(geom?: SceneGeometry): geom is SceneGeometry {
  return !!geom && Object.values(geom).some((v) => typeof v === "number");
}

// --------------------------------------------------------------------------
// Representations
// --------------------------------------------------------------------------

interface ApplyRepCtx {
  molecule: moorhen.Molecule;
  rep: SceneRepresentation;
  domains: SceneDomain[];
  fileName: string;
  log: SceneResolveLogEntry[];
  policy: "clamp-and-log" | "strict";
  dispatch: Dispatch;
  /** Molecule-scoped colour from element.colour — the per-rep colour falls
   *  back to this when the representation has no `colour` of its own. */
  elementColour?: SceneColour;
}

/**
 * A colour rule expressed as the arguments to Moorhen's ColourRule constructor.
 * Lets us stage the rule independently of how Moorhen wires it together.
 *
 * A single-colour rule is its `cid` + `color`. A multi-colour rule is its
 * `multiColourData`, pipe-joined `cid^#hex` segments — except for Moorhen's
 * named schemes (b-factor, af2-plddt, ...), whose data depends on the loaded
 * molecule: those are staged with `multiColourData: null` and computed when the
 * rule is applied.
 */
interface PendingRule {
  ruleType: string;
  cid: string;
  color: string;
  multiColourData: string | null;
  isMultiColourRule: boolean;
  applyColourToNonCarbonAtoms?: boolean;
}

/**
 * Scene-format style name → Moorhen's internal `RepresentationStyles` name,
 * for the (currently single) case where the scene format deliberately diverges
 * from Moorhen's spelling. The scene format is user-facing and uses the correct
 * English `adaptiveBonds`; Moorhen's API string is the non-word `adaptativeBonds`
 * (see lib/scene/core.ts). We translate here, at the one boundary that hands a
 * style to Moorhen, so the ugly spelling never leaks into the scene contract.
 *
 * TODO: upstream a rename into Moorhen so this map can be emptied.
 */
const STYLE_TO_MOORHEN: Record<string, string> = {
  adaptiveBonds: "adaptativeBonds",
};

/** Canonical scene style → the string Moorhen's addRepresentation expects. */
function toMoorhenStyle(style: string): string {
  return STYLE_TO_MOORHEN[style] ?? style;
}

async function applyRepresentation(ctx: ApplyRepCtx): Promise<boolean> {
  const { molecule, rep, dispatch, fileName, log } = ctx;

  const cid = rep.selection ?? "/*/*/*/*";

  // Coot supports "||"-joined multi-CID strings as a convention in *some*
  // APIs (copy_fragment, rigid_body_fit), but MoorhenMoleculeRepresentation
  // does NOT split them — it passes the whole string through as one CID,
  // which silently selects nothing. We split here and emit one
  // representation per chunk, all sharing the same style and colour rules.
  const cids = splitMultiCid(cid);

  const pendingRules = buildPendingRules(ctx, cid);

  let anySucceeded = false;
  for (const subCid of cids) {
    try {
      const created = await molecule.addRepresentation(
        toMoorhenStyle(rep.style) as moorhen.RepresentationStyles,
        subCid,
        true, // isCustom — keeps it under our control to clear later
      );
      if (!created) continue;
      const hasAlpha = typeof rep.alpha === "number" && rep.alpha < 1;
      const geomSet = hasGeometry(rep.geometry);
      // Honoured geometry → the dimensions the style actually reads: coot
      // bond options for the bond styles, m2tParameters for the rest. Applied
      // before the redraw so the rebuilt buffers use the new dimensions.
      if (geomSet && COOT_BOND_STYLES.has(rep.style)) {
        created.setBondOptions(
          geometryToBondOptions(rep.geometry as SceneGeometry, molecule.defaultBondOptions),
        );
      } else if (geomSet) {
        created.useDefaultM2tParams = false;
        created.setM2tParams(
          geometryToM2tParams(
            rep.geometry as SceneGeometry,
            created.m2tParams as unknown as Record<string, unknown>,
          ) as unknown as typeof created.m2tParams,
        );
      }
      if (pendingRules.length > 0) {
        // Colour rule CID stays as authored — the rule's CID and the
        // representation's CID don't have to match (e.g. by-domain rules
        // target absolute residue numbers regardless of the representation's
        // selection). The rules are built here rather than through
        // created.addColourRule because that cannot carry multi-colour data.
        const rules: ColourRule[] = [];
        for (const r of pendingRules) {
          const multiColourData = !r.isMultiColourRule
            ? ""
            : r.multiColourData ?? (await getMultiColourRuleArgs(molecule, r.ruleType));
          const rule = new ColourRule(
            r.ruleType as ConstructorParameters<typeof ColourRule>[0],
            r.cid,
            r.color,
            molecule.commandCentre,
            r.isMultiColourRule,
            r.applyColourToNonCarbonAtoms ?? false,
            multiColourData,
          );
          rule.setParentMolecule(molecule);
          rules.push(rule);
        }
        // Assigning gives the representation its own copy of the list and
        // turns its default colour rules off.
        created.colourRules = rules;
      }
      // Rebuild the buffers once if colour rules and/or geometry changed.
      if (pendingRules.length > 0 || geomSet) {
        await molecule.redrawRepresentation(created.uniqueId);
      }
      // Opacity (Moorhen `nonCustomOpacity`, 0..1, 1=opaque; surfaces included),
      // applied after any redraw. Moorhen before 1.0.2-dev.g624b7e29e rebuilt
      // buffers opaque in draw()/redraw() without re-applying nonCustomOpacity,
      // so setting it before the redraw above was clobbered (the "transparent
      // while loading, opaque once drawn" flip). Moorhen now re-applies it
      // (e8a75398f), so the order no longer matters; last is still right.
      if (hasAlpha) created.setNonCustomOpacity(rep.alpha as number);
      dispatch(addCustomRepresentation(created));
      anySucceeded = true;
    } catch (e) {
      const detail = extractRepError(e);
      console.warn(
        `[scene] failed to add ${rep.style} on ${molecule.name} (cid=${subCid}):`,
        e,
      );
      // Surface in the result log so the user sees what went wrong
      // without having to open DevTools. Coot's `Invalid selection
      // syntax` errors are the most common cause and the most
      // actionable for the author.
      log.push({
        file: fileName,
        domain: `${rep.style} ${subCid}`,
        message: detail,
      });
    }
  }
  return anySucceeded;
}

/**
 * Pull a useful one-line message out of whatever Moorhen/Coot threw at
 * us. The exception shape varies (sometimes a plain Error with stack,
 * sometimes a Coot-side Exception with an `Array` message), so we
 * sniff and reach for the most informative string we can find.
 */
function extractRepError(e: unknown): string {
  if (!e) return "unknown error";
  const anyE = e as { message?: unknown; stack?: unknown };
  // Coot exceptions surface their message as an array like
  // ["std::runtime_error", "Invalid selection syntax: //A/115,116"].
  if (Array.isArray(anyE.message)) {
    return anyE.message.filter((s) => typeof s === "string").join(": ");
  }
  if (typeof anyE.message === "string") return anyE.message;
  if (typeof anyE.stack === "string") {
    // Coot's "Error: std::runtime_error,Invalid selection syntax..." pattern.
    const m = anyE.stack.match(/Error:\s*(.+?)(?:\n|$)/);
    if (m) return m[1].slice(0, 200);
  }
  try {
    return String(e).slice(0, 200);
  } catch {
    return "unknown error";
  }
}

export function buildPendingRules(ctx: ApplyRepCtx, defaultCid: string): PendingRule[] {
  const { molecule, rep, domains, fileName, log, policy } = ctx;
  // Effective colour: the representation's own, else the molecule-scoped
  // element.colour (the cascade — a rep's own colour overrides element.colour).
  const colour = rep.colour ?? ctx.elementColour;
  if (!colour) return [];

  if (Array.isArray(colour)) {
    // Per-selection colour list: one single-colour rule per entry. A whole-chain
    // CID ("//A") and a residue range ("//A/121-130") apply identically here —
    // it's the general form by-domain compiles to, and what coot's default
    // per-chain colouring round-trips through.
    return colour.map((c) => ({
      ruleType: "molecule",
      cid: c.selection,
      color: c.colour,
      multiColourData: "",
      isMultiColourRule: false,
    }));
  }

  if (isSceneHexColour(colour)) {
    return [
      {
        ruleType: "molecule",
        cid: defaultCid,
        color: colour,
        multiColourData: "",
        isMultiColourRule: false,
      },
    ];
  }

  if (isSceneNamedColour(colour)) {
    if (colour === "by-domain") {
      return buildByDomainPendingRule(molecule, domains, fileName, log, policy);
    }
    // Named schemes (b-factor, af2-plddt, etc.) are Moorhen multi-rules whose
    // data is computed from the molecule. Moorhen does not do that for us: the
    // rule goes to coot exactly as built, so the data is fetched with
    // getMultiColourRuleArgs when the rule is applied (multiColourData: null).
    return [
      {
        ruleType: colour,
        cid: defaultCid,
        color: "#ffffff",
        multiColourData: null,
        isMultiColourRule: true,
      },
    ];
  }

  if (isSceneRawColour(colour)) {
    // `args` is the scene format's spelling of what the rule sends to coot:
    // the multi-colour data for a multi-rule, else [cid, colour].
    const raw = colour.raw;
    const isMultiColourRule = raw.isMultiColourRule ?? true;
    return [
      {
        ruleType: raw.ruleType,
        cid: isMultiColourRule ? defaultCid : String(raw.args[0] ?? defaultCid),
        color: isMultiColourRule ? "#ffffff" : String(raw.args[1] ?? "#ffffff"),
        multiColourData: isMultiColourRule ? String(raw.args[0] ?? "") : "",
        isMultiColourRule,
        applyColourToNonCarbonAtoms: raw.applyColourToNonCarbonAtoms,
      },
    ];
  }

  return [];
}

// --------------------------------------------------------------------------
// by-domain compilation: clamp ranges, build pipe-delimited args
// --------------------------------------------------------------------------

/**
 * Turn a domain CID `selection` into colour-rule segments. When the CID is the
 * `//chain/start-end` shape (a concrete chain + numeric range), or a single
 * residue `//chain/N` (read as the range N-N), it is clamped to the residues
 * present and warned about — diagnostic parity with the legacy chain+range
 * form. Any other CID (whole chain `//F`, residue names, atoms, wildcard
 * chains) passes straight through to Coot.
 */
function selectionToSegments(
  selection: string,
  color: string,
  domainName: string,
  presentByChain: Map<string, Set<number>>,
  log: SceneResolveLogEntry[],
  fileName: string,
  policy: "clamp-and-log" | "strict",
): string[] {
  const m = /^(\/[^/]*\/([^/*]+))\/(-?\d+)(?:-(-?\d+))?$/.exec(selection);
  if (!m) return [`${selection}^${color}`];
  const prefix = m[1];
  const chainId = m[2];
  const start = parseInt(m[3], 10);
  const end = m[4] === undefined ? start : parseInt(m[4], 10);
  const present = presentByChain.get(chainId);
  if (!present) {
    log.push({ file: fileName, domain: domainName, message: `chain ${chainId} not present in molecule; skipped` });
    return [];
  }
  const subRanges = clampRangeToPresent(start, end, present);
  if (subRanges.length === 0) {
    log.push({ file: fileName, domain: domainName, message: `range ${start}-${end} has no present residues in chain ${chainId}; skipped` });
    return [];
  }
  if (subRanges.length > 1 || subRanges[0][0] !== start || subRanges[0][1] !== end) {
    log.push({
      file: fileName,
      domain: domainName,
      message: `chain ${chainId}: range ${start}-${end} resolved to ${subRanges
        .map(([s, e]) => `${s}-${e}`)
        .join(", ")} after clamping to present residues`,
    });
    if (policy === "strict") {
      throw new Error(
        `Scene resolver in strict mode: domain "${domainName}" range ${start}-${end} not fully present in chain ${chainId}`,
      );
    }
  }
  return subRanges.map(([s, e]) => `${prefix}/${s}-${e}^${color}`);
}

function buildByDomainPendingRule(
  molecule: moorhen.Molecule,
  domains: SceneDomain[],
  fileName: string,
  log: SceneResolveLogEntry[],
  policy: "clamp-and-log" | "strict",
): PendingRule[] {
  if (domains.length === 0) return [];

  // Index present residues per chain from molecule.sequences.
  const presentByChain = new Map<string, Set<number>>();
  for (const seq of molecule.sequences ?? []) {
    const present = new Set<number>();
    for (const r of seq.sequence) present.add(r.resNum);
    presentByChain.set(seq.chain, present);
  }

  const segments: string[] = [];
  for (const d of domains) {
    // Preferred CID form: clamp the //chain/start-end shape (diagnostic parity
    // with chain+range), pass any other CID straight through. A "||"-joined
    // union (the grammar's join, valid in every selection field) is split
    // first, one segment per part: the segments are pipe-joined for Coot's
    // add_colour_rules_multi below, so a "||" left inside a segment would
    // split there into colourless fragments and lose the whole footprint
    // but its last range.
    if (d.selection) {
      for (const part of splitMultiCid(d.selection)) {
        segments.push(
          ...selectionToSegments(
            part, d.color, d.name, presentByChain, log, fileName, policy,
          ),
        );
      }
      continue;
    }
    if (!d.chain) continue; // neither selection nor chain (invalid; validated upstream)

    // Legacy: resolve the chain selector into concrete chain ids.
    // - "*"      → every chain present in the structure
    // - "A"      → exactly chain A (legacy single-chain form)
    // - ["A","B"] → exactly those chains
    const targetChains = resolveChainSelector(d.chain, presentByChain);
    if (targetChains.length === 0) {
      log.push({
        file: fileName,
        domain: d.name,
        message:
          typeof d.chain === "string"
            ? `chain ${d.chain} not present in molecule; skipped`
            : `no chains from [${(d.chain as string[]).join(", ")}] present; skipped`,
      });
      continue;
    }

    // Range-less domain ⇒ the WHOLE chain: one `//chain` segment per chain, no
    // residue range (so a molecule's per-chain colouring is a set of whole-chain
    // "domains" adopted via colour: by-domain, the same path as range domains).
    if (!d.range) {
      for (const chainId of targetChains) segments.push(`//${chainId}^${d.color}`);
      continue;
    }

    const m = /^(-?\d+)-(-?\d+)$/.exec(d.range);
    if (!m) continue;
    const start = parseInt(m[1], 10);
    const end = parseInt(m[2], 10);

    for (const chainId of targetChains) {
      const present = presentByChain.get(chainId);
      if (!present) {
        // Should only happen with an explicit list naming an absent
        // chain; "*" already excludes absent ones, single-chain hit the
        // outer check.
        log.push({
          file: fileName,
          domain: d.name,
          message: `chain ${chainId} not present in molecule; skipped`,
        });
        continue;
      }

      const subRanges = clampRangeToPresent(start, end, present);
      if (subRanges.length === 0) {
        log.push({
          file: fileName,
          domain: d.name,
          message: `range ${start}-${end} has no present residues in chain ${chainId}; skipped`,
        });
        continue;
      }
      if (subRanges.length > 1 || subRanges[0][0] !== start || subRanges[0][1] !== end) {
        log.push({
          file: fileName,
          domain: d.name,
          message:
            `chain ${chainId}: range ${start}-${end} resolved to ${subRanges
              .map(([s, e]) => `${s}-${e}`)
              .join(", ")} after clamping to present residues`,
        });
      }
      if (
        policy === "strict" &&
        (subRanges.length > 1 || subRanges[0][0] !== start || subRanges[0][1] !== end)
      ) {
        throw new Error(
          `Scene resolver in strict mode: domain "${d.name}" range ${start}-${end} not fully present in chain ${chainId}`,
        );
      }

      for (const [s, e] of subRanges) {
        segments.push(`//${chainId}/${s}-${e}^${d.color}`);
      }
    }
  }

  if (segments.length === 0) return [];

  // One multi-rule, data = pipe-joined segments. Matches Moorhen's own
  // internal shape for multi-residue colouring (see secondary-structure
  // colouring in baby-gru/src/utils/utils.ts).
  return [
    {
      ruleType: "by-domain", // label only; not a built-in scheme
      cid: "/*/*/*/*",
      color: "#ffffff",
      multiColourData: segments.join("|"),
      isMultiColourRule: true,
    },
  ];
}

/**
 * Resolve a SceneDomain.chain value into a concrete list of chain ids
 * for the loaded structure.
 *
 *   - "*"        → every chain that has at least one residue present
 *                  (sorted for stable output)
 *   - "A" etc.   → just ["A"]; the chain might be absent — the caller
 *                  is responsible for handling that case
 *   - ["A","B"]  → that list verbatim (in declared order)
 *
 * For "*", returns an empty list when no chains are present (e.g. an
 * un-loaded molecule) so callers can short-circuit with a single log
 * entry rather than emitting a misleading per-chain error.
 */
export function resolveChainSelector(
  selector: string | string[],
  presentByChain: Map<string, Set<number>>,
): string[] {
  if (typeof selector === "string") {
    if (selector === "*") {
      return [...presentByChain.keys()].sort();
    }
    return [selector];
  }
  return selector;
}

/**
 * Given an inclusive range [start, end] and the set of residue numbers
 * actually present, return one or more sub-ranges that:
 *   1. Are inside [start, end]
 *   2. Are contiguous in the present set
 *   3. Don't include any residues not present
 *
 * Sub-ranges are returned in ascending order.
 */
export function clampRangeToPresent(
  start: number,
  end: number,
  present: Set<number>,
): [number, number][] {
  const out: [number, number][] = [];
  let runStart: number | null = null;
  let runEnd: number | null = null;
  for (let n = start; n <= end; n++) {
    if (present.has(n)) {
      if (runStart === null) runStart = n;
      runEnd = n;
    } else if (runStart !== null) {
      out.push([runStart, runEnd!]);
      runStart = null;
      runEnd = null;
    }
  }
  if (runStart !== null) out.push([runStart, runEnd!]);
  return out;
}

// --------------------------------------------------------------------------
// Small utilities
// --------------------------------------------------------------------------

function hexToRgba01(hex: string): [number, number, number, number] | null {
  if (!/^#[0-9a-fA-F]{6}$/.test(hex)) return null;
  const r = parseInt(hex.slice(1, 3), 16) / 255;
  const g = parseInt(hex.slice(3, 5), 16) / 255;
  const b = parseInt(hex.slice(5, 7), 16) / 255;
  return [r, g, b, 1];
}

export interface ResolvedClipFog {
  clipStart?: number;
  clipEnd?: number;
  fogStart?: number;
  fogEnd?: number;
  /** setAutoClip / setAutoFog value: `true` = let coot recompute from zoom (auto);
   *  `false` = freeze; `undefined` = leave Moorhen's current state untouched. */
  reset?: boolean;
}

/**
 * Resolve clip/fog planes with broad → fine precedence (the cascade principle,
 * design doc §11):
 *   1. the broadest source present sets all four planes — `slab` (absolute
 *      world-Å half-thickness about the fog-clip offset) OR `clip: {front,back}`
 *      (zoom-scaled coot field depths);
 *   2. explicit `clipStart`/`clipEnd`/`fogStart`/`fogEnd` then override per-plane
 *      (finest wins) — so e.g. `slab` + explicit `fogEnd` keeps the slab's other
 *      three planes and overrides only the back fog plane.
 * `clip: "auto"` with nothing finer = recompute (`reset:true`); no clip/fog/slab
 * at all = leave untouched (`reset` undefined); anything else = freeze
 * (`reset:false`). Pure (no dispatch) so the precedence is unit-testable.
 */
export function resolveClipFogPlanes(
  view: SceneView,
  slabDepth: number | undefined,
  zoom: number,
  fco: number,
): ResolvedClipFog {
  const clip = view.clip;
  const hasBroad = slabDepth !== undefined || (!!clip && typeof clip === "object");
  const hasExplicit =
    view.clipStart !== undefined || view.clipEnd !== undefined ||
    view.fogStart !== undefined || view.fogEnd !== undefined;

  if (clip === "auto" && !hasBroad && !hasExplicit) return { reset: true };
  if (clip === undefined && !hasBroad && !hasExplicit) return {}; // nothing → leave

  const out: ResolvedClipFog = { reset: false };
  if (slabDepth !== undefined) {
    out.clipStart = slabDepth;
    out.clipEnd = slabDepth;
    out.fogStart = fco - slabDepth;
    out.fogEnd = fco + slabDepth;
  } else if (clip && typeof clip === "object") {
    out.clipStart = zoom * clip.front;
    out.clipEnd = zoom * clip.back;
    out.fogStart = fco - zoom * clip.front;
    out.fogEnd = fco + zoom * clip.back;
  }
  // Finer explicit planes override the broad bracket, per-plane.
  if (view.clipStart !== undefined) out.clipStart = view.clipStart;
  if (view.clipEnd !== undefined) out.clipEnd = view.clipEnd;
  if (view.fogStart !== undefined) out.fogStart = view.fogStart;
  if (view.fogEnd !== undefined) out.fogEnd = view.fogEnd;
  return out;
}

/**
 * Convert a scene's conceptual light DIRECTION into Moorhen's lightPosition,
 * which is a POSITION (default [25,25,50,1], |·|≈61, w=1) — not a unit vector.
 * Normalise the direction and place the light at `distance` along it, w=1, so
 * "lit from this direction" maps to a sensible far light rather than one sitting
 * at the model centre. See MOORHEN_SCENES_SCHEMA_V1_DESIGN.md §4b.
 */
export function directionToLightPosition(
  dir: [number, number, number],
  distance = 60,
): [number, number, number, number] {
  const [x, y, z] = dir;
  const len = Math.hypot(x, y, z) || 1;
  const s = distance / len;
  return [x * s, y * s, z * s, 1];
}

/**
 * Apply scene-level render hints (lighting + perceptual effects) to the Moorhen
 * store. Advisory: every field is optional and only dispatched when present, so
 * a scene with no hints leaves Moorhen's current state untouched. Lighting is
 * the "substituted" class (a renderer falls back to its default if absent);
 * effects are additive toggles.
 */
function applyHints(hints: SceneHints, dispatch: Dispatch): void {
  const l = hints.lighting;
  if (l) {
    if (l.direction) dispatch(setLightPosition(directionToLightPosition(l.direction)));
    if (l.ambient) {
      const c = hexToRgba01(l.ambient);
      if (c) dispatch(setAmbient(c));
    }
    if (l.diffuse) {
      const c = hexToRgba01(l.diffuse);
      if (c) dispatch(setDiffuse(c));
    }
    if (l.specular) {
      const c = hexToRgba01(l.specular);
      if (c) dispatch(setSpecular(c));
    }
    if (typeof l.shininess === "number") dispatch(setSpecularPower(l.shininess));
  }
  // Effects are scene-AUTHORITATIVE: when an `effects` block is present it fully
  // determines effect state, so an effect the scene doesn't mention is reset to
  // its Moorhen default (off). This makes a scene reproduce its look regardless
  // of prior UI fiddling (design doc §4b). Lighting (above) stays additive.
  const e = hints.effects;
  if (e) {
    dispatch(setDoSSAO(e.ssao?.enabled ?? false));
    if (typeof e.ssao?.radius === "number") dispatch(setSsaoRadius(e.ssao.radius));
    if (typeof e.ssao?.bias === "number") dispatch(setSsaoBias(e.ssao.bias));

    dispatch(setDoEdgeDetect(e.edgeDetect?.enabled ?? false));
    const ed = e.edgeDetect;
    if (ed) {
      if (typeof ed.depthThreshold === "number") dispatch(setEdgeDetectDepthThreshold(ed.depthThreshold));
      if (typeof ed.normalThreshold === "number") dispatch(setEdgeDetectNormalThreshold(ed.normalThreshold));
      if (typeof ed.depthScale === "number") dispatch(setEdgeDetectDepthScale(ed.depthScale));
      if (typeof ed.normalScale === "number") dispatch(setEdgeDetectNormalScale(ed.normalScale));
    }

    dispatch(setDoShadow(e.shadows ?? false));
    dispatch(setDoPerspectiveProjection(e.perspective ?? false));

    // depthBlur maps to Moorhen's `useOffScreenBuffers` (historically named).
    dispatch(setUseOffScreenBuffers(!!e.depthBlur));
    if (e.depthBlur) {
      if (typeof e.depthBlur.radius === "number") dispatch(setDepthBlurRadius(e.depthBlur.radius));
      if (typeof e.depthBlur.depth === "number") dispatch(setDepthBlurDepth(e.depthBlur.depth));
    }
  }
}
