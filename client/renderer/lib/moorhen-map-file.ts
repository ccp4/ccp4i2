/**
 * Helpers for rendering real-space CCP4 map files (application/CCP4-map) in
 * Moorhen — including masks, which are the same FileType distinguished only by
 * File.sub_type (CMapDataFile.SUBTYPE_MASK).
 *
 * Real-space maps load via MoorhenMap.loadToCootFromMapData (not the MTZ
 * loadToCootFromMtzData path). A mask reads best as a translucent solid
 * surface so it shows the *region* it covers over the model; these defaults
 * are shared by the job/file/campaign viewers and the scene resolver so a
 * mask looks the same however it's loaded.
 */
import type { Dispatch } from "redux";
import type { MoorhenInstance } from "moorhen/react-lib";
import {
  setMapStyle,
  setMapAlpha,
  setMapRadius,
  setContourLevel,
  setMapColours,
} from "moorhen/react-lib";

/** File.sub_type marking a CCP4-map file as a mask (CMapDataFile.SUBTYPE_MASK). */
export const MASK_SUBTYPE = 4;

/**
 * File.sub_type marking a CCP4-map file as a cryo-EM half map
 * (CMapDataFile.SUBTYPE_HALFMAP) — one of a pair, for FSC cross-validation. It
 * renders as ordinary density; the sub_type only lets tasks that consume half
 * maps (servalcat --halfmaps) recognise it and keep it distinct from a full map.
 */
export const HALFMAP_SUBTYPE = 5;

/**
 * The wrapper's MoorhenInstance, or a clear error if Moorhen has not set it yet.
 *
 * MoorhenMap and MoorhenMolecule are both constructed from a MoorhenInstance
 * (as are the static MoorhenMap.loadToCootFrom* factories). Until Moorhen 1.0.1
 * a `{ commandCentre, store }` stand-in was enough for maps; it no longer is
 * for anything: a molecule reports every edit through
 * `moorhenInstance.triggerMoleculeChanged` and takes its monomer library from
 * `moorhenInstance.paths`. So the wrappers hand MoorhenContainer a
 * `moorhenInstanceRef` and build from the real thing. The container fills the
 * ref on mount, well before coot is initialised and any load can start.
 */
export function requireMoorhenInstance(
  moorhenInstanceRef: { current: MoorhenInstance | null },
): MoorhenInstance {
  const instance = moorhenInstanceRef.current;
  if (!instance) throw new Error("Moorhen is not initialised yet");
  return instance;
}

/**
 * Populate the contour-relevant stats (mapRmsd, suggestedContourLevel) on a
 * freshly MTZ-loaded MoorhenMap.
 *
 * Moorhen beta.1's static MoorhenMap.loadToCootFromMtzData — unlike
 * loadToCootFromMapData — does NOT run map.initialise(), so mapRmsd stays null.
 * MoorhenMapManager then contours xtal maps at `1 * mapRmsd === 0` (difference
 * maps at `3 * mapRmsd === 0`), i.e. the whole cell fills with noise-level
 * density. We can't just call initialise() here because it needs an MTZ
 * fileHeader the static loader never attaches; but these two coot calls need
 * only the map's molNo, so they safely reproduce the stats the manager reads.
 * Best-effort: swallow errors so a stats hiccup never blocks the map drawing.
 */
export async function primeXtalMapContourStats(map: any): Promise<void> {
  if (!map) return;
  try {
    await map.fetchMapRmsd?.();
    await map.fetchSuggestedLevelXtal?.();
  } catch (err) {
    console.warn("Failed to prime map contour stats:", err);
  }
  // Moorhen's map card reads map.levelRange[1] for its contour slider with no
  // null guard, and only initialise() sets it. A map we construct ourselves
  // (a scene's masked map) never runs initialise(), so opening the Maps panel
  // threw "null is not an object (evaluating 'r.map.levelRange[1]')". The
  // histogram call needs only the molNo. Its own try, so a failure above does
  // not leave the range unset, with a fallback range so the card always renders.
  if (map.levelRange == null) {
    try {
      await map.guessMapRangeAndLevel?.();
    } catch (err) {
      console.warn("Failed to prime map level range:", err);
    }
    const range = map.levelRange;
    if (!Array.isArray(range) || !range.every((v: unknown) => Number.isFinite(v) && (v as number) > 0)) {
      const rmsd = Number.isFinite(map.mapRmsd) && map.mapRmsd > 0 ? map.mapRmsd : 1;
      map.levelRange = [0.01, 20 * rmsd];
    }
  }
}

/**
 * Give an EM-flagged MTZ map the header info Moorhen's MapOriginListener
 * reads.
 *
 * MoorhenMap.initialise() flags a P1 map with 90° angles as EM and locks its
 * origin, and MapOriginListener (src/components/managers/maps/
 * MapOriginListener.tsx, line 25, still so in 1.0.1-dev.g10d4c0b00) then reads
 * `map.headerInfo.cell` during render for any EM map with dataOrigin "mtz".
 * But MoorhenMap never assigns `headerInfo`: initialise() keeps the header in
 * a local, and the property stays null. So loading the map coefficients of a
 * cryo-EM servalcat refinement (P1, orthogonal cell) crashed the whole viewer
 * with "Cannot read properties of null (reading 'cell')"; real-space maps
 * take a different branch and were fine. The upstream fix is for Moorhen to
 * set `this.headerInfo` in initialise() or read getSimpleHeaderInfo() in the
 * listener; until that ships, hand the listener the same object here.
 * Must run before the map is added to the store, which is what renders the
 * listener. No-op for non-EM maps and when Moorhen already set the property.
 */
export function primeEmMapHeaderInfo(map: any): void {
  if (!map || !map.isEM || map.headerInfo != null) return;
  try {
    const info = map.getSimpleHeaderInfo?.();
    if (info && info.cell) map.headerInfo = info;
  } catch (err) {
    console.warn("Could not prime EM map header info:", err);
  }
}

// --------------------------------------------------------------------------
// CCP4 map mode-0 -> float conversion
//
// dm's masks are written as mode-0 (signed int8) CCP4 maps — the natural mask
// grid, and what dm reads back as NCSIN. coot/Moorhen, though, read mode-0
// maps with degenerate statistics (zero range), which makes the map card crash
// (toFixed on a bad digit count) and contour pathologically. Rather than change
// the files dm consumes, we convert mode-0 -> mode-2 (float32) in the browser
// before handing the bytes to Moorhen: a 0.0/1.0 float map with real header
// stats renders cleanly. Other modes (incl. mode-2 float) pass through
// untouched.
// --------------------------------------------------------------------------

// CCP4 map header layout (256 4-byte words). Byte offsets we touch:
const OFF_NC = 0, OFF_NR = 4, OFF_NS = 8, OFF_MODE = 12;
const OFF_CELL_ALPHA = 52, OFF_CELL_BETA = 56, OFF_CELL_GAMMA = 60;
const OFF_DMIN = 76, OFF_DMAX = 80, OFF_DMEAN = 84, OFF_ISPG = 88, OFF_NSYMBT = 92;
const OFF_MACHST = 212, OFF_RMS = 216;
const CCP4_HEADER_BYTES = 1024;

/**
 * Convert a mode-0 (signed int8) CCP4 map to mode-2 (float32), recomputing the
 * DMIN/DMAX/DMEAN/RMS header stats. Returns a new ArrayBuffer. Any non-mode-0
 * input (or a too-short buffer) is returned unchanged.
 */
export function ccp4Mode0ToFloat(buffer: ArrayBuffer): ArrayBuffer {
  if (buffer.byteLength < CCP4_HEADER_BYTES) return buffer;
  const src = new DataView(buffer);
  // Endianness from the machine stamp (BE stamp starts 0x11); default little.
  const le = src.getUint8(OFF_MACHST) !== 0x11;
  if (src.getInt32(OFF_MODE, le) !== 0) return buffer; // only mode-0

  const nc = src.getInt32(OFF_NC, le);
  const nr = src.getInt32(OFF_NR, le);
  const ns = src.getInt32(OFF_NS, le);
  const nsymbt = src.getInt32(OFF_NSYMBT, le);
  const n = nc * nr * ns;
  const dataStart = CCP4_HEADER_BYTES + nsymbt;
  if (n <= 0 || dataStart + n > buffer.byteLength) return buffer; // malformed

  // Read int8 values -> float32, accumulating stats.
  const i8 = new Int8Array(buffer, dataStart, n);
  const floats = new Float32Array(n);
  let min = Infinity, max = -Infinity, sum = 0, sumSq = 0;
  for (let i = 0; i < n; i++) {
    const v = i8[i];
    floats[i] = v;
    if (v < min) min = v;
    if (v > max) max = v;
    sum += v;
    sumSq += v * v;
  }
  const mean = n ? sum / n : 0;
  const rms = n ? Math.sqrt(Math.max(0, sumSq / n - mean * mean)) : 0;

  // New buffer: header + symmetry records (copied) + float32 data.
  const out = new ArrayBuffer(dataStart + n * 4);
  const outBytes = new Uint8Array(out);
  outBytes.set(new Uint8Array(buffer, 0, dataStart)); // header + symmetry verbatim
  const dst = new DataView(out);
  dst.setInt32(OFF_MODE, 2, le);
  dst.setFloat32(OFF_DMIN, min === Infinity ? 0 : min, le);
  dst.setFloat32(OFF_DMAX, max === -Infinity ? 0 : max, le);
  dst.setFloat32(OFF_DMEAN, mean, le);
  dst.setFloat32(OFF_RMS, rms, le);
  // Write float data in the file's byte order.
  for (let i = 0; i < n; i++) {
    dst.setFloat32(dataStart + i * 4, floats[i], le);
  }
  return out;
}

// --------------------------------------------------------------------------
// Dodge coot's EM-map heuristic so a P1 mask contours periodically
//
// coot tags a CCP4 map IS_SLURPABLE_EM_MAP when (space group == 1 AND all three
// cell angles == 90°) — which is exactly a crystallographic P1 mask in an
// orthogonal cell. That flag drives two behaviours that break mask display
// (traced in coot's slurp-map.cc / CIsoSurface.cpp):
//   1. the marching-cubes output is CLAMPED to the [0, cell] box: every triangle
//      whose midpoint falls outside a unit-cell face is discarded — so a domain
//      that straddles a boundary is cut in half (the rest wraps to the far face);
//   2. the contour is centred on the map's own box rather than following the view.
// The underlying clipper Xmap is genuinely periodic; the clamp just deletes the
// out-of-cell triangles.
//
// Fix: keep space group P1 (so there are NO symmetry mates) but set one cell
// angle a hair off 90°. coot then reads it as triclinic-P1 — still no symmetry —
// and contours it periodically across cell boundaries, so the mask follows the
// model wherever the domain sits. The sub-0.1° tweak displaces the mask <0.1 Å
// relative to the model. Display-only: the on-disk mask dm reads stays exactly
// orthogonal P1.
// --------------------------------------------------------------------------

/** One cell angle (deg, off 90) that defeats coot's "all angles == 90°" EM test
 *  while keeping the cell metrically orthogonal to <0.1 Å over the box. */
export const EM_DODGE_ANGLE = 89.9;

/**
 * If `buffer` is a P1 + orthogonal CCP4 map (the case coot misreads as EM),
 * return a copy with one cell angle nudged off 90° so coot contours it
 * periodically instead of clamping to the unit cell. Anything else (non-P1,
 * already non-orthogonal, too short) is returned unchanged. Apply only to masks.
 */
export function ccp4DodgeEmClamp(buffer: ArrayBuffer): ArrayBuffer {
  if (buffer.byteLength < CCP4_HEADER_BYTES) return buffer;
  const dv = new DataView(buffer);
  const le = dv.getUint8(OFF_MACHST) !== 0x11;
  let ispg = dv.getInt32(OFF_ISPG, le);
  if (ispg === 0) ispg = 1;   // coot maps space group 0 -> 1 (EM/chimera)
  const alpha = dv.getFloat32(OFF_CELL_ALPHA, le);
  const beta = dv.getFloat32(OFF_CELL_BETA, le);
  const gamma = dv.getFloat32(OFF_CELL_GAMMA, le);
  if (!(ispg === 1 && alpha === 90 && beta === 90 && gamma === 90)) return buffer;
  const out = buffer.slice(0);
  new DataView(out).setFloat32(OFF_CELL_GAMMA, EM_DODGE_ANGLE, le);
  return out;
}

// --------------------------------------------------------------------------
// Give a crystal's P1 map back its space group
//
// Some programs write a crystal's maps as P1 over the crystal's own cell --
// PanDDA does, for every Z-map and event map. With orthogonal angles that is
// exactly coot's EM test above, so the map is contoured inside the unit-cell
// box, nowhere near a model that sits outside it. The receipt job rewrites its
// copies with the crystal's space group (pandda_events: _write_with_spacegroup,
// header word 23 only); a map opened straight from the run's tree needs the
// same, done here on the bytes before coot reads them.
// --------------------------------------------------------------------------

/** A crystal a P1 map may belong to: its space group (CCP4 number) and cell. */
export interface CrystalSymmetry {
  ccp4: number;
  cell: [number, number, number, number, number, number];
}

const OFF_CELL_A = 40;
/** Relative tolerance on cell lengths, absolute (deg) on angles. */
const CELL_LENGTH_TOLERANCE = 0.005;
const CELL_ANGLE_TOLERANCE = 0.1;

/**
 * If ``buffer`` is a P1 CCP4 map on the cell of one of ``crystals`` (a crystal
 * that is not P1), return a copy carrying that crystal's space group; else the
 * buffer unchanged. Only ISPG changes, as when the receipt writes its copies.
 * The cell must match: a P1 map on another cell (an EM map, a different
 * crystal) is left alone.
 */
export function ccp4RestoreSpaceGroup(
  buffer: ArrayBuffer,
  crystals: CrystalSymmetry[],
): ArrayBuffer {
  if (buffer.byteLength < CCP4_HEADER_BYTES || crystals.length === 0) return buffer;
  const dv = new DataView(buffer);
  const le = dv.getUint8(OFF_MACHST) !== 0x11;
  const ispg = dv.getInt32(OFF_ISPG, le);
  if (ispg !== 0 && ispg !== 1) return buffer;
  const cell = [0, 1, 2, 3, 4, 5].map((i) => dv.getFloat32(OFF_CELL_A + 4 * i, le));
  const match = crystals.find(
    (c) =>
      c.ccp4 > 1 &&
      c.cell.every((v, i) =>
        i < 3
          ? Math.abs(v - cell[i]) <= CELL_LENGTH_TOLERANCE * Math.max(v, 1)
          : Math.abs(v - cell[i]) <= CELL_ANGLE_TOLERANCE,
      ),
  );
  if (!match) return buffer;
  const out = buffer.slice(0);
  new DataView(out).setInt32(OFF_ISPG, match.ccp4, le);
  console.info(`[maps] P1 map on a loaded model's cell: given its space group (CCP4 ${match.ccp4})`);
  return out;
}

/** Default mask look: a translucent solid surface in a soft blue. NB Moorhen's
 *  setMapColours expects 0-255 components (it divides by 255 internally) — 0-1
 *  floats render as a near-black mesh. */
export const MASK_STYLE = "solid" as const;
export const MASK_ALPHA = 0.45;
export const MASK_COLOUR = "#7e9cd8";
export const MASK_COLOUR_RGB = { r: 126, g: 156, b: 216 };

/** True if a DB file's sub_type marks it as a mask. */
export function isMaskSubType(subType: number | null | undefined): boolean {
  return subType === MASK_SUBTYPE;
}

/** True if a DB file's sub_type marks it as a cryo-EM half map. */
export function isHalfMapSubType(subType: number | null | undefined): boolean {
  return subType === HALFMAP_SUBTYPE;
}

/**
 * Tag a freshly-loaded MoorhenMap as a mask. Sets:
 *  - `isCcp4Mask` — read by the lifter (with `isCcp4MapFile`) to emit isMask;
 *  - `mapSubType` — so the contour-slider label reads "Mask" (not "2Fo-Fc").
 *
 * Note: we do NOT set `isEM`. coot's is_EM_map heuristic would otherwise flag a
 * P1/orthogonal mask as EM and clamp its contour to the unit cell; ccp4DodgeEmClamp
 * sidesteps that at load time (one cell angle nudged off 90°) so the mask contours
 * periodically and follows the model across cell boundaries.
 */
export function markMaskMap(map: unknown): void {
  const m = map as {
    isCcp4Mask?: boolean;
    mapSubType?: number;
  };
  m.isCcp4Mask = true;
  m.mapSubType = MASK_SUBTYPE;
}

/**
 * Apply the default mask look to a freshly-loaded Moorhen map.
 *
 * Crucially the contour LEVEL and RADIUS are taken from Coot's own
 * getSuggestedSettings(), not hardcoded: Coot reads contour level in sigma
 * units, and a mask (mostly 0, with 1s) has a tiny sigma, so a "sensible"
 * absolute level clears nothing -> empty mesh -> undefined bounding sphere ->
 * crash. We override only cosmetics (style / alpha / colour), then force a
 * contour + colour flush so the GL buffers actually pick them up.
 *
 * (Lesson set distilled from the FragVol sub-volume work.)
 */
export async function applyMaskDefaults(
  dispatch: Dispatch,
  map: { molNo: number; suggestedContourLevel?: number; suggestedRadius?: number;
         getSuggestedSettings?: () => Promise<void>;
         drawMapContour?: () => Promise<void>;
         fetchColourAndRedraw?: () => Promise<void>; },
): Promise<void> {
  const molNo = map.molNo;
  try {
    await map.getSuggestedSettings?.();
  } catch {
    /* fall back to whatever level Coot already has */
  }
  if (typeof map.suggestedContourLevel === "number") {
    dispatch(setContourLevel({ molNo, contourLevel: map.suggestedContourLevel } as never));
  }
  if (typeof map.suggestedRadius === "number") {
    dispatch(setMapRadius({ molNo, radius: map.suggestedRadius } as never));
  }
  // Cosmetics only.
  dispatch(setMapStyle({ molNo, style: MASK_STYLE } as never));
  dispatch(setMapAlpha({ molNo, alpha: MASK_ALPHA } as never));
  dispatch(setMapColours({ molNo, rgb: MASK_COLOUR_RGB } as never));
  // The colour/level don't reach the GL buffers until a contour runs.
  try {
    await map.drawMapContour?.();
    await map.fetchColourAndRedraw?.();
  } catch {
    /* best-effort flush */
  }
}
