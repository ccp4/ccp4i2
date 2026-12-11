/**
 * Moorhen Scene Zod schema — drift guard + validity tests.
 *
 * The "published contracts" block regenerates the JSON Schemas from the Zod
 * source and asserts byte-equality with the committed files, so the published
 * moorhen-scene.{core,ccp4i2}.v1.json can never drift from the schema. To
 * (re)generate after an intentional schema change:
 *
 *   UPDATE_SCHEMA=1 npx vitest run renderer/__tests__/scene-schema.test.ts
 */
import { readFileSync, writeFileSync, existsSync, mkdirSync } from "node:fs";
import { fileURLToPath } from "node:url";
import path from "node:path";

import { describe, it, expect } from "vitest";

import {
  parseScene,
  validateScene,
  buildJsonSchemas,
  buildStructuredJsonSchema,
  serialiseJsonSchema,
  normaliseGeneratedScene,
  SceneParseError,
} from "../lib/scene";
import { sceneMarkers, pathToSegments } from "../lib/scene/yaml-markers";
import { buildSceneBrief, buildSceneMarkdown } from "../lib/scene/brief";
import { buildSceneSystemPrompt } from "../lib/moorhen-scene-prompt";

const SCENE_DIR = path.resolve(
  path.dirname(fileURLToPath(import.meta.url)),
  "../lib/scene",
);
const CONTRACTS = {
  core: path.join(SCENE_DIR, "moorhen-scene.core.v1.json"),
  ccp4i2: path.join(SCENE_DIR, "moorhen-scene.ccp4i2.v1.json"),
} as const;

// Server-side mirror of the artifacts a slim (frontend-free) Django deployment
// consumes — Materia's nlp_scene endpoint reads them from the installed ccp4i2
// package via importlib.resources. client/renderer is canonical (the Zod source
// lives here); this keeps the server copies byte-identical so they can never
// drift. See MOORHEN_SCENES_SCHEMA_V1_DESIGN.md §12.
const SERVER_CONTRACTS_DIR = path.resolve(
  path.dirname(fileURLToPath(import.meta.url)),
  "../../../server/ccp4i2/scene_contracts",
);

/** Assert a server-tree mirror is byte-identical to the canonical content
 *  (regenerating it under UPDATE_SCHEMA). */
function assertServerMirror(filename: string, content: string): void {
  const p = path.join(SERVER_CONTRACTS_DIR, filename);
  if (process.env.UPDATE_SCHEMA) {
    mkdirSync(SERVER_CONTRACTS_DIR, { recursive: true });
    writeFileSync(p, content);
  }
  expect(
    existsSync(p),
    `server mirror ${filename} missing; run with UPDATE_SCHEMA=1`,
  ).toBe(true);
  expect(readFileSync(p, "utf8")).toBe(content);
}

describe("published JSON Schema contracts", () => {
  const built = buildJsonSchemas();

  for (const key of ["core", "ccp4i2"] as const) {
    it(`${key} schema matches the committed contract`, () => {
      const serialised = serialiseJsonSchema(built[key]);
      if (process.env.UPDATE_SCHEMA) {
        writeFileSync(CONTRACTS[key], serialised);
      }
      expect(
        existsSync(CONTRACTS[key]),
        "committed contract missing; run with UPDATE_SCHEMA=1",
      ).toBe(true);
      expect(serialised).toBe(readFileSync(CONTRACTS[key], "utf8"));
      // The ccp4i2 dialect is what the scene_capture task validates against on
      // the server (wrappers/scene_capture), so it is mirrored too.
      if (key === "ccp4i2") assertServerMirror("moorhen-scene.ccp4i2.v1.json", serialised);
    });
  }

  it("types/moorhen-scene.md matches the generated human docs", () => {
    const md = buildSceneMarkdown();
    const mdPath = path.resolve(
      path.dirname(fileURLToPath(import.meta.url)),
      "../types/moorhen-scene.md",
    );
    if (process.env.UPDATE_SCHEMA) writeFileSync(mdPath, md);
    expect(readFileSync(mdPath, "utf8")).toBe(md);
  });

  it("moorhen-scene.system-prompt.v1.md matches the generated system prompt", () => {
    // The static system prompt is committed verbatim so a pinned submodule (e.g.
    // Materia's nlp_scene endpoint) can read it as the server-held system message
    // without importing the TS. This drift guard keeps that file byte-identical
    // to buildSceneSystemPrompt(); regenerate with UPDATE_SCHEMA=1.
    const sys = buildSceneSystemPrompt();
    const sysPath = path.join(SCENE_DIR, "moorhen-scene.system-prompt.v1.md");
    if (process.env.UPDATE_SCHEMA) writeFileSync(sysPath, sys);
    expect(existsSync(sysPath), "committed system prompt missing; run with UPDATE_SCHEMA=1").toBe(true);
    expect(readFileSync(sysPath, "utf8")).toBe(sys);
    assertServerMirror("moorhen-scene.system-prompt.v1.md", sys);
  });

  const STRUCTURED = path.join(SCENE_DIR, "moorhen-scene.structured.v1.json");

  it("moorhen-scene.structured.v1.json matches the strict profile", () => {
    const serialised = serialiseJsonSchema(buildStructuredJsonSchema());
    if (process.env.UPDATE_SCHEMA) writeFileSync(STRUCTURED, serialised);
    expect(existsSync(STRUCTURED), "committed structured profile missing; run with UPDATE_SCHEMA=1").toBe(true);
    expect(serialised).toBe(readFileSync(STRUCTURED, "utf8"));
    assertServerMirror("moorhen-scene.structured.v1.json", serialised);
  });

  it("the strict profile obeys OpenAI Structured Outputs shape rules", () => {
    // Walk every node and assert the invariants strict mode enforces: no dropped
    // vocabulary survives, oneOf is gone, and every object is closed with all
    // keys required. (The lossy constraints are re-checked by parseScene.)
    const FORBIDDEN = [
      "pattern", "format", "minimum", "maximum", "exclusiveMinimum",
      "exclusiveMaximum", "multipleOf", "minLength", "maxLength", "minItems",
      "maxItems", "uniqueItems", "default", "oneOf", "allOf", "not", "$schema",
      "prefixItems", // Azure strict rejects tuple arrays; must be lowered to items
    ];
    // eslint-disable-next-line @typescript-eslint/no-explicit-any
    const walk = (node: any): void => {
      if (Array.isArray(node)) return node.forEach(walk);
      if (!node || typeof node !== "object") return;
      for (const key of FORBIDDEN) {
        expect(key in node, `forbidden keyword "${key}" leaked into the strict profile`).toBe(false);
      }
      const isObjectNode =
        node.properties !== undefined ||
        node.type === "object" ||
        (Array.isArray(node.type) && node.type.includes("object"));
      if (isObjectNode && node.properties) {
        expect(node.additionalProperties).toBe(false);
        expect([...(node.required ?? [])].sort()).toEqual(
          Object.keys(node.properties).sort(),
        );
      }
      const isArrayNode =
        node.type === "array" ||
        (Array.isArray(node.type) && node.type.includes("array"));
      if (isArrayNode) {
        // Every array must carry `items` (no bare/tuple arrays) — Azure strict.
        expect(node.items, "array node missing items").toBeDefined();
      }
      for (const v of Object.values(node)) walk(v);
    };
    walk(buildStructuredJsonSchema());
  });

  it("the shipped authoring guide's scene examples still validate", () => {
    // moorhen-scene-authoring.v1.md is hand-written (not generated from Zod) and
    // ships as ccp4i2 package data for external adopters to feed their own model.
    // Its examples are the part that rots silently when the schema moves — the
    // deprecated-domain divergence this guard was added for shipped docs whose
    // every domain example the validator rejected. Parse each complete scene
    // block; skip schematic ones (placeholders like `scene: <string>`) and
    // fragments that are not whole scenes.
    const guide = path.join(SERVER_CONTRACTS_DIR, "moorhen-scene-authoring.v1.md");
    expect(existsSync(guide), "authoring guide missing from scene_contracts").toBe(true);
    const md = readFileSync(guide, "utf8");

    const blocks = [...md.matchAll(/```yaml\n([\s\S]*?)```/g)].map((m) => m[1]);
    expect(blocks.length, "expected yaml examples in the guide").toBeGreaterThan(5);

    // Skip blocks that are illustrative rather than complete: schematic
    // placeholders (`scene: <string>`), and any block using `[ ... ]` / `...`
    // elision for a value the validator would then see as empty.
    const schematic = (b: string) =>
      /<[a-z][^>]*>/i.test(b) || /\.\.\./.test(b);

    let whole = 0;
    let fragments = 0;
    for (const block of blocks) {
      if (schematic(block)) continue;

      if (/^\s*scene:/.test(block)) {
        expect(() => parseScene(block), `guide example failed to validate:\n${block}`).not.toThrow();
        whole++;
        continue;
      }

      // Most examples are fragments (a bare `domains:` or `elements:` list).
      // Those are where the rot actually showed: every documented domain used a
      // shape the validator rejected. Wrap a fragment in a minimal scene so it
      // is checked too.
      const top = block.match(/^([a-zA-Z]+):/m)?.[1];
      if (top !== "domains" && top !== "elements" && top !== "superpose") continue;
      // Declare every name the fragment references (coords via file/move/onto,
      // dictionaries via `dictionaries: [a, b]`) so cross-reference checks pass.
      const coords = [...block.matchAll(/\b(?:file|move|onto):\s*([\w-]+)/g)].map((m) => m[1]);
      const dicts = [...block.matchAll(/dictionaries:\s*\[([^\]]*)\]/g)].flatMap((m) =>
        m[1].split(",").map((d) => d.trim()).filter(Boolean),
      );
      const uniq = (xs: string[]) => xs.filter((n, i, a) => a.indexOf(n) === i);
      const files =
        top === "domains"
          ? ""
          : "files:\n" +
            uniq(coords).map((n) => `  - { name: ${n}, pdb: 1abc }\n`).join("") +
            uniq(dicts)
              .map((n) => `  - { name: ${n}, kind: dictionary, url: https://example/${n}.cif }\n`)
              .join("");
      const wrapped = `scene: guide-fragment\nversion: 1\n${files}${block}`;
      expect(() => parseScene(wrapped), `guide fragment failed to validate:\n${block}`).not.toThrow();
      fragments++;
    }
    expect(whole, "no complete scene examples were checked").toBeGreaterThan(0);
    expect(fragments, "no domain/element fragments were checked").toBeGreaterThan(3);
  });

  it("the strict profile prunes the deprecated domain form but keeps the LSQ shorthand", () => {
    // `chain`/`range` are the deprecated domain fields AND the current superpose
    // LSQ shorthand. STRUCTURED_PRUNE.scopedProps drops them only from the
    // domain object (matched on its `selection`+`color` siblings); pruning by
    // bare name would strip the LSQ form too. Guards that scoping.
    const domains: string[][] = [];
    const lsq: string[][] = [];
    // eslint-disable-next-line @typescript-eslint/no-explicit-any
    const walk = (node: any): void => {
      if (Array.isArray(node)) return node.forEach(walk);
      if (!node || typeof node !== "object") return;
      const props = node.properties;
      if (props && typeof props === "object") {
        const keys = Object.keys(props);
        if (keys.includes("name") && keys.includes("color")) domains.push(keys.sort());
        if (keys.includes("matches")) lsq.push(keys.sort());
      }
      for (const v of Object.values(node)) walk(v);
    };
    walk(buildStructuredJsonSchema());

    expect(domains.length, "expected one domains[] item schema").toBe(1);
    expect(domains[0]).toEqual(["color", "name", "selection"]);
    expect(lsq.length, "expected one lsq superpose branch").toBe(1);
    expect(lsq[0]).toContain("chain");
    expect(lsq[0]).toContain("range");
  });

  it("the strict profile stays under Azure's 100-property cap (with headroom)", () => {
    // Azure OpenAI hard-caps a strict json_schema at 100 object properties total
    // and 5 nesting levels. The authoring-core prune (STRUCTURED_PRUNE) keeps us
    // under; this guard fails loudly if a schema addition pushes it back over,
    // rather than the model 400ing in production.
    let properties = 0;
    let maxDepth = 0;
    // eslint-disable-next-line @typescript-eslint/no-explicit-any
    const walk = (node: any, depth: number): void => {
      if (Array.isArray(node)) return node.forEach((n) => walk(n, depth));
      if (!node || typeof node !== "object") return;
      const here = node.properties ? depth + 1 : depth;
      if (node.properties) {
        properties += Object.keys(node.properties).length;
        maxDepth = Math.max(maxDepth, here);
      }
      for (const v of Object.values(node)) walk(v, here);
    };
    walk(buildStructuredJsonSchema(), 0);
    expect(properties).toBeLessThanOrEqual(90); // ≤100 cap, ≥10 headroom
    expect(maxDepth).toBeLessThanOrEqual(5);
  });
});

// --- a minimal portable scene used across validity tests ------------------
const VALID_CORE = {
  scene: "demo",
  version: 1,
  files: [{ name: "prot", pdb: "1abc" }],
  elements: [
    {
      file: "prot",
      representations: [{ style: "CRs", colour: "by-domain", alpha: 0.8 }],
    },
  ],
  view: { centre: { file: "prot", selection: "//A" } },
};

describe("validity", () => {
  it("accepts a minimal portable scene", () => {
    expect(validateScene(VALID_CORE).errors).toEqual([]);
  });

  it("rejects unknown keys (strict)", () => {
    const { errors } = validateScene({ ...VALID_CORE, wibble: 1 });
    expect(errors.length).toBeGreaterThan(0);
  });

  it("flags a dangling activeMap cross-reference", () => {
    const { errors } = validateScene({ ...VALID_CORE, activeMap: "nope" });
    expect(errors.some((e) => e.path === "activeMap")).toBe(true);
  });

  it("flags an element referencing an unknown file", () => {
    const { errors } = validateScene({
      ...VALID_CORE,
      elements: [{ file: "ghost" }],
    });
    expect(errors.some((e) => e.path.includes("elements"))).toBe(true);
  });

  it("requires exactly one file source", () => {
    expect(
      validateScene({ ...VALID_CORE, files: [{ name: "x" }] }).errors.length,
    ).toBeGreaterThan(0);
    expect(
      validateScene({
        ...VALID_CORE,
        files: [{ name: "x", pdb: "1abc", url: "https://e/x.cif" }],
      }).errors.length,
    ).toBeGreaterThan(0);
  });

  it("validates the superpose discriminated union", () => {
    const ssm = {
      scene: "sup",
      version: 1,
      files: [
        { name: "a", pdb: "1abc" },
        { name: "b", pdb: "2def" },
      ],
      superpose: [
        { method: "ssm", move: "b", onto: "a", movChain: "A", refChain: "A" },
      ],
    };
    expect(validateScene(ssm).errors).toEqual([]);
    // unknown move file → cross-ref error
    const bad = { ...ssm, superpose: [{ ...ssm.superpose[0], move: "zzz" }] };
    expect(validateScene(bad).errors.some((e) => e.path.includes("move"))).toBe(
      true,
    );
  });

  describe("superpose method: matrix (a server-computed transform)", () => {
    const files = [
      { name: "a", pdb: "1abc" },
      { name: "b", pdb: "2def" },
    ];
    const identity = [1, 0, 0, 0, 1, 0, 0, 0, 1];
    const entry = {
      method: "matrix",
      move: "b",
      mat: identity,
      vec: [-0.31, 0.12, 0.05],
      fitted: { onto: "a", atoms: 47, radius: 15, rmsd: 0.21 },
    };
    const scene = (sp: unknown) => ({ scene: "m", version: 1, files, superpose: [sp] });

    it("accepts a full entry, and one without provenance or radius", () => {
      expect(validateScene(scene(entry)).errors).toEqual([]);
      expect(validateScene(scene({ ...entry, fitted: undefined })).errors).toEqual([]);
      // a global fit has no radius; null (as JSON from the server) is fine too
      expect(
        validateScene(scene({ ...entry, fitted: { onto: "a", atoms: 300, rmsd: 0.4 } })).errors,
      ).toEqual([]);
      expect(
        validateScene(scene({ ...entry, fitted: { ...entry.fitted, radius: null } })).errors,
      ).toEqual([]);
    });

    it("rejects a mat that is not nine numbers and a vec that is not three", () => {
      const eightErrs = validateScene(scene({ ...entry, mat: identity.slice(0, 8) })).errors;
      expect(eightErrs.some((e) => e.path.includes("mat"))).toBe(true);
      const tenErrs = validateScene(scene({ ...entry, mat: [...identity, 0] })).errors;
      expect(tenErrs.some((e) => e.path.includes("mat"))).toBe(true);
      const vecErrs = validateScene(scene({ ...entry, vec: [1, 2] })).errors;
      expect(vecErrs.some((e) => e.path.includes("vec"))).toBe(true);
    });

    it("cross-references move and fitted.onto against files[]", () => {
      const move = validateScene(scene({ ...entry, move: "zzz" })).errors;
      expect(move.some((e) => e.path.includes("move"))).toBe(true);
      const onto = validateScene(
        scene({ ...entry, fitted: { ...entry.fitted, onto: "zzz" } }),
      ).errors;
      expect(onto.some((e) => e.path.includes("fitted") && e.path.includes("onto"))).toBe(true);
    });

    it("has no top-level onto and takes no ssm/lsq fields (strict)", () => {
      expect(validateScene(scene({ ...entry, onto: "a" })).errors.length).toBeGreaterThan(0);
      expect(validateScene(scene({ ...entry, movChain: "A" })).errors.length).toBeGreaterThan(0);
    });

    it("is pruned from the strict authoring profile (machine output, not authored)", () => {
      const json = JSON.stringify(buildStructuredJsonSchema());
      expect(json).not.toContain('"matrix"');
      // ...but the published contracts still carry it
      expect(JSON.stringify(buildJsonSchemas().core)).toContain('"matrix"');
    });
  });
});

describe("map masking (derived maps)", () => {
  const base = {
    scene: "m",
    version: 1,
    files: [
      { name: "prot", pdb: "1abc" },
      { name: "refl", url: "http://x/y.mtz", kind: "mtz" },
    ],
  };

  it("accepts a mask recipe rendered via maps[].from", () => {
    const s = {
      ...base,
      maskMaps: [
        { name: "masked", map: "refl", model: "prot", selection: "//A/50", radius: 5 },
      ],
      maps: [{ name: "view", from: "masked", contourLevel: 1.2 }],
    };
    expect(validateScene(s).errors).toEqual([]);
  });

  it("accepts a mask sourced from a file-backed maps[] entry (columns route)", () => {
    const s = {
      ...base,
      maps: [
        { name: "full", file: "refl", columns: { F: "FWT", PHI: "PHWT" }, visible: false },
        { name: "view", from: "masked" },
      ],
      maskMaps: [{ name: "masked", map: "full", model: "prot", selection: "//A" }],
    };
    expect(validateScene(s).errors).toEqual([]);
  });

  it("allows chaining: a mask whose source is an earlier mask output", () => {
    const s = {
      ...base,
      maskMaps: [
        { name: "m1", map: "refl", model: "prot" },
        { name: "m2", map: "m1", model: "prot", keep: "outside" },
      ],
      maps: [{ name: "view", from: "m2" }],
    };
    expect(validateScene(s).errors).toEqual([]);
  });

  it("rejects a forward/self reference in the mask source (keeps chaining acyclic)", () => {
    const s = {
      ...base,
      maskMaps: [
        { name: "m1", map: "m2", model: "prot" }, // m2 defined later
        { name: "m2", map: "refl", model: "prot" },
      ],
    };
    const { errors } = validateScene(s);
    expect(errors.some((e) => e.path === "maskMaps[0].map")).toBe(true);
  });

  it("accepts keep: inside/outside and rejects the removed invert field", () => {
    const ok = {
      ...base,
      maskMaps: [{ name: "m", map: "refl", model: "prot", keep: "inside" }],
      maps: [{ name: "view", from: "m" }],
    };
    expect(validateScene(ok).errors).toEqual([]);
    const bad = {
      ...base,
      maskMaps: [{ name: "m", map: "refl", model: "prot", invert: true }],
    };
    expect(validateScene(bad).errors.length).toBeGreaterThan(0);
  });

  it("rejects a maps[] entry with both file and from", () => {
    const s = {
      ...base,
      maskMaps: [{ name: "masked", map: "refl", model: "prot" }],
      maps: [{ name: "view", file: "refl", from: "masked" }],
    };
    expect(validateScene(s).errors.length).toBeGreaterThan(0);
  });

  it("rejects a maps[] entry with neither file nor from", () => {
    const s = { ...base, maps: [{ name: "view", contourLevel: 1 }] };
    expect(validateScene(s).errors.length).toBeGreaterThan(0);
  });

  it("rejects a mask model that is not a coordinates file", () => {
    const s = {
      ...base,
      maskMaps: [{ name: "masked", map: "refl", model: "refl" }], // refl is mtz
    };
    const { errors } = validateScene(s);
    expect(errors.some((e) => e.path === "maskMaps[0].model")).toBe(true);
  });
});

describe("hints + honoured geometry", () => {
  it("accepts scene-level lighting/effects hints", () => {
    const s = {
      ...VALID_CORE,
      hints: {
        lighting: { direction: [1, 1, 1], ambient: "#202020", shininess: 32 },
        effects: { ssao: { enabled: true, radius: 0.5 }, edgeDetect: { enabled: true } },
      },
    };
    expect(validateScene(s).errors).toEqual([]);
  });

  it("accepts per-representation honoured geometry (Å)", () => {
    const s = {
      ...VALID_CORE,
      elements: [
        {
          file: "prot",
          representations: [
            { style: "CBs", geometry: { bondRadius: 0.2, ballRadius: 0.4 } },
            { style: "CRs", geometry: { ribbonHelixWidth: 1.4 } },
          ],
        },
      ],
    };
    expect(validateScene(s).errors).toEqual([]);
  });

  it("rejects unknown keys in hints and geometry (strict)", () => {
    expect(
      validateScene({ ...VALID_CORE, hints: { lighting: { glow: 1 } } }).errors
        .length,
    ).toBeGreaterThan(0);
    expect(
      validateScene({
        ...VALID_CORE,
        elements: [
          { file: "prot", representations: [{ style: "CBs", geometry: { width: 2 } }] },
        ],
      }).errors.length,
    ).toBeGreaterThan(0);
  });

  it("rejects a non-positive bond radius", () => {
    const { errors } = validateScene({
      ...VALID_CORE,
      elements: [
        { file: "prot", representations: [{ style: "CBs", geometry: { bondRadius: 0 } }] },
      ],
    });
    expect(errors.length).toBeGreaterThan(0);
  });
});

describe("profiles (portable vs permissive)", () => {
  const sceneWithFileId = {
    scene: "p",
    version: 1,
    files: [{ name: "x", fileId: 7, projectId: "uuid-1" }],
    elements: [{ file: "x" }],
  };

  it("permissive accepts ccp4i2 deployment refs", () => {
    expect(validateScene(sceneWithFileId).errors).toEqual([]);
  });

  it("strict-portable rejects ccp4i2 deployment refs", () => {
    const { errors } = validateScene(sceneWithFileId, { portable: true });
    expect(errors.length).toBeGreaterThan(0);
  });

  it("accepts fileId qualified by projectName instead of projectId", () => {
    const s = {
      ...sceneWithFileId,
      files: [{ name: "x", fileId: 7, projectName: "apo-lysozyme" }],
    };
    expect(validateScene(s).errors).toEqual([]);
  });

  it("accepts job+param qualified by projectName", () => {
    const s = {
      ...sceneWithFileId,
      files: [{ name: "x", job: 3, param: "XYZOUT", projectName: "apo-lysozyme" }],
    };
    expect(validateScene(s).errors).toEqual([]);
  });

  it("accepts fileId with NO project qualifier (fileId is globally unique)", () => {
    const s = { ...sceneWithFileId, files: [{ name: "x", fileId: 7 }] };
    expect(validateScene(s).errors).toEqual([]);
  });

  it("still requires a project qualifier for job+param (needs project→jobs scope)", () => {
    const s = { ...sceneWithFileId, files: [{ name: "x", job: 3, param: "XYZOUT" }] };
    const { errors } = validateScene(s);
    expect(errors.some((e) => e.path.includes("projectId"))).toBe(true);
  });
});

describe("real authored scene (fixture-corpus seed)", () => {
  it("the demo fixture validates end-to-end through the live contract", () => {
    const TEST_DIR = path.dirname(fileURLToPath(import.meta.url));
    const yaml = readFileSync(
      path.join(TEST_DIR, "fixtures/demo.scene.yaml"),
      "utf8",
    );
    const scene = parseScene(yaml);
    expect(scene.scene).toBe("gamma-demo");
    // the step-2 additions survive the parse (not stripped)
    expect(scene.hints?.lighting?.shininess).toBe(24);
    expect(scene.elements?.[0].representations?.[1].geometry?.bondRadius).toBe(
      0.18,
    );
    // pdb: ref ⇒ portable: also validates under the upstreamable core profile
    expect(() => parseScene(yaml, { portable: true })).not.toThrow();
  });
});

describe("editor markers (in-app conformance squiggles)", () => {
  const ERR = 8; // monaco.MarkerSeverity.Error

  it("parses dotted+bracket paths to segments", () => {
    expect(pathToSegments("elements[0].representations[1].style")).toEqual([
      "elements",
      0,
      "representations",
      1,
      "style",
    ]);
  });

  it("no markers for a valid scene", () => {
    const yaml = "scene: x\nversion: 1\nfiles:\n  - { name: a, pdb: 1abc }\n";
    expect(sceneMarkers(yaml, ERR)).toEqual([]);
  });

  it("locates a bad representation style at its source line", () => {
    const yaml = [
      "scene: x",
      "version: 1",
      "files:",
      "  - { name: a, pdb: 1abc }",
      "elements:",
      "  - file: a",
      "    representations:",
      "      - { style: NOPE }",
    ].join("\n");
    const markers = sceneMarkers(yaml, ERR);
    expect(markers.length).toBeGreaterThan(0);
    // the offending style is on line 8
    expect(markers.some((m) => m.startLineNumber === 8 && m.severity === ERR)).toBe(
      true,
    );
  });
});

describe("LLM authoring brief (generated from the contract)", () => {
  const brief = buildSceneBrief();

  it("is compact (≪ the 38KB prose grammar) and prints its size", () => {
    const chars = brief.length;
    const approxTokens = Math.round(chars / 4);
    // eslint-disable-next-line no-console
    console.log(
      `\n[scene brief] ${chars} chars ≈ ${approxTokens} tokens\n` +
        "──────────────────────────────────────────\n" +
        brief +
        "\n──────────────────────────────────────────",
    );
    // ~7.9k before `annotations` (a three-branch union, ~1.2k); still a fifth
    // of the prose grammar.
    expect(chars).toBeLessThan(10000); // vs ~38000 for the .md
  });

  it("teaches the CURRENT format (not the stale grammar)", () => {
    expect(brief).toContain("relativeUrl");
    expect(brief).toContain("geometry");
    expect(brief).toContain("hints");
    expect(brief).toContain("edgeDetect");
    expect(brief).not.toContain('"outline"'); // removed effect
  });

  it("enumerates valid representation styles + colour schemes authoritatively", () => {
    expect(brief).toContain('"CRs"');
    expect(brief).toContain('"MolecularSurface"');
    expect(brief).toContain('"by-domain"');
  });
});

describe("parseScene", () => {
  it("parses YAML and strips a code fence", () => {
    const yaml = "```yaml\nscene: x\nversion: 1\n```";
    expect(parseScene(yaml)).toMatchObject({ scene: "x", version: 1 });
  });

  it("throws SceneParseError on invalid scene", () => {
    expect(() => parseScene("scene: x\nversion: 99")).toThrow(SceneParseError);
  });
});

describe("normaliseGeneratedScene (LLM ingest tidy-up)", () => {
  it("strips explicit nulls that strict Structured Outputs emits", () => {
    // Strict mode makes every optional present-as-null; Zod optional ≠ null,
    // so these must be dropped before parseScene sees them.
    const json = JSON.stringify({
      scene: "s",
      version: 1,
      files: [{ name: "prot", pdb: "1abc" }],
      view: { centre: { file: "prot", selection: "//A" }, zoom: null, origin: null },
      hints: null,
    });
    const out = normaliseGeneratedScene(json);
    expect(out).not.toContain("null");
    const parsed = parseScene(out);
    expect(parsed).toMatchObject({ scene: "s", version: 1 });
    expect(parsed.view?.zoom).toBeUndefined();
  });

  it("strips a ```json fence and re-serialises to YAML", () => {
    const fenced = "```json\n{\"scene\":\"s\",\"version\":1}\n```";
    const out = normaliseGeneratedScene(fenced);
    expect(out).not.toContain("```");
    expect(parseScene(out)).toMatchObject({ scene: "s", version: 1 });
  });

  it("leaves plain YAML without nulls essentially unchanged in meaning", () => {
    const yaml = "scene: s\nversion: 1\n";
    expect(parseScene(normaliseGeneratedScene(yaml))).toMatchObject({
      scene: "s",
      version: 1,
    });
  });

  it("falls back to the raw text when it doesn't parse", () => {
    const junk = "this is: not: valid: yaml: [";
    expect(normaliseGeneratedScene(junk)).toBe(junk);
  });

  it("keeps array elements (only object nulls are dropped)", () => {
    const json = JSON.stringify({
      scene: "s",
      version: 1,
      domains: [{ name: "d", selection: "//A", color: "#112233" }],
    });
    const parsed = parseScene(normaliseGeneratedScene(json));
    expect(parsed.domains).toHaveLength(1);
  });
});
