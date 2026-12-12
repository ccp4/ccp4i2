# Scenes in a project: the `scene_capture` task

A Moorhen scene is a portable YAML description of a view: which files to
load, how to draw them, which maps to contour, where the camera sits (the
format is the Zod schema under `client/renderer/lib/scene/`, mirrored for the
server under `ccp4i2/scene_contracts/`). Until now a scene reached a project
only when a task authored one about its own outputs (PanDDA receipts), and a
scene lifted from the viewer's Scenes tab could only be downloaded.

## The decision

**A scene is a file like any other, so it gets into a project the way every
file does: a job produces it.** The job is `scene_capture`
(`wrappers/scene_capture/`): a scene file in, the same scene out. That one
rule buys everything that was otherwise going to need building:

- the scene appears in the **job list**, under its own name, with a date;
- it is **gleaned** as a typed file (`application/moorhen-scene`, file type 41)
  with provenance, so it travels with project export and import;
- the job's **Moorhen preview applies it** (the loaders already treat a
  job's scene output as the authority on how its files look);
- the job's **report** says what the scene draws and which files it refers
  to, and offers *Open this scene in Moorhen*;
- discovery is the job list's search, and a scenes table later is a files
  query filtered by type, not a new model.

The alternative, uploading a scene straight into the project's files, was
rejected because it would be the only file in CCP4i2 with no job behind it.

## What the task does

`scene_capture` is CCP4-free. It parses the YAML, refuses anything that is
not a mapping with a `scene` name and a `version`, validates against the
ccp4i2 dialect schema when `jsonschema` is importable, and copies the input
bytes to `SCENEOUT.scene.yaml` untouched (comments and key order survive).
The output's annotation, and so the job list entry, is the `TITLE` parameter
if given, else the scene's own name. `program.xml` records the name, the
file references (each described: *project file 482*, *job 3 FPHIOUT*, *PDB
1m17*, *bundled assets/x.cif*), and counts of elements, maps, domains and
superpositions for the report. `capturedScene()` returns the scene as a dict
for the report's Moorhen link.

It does **not** yet resolve the references: a scene that names a file this
project does not have is accepted and fails only when applied. See below.

## Two front doors, one task

- **From the viewer.** The Scenes tab has *Save to project* beside *Save*.
  It creates a `scene_capture` job in the page's project (titled after the
  scene), uploads the editor's YAML as `SCENEIN`, runs the job and links to
  it. Everything a lifted scene refers to is already a project file, so
  these scenes apply without further work. The button is absent when the
  page has no project (the campaign viewer).
- **From the task chooser** (Model building and Graphics), for a
  `.scene.yaml` from elsewhere: the ordinary file picker.

## Follow-ups, in order

1. **Imported scenes with bundled assets.** A `.scene.zip` carries the files
   its `bundle:` refs name. The task should import those as imported files
   and rewrite the refs to `fileId`s, the way the import tasks do; the
   capture-from-viewer path never needs this.
2. **Reference checking.** Resolve `fileId` / `job`+`param` refs against the
   database at run time and fail the job, with the missing reference named,
   rather than let the viewer discover it.
3. **A thumbnail.** Capture a PNG from the viewer at save time and glean it
   as a second output, so a project scenes view can show pictures.
4. **A project scenes view**: the files of type 41 as cards, each opening
   Moorhen on its job.
