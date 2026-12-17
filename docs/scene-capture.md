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

A scene may come with a **picture of the view** (`THUMBIN`, a PNG), which the
task copies out as `THUMBOUT` (file type 43, `image/png`,
`CPictureDataFile`) and the report shows. The viewer's *Save to project*
takes one at the moment of saving, by drawing the scene and copying the
canvas in the same task (`lib/moorhen-thumbnail.ts`): a WebGL drawing
buffer is cleared once composited, so draw-then-copy must be one step.

## Pictures without a viewer: `scene_render`

A scene is also a thing to *render*: a figure for a report, a thumbnail for a
scene nobody has opened, a picture an agent can look at. Moorhen draws with
WebGL and WebAssembly, so that needs a browser engine, which the server does
not carry. The rule from run targets applies: **CCP4i2 builds the generic
capability with a hook; the deployment registers what it has.**

- **The contract.** A *scene renderer* is an HTTP service:
  `POST <url>/render` with `{"yaml", "project", "width", "height"}`, answering
  `200 image/png` or a JSON `{"error"}` with another status; `GET /health`.
  A deployment registers one by setting `CCP4I2_SCENE_RENDERER_URL` in the
  environment of the API process (validation reads it) and of whatever runs
  jobs (the task reads it). If the renderer wants a bearer, set
  `CCP4I2_SCENE_RENDERER_TOKEN` in both places too: its own variable, because
  the desktop's `CCP4I2_LOCAL_SESSION_TOKEN` is also the desktop *marker*
  (settings, preferences, the parent watchdog switch on it) and a server must
  never set it. The task falls back to the desktop token only when no renderer
  token is given; the desktop app sets both. A renderer should answer within
  about 220 s, under the 240 s request limit some ingresses impose; the task
  waits 300 s.
- **The task.** `scene_render` (`wrappers/scene_render/`, CCP4-free) takes a
  scene and a size, asks the registered renderer, and writes the PNG as
  `IMAGEOUT`. With no renderer registered its `validity()` says so, so the
  Run dialog explains rather than the job failing. It is the *What next* of
  `scene_capture`.
- **The desktop app's renderer** (`client/main/ccp4i2-scene-renderer.ts`):
  the app is a browser engine, so it registers a loopback service before it
  spawns the Django server. A request opens a hidden window on the app's own
  render page (`/ccp4i2/render?project=<uuid>`, a Moorhen with
  the project's context and nothing loaded), which publishes
  `window.__ccp4i2Render`; the main process hands it the YAML, the page
  applies it with the loaders every viewer uses, waits for the maps to
  land, photographs the canvas, and the PNG goes back. One render at a time:
  the hidden window is a whole Moorhen. The window has background
  throttling off, or its animation frames would never fire.
- **The reference renderer** (`scripts/scene-renderer-headless.mjs`) provides
  the same contract from headless Chrome, for a dev server, a container in a
  server deployment, or CI: `--host 0.0.0.0` to serve a network, `--token`
  (or the environment variable) to require the bearer, and the page's own
  credential as `--page-header "Name: value"` (repeatable), `--page-header-file`
  or `--page-header-command`, the last two re-read before every render so a
  token that expires hourly, a managed identity's for instance, keeps a
  five-hour gallery pass alive. A header file that cannot be read or a
  command that fails ends that render at once with the error, rather than
  waiting out the page timeout without a credential.
- **A big campaign is a long job, and the pass must survive being stopped.**
  Materia's worker stopped every job at a literal hour; a gallery over a few
  hundred events takes longer. The limit is now `CCP4I2_JOB_TIMEOUT_S` on the
  worker (0 for none), and a job it stops gets the reason in its own
  `diagnostic.xml` (`set_job_status --message`), where before it was FAILED
  with no word why. The gallery registers each picture as a `File` the moment
  it is written, with the gleaner's own key (job + parameter name), so a pass
  stopped early keeps what it made and the next "only missing" pass starts
  where it stopped, instead of re-rendering everything and leaving events
  pointing at pictures with no file row.
- **Throughput comes from two places.** The task keeps several renders in
  flight (`CONCURRENCY`, or the deployment's `CCP4I2_SCENE_RENDERER_CONCURRENCY`,
  one per renderer replica): scenes are composed and outcomes recorded on the
  job's thread, only the HTTP calls run in parallel, so the ORM is never
  touched from a worker thread. And the headless renderer keeps its page
  warm: Moorhen's start-up on a software GPU, not the scene, is most of a
  picture's cost, so a page is reused for the next render of the same
  project at the same size, the page clearing its molecules and maps between
  scenes (`RenderViewerApi.clear`), and replaced after `--renders-per-page`
  renders, on a change of project or size, or when a render fails. Events are
  planned dataset by dataset, so consecutive renders usually share a page.
- **The tile, composition 2** (Materia's first full passes, 2026-12-16): the
  pocket framed, not the ligand (the pose's extent plus 4.5 A each side,
  never less than 15 A across: `scene_camera.POCKET_MARGIN`, `MIN_FRAME`);
  the ribbon at half opacity with the residues within 4.5 A of the pose as
  ball-and-stick in pocket grey (`scene_gallery.contact_residue_cids`); the
  pose as `CBs` with a heavy-atom selection, because the `ligands` style
  draws every atom whatever the selection says and the hydrogens were most
  of the clutter; the event map carved to 2 A around the pose with
  `maskMaps`, its source hidden; and the depth window on the pose
  (`view.slab`), which sets clip and fog together. Each picture records the
  composition it was made with (`CampaignEvent.picture_composition`,
  `pandda_scene.GALLERY_COMPOSITION`); bump the number when the look
  changes and the next "only missing" pass renders the old ones again
  (`REDO_STALE`, on by default; `ONLY_MISSING` off still redoes everything).
  Three viewer defects surfaced on the way and are fixed in the resolver:
  Moorhen's map colour store holds 0 to 255 and we dispatched 0 to 1, so
  every scene map was near black; a map just added is initialised by
  Moorhen's managers in an effect, which overwrote state dispatched before
  it ran (the masked map stayed at Coot's own level); and nothing redrew a
  map after its state changed before a headless capture. The resolver now
  waits for the map, applies the state, and contours it again.
- **A tile in a site takes the site's camera** (composition 3). A
  CampaignSite saves Moorhen's view when it is adopted: origin, quaternion
  and zoom, beside its radius. An event whose centroid lies in a site that
  saved an orientation is framed with the site's quaternion and centre, at
  twice the site's radius and never less than 15 A across
  (`scene_gallery.site_view`, nearest site by `campaign_matrix
  .site_for_event`), so every tile of a site shares one view and poses can
  be compared across datasets; the view a click on the tile opens is built
  the same way (`pandda_events.galleryScene`). An event in no site, or in a
  site without a saved view, keeps the pose-axis camera. `SITE_VIEW` turns
  it off. The adopter's view is therefore the site's view: worth choosing
  with care when a site is saved.
- **A pass can stop at a resolution.** `MAX_RESOLUTION` (0 for no limit)
  leaves out every event of a dataset whose latest refined reflections are
  worse than that, read from the MTZ header the way the PanDDA staging
  reads it (`lib.pandda_export.dataset_resolution`); a dataset whose
  resolution is unknown is kept. For a campaign triaged at 2.7 A that drops
  a third of the datasets and their noisier events before any render.
- **The gallery request names no project.** Every ref in a gallery scene
  carries its own project id, so the renderer keeps one page warm for the
  whole pass instead of one per dataset; Materia saw no gain from the warm
  page because consecutive events were in different projects.
- **The contact sheet has an Unassigned tab and an All tab** beside the
  sites (`member_projects` now lists every event of a dataset with the
  sites it falls in, `events[]`). A fresh campaign with no annotated sites
  opens on Unassigned, which is every event it has; those tiles show the
  picture and open Moorhen but take no verdict, because a verdict is given
  at a site, and the buttons say so.
- **The gallery job's report is a grid** (`addPictureGrid`,
  `CCP4i2ReportPictureGrid`): thumbnails that reflow with the page, each
  fetched only as it scrolls into view, a click opening the full picture.
- **A managed identity gets in by app role, not group.** Its token is
  app-only (`idtyp: app`) with `roles` and no `groups`, and a Microsoft 365
  group cannot contain a service principal, so the group rule can never admit
  it. `ccp4i2-api` 0.8.0 adds `ALLOWED_AZURE_AD_APP_ROLES`: an app token
  carrying one of those roles is admitted without the group check, for GET,
  HEAD and OPTIONS only. The render page only reads, so that is enough.
- **The render page lives outside the login gate** (`app/ccp4i2/render`, with
  its own provider layout and no `RequireAuth`), because a headless browser
  cannot complete an interactive login; the Next middleware admits it with a
  bearer, and its API calls carry whatever the renderer injects. On the
  desktop, where `RequireAuth` is off, nothing changes.

## Two front doors, one task

- **From the viewer.** The Scenes tab has *Save to project* beside *Save*.
  It creates a `scene_capture` job in the page's project (titled after the
  scene), uploads the editor's YAML as `SCENEIN`, runs the job and links to
  it. Everything a lifted scene refers to is already a project file, so
  these scenes apply without further work. The button is absent when the
  page has no project (the campaign viewer).
- **From the task chooser** (Model building and Graphics), for a
  `.scene.yaml` from elsewhere: the ordinary file picker.

## A gallery for a fragment campaign: `scene_gallery`

Triage wants a contact sheet. `scene_gallery` (`wrappers/scene_gallery/`)
pictures every PanDDA event of a campaign the same way: the receipt's apo
model as ribbon, the autobuilt pose as sticks, the event map close around
it, and a **standard camera** from the pose itself
(`lib/utils/scene_camera.py`): fit an ellipsoid to the ligand's atoms and
look along its shortest principal axis, so its largest face is presented;
hold the longest axis across the picture, so roll is fixed; put the camera on
the side with fewer protein atoms, so it looks into the pocket's mouth. The
ligand supplies the frame, so no reference structure is needed and datasets
of one site read the same way. The convention was checked by rendering: the
longest-axis view shows the ligand end-on, as it should.

One job per render pass, created from the campaign page's *Render gallery*
button in the parent project, incremental: each `CampaignEvent` records the
job and output parameter its picture is under (`picture_job`,
`picture_param`), and the next pass pictures only events without one. The
overview resolves the picture's file id per cell (`picture_file_id`), and the
member table's **Pictures** switch turns the site matrix into tiles with the
verdict in the corner, each opening the event in Moorhen. A still is a
filter, not a verdict: the tile sorts the obvious, the viewer decides the
rest.

### The contact sheet

Twenty sites at a tile's width is three metres of table, so the pictures
have their own page: `/ccp4i2/campaigns/<id>/sheet`, one site at a time, a
grid of every dataset's event there at a size the eye can judge, my
undecided first, then the disputed, then by hit probability. Each tile
carries the verdict buttons (the control the campaign viewer's site drawer
uses, now shared), the other reviewers' badges, and opens the event in
Moorhen on click or Enter; `h`, `u`, `e` record a verdict from the keyboard
and the arrows move. The site tabs show how many tiles still wait for my
verdict, and the sheet can start the gallery job for missing pictures. The
matrix on the campaign page stays the map; the sheet is where triage
happens.

**A pass over part of a campaign.** `SITES` on `scene_gallery` takes site
names, comma separated, `*` as a wildcard (`RXL*`): only events lying within
one of those sites are pictured, by the rule the overview uses to put an
event at a site (within the radius, and the dataset in the parent's frame).
A big campaign can then be pictured a site family at a time. Which site's
view frames a tile is not affected: the nearest of all the campaign's sites.
A name that matches no site fails the job and lists the names there are.

**A tile opens as itself.** The click goes to the campaign viewer with
`tile=1` beside the event: the viewer loads nothing of the dataset and
applies the scene the picture was made from (`pandda_events.galleryScene`,
which calls the same `scene_gallery.compose_gallery_scene` the gallery
renders), so the first thing seen in three dimensions is the tile: the event
map around the autobuilt pose. That is the evidence a first pass judges; the
dataset's current model and its own maps answer a later question, and the
Campaign panel's *Load current model* moves on to them with the event laid
over, as a box in the site matrix opens. An event in no annotated site has no
site to move the camera, so that view centres on the event's centroid. A
receipt that cannot build the scene falls back to the dataset view.

## Follow-ups, in order

1. **Imported scenes with bundled assets.** A `.scene.zip` carries the files
   its `bundle:` refs name. The task should import those as imported files
   and rewrite the refs to `fileId`s, the way the import tasks do; the
   capture-from-viewer path never needs this.
2. **Reference checking.** Resolve `fileId` / `job`+`param` refs against the
   database at run time and fail the job, with the missing reference named,
   rather than let the viewer discover it.
3. **A server-side renderer**: headless Chrome behind the same contract, for
   deployments without the desktop app, so reports and agents get pictures
   there too.
4. **A project scenes view**: the files of type 41 as cards with their
   pictures (type 43), each opening Moorhen on its job.
5. **Gallery scale**: hundreds of events at tens of seconds each is hours on
   the desktop renderer; a server renderer, and rendering visible rows first,
   are the answers. Two fixed angles per event may read better than one.
