# Evaluating agents that drive CCP4i2

> **Status.** Design note, 2026-10-06; the harness was built on 2026-12-01
> (`server/ccp4i2/agent/eval/`, section 11 below). It follows
> [agentic-knowledge.md](agentic-knowledge.md), which describes what an
> agent is given: per-task judgements, routes and the MCP facade. This note
> covers how to tell whether a change to those makes agents better across
> the board, not just on the structure that prompted it. Built so far: the
> corpus (18 scenarios from the bundled demo data), live runs by Claude and
> Ollama agents on a scratch server, grading against the deposited facts,
> friction classification, the round report, the supervisor pass and the
> fixture snapshot. Not built: the replay job target (section 4.2) and the
> mrparse exclusion parameter (section 6.2); runs execute for real.

## 1. The problem: one dataset at a time

Until now the material has been tuned one trial at a time. An agent solves,
or fails to solve, one structure; we read what it did; we fix what misled
it. The week of CDK4/cyclin D1 (2026-10-05) shows both what this finds and
what it costs.

- Haiku placed CDK4 against a cyclin chain cut from another crystal's entry
  (6p8e), given to Phaser as a structure *already placed*. R-free stalled at
  0.42.
- Reading its transcript found three causes, none of them the one first
  guessed:
  - `list_tasks("phaser molrep molecular replacement")` returned nothing,
    because the query was matched as one phrase;
  - mrparse's judgement offered `phaser_simple_phil` first to every job.
    "One kind of molecule" was prose in the advice, not a condition;
  - nothing refused a fixed structure from another crystal.
- Each fix was checked on CDK4's files, and on nothing else.

Every fix to a judgement, a validity check or a facade tool may change what
an agent does on structures we are not looking at. A fix for dataset B can
quietly break dataset A, and the only check today is another expensive live
trial, on one dataset.

What is needed is a fixed set of scenarios that every change is measured
against, cheap enough to run on every change, and a routine for turning
failures into fixes that stay fixed.

## 2. What is being tested

Three things, which fail differently and are best tested separately.

| Layer | Example of a failure | Deterministic? |
|---|---|---|
| **The material**: judgements, validity checks | mrparse offers the single-model task for a complex | Yes: a pure function of a job's files |
| **The facade**: MCP tools | `list_tasks` finds nothing for a natural query | Yes, given the server's answers |
| **The agent's behaviour** given both | Haiku fills the fixed-structure slot with the second component | No: a model choosing, differently each run |

The first two can be tested like any other code. Only the third needs agent
runs, and those runs need not execute any crystallographic program, as §4
explains.

## 3. Tier 1: decision fixtures (no agent, no CCP4 programs)

Judgements read only what a job wrote: `program.xml`, `params.xml`,
`diagnostic.xml` and the job's KPIs, never `report_xml.xml`
(agentic-knowledge.md). Validity checks read a job's parameters and, at
submission, the headers of its input files. So a job's conclusions can be
recomputed in milliseconds from a snapshot of its directory, without
running anything.

**A fixture** is one scenario's jobs, recorded once from real runs. For
each job it keeps the files the judgement and validity checks read. The
large binary outputs are dropped. Input files are kept only as far as the
checks need them: an MTZ cut down to its header and a few reflections still
answers a cell check.

```
agent-fixtures/<scenario>/
  scenario.yaml            # what it is, its source, which entries to hide (§6)
  jobs/03_mrparse/         # params.xml, program.xml, diagnostic.xml, kpis.json
  jobs/05_phaser_simple_phil/
  inputs/                  # trimmed input files the validity checks open
  expect.yaml              # what each job should conclude
```

**The assertions**, in `expect.yaml`, state what a crystallographer would
check:

- each finished job's verdict outcome;
- the tasks its next steps offer, in order, and any that must not appear.
  For CDK4's mrparse: `phaser_pipeline_phil` first, `phaser_simple_phil`
  absent;
- for prepared-but-unrun jobs, the validity codes they must raise or must
  not. For CDK4: a Phaser job with 6p8e_B as the fixed structure raises
  210, a blocking error.

These are the "decision tables" that settle the regression worry directly.
A change to a judgement either keeps every expected decision across every
scenario or names the ones it changed.

**Where they come from.**
- The scripted help scenarios (`docs/user/tools/scenario_*.py`) already
  build real projects through i2run: MR, MR steps, experimental phasing,
  SHELX, predicted models, data reduction, refinement, ligands and more.
  Their job directories are the first fixtures.
- The held-out trials (rnase, cdk1 ternary, HypF Hg-SAD) add more.
- So does the CDK4/cyclin D1 project.

**Changing expectations.** When a judgement is changed on purpose, the run
lists every decision that moved. The reviewer accepts them by updating
`expect.yaml` in the same PR. A decision that moves without anyone meaning
it to is the regression this tier exists to catch.

**Where they run.** The judgement engine and the validity checks are
CCP4-free, so this tier joins the CI unit suites. It needs seconds, not
hours.

## 4. Tier 2: agent runs on replayed execution

Tier 1 cannot say whether an agent will *find* the right step, as the empty
task search showed. That takes an agent driving the real facade. What it
does not take is real crystallographic computing: a job whose inputs have
been run before can return what it returned then.

### 4.1 Why not record the MCP responses

The obvious harness records each tool call and its response, and replays
the response when the same call comes again. This breaks at the first fix.
A fix exists to make the agent do something different, and what it does
next was never recorded. After this week's changes Haiku would call
`phaser_pipeline_phil`, and no recording covers it. Replay keyed on request
bytes tests only that nothing changed.

### 4.2 Replay below the facade, keyed on meaning

So the harness replays at the one point where time is spent: running a job.
Everything above it is real:
- the Django server and its database (in a scratch home, never a live one);
- the REST API and the MCP facade;
- validation, filling in inputs from earlier jobs, and gleaning outputs;
- judgements.

**A replay job target.** The run-target registry (`ccp4i2/lib/dispatch/`)
already lets a deployment add a job target by naming its class in settings
(`CCP4I2_RUN_TARGETS`, `CCP4I2_JOB_TARGET`). The harness registers a
`replay` target in its own settings overlay, so no code in ccp4i2 knows it
exists. Its `run_job`:

1. computes the job's **key** from:
   - the task name;
   - a content hash of each input file, computed by the target. CCP4i2
     records a checksum only for imported files (`FileImport.checksum`),
     not for job outputs;
   - the parameters that were set, normalised (sorted, defaults dropped).
2. on a **hit**, copies the recorded job's outputs into the new job's
   directory, then lets the normal finishing path run: gleaning registers
   the output files, the KPIs are stored, and the status becomes the
   recorded status. The agent sees a real job that finished instantly.
3. on a **miss**, follows the run's policy:
   - *regression* runs stop the scenario and record where, and with what
     key, the agent left the recordings. That location is itself a finding:
     either a new route the agent took, or a fix that sent it somewhere
     unrecorded.
   - *exploration* runs execute the job for real (the `local` target),
     within a budget of CCP4 hours, and add it to the recordings.

Chained jobs keep their keys stable. A replayed job's outputs are the
recorded files, byte for byte, so the next job's key matches the recording
made after that same job.

A recording is one run of each program, so randomness in a program's own
search (Phaser, ModelCraft) is frozen. That is acceptable for testing the
agent. The occasional live run (§4.4) keeps the recordings honest.

### 4.3 Running the agent

- **The driver.** The agent is driven headless (the Claude Agent SDK, or
  `claude -p` with an MCP configuration pointing at the harness server).
  Its brief is the scenario's prompt and nothing else, the way the held-out
  trials were run. The transcript is saved; this week's diagnosis came from
  one.
- **The model.** By default the weakest model we intend to support (Haiku
  today). Material that steers Haiku right steers stronger models too, but
  not the other way round.
- **Repetition.** Each scenario runs 3–5 times. An agent is random: one run
  that passes, or one that fails, says little. Results are pass *rates*.

### 4.4 Tier 3: live runs

A small rotating subset (two or three scenarios a night) runs with real
execution throughout. This catches recordings that no longer match what the
programs do: a new CCP4 build, a wrapper change.

## 5. Grading

**The outcome** is checked against the deposited structure, automatically:

- the space group, or at least the point group, matches;
- every component the deposited model has was placed, matched by sequence
  to its chains;
- the final R-free is within a margin of the deposited value, or below a
  fixed bound when the deposited value is not comparable;
- the run finished, and did not give up.

**The process** is checked by rules over the transcript and the project's
jobs:

- validity errors hit, and whether the agent then corrected the job;
- tool errors, and tool calls returning nothing (an empty `list_tasks`);
- known misuses (§7): a homologue as a fixed structure, two components in
  one ensemble, a stage-by-stage route where a pipeline exists;
- the number of jobs, and repeated identical jobs.

A model grading the transcript against a rubric can come later, for things
rules cannot see: whether the agent said why it chose what it did, or
reported honestly. Rules come first, because they are cheap, repeatable and
cannot be argued with.

**The report** gives each scenario's pass rate and the misuses counted. It
also compares the totals with the last accepted run. A change is accepted
when tier 1 keeps every decision it did not mean to change, and the tier-2
totals do not fall. One scenario improving is not enough.

## 6. The scenario corpus

### 6.1 Coverage, not volume

About **50** scenarios to start, chosen to cover the kinds of problem, not
picked at random. A thousand would mostly be copies of easy molecular
replacement. Proposed coverage:

| Kind | About | Notes |
|---|---|---|
| MR, close homologue (> 60%) | 6 | including several copies in the AU |
| MR, distant homologue (25–40%) | 6 | where trimming (sculptor) matters |
| MR, predicted model only | 5 | AlphaFold; domain splitting (slicendice) |
| MR, complexes | 6 | two to four components, as CDK4/cyclin D1 |
| Nucleic acid, or protein with nucleic acid | 3 | |
| SAD / MAD | 6 | Se-Met, S, metals, halides; the HypF Hg case |
| Twinned or pseudo-symmetric | 4 | |
| Low resolution (> 3.2 Å) | 4 | |
| Ligands | 4 | where the ligand changes the route |
| Data reduction from unmerged data | 4 | §6.3 |
| Held out | ~10 | §6.4 |

The corpus grows when a real run fails in a way the corpus does not yet
contain, as CDK4 did this week.

### 6.2 Keeping the answer out of the search

A scenario made from a PDB entry has its answer in the PDB. mrparse would
find the target entry itself, at 100% identity, from the same crystal. Its
command-line options (`ccp4-20260702`) include none that excludes entries or
sets a date cutoff, so the exclusion has to be done by CCP4i2 or the harness:

- each `scenario.yaml` names the entries to hide:
  - the target entry;
  - other entries of the same crystal form;
  - for a fair test, entries deposited after it;
- a recorded mrparse job has those hits removed before it is stored, so
  replay never offers them;
- a live mrparse run needs the same filter in the wrapper. That means a
  parameter listing entries to drop from `homologs.json` before models are
  registered. It is a small change to `mrparse_wrapper.py`, and useful
  beyond evaluation (re-solving a known structure as a teaching exercise).

The agent's own memory cannot be filtered. A brief never names the entry,
and the facade's rule against fetching structures from outside CCP4i2
stands. Famous structures may still be recognised; scenarios where the
model is suspiciously quick deserve a look.

### 6.3 Data reduction needs unmerged data

Most PDB entries deposit merged data. Data-reduction scenarios therefore
come from:
- the demo data that ships unmerged (gamma, mdm2, the help scenarios'
  reduction projects);
- the few entries that deposit unmerged intensities;
- data of our own, such as CDK4/cyclin D1, which stay local. Nothing from
  such a scenario goes to an outside service beyond what the tasks
  themselves send (mrparse sends the sequence to EBI).

### 6.4 A held-out set

About ten scenarios are never looked at while the material is being edited.
They are run only to report. Otherwise the judgements come to fit the
suite, which is whack-a-mole at a larger scale. The held-out trials of
2026-10-03 did this informally; here it becomes a rule.

## 7. The loop

1. Run the suite: tier 1 always, tier 2 on the scenarios a change could
   touch, or all of them before a release.
2. **Read failures in bulk, then group them** by what went wrong, not by
   scenario: "empty task search", "homologue given as fixed", "stalled
   refinement accepted". Count each group.
3. Fix the largest group, at the right layer: a facade tool, a validity
   check, a judgement condition, or advice.
4. **Lock it in tier 1.** Every fix adds the decision it corrects as an
   expectation on a fixture, so the same failure cannot come back
   unnoticed.
5. Rerun. Accept on the totals (§5).

Step 2 is where this week went wrong. One transcript, read early, would
have shown the empty task search; the first explanation was guessed from
the judgement instead. Across fifty transcripts, groups make the commonest
failure obvious.

## 8. Cost

- **Recording:** one real run of each scenario's route. Exploration runs
  add more as agents find new routes, within a budget of CCP4 hours.
- **Regression:** agent tokens only. At Haiku's prices, 50 scenarios × 3
  runs is affordable per change. Job time is negligible on replay; what
  remains is the agent's own thinking.
- **Storage:** recordings are job directories without large binaries. Like
  the i2run tier's downloads (`~/.cache/ccp4i2-tests/downloads`), they are
  kept outside the repository, fetched by a script, and versioned by the
  CCP4 build they were recorded on. Tier-1 fixtures are small enough for
  the repository.

## 9. Plan

1. **Tier 1 on what we have.** Fixtures from the help scenarios, the
   held-out trials and CDK4/cyclin D1, about 10 scenarios. Expectations for
   every judgement decision they contain, plus the CDK4 validity cases. Run
   in CI.
2. **The replay target and the driver.** The settings overlay, the key, the
   hit and miss paths, and the headless driver with saved transcripts, on
   the same 10 scenarios.
3. **Grading and the report.** The outcome checks against deposited models;
   the process rules; comparison with the last accepted run.
4. **The corpus to ~50,** with the mrparse exclusion parameter and the
   held-out set.
5. **Nightly live runs** of a rotating subset.

## 10. Open questions

- **R-free margin.** How close to the deposited R-free counts as solved?
  It should vary with resolution.
- **Which models to measure.** Haiku only, or Sonnet as well, so we know
  whether a change helps the weakest model at the strongest one's expense?
- **Model-graded rubric.** Worth it, and for which judgements?
- **Recordings and CCP4 builds.** Recordings made on one build may not match
  another's programs. Re-record a build's whole corpus when we validate it,
  as the i2run baselines are re-run now?

## 11. What is built: `python -m ccp4i2.agent.eval`

Package `server/ccp4i2/agent/eval/`, CCP4-free (stdlib, PyYAML, the `mcp`
client); only the scratch server it starts runs on ccp4-python. Everything
it writes goes to a workspace, `~/ccp4i2-agent-eval` by default
(`CCP4I2_EVAL_WORKSPACE` or `--workspace` to move it), never to a live
CCP4i2 home.

### The pieces

| Module | What it does |
|---|---|
| `scenarios/*.yaml`, `scenario.py` | the corpus: axes (method, resolution band, complexity, homology, merged/unmerged), the data files, the prompt, what counts as solved, `held_out`, `leaks_answer` |
| `server.py` | the scratch server: its own `CCP4I2_HOME` and projects directory, migrated and started on uvicorn as the desktop runs it; writes `i2-mcp.sh` and `mcp.json` so agents reach it over stdio |
| `drivers/claude_cli.py` | a Claude model via `claude -p`, only the ccp4i2 MCP tools (the Haiku-control recipe of 2026-10-13) |
| `drivers/ollama.py` | a local model via Ollama's tool calling, headless, with history trimming, bounded nudges and the optional `--challenge` |
| `transcript.py` | one transcript format for both drivers |
| `grade.py` | the outcome from the server, not the agent's report: last refinement's R-free against the scenario's bound, space group by point group, components by matching built chains to the expected sequences |
| `friction.py` | the friction taxonomy: `empty_search`, `invented_path`, `validation_blocked`, `judgement_missing_numbers`, `unverified_threshold`, `stage_by_stage`, `stopped_on_caution`, `misreported_number`, `gave_up`, ... each with the layer the fix belongs to |
| `report.py` | the round: scenario x model table, pass rates, friction by category, change against the accepted baseline |
| `supervise.py` | `survey` (the friction digest, held-out scenarios withheld), `propose` (a model reads digest, transcripts and job files and writes findings; `--apply` lets it edit judgement files and the facade), `review` (a second model checks the proposal, as in the agent-judgement skill) |
| `fixtures.py` | `snapshot` copies the files a judgement reads from the real jobs into `tests/unit/lib/agent_fixtures/` with the verdicts; `fixtures` (and the unit test) re-judge them |

### The loop, by hand

```bash
cd server
P=.venv/bin/python                      # any Python with mcp and pyyaml
$P -m ccp4i2.agent.eval config          # workspace, CCP4 tree, models; edit ~/ccp4i2-agent-eval/eval.yaml
$P -m ccp4i2.agent.eval check           # every scenario well formed, data present
$P -m ccp4i2.agent.eval server start
$P -m ccp4i2.agent.eval round method=mr held_out=false --models claude:haiku,ollama:gpt-oss:20b --repeat 2
$P -m ccp4i2.agent.eval survey <round>              # friction-digest.md
$P -m ccp4i2.agent.eval supervise <round> --apply   # findings + edits in the working tree
$P -m ccp4i2.agent.eval review <round>              # a second model's findings on those edits
$P -m ccp4i2.agent.eval fixtures                    # did any locked decision move?
#  ... read, keep or `git checkout --` the edits ...
$P -m ccp4i2.agent.eval round ... --round <round>-rerun     # the failed scenarios again
$P -m ccp4i2.agent.eval accept <round>              # the new baseline the next report compares with
$P -m ccp4i2.agent.eval snapshot <round>            # lock the judged jobs in as fixtures
$P -m ccp4i2.agent.eval prune <round>               # the scratch projects, when the disk fills
```

`loop --rounds N --apply` runs round, survey, supervise and the fixture check
N times, each round in its own directory; the person reads the reports and the
working-tree diff between rounds. Held-out scenarios (`ceue_mr`, `gere_mad`,
`vapd_sad`) are run and graded but never shown to the supervisor.

### What a pass means

A run is `solved` when the last job with an R-free gave a value at or below
the scenario's bound (set per resolution: 0.28 at 1.8 A, 0.35 at 2.3-2.5 A,
0.40 at 3.0 A), the space group agrees with the deposited one up to screw
axes, every expected component is found among the built chains (half of a
component's 5-mers present in some chain), and the built chains read as the
target's sequence rather than the search model's (nine tenths of the 5-mers:
a 94%-identical homologue keeps about seven tenths, and the smoke round's
gpt-oss model did exactly that while refining to R-free 0.226). `refined`, `placed`, `phased`,
`attempted` and `no_result` say how far it got. A scenario marked
`leaks_answer` can be solved by finding its own entry, so its pass says
less.

### Costs and limits

- Runs are live: a scenario costs its CCP4 time (minutes for RNase, hours for
  ModelCraft or MrBUMP). One run at a time; Ollama holds one model slot on a
  32 GB machine.
- Claude runs cost tokens (Haiku 4.5 solved five of seven demo cases for
  about $3.76 in October). Ollama runs cost electricity.
- Scratch projects accumulate in the workspace. `prune` deletes a round's
  project directories (the database rows stay, so graded runs still read).

## 12. The first campaign: 1-3 December 2026

Four rounds, run unattended with the loop above (a hypervisor session
checking hourly; the supervisor on Opus with `--apply`, the review on
Fable, the resolutions by the hypervisor). 67 live runs, every one graded
from the server; 12 commits on branch `agent-eval`.

| round | what ran | claude:haiku | ollama:gpt-oss:20b |
|---|---|---|---|
| r1-baseline | 15 scenarios, unchanged material | 12 / 15 solved ($2.92) | 2 / 15 |
| r2 | Haiku's misses + 3 regression; gpt-oss's 13 misses | 3 / 6 | 5 / 13 of its misses |
| r3 | Haiku: identity fix confirmed + regression; gpt-oss's 8 misses | 2 / 4 | 1 / 8 |
| r4-heldout | ceue_mr, gere_mad, vapd_sad: never shown to the supervisor | 2 / 3 | 1 / 3 |

Across the rounds Haiku solved 15 of the 18 scenarios at least once and
gpt-oss:20b 9 of 18, against 2 of 15 for gpt-oss before any change. The
held-out pair that passed for both (CeuE in P1, three copies from 30%
models, R-free 0.224 and 0.218) and Haiku's GerE by Se SAD at 2.7 A
(0.288, two friction events) are the evidence that the changes generalise
rather than fit the suite. VapD by SeMet SAD timed out for both: Crank2 in
F 4 3 2 from two XDS datasets ran past the three-hour budget, a budget
finding, not a material one.

What the rounds changed, by layer (the commit messages carry the evidence):

- **Facade.** A finished job returns with its verdict; sequence files are
  read, never typed (and typed placeholders or accessions are refused);
  a list's lone empty row is filled, not duplicated; re-setting a file an
  input holds changes nothing; the AU-contents table is echoed after every
  change to it; a job given its own files, a derived parameter, a finished
  job run again, are each refused with the way on; refusals carry the
  server's reason.
- **Validity.** aimless_pipe refuses the same file twice (204);
  ProvideSequence refuses unreadable text (201); import_merged refuses a
  column selector where labels belong (205); pointless_reindexToMatch
  refuses a missing reference (204/205).
- **Wrappers.** Phaser pipelines record each refined chain's identity to the
  AU contents (ModelSequence/MinIdentity); ProvideAsuContents lets
  placeholder rows give way and carries their copy count; ProvideSequence
  strips alignment gaps; mrparse hands MrParse FASTA; gesamt no longer
  crashes on a chain with no ID.
- **Judgements.** Phaser: `partial` when the placement covers under 0.7 of
  the AU, routed to placing the rest; a solved placement below 98% identity
  rebuilt before refinement; a failed untrimmed distant search routed to
  sculptor. Refinement: stalled models at better than 2.5 A to ModelCraft
  first, unless ModelCraft made them. aimless_pipe: the lower-Laue-group
  rerun first, as a task. mrparse: a second model with the target's own
  sequence preferred over a higher-eLLG homologue. New: matthews.agent.yaml.
  Many results marked `optional` where absence is normal.
- **Grader.** Chains must read as the target, not merely cover it;
  enantiomorphs are different hands; compact space-group symbols; HypF is
  H 3 2; MDM2's hand left open; distant HypF's bound 0.40 on Hg-derivative
  data.

**Regression gate before merging (r5, 3 December).** Haiku on all 15
non-held-out scenarios on the final material: 13 of 15 solved against the
baseline's 12, no round-1 pass flipped to a miss, friction 67 to 53 events,
$2.31. The new pass is BetaBlip from sequences alone (0.306), placed from
the model with the target's own sequence that the mrparse rule now names.
The two misses are the known ones: distant HypF, and MDM2 at 0.301 against
a 0.30 bound (0.288 in r2: variance at the bound, not a regression).

Left as findings for a person (wrapper code the supervisors proposed but
did not change): Sculptor renames MET to MSE while keeping SD (refinement
refuses it); gesamt's PAIR mode has no validity check and its minusOF
outputs are not gleaned; Crank2 crashes on the Hg derivative with
`cannot pickle '_thread.lock'` and loses the traceback; mrbump_basic writes
no relabelled data after a space-group change; ProvideAsuContents' HKLIN
is never pre-filled (CMtzDataFile's mime type never matches OBSOUT's);
import_merged offers no phasing route from a multi-dataset MTZ; zanuda,
ProvideSequence and phaser_ensembler have no judgement; the facade's
empty-row reuse belongs server-side too; ModelSequence should also list
the AU kinds no chain aligns to. And the two honest limits: at 3.0 A
nothing rebuilds a homologue's sequence (BetaBlip from sequence alone
stays `refined`), and distant MR on HypF's Hg-derivative data is hard for
every agent.
