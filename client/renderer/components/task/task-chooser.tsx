import { useMemo, useState } from "react";
import {
  Accordion,
  AccordionDetails,
  AccordionSummary,
  Avatar,
  Box,
  Card,
  CardContent,
  CardHeader,
  Chip,
  List,
  ListItemAvatar,
  ListItemButton,
  ListItemText,
  Stack,
  Typography,
} from "@mui/material";
import SearchField from "../search-field";
import ExpandMoreIcon from "@mui/icons-material/ExpandMore";
import { useApi } from "../../api";
import { useCCP4i2Window } from "../../app-context";
import { ViewMode, ViewModeToggle } from "../view-mode-toggle";

interface TaskCategory {
  icon: string;
  title: string;
  tasks: string[];
}

// The single-purpose Import* tasks (ImportCoordinate, ImportSequence,
// ImportAsuContent, ImportObs, ImportFreeR, ImportMapCoeffs, ImportPhases)
// are deliberately in no category: each is a subset of a richer task that is
// (coordinate_selector, ProvideSequence, ProvideAsuContents, import_merged,
// splitMtz), and two ways to do one thing confused the chooser (#721). They
// stay registered for scripts (i2run) and appear under Uncategorised in
// developer mode. ImportDictionary, ImportMap and ImportUnmerged have no
// richer counterpart and stay listed.
const TASK_CATEGORIES: TaskCategory[] = [
  {
    icon: "data_entry",
    title: "Import merged data, AU contents, alignments or coordinates",
    tasks: [
      "import_merged",
      "ProvideAsuContents",
      "ProvideSequence",
      "ProvideAlignment",
      "AlternativeImportXIA2",
      "coordinate_selector",
      "splitMtz",
      "import_serial_pipe",
      "ImportDictionary",
      "ImportMap",
    ],
  },
  {
    icon: "data_processing",
    title: "Integrate X-ray images",
    tasks: [
      "xia2_dials",
      "xia2_xds",
      "imosflm",
      "dials_image",
      "dials_rlattice",
      "dui",
    ],
  },
  {
    icon: "data_reduction",
    title: "X-ray data reduction and analysis",
    tasks: [
      "aimless_pipe",
      "freerflag",
      "matthews",
      "molrep_selfrot",
      "AUSPEX",
      "xia2_multiplex",
      "xia2_ssx_reduce",
    ],
  },
  {
    icon: "dr_mr_modelbuild_pipeline",
    title: "Data to complete structure solution including ligand fitting",
    tasks: ["SubstituteLigand", "dr_mr_modelbuild_pipeline"],
  },
  {
    icon: "alpha_fold",
    title: "AlphaFold and RoseTTAFold Utilities",
    tasks: [
      "ccp4mg_edit_model",
      "mrparse",
      "editbfac",
      "arcimboldo",
      "slicendice",
    ],
  },
  {
    icon: "expt_phasing",
    title: "Experimental phasing",
    tasks: ["crank2", "shelx", "phaser_EP", "phaser_ep_phil", "phaser_ep_auto_phil", "add_substructure"],
  },
  {
    icon: "bioinformatics",
    title:
      "Bioinformatics including model preparation for Molecular Replacement",
    tasks: [
      "ccp4mg_edit_model",
      "ccp4mg_edit_nomrbump",
      "chainsaw",
      "sculptor",
      "phaser_ensembler",
      "clustalw",
      "findmyseq",
      "mrparse",
    ],
  },
  {
    icon: "molecular_replacement",
    title: "Molecular Replacement",
    tasks: [
      "mrbump_basic",
      "phaser_simple",
      "phaser_pipeline",
      "phaser_simple_phil",
      "phaser_pipeline_phil",
      "phasertng_picard",
      "phaser_mr_auto_phil",
      "phaser_mr_rnp_phil",
      "phaser_mr_frf_phil",
      "phaser_mr_ftf_phil",
      "phaser_mr_pak_phil",
      "molrep_pipe",
      "molrep_map",
      "csymmatch",
      "AMPLE",
      "SIMBAD",
      "arcimboldo",
      "comit",
      "i2Dimple",
      "morda_i2",
      "phaser_singleMR",
    ],
  },
  {
    icon: "density_modification",
    title: "Density modification",
    tasks: ["acorn", "parrot", "dm_multidomain"],
  },
  {
    icon: "model_building",
    title: "Model building and Graphics",
    tasks: [
      "modelcraft",
      "coot_rebuild",
      "coot_script_lines",
      "coot_find_waters",
      "arp_warp_classic",
      "shelxeMR",
      "dr_mr_modelbuild_pipeline",
      "ccp4mg_general",
      "coot1",
      "moorhen",
      "scene_capture",
      "scene_render",
      "nucleofind",
      "geometry_polish",
    ],
  },
  {
    icon: "refinement",
    title: "Refinement",
    tasks: [
      "servalcat_pipe",
      "prosmart_refmac",
      "ProvideTLS",
      "SubtractNative",
      "buster",
      "coot_rsr_morph",
      "lorestr_i2",
      "metalCoord",
      "pairef",
      "pdb_redo_api",
      "sheetbend",
      "zanuda",
      "phaser_rnp_pipeline_phil",
      "phaser_rnp_pipeline",
    ],
  },
  {
    icon: "ligands",
    title: "Ligands",
    tasks: [
      "LidiaAcedrgNew",
      "MakeLink",
      "SubstituteLigand",
      "pandda_campaign",
      "pandda_fanout",
      "pandda_events",
    ],
  },
  {
    icon: "validation",
    title: "Validation and analysis",
    tasks: ["validate_protein", "dnatco_pipe", "edstats", "privateer", "qtpisa"],
  },
  {
    icon: "export",
    title: "Export and Deposition",
    tasks: ["prepare_deposition", "onedep_submit", "mergeMtz"],
  },
  {
    icon: "expt_data_utility",
    title: "Reflection data tools",
    tasks: [
      "pointless_reindexToMatch",
      "phaser_EP_LLG",
      "cmapcoeff",
      "chltofom",
      "cphasematch",
      "ctruncate",
      "scaleit",
      "cpatterson",
      "density_calculator",
      "freerflag",
      "matthews",
      "ImportUnmerged",
    ],
  },
  {
    icon: "model_data_utility",
    title: "Coordinate data tools",
    tasks: [
      "csymmatch",
      "gesamt",
      "coordinate_selector",
      "add_fractional_coords",
      "areaimol",
      "editbfac",
      "modelASUCheck",
      "pdbset_ui",
      "pdbview_edit",
    ],
  },
];

const DEPRECATED_TASKS: Record<string, string> = {
  PrepareDeposit: "Superseded by prepare_deposition — do not use",
  adding_stats_to_mmcif_i2: "Superseded by prepare_deposition — do not use",
};

type TaskInfo = {
  TASKTITLE?: string;
  DESCRIPTION?: string;
  shortTitle?: string;
  isAutogenerated: boolean;
  /** The task that replaces this one: it stays registered (old jobs still
   *  open, and clone as the successor) but is not offered for new jobs. */
  supersededBy?: string | null;
  /** Search terms the title and description lack */
  searchTerms?: string[];
};
type TaskRef = { name: string; info: TaskInfo };
type TaskLookup = Record<string, TaskInfo>;

const CATEGORISED_TASKS = new Set(
  TASK_CATEGORIES.flatMap((category) => category.tasks),
);

function uncategorisedCategory(lookup: TaskLookup): TaskCategory {
  return {
    icon: "ccp4i2",
    title: "Uncategorised (for developer use only)",
    tasks: Object.keys(lookup)
      .filter((t) => !CATEGORISED_TASKS.has(t))
      .sort((a, b) => {
        const titleA = (lookup[a]?.TASKTITLE ?? a).toLowerCase();
        const titleB = (lookup[b]?.TASKTITLE ?? b).toLowerCase();
        return titleA.localeCompare(titleB);
      }),
  };
}

export function TaskChooser(props: {
  onTaskSelect: (taskName: string) => void;
}) {
  const api = useApi();
  const [searchText, setSearchText] = useState<string>("");
  const [viewMode, setViewMode] = useState<ViewMode>("list");
  const { devMode } = useCCP4i2Window();
  const { data: allTasks } = api.get<TaskLookup>("task_lookup/");
  const taskLookup = useMemo(
    () =>
      allTasks &&
      Object.fromEntries(
        Object.entries(allTasks).filter(
          ([name, info]) =>
            !info.supersededBy && (devMode || CATEGORISED_TASKS.has(name)),
        ),
      ),
    [allTasks, devMode],
  );

  return (
    <Stack sx={{ height: "100%" }}>
      <Stack direction="row" alignItems="center" spacing={2} sx={{ p: 2 }}>
        {taskLookup && (
          <Typography>Tasks&nbsp;({Object.keys(taskLookup).length})</Typography>
        )}
        <SearchField
          value={searchText}
          onChange={setSearchText}
          placeholder="Search tasks..."
          size="small"
          autoFocus
        />
        <ViewModeToggle mode={viewMode} onChange={setViewMode} />
      </Stack>
      <Box
        sx={{ flex: "auto", overflowY: "auto", p: 1, scrollbarWidth: "thin" }}
      >
        {taskLookup &&
          (searchText.trim().length > 0 ? (
            <FilteredTasks
              taskLookup={taskLookup}
              searchText={searchText}
              viewMode={viewMode}
              onTaskSelect={props.onTaskSelect}
            />
          ) : (
            <TaskTree
              taskLookup={taskLookup}
              viewMode={viewMode}
              onTaskSelect={props.onTaskSelect}
            />
          ))}
      </Box>
    </Stack>
  );
}

function FilteredTasks(props: {
  taskLookup: TaskLookup;
  searchText: string;
  viewMode: ViewMode;
  onTaskSelect: (taskName: string) => void;
}) {
  const filteredTasks = useMemo(() => {
    const searchText = props.searchText.trim().toUpperCase();
    // Rank matches so title matches weigh more.
    // Lower score = shown first; -1 = no match.
    const score = (name: string): number => {
      const info = props.taskLookup[name];
      const title = info.TASKTITLE?.toUpperCase() ?? "";
      if (title.startsWith(searchText)) return 0;
      if (title.includes(searchText)) return 1;
      if (name.toUpperCase().includes(searchText)) return 2;
      if (info.searchTerms?.some((t) => t.toUpperCase().includes(searchText)))
        return 3;
      if (info.DESCRIPTION?.toUpperCase().includes(searchText)) return 4;
      return -1;
    };
    return Object.keys(props.taskLookup)
      .filter((name) => score(name) >= 0)
      .sort((a, b) => score(a) - score(b));
  }, [props.searchText, props.taskLookup]);

  return (
    <TaskItems
      taskLookup={props.taskLookup}
      taskNames={filteredTasks}
      viewMode={props.viewMode}
      onTaskSelect={props.onTaskSelect}
    />
  );
}

function TaskTree(props: {
  taskLookup: TaskLookup;
  viewMode: ViewMode;
  onTaskSelect: (taskName: string) => void;
}) {
  const uncategorised = useMemo(
    () => uncategorisedCategory(props.taskLookup),
    [props.taskLookup],
  );

  return (
    <>
      {TASK_CATEGORIES.map((category, index) => (
        <TaskTreeFolder
          key={index}
          category={category}
          taskLookup={props.taskLookup}
          viewMode={props.viewMode}
          onTaskSelect={props.onTaskSelect}
        />
      ))}
      {uncategorised.tasks.length > 0 && (
        <TaskTreeFolder
          category={uncategorised}
          taskLookup={props.taskLookup}
          viewMode={props.viewMode}
          onTaskSelect={props.onTaskSelect}
        />
      )}
    </>
  );
}

function TaskTreeFolder(props: {
  category: TaskCategory;
  taskLookup: TaskLookup;
  viewMode: ViewMode;
  onTaskSelect: (taskName: string) => void;
}) {
  return (
    <Accordion disableGutters>
      <AccordionSummary expandIcon={<ExpandMoreIcon />}>
        <Stack direction="row" alignItems="center" spacing={2}>
          <Avatar src={`/svgicons/${props.category.icon}.svg`} alt="" />
          <Typography variant="subtitle1" sx={{ fontWeight: 500 }}>
            {props.category.title}
          </Typography>
        </Stack>
      </AccordionSummary>
      <AccordionDetails>
        <TaskItems
          taskLookup={props.taskLookup}
          taskNames={props.category.tasks}
          viewMode={props.viewMode}
          onTaskSelect={props.onTaskSelect}
        />
      </AccordionDetails>
    </Accordion>
  );
}

function TaskItems(props: {
  taskLookup: TaskLookup;
  taskNames: string[];
  viewMode: ViewMode;
  onTaskSelect: (taskName: string) => void;
}) {
  const tasks = useMemo<TaskRef[]>(
    () =>
      props.taskNames.flatMap((name) => {
        const info = props.taskLookup[name];
        return info ? [{ name, info }] : [];
      }),
    [props.taskLookup, props.taskNames],
  );

  return props.viewMode === "cards" ? (
    <TaskCards tasks={tasks} onTaskSelect={props.onTaskSelect} />
  ) : (
    <TaskList tasks={tasks} onTaskSelect={props.onTaskSelect} />
  );
}

function TaskList(props: {
  tasks: TaskRef[];
  onTaskSelect: (taskName: string) => void;
}) {
  return (
    <List>
      {props.tasks.map(({ name, info }) => {
        return (
          <ListItemButton key={name} onClick={() => props.onTaskSelect(name)}>
            <ListItemAvatar>
              <Avatar src={`/svgicons/${name}.svg`} alt="" />
            </ListItemAvatar>
            <ListItemText
              primary={info.TASKTITLE || name}
              secondary={info.DESCRIPTION || ""}
            />
          </ListItemButton>
        );
      })}
    </List>
  );
}

function TaskCards(props: {
  tasks: TaskRef[];
  onTaskSelect: (taskName: string) => void;
}) {
  return (
    <Box
      sx={{
        display: "grid",
        gridTemplateColumns: "repeat(auto-fill, minmax(min(280px, 100%), 1fr))",
        gap: 2,
        p: 1,
      }}
    >
      {props.tasks.map(({ name, info }) => (
        <TaskCard
          key={name}
          taskName={name}
          taskInfo={info}
          onTaskSelect={props.onTaskSelect}
        />
      ))}
    </Box>
  );
}

function TaskCard(props: {
  taskName: string;
  taskInfo: TaskInfo;
  onTaskSelect: (taskName: string) => void;
}) {
  return (
    <Card
      sx={{
        minHeight: "14rem",
        minWidth: "280px",
        ":hover": { boxShadow: 24, cursor: "pointer" },
      }}
      onClick={() => props.onTaskSelect(props.taskName)}
    >
      <CardHeader
        slotProps={{ title: { variant: "button", my: 0, py: 0 } }}
        title={
          <>
            <Avatar src={`/svgicons/${props.taskName}.svg`} alt="">
              {props.taskName?.[0]?.toUpperCase()}
            </Avatar>
            {props.taskInfo.shortTitle || props.taskInfo.TASKTITLE || props.taskName}
          </>
        }
        subheader={props.taskInfo.TASKTITLE || props.taskName}
      />
      <CardContent>
        {DEPRECATED_TASKS[props.taskName] && (
          <Chip
            label={DEPRECATED_TASKS[props.taskName]}
            size="small"
            color="error"
            variant="filled"
            sx={{ mb: 1, fontSize: "0.7rem" }}
          />
        )}
        {props.taskInfo.isAutogenerated && (
          <Chip
            label="Auto-generated Interface"
            size="small"
            color="info"
            variant="outlined"
            sx={{ mb: 1, fontSize: "0.7rem" }}
          />
        )}
        <p>{`${props.taskInfo.DESCRIPTION || ""}`}</p>
      </CardContent>
    </Card>
  );
}
