"""The agent evaluation harness (ccp4i2.agent.eval): the scenario corpus is
well formed, friction is classified from a transcript, the Claude stream is
translated, grading helpers judge what they should. CCP4-free."""
import json
from pathlib import Path

import pytest

from ccp4i2.agent.eval import friction as F
from ccp4i2.agent.eval import grade as G
from ccp4i2.agent.eval import scenario as S
from ccp4i2.agent.eval import transcript as T
from ccp4i2.agent.eval.drivers import model_slug, parse_model

SCENARIOS = S.load_all()


# -- the corpus -------------------------------------------------------------------

def test_corpus_has_both_methods_and_the_axes_the_design_asks_for():
    methods = {s["method"] for s in SCENARIOS}
    assert methods == {"mr", "ep"}
    assert {s.axes["complexity"] for s in SCENARIOS} == S.COMPLEXITIES
    assert {s.axes["resolution_band"] for s in SCENARIOS} == S.RESOLUTION_BANDS
    assert {"close", "distant", "none"} <= {s.axes["homology"] for s in SCENARIOS}
    assert any(s.held_out for s in SCENARIOS), "a held-out set is a rule, not an option"
    assert len(SCENARIOS) >= 15


@pytest.mark.parametrize("scenario", SCENARIOS, ids=lambda s: s.name)
def test_scenario_well_formed(scenario):
    assert scenario.problems() == []


@pytest.mark.parametrize("scenario", [s for s in SCENARIOS if "local" not in (s.get("tags") or [])],
                         ids=lambda s: s.name)
def test_demo_data_present(scenario):
    missing = [str(f) for f in scenario.data_files() if not f.exists()]
    assert not missing, missing


def test_names_unique_and_match_files():
    names = [s.name for s in SCENARIOS]
    assert len(names) == len(set(names))
    for s in SCENARIOS:
        assert s.path.stem == s.name


def test_select_by_axis_and_tag():
    ep = S.select(["method=ep"])
    assert ep and all(s["method"] == "ep" for s in ep)
    held = S.select(["held_out=true"])
    assert held and all(s.held_out for s in held)
    assert S.select(["complexity=hetero_oligomer", "method=mr"])
    assert S.select(["name=rnase*"])
    assert not S.select(["method=nmr"])


def test_prompt_renders_with_data_folder_and_constraints(tmp_path):
    s = S.get("betablip_mr")
    data_dir = s.stage(tmp_path)
    assert (data_dir / "beta_blip_P3221.mtz").is_symlink()
    prompt = s.render_prompt(data_dir)
    assert str(data_dir) in prompt
    assert "{data}" not in prompt
    assert "create a new project" in prompt


def test_expected_sequences_read_from_fasta_seq_and_pir():
    beta = S.get("betablip_mr").expected_sequences()
    assert [c["name"] for c in beta] == ["TEM-1", "BLIP"]
    assert len(beta[0]["sequence"]) == 263 and len(beta[1]["sequence"]) == 165
    gamma = S.get("gamma_mr").expected_sequences()[0]
    assert len(gamma["sequence"]) == 134 and gamma["sequence"].isalpha()
    rnase = S.get("rnase_mr").expected_sequences()[0]
    assert rnase["copies"] == 2 and len(rnase["sequence"]) == 96


def test_read_sequence_formats(tmp_path):
    (tmp_path / "a.fasta").write_text(">x\nACDE\nFGH\n")
    (tmp_path / "b.pir").write_text(">P1;x\ntitle line here\nACDEFGH*\n")
    (tmp_path / "c.seq").write_text("ACDEFGH\n")
    assert S.read_sequence(tmp_path / "a.fasta") == "ACDEFGH"
    assert S.read_sequence(tmp_path / "b.pir") == "ACDEFGH"
    assert S.read_sequence(tmp_path / "c.seq") == "ACDEFGH"


# -- models --------------------------------------------------------------------------

def test_model_specs():
    assert parse_model("claude:haiku") == ("claude", "haiku")
    assert parse_model("ollama:gpt-oss:20b") == ("ollama", "gpt-oss:20b")
    assert parse_model("sonnet") == ("claude", "sonnet")
    assert model_slug("ollama:gpt-oss:20b") == "ollama-gpt-oss-20b"
    with pytest.raises(ValueError):
        parse_model("openai:gpt")


# -- grading helpers --------------------------------------------------------------------

@pytest.mark.parametrize("a, b, same", [
    ("P 21 21 21", "P 2 2 2", True),
    ("P 32 2 1", "P 3 2 1", True),
    ("P 61 2 2", "P 6 2 2", True),
    ("C 1 2 1", "C 2", True),
    ("P 1 21 1", "P 2", True),
    ("R 3", "H 3", True),
    ("P 21 21 21", "P 2 2 21", True),
    ("P 21 21 21", "C 2 2 21", False),
    ("F 4 3 2", "I 4 3 2", False),
    ("P212121", "P 21 21 21", True),
    ("P3221", "P 32 2 1", True),
    ("P4212", "P 4 21 2", True),
    ("I4132", "I 41 3 2", True),
    ("P6522", "P 61 2 2", True),
    ("H 3 2", "R 3 2", True),
    ("H32", "R 3 2", True),
    ("H3", "R 3", True),
    ("P 21 21 2", "P 2 2 21", True),
    ("P 3 1 2", "P 3 2 1", False),
])
def test_point_group(a, b, same):
    assert (G.point_group(a) == G.point_group(b)) is same


def test_chain_matching_tolerates_unbuilt_and_unknown_residues():
    seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHDHV"
    built = "X" * 20 + seq[25:200] + "XXXX" + seq[210:280]
    assert G.chain_matches(seq, built) > 0.5
    assert G.chain_matches(seq, "ACDEFGHIKLMNPQRSTVWY" * 10) < 0.05
    assert G.chain_matches(seq, "") == 0.0


# -- transcripts --------------------------------------------------------------------------

def test_claude_stream_translation(tmp_path):
    raw = tmp_path / "claude-stream.jsonl"
    lines = [
        {"type": "system", "subtype": "init", "model": "claude-haiku-5-5", "mcp_servers": [{"name": "ccp4i2", "status": "connected"}]},
        {"type": "assistant", "message": {"content": [
            {"type": "text", "text": "I will create a project."},
            {"type": "tool_use", "id": "t1", "name": "mcp__ccp4i2__create_project", "input": {"name": "x"}}],
            "usage": {"input_tokens": 10, "output_tokens": 5}}},
        {"type": "user", "message": {"content": [{"type": "tool_result", "tool_use_id": "t1",
                                                  "content": [{"type": "text", "text": "{\"project_id\": 1}"}]}]}},
        {"type": "assistant", "message": {"content": [
            {"type": "tool_use", "id": "t2", "name": "mcp__ccp4i2__list_tasks", "input": {"query": "phaser molrep"}}]}},
        {"type": "user", "message": {"content": [{"type": "tool_result", "tool_use_id": "t2", "is_error": True,
                                                  "content": "ERROR: boom"}]}},
        {"type": "assistant", "message": {"content": [{"type": "text", "text": "Done. Final R-free 0.251."}]}},
        {"type": "result", "stop_reason": "end_turn", "total_cost_usd": 0.42, "duration_ms": 60000, "num_turns": 3},
    ]
    raw.write_text("\n".join(json.dumps(l) for l in lines))
    events, summary = T.from_claude_stream(raw, prompt="solve it")
    tools = T.tool_events(events)
    assert [e["name"] for e in tools] == ["create_project", "list_tasks"]
    assert tools[0]["arguments"] == {"name": "x"} and not tools[0]["is_error"]
    assert tools[1]["is_error"]
    assert T.final_report(events) == "Done. Final R-free 0.251."
    assert summary["cost_usd"] == 0.42 and summary["stop_reason"] == "end_turn"
    assert events[0]["role"] == "user" and events[0]["content"] == "solve it"
    assert all(isinstance(e["t"], float) for e in events)


def test_strip_prefix():
    assert T.strip_prefix("mcp__ccp4i2__judge_job") == "judge_job"
    assert T.strip_prefix("mcp__my-server__wait_for_any") == "wait_for_any"
    assert T.strip_prefix("judge_job") == "judge_job"


# -- friction ---------------------------------------------------------------------------------

def _tool(name, content, is_error=False, **args):
    return {"t": 1.0, "role": "tool", "name": name, "arguments": args, "content": content, "is_error": is_error}


def test_friction_rules_fire_on_the_known_failures(tmp_path):
    data_dir = tmp_path / "data"
    events = [
        {"t": 0, "role": "user", "content": "solve"},
        _tool("list_tasks", json.dumps({"tasks": []}), query="phaser molrep molecular replacement"),
        _tool("upload_file", "ERROR: No such file: /elsewhere/model.pdb", True, local_path="/elsewhere/model.pdb"),
        _tool("run_job", "ERROR: Not started: validation has errors. XYZIN: no file", True, job=3),
        _tool("judge_job", json.dumps({"task": "phaser_simple_phil", "outcome": "placed", "missing": ["LLG"],
                                       "unverified": True}), job=3),
        _tool("create_job", json.dumps({"job": 4}), task="ShelxCD"),
        _tool("wait_for_job", json.dumps({"status": "Pending", "not_started": "run_job starts it"}), job=4),
        {"t": 5, "role": "user", "content": "(automated) continue", "nudge": True},
        {"t": 6, "role": "assistant", "content": "The structure is solved and refined, R-free 0.21. DONE"},
    ]
    jobs = [{"job": 1, "task": "import_merged", "status": "Finished", "outcome": "imported"},
            {"job": 2, "task": "phaser_simple_phil", "status": "Failed"},
            {"job": 3, "task": "phaser_simple_phil", "status": "Finished", "outcome": "placed"},
            {"job": 4, "task": "ShelxCD", "status": "Pending"},
            {"job": 5, "task": "phaser_simple_phil", "status": "Running"}]
    grade = {"final": {"rfree": 0.31}, "outcome": "refined"}
    found = F.counts(F.classify(events, jobs=jobs, data_dir=data_dir, grade=grade, summary={"stop_reason": "done"}))
    for category in ("empty_search", "invented_path", "validation_blocked", "judgement_missing_numbers",
                     "unverified_threshold", "stage_by_stage", "waited_on_unstarted_job", "nudged",
                     "repeated_task", "failed_job", "job_never_run", "job_left_running", "misreported_number"):
        assert found[category] >= 1, category
    assert "tool_error" not in found   # every error above was classified more precisely


def test_friction_is_quiet_on_a_clean_run():
    events = [
        {"t": 0, "role": "user", "content": "solve"},
        _tool("list_tasks", json.dumps({"tasks": [{"task": "phaser_simple_phil"}]}), query="phaser"),
        _tool("judge_job", json.dumps({"task": "prosmart_refmac", "outcome": "refined", "missing": []}), job=2),
        {"t": 6, "role": "assistant", "content": "Refined: R-free 0.251 (job 2). DONE"},
    ]
    jobs = [{"job": 1, "task": "phaser_simple_phil", "status": "Finished", "outcome": "solved"},
            {"job": 2, "task": "prosmart_refmac", "status": "Finished", "outcome": "refined"}]
    grade = {"final": {"rfree": 0.251}, "outcome": "solved"}
    assert F.classify(events, jobs=jobs, grade=grade, summary={"stop_reason": "done"}) == []


def test_stopped_on_caution_is_a_finding():
    events = [{"t": 0, "role": "user", "content": "solve"},
              {"t": 1, "role": "assistant", "content": "Placed. Good enough. DONE"}]
    jobs = [{"job": 1, "task": "phaser_simple_phil", "status": "Finished", "outcome": "placed"}]
    found = F.counts(F.classify(events, jobs=jobs, grade={"final": {"rfree": None}, "outcome": "placed"},
                                summary={"stop_reason": "done"}))
    assert found["stopped_on_caution"] == 1


# -- the CLI parses ----------------------------------------------------------------------------

def test_cli_lists_without_a_server(capsys, tmp_path):
    from ccp4i2.agent.eval.__main__ import main
    assert main(["--workspace", str(tmp_path), "list", "method=ep"]) == 0
    out = capsys.readouterr().out
    assert "gamma_sad" in out and "betablip_mr" not in out


def test_fixture_check_passes_on_empty_tree(tmp_path):
    from ccp4i2.agent.eval import fixtures
    assert fixtures.check(tmp_path) == []


def test_snapshotted_fixture_decisions_stand():
    """Every fixture `snapshot` wrote re-judges to the verdict it recorded.
    A judgement change that moves one shows here, by name."""
    from ccp4i2.agent.eval import fixtures
    if not fixtures.FIXTURES.is_dir():
        pytest.skip("no agent fixtures snapshotted yet")
    diffs = fixtures.check()
    assert diffs == [], "\n".join(json.dumps(d) for d in diffs)


def test_homologue_sequence_is_present_but_not_ok():
    """A 94%-identical homologue counts as the component being there, but
    its sequence is not yet the target's (the smoke round's gpt-oss model)."""
    target = S.get("rnase_mr").expected_sequences()[0]["sequence"]
    homologue = list(target)
    for i in (0, 16, 24, 40, 71, 73):
        homologue[i] = "K" if homologue[i] != "K" else "T"
    score = G.chain_matches(target, "".join(homologue))
    assert 0.5 <= score < G.SEQUENCE_OK
    assert G.chain_reads_as("".join(homologue), target) < G.SEQUENCE_OK
    assert G.chain_reads_as(target, target) == 1.0


def test_a_complete_model_of_a_shorter_construct_reads_as_the_target():
    """Cyclin B1: the crystallised construct is 267 of the 433 UniProt
    residues. It covers under two thirds of the target (presence still
    passes at 0.5) but reads as the target entirely; X breaks k-mers
    without counting against it."""
    full = S.get("cdk1_ternary_mr").expected_sequences()[1]["sequence"]
    assert len(full) == 433
    construct = full[165:432]
    assert 0.5 < G.chain_matches(full, construct) < 0.7
    assert G.chain_reads_as(construct, full) == 1.0
    assert G.chain_reads_as(construct[:100] + "XXXX" + construct[110:], full) == 1.0


def test_enantiomorphs_are_different_hands_unless_only_the_point_group_is_named():
    assert G.opposite_hands("P 61 2 2", "P 65 2 2")
    assert G.opposite_hands("P41212", "P 43 21 2")
    assert not G.opposite_hands("P 61 2 2", "P 61 2 2")
    assert not G.opposite_hands("P 6 2 2", "P 65 2 2")   # a point group names no hand
    assert not G.opposite_hands("P 21 21 21", "P 2 2 21")
    assert G.point_group("P 6 2 2") == G.point_group("P 65 2 2")


def test_misreported_number_only_when_no_job_has_the_figure():
    events = [{"t": 0, "role": "user", "content": "solve"},
              {"t": 1, "role": "assistant", "content": "Crank2 gave R-free 0.296; final model 0.269. DONE"}]
    jobs = [{"job": 3, "task": "crank2", "status": "Finished", "outcome": "built", "results": {"RFREE": 0.296}},
            {"job": 4, "task": "servalcat_pipe", "status": "Finished", "outcome": "refined", "results": {"RFREE": 0.269}}]
    grade = {"final": {"rfree": 0.269}, "outcome": "solved", "checks": {}}
    found = F.counts(F.classify(events, jobs=jobs, grade=grade, summary={"stop_reason": "done"}))
    assert "misreported_number" not in found
    events[1]["content"] = "Final R-free 0.21. DONE"
    found = F.counts(F.classify(events, jobs=jobs, grade=grade, summary={"stop_reason": "done"}))
    assert found["misreported_number"] == 1
