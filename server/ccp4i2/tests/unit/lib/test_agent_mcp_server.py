"""The MCP facade (ccp4i2/agent/mcp_server.py): a thin client of the REST
API. Here the API is faked: what is tested is what the tools ask of it and
what they hand the agent."""
import asyncio

import pytest

pytest.importorskip("mcp", reason="needs the mcp package (pip install ccp4i2[agent])")

from mcp.server.mcpserver.exceptions import ToolError  # noqa: E402

from ccp4i2.agent import mcp_server  # noqa: E402

EXPECTED_TOOLS = {
    "list_projects", "create_project", "list_tasks", "describe_task", "project_jobs",
    "create_job", "clone_job", "job_parameters", "set_parameter", "set_file",
    "upload_file", "validate", "run_job", "job_status", "wait_for_job", "judge_job",
    "what_next", "job_errors", "file_summary", "inspect_file", "find_sequence",
    "fetch_sequence", "stop_job", "wait_for_any", "add_list_item",
}


@pytest.fixture
def api(monkeypatch):
    calls = []
    answers = {}

    def fake(method, path, body=None, query=None, content_type="application/json"):
        calls.append((method, path, body, query))
        answer = answers.get((method, path))
        if isinstance(answer, Exception):
            raise answer
        return answer

    monkeypatch.setattr(mcp_server, "_request", fake)
    # No file is fetched from a server in these tests either (set_file reads
    # an mrparse job's program.xml for the model's identity): "" unless a
    # test says otherwise. It passed locally against a dev server on the
    # default port and failed in CI with nothing listening.
    monkeypatch.setattr(mcp_server, "_text", lambda path: "")
    # Project 3 holds job number "5" (server id 7) and its step "5.1" (id 8)
    answers[("GET", "projects/3/job_tree")] = {"job_tree": [
        {"id": 7, "number": "5", "status": 5, "task_name": "x",
         "children": [{"id": 8, "number": "5.1", "status": 5, "task_name": "y", "children": []}]}]}
    return calls, answers


def test_the_tools_offered():
    tools = asyncio.run(mcp_server.server.list_tools())
    assert {t.name for t in tools} == EXPECTED_TOOLS
    # Nothing that deletes or rewrites a job's status (stop_job goes through
    # the server's own cancel action, which refuses a job not running or queued).
    assert not any("delete" in t.name or "status" in t.name and t.name != "job_status" for t in tools)


def test_set_file_resolves_the_reference_and_drops_the_full_path(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "projects/3/resolve_fileuse")] = {
        "project": "p", "baseName": "PHASER.1.pdb", "dbFileId": "f", "relPath": "CCP4_JOBS/job_5",
        "annotation": "Positioned coordinates", "fullPath": "/somewhere/PHASER.1.pdb"}
    out = mcp_server.set_file(3, "5", "inputData.XYZIN", "[5].XYZOUT[0]")
    assert out == {"path": "inputData.XYZIN", "file": "PHASER.1.pdb",
                   "annotation": "Positioned coordinates"}
    method, path, body, _ = calls[-1]
    assert (method, path) == ("POST", "jobs/7/set_parameter")
    assert body["object_path"] == "inputData.XYZIN"
    assert "fullPath" not in body["value"] and body["value"]["dbFileId"] == "f"
    resolve = next(c for c in calls if c[1] == "projects/3/resolve_fileuse")
    assert resolve[3] == {"fileuse": "[5].XYZOUT[0]"}


def test_validate_splits_errors_from_warnings(api):
    _, answers = api
    answers[("GET", "jobs/7/validation")] = {"xml": (
        "<errorReportList><errorReport><severity>4</severity><description>no data</description>"
        "</errorReport><errorReport><severity>2</severity><description>no free R</description>"
        "</errorReport></errorReportList>")}
    answers[("GET", "jobs/7/run_time_validation")] = {"xml": "<errorReportList/>"}
    out = mcp_server.validate(3, "5")
    assert [e["description"] for e in out["errors"]] == ["no data"]
    assert [w["description"] for w in out["warnings"]] == ["no free R"]


def test_a_refusal_reaches_the_agent_as_its_reason(api):
    _, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("POST", "jobs/7/set_parameter")] = mcp_server.ApiError("Use clone API first")
    # The SDK hands a ToolError's message to the model (an is_error result
    # over the protocol); any other exception would reach it as a bare
    # "Error executing tool".
    with pytest.raises(ToolError, match="Use clone API first"):
        asyncio.run(mcp_server.server.call_tool(
            "set_parameter", {"project_id": 3, "job": "5", "path": "inputData.NCOPIES", "value": 2}))


def test_list_tasks_leaves_out_superseded_and_interactive(api):
    _, answers = api
    answers[("GET", "task_lookup")] = {
        "phaser_simple_phil": {"TASKTITLE": "Phaser basic", "DESCRIPTION": "MR"},
        "phaser_simple": {"TASKTITLE": "Phaser old", "supersededBy": "phaser_simple_phil"},
        "moorhen_rebuild": {"TASKTITLE": "Moorhen", "interactive": True},
    }
    assert [t["task"] for t in mcp_server.list_tasks("phaser")["tasks"]] == ["phaser_simple_phil"]


def test_list_tasks_says_which_tasks_are_judged(api):
    # An agent choosing between a pipeline and its stages sees which have
    # been written up (Haiku twice started SAD phasing with ShelxCD)
    _, answers = api
    answers[("GET", "task_lookup")] = {
        "shelx": {"TASKTITLE": "SHELX pipeline", "hasJudgement": True},
        "ShelxCD": {"TASKTITLE": "Find HA sites", "hasJudgement": False},
    }
    judged = {t["task"]: t["judged"] for t in mcp_server.list_tasks()["tasks"]}
    assert judged == {"shelx": True, "ShelxCD": False}


def test_wait_for_job_returns_when_the_job_ends(api, monkeypatch):
    _, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "number": "5", "task_name": "x", "status": 6, "project": 3}
    monkeypatch.setattr("time.sleep", lambda s: None)
    out = mcp_server.wait_for_job(3, "5", max_seconds=5)
    assert out["status"] == "Finished" and out["waited_out"] is False


def test_a_list_is_set_whole_with_its_files_resolved(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "projects/3/resolve_fileuse")] = {
        "project": "p", "baseName": "beta.pdb", "dbFileId": "f1", "relPath": "CCP4_JOBS/job_3",
        "fullPath": "/x/beta.pdb"}
    answers[("GET", "jobs/7/parameters")] = {"parameters": [
        {"path": "inputData.ENSEMBLES", "set": True, "value": [{"label": "beta"}]}]}
    out = mcp_server.set_parameter(3, "5", "inputData.ENSEMBLES", [
        {"label": "beta", "number": 1, "use": True,
         "pdbItemList": [{"structure": {"file": "[3].XYZOUT"}, "identity_to_target": 1.0}]}])
    posted = next(c for c in calls if c[1] == "jobs/7/set_parameter")[2]
    structure = posted["value"][0]["pdbItemList"][0]["structure"]
    assert structure == {"project": "p", "baseName": "beta.pdb", "dbFileId": "f1",
                         "relPath": "CCP4_JOBS/job_3"}
    assert posted["value"][0]["label"] == "beta"
    assert out == {"path": "inputData.ENSEMBLES", "now": [{"label": "beta"}], "set": True}


def test_a_value_echoed_from_job_parameters_round_trips(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "projects/3/resolve_fileuse")] = {"project": "p", "baseName": "a.mtz",
                                                      "dbFileId": "abc"}
    answers[("GET", "jobs/7/parameters")] = {"parameters": []}
    mcp_server.set_parameter(3, "5", "inputData.F_SIGF", {"file": "a.mtz", "annotation": "x", "fileId": "abc"})
    resolve = next(c for c in calls if c[1] == "projects/3/resolve_fileuse")
    assert resolve[3] == {"fileuse": "abc"}


def test_severity_as_the_server_writes_it(api):
    # The validation endpoint writes <severity>ERROR</severity>: read as a
    # number it was 0, and an agent was told there were no errors.
    _, answers = api
    answers[("GET", "jobs/7/validation")] = {"xml": (
        "<errorReportList><errorReport><code>113</code><description>add a sequence"
        "</description><severity>ERROR</severity></errorReport><errorReport>"
        "<severity>WARNING</severity><description>no free set</description>"
        "</errorReport></errorReportList>")}
    answers[("GET", "jobs/7/run_time_validation")] = {"xml": "<errorReportList/>"}
    out = mcp_server.validate(3, "5")
    assert [e["code"] for e in out["errors"]] == ["113"]
    assert [w["description"] for w in out["warnings"]] == ["no free set"]


def test_a_value_inside_a_list_item_is_echoed(api):
    _, answers = api
    answers[("GET", "jobs/7/parameters")] = {"parameters": [{"path": "inputData.ENSEMBLES", "value": [
        {"label": "beta", "pdbItemList": [{"structure": {"file": "beta.pdb"}}]}]}]}
    assert mcp_server._value_at(7, "inputData.ENSEMBLES[0].pdbItemList[0].structure") == (
        {"file": "beta.pdb"}, True)
    assert mcp_server._value_at(7, "inputData.ENSEMBLES[1].label") == (None, False)


def test_a_job_is_named_by_its_number_in_its_project(api):
    _, answers = api
    assert mcp_server._jid(3, "5") == 7 and mcp_server._jid(3, "5.1") == 8
    # A number that is not this project's is refused, never another project's job
    with pytest.raises(mcp_server.ApiError, match="No job 9 in project 3"):
        mcp_server._jid(3, "9")


def test_job_errors_reports_the_job_and_its_failed_steps(api, monkeypatch):
    _, answers = api
    xml = ("<errorReportList><errorReport><code>201</code><description>No output"
           "</description><severityName>WARNING</severityName></errorReport></errorReportList>")
    answers[("GET", "jobs/7/diagnostic_xml")] = {"xml": xml}
    answers[("GET", "jobs/8/diagnostic_xml")] = {"xml": "<errorReportList/>"}
    logs = {"projects/3/files_by_path/CCP4_JOBS/job_5/log.txt": "a\n\nlast line\n",
            "projects/3/files_by_path/CCP4_JOBS/job_5/job_1/log.txt": "step log"}
    monkeypatch.setattr(mcp_server, "_text", lambda path: logs.get(path, ""))
    out = mcp_server.job_errors(3, "5", log_lines=1)
    assert out["status"] == "Failed" and out["errors"][0]["code"] == "201"
    assert out["log_tail"] == "last line"
    assert out["failed_steps"][0]["job"] == "5.1" and out["failed_steps"][0]["log_tail"] == "step log"


def test_a_job_with_validation_errors_is_not_started(api):
    calls, answers = api
    answers[("GET", "jobs/7/validation")] = {"xml": (
        "<errorReportList><errorReport><severity>ERROR</severity><objectPath>x.inputData.HKLIN"
        "</objectPath><description>Required value not set</description></errorReport>"
        "</errorReportList>")}
    answers[("GET", "jobs/7/run_time_validation")] = {"xml": "<errorReportList/>"}
    with pytest.raises(mcp_server.ApiError, match="Required value not set"):
        mcp_server.run_job(3, "5")
    assert not any(c[1] == "jobs/7/run" for c in calls)


def test_a_job_number_may_be_given_as_a_number(api):
    import asyncio as _asyncio
    _, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "number": "5", "task_name": "x", "status": 6, "project": 3}
    # An agent sent "job": 1 and the argument check refused it; now it is the
    # same job as "5" (the call would raise ToolError on a rejected argument)
    _asyncio.run(mcp_server.server.call_tool("job_status", {"project_id": 3, "job": 5}))
    assert mcp_server.job_status(3, 5)["job"] == "5"


def test_file_summary_digests_the_file_a_reference_names(api):
    # What an agent could not see without it: whether the heavy atoms
    # survived into a rebuilt model, which residues were left unbuilt
    calls, answers = api
    answers[("GET", "projects/3/resolve_fileuse")] = {
        "baseName": "modelcraft.cif", "dbFileId": "abc", "relPath": "CCP4_JOBS/job_8",
        "annotation": "ModelCraft model", "fullPath": "/somewhere/modelcraft.cif"}
    answers[("GET", "files_by_uuid/abc/digest")] = {"composition": {"elements": ["S"]}}
    out = mcp_server.file_summary(3, "[8].XYZOUT")
    assert out == {"file": {"name": "modelcraft.cif", "annotation": "ModelCraft model",
                            "job_directory": "CCP4_JOBS/job_8"},
                   "summary": {"composition": {"elements": ["S"]}}}
    assert ("GET", "projects/3/resolve_fileuse", None, {"fileuse": "[8].XYZOUT"}) in calls
    assert "/somewhere" not in str(out)


def test_file_summary_of_nothing_says_so(api):
    _, answers = api
    answers[("GET", "projects/3/resolve_fileuse")] = {}
    with pytest.raises(ToolError, match="no file found"):
        mcp_server.file_summary(3, "[9].XYZOUT")


def test_inspect_file_names_the_import_task(tmp_path, monkeypatch):
    # An agent found import_merged refused unmerged data only after creating
    # the job and uploading the file
    from ccp4i2.lib.utils.files import reflection_diagnosis
    path = tmp_path / "data.sca"
    path.write_text("x")
    monkeypatch.setattr(reflection_diagnosis, "diagnose_reflection_file",
                        lambda p: {"format": "scalepack", "merged": False, "anomalous": None})
    out = mcp_server.inspect_file(str(path))
    assert out["import_with"] == "aimless_pipe" and "aimless_pipe" in out["advice"]
    monkeypatch.setattr(reflection_diagnosis, "diagnose_reflection_file",
                        lambda p: {"format": "scalepack", "merged": True, "anomalous": True})
    assert mcp_server.inspect_file(str(path))["import_with"] == "import_merged"
    with pytest.raises(ToolError):
        mcp_server.inspect_file(str(tmp_path / "missing.mtz"))


def test_a_job_still_running_comes_back_with_its_progress(api, monkeypatch):
    # An agent's client cut off wait_for_job calls of 240-900 s; a short wait
    # that says what the job is doing replaces the long one
    calls, answers = api
    answers[("GET", "projects/3/job_tree")] = {"job_tree": [
        {"id": 7, "number": "5", "status": 3, "task_name": "crank2",
         "children": [{"id": 8, "number": "5.1", "status": 6, "task_name": "crank2_faest", "children": []},
                      {"id": 9, "number": "5.2", "status": 3, "task_name": "crank2_substrdet",
                       "children": []}]}]}
    answers[("GET", "jobs/7")] = {"id": 7, "number": "5", "task_name": "crank2", "status": 3, "project": 3}
    monkeypatch.setattr("time.sleep", lambda s: None)
    monkeypatch.setattr(mcp_server, "_text", lambda path: "start\nTry 12\nCFOM 41.2\n" if path.endswith(
        "CCP4_JOBS/job_5/job_2/log.txt") else "")
    out = mcp_server.wait_for_job(3, "5", max_seconds=0)
    assert out["waited_out"] is True
    assert out["progress"] == {"step": "5.2", "task": "crank2_substrdet",
                               "log_tail": "start\nTry 12\nCFOM 41.2", "log_unchanged_seconds": 0}


def test_sequences_are_found_and_fetched_through_the_jobs_own_methods(api):
    # From a name to a sequence, for an agent told "CDK4/cyclin D" and given
    # no sequences
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3, "task_name": "ProvideAsuContents"}
    answers[("POST", "jobs/7/object_method")] = {"result": {"success": True, "index": 0}}
    out = mcp_server.fetch_sequence(3, "5", "P14635", residue_range="175-432", n_copies=1)
    assert out["success"]
    # (then it reads the contents table back, for the "then" it answers with)
    method, path, body, _ = next(c for c in reversed(calls) if c[1] == "jobs/7/object_method")
    assert body == {"object_path": "ProvideAsuContents", "method_name": "fetchUniProt",
                    "args": ["P14635", "175-432", None, 1]}
    answers[("POST", "jobs/7/object_method")] = {"result": {"read_as": {}, "candidates": []}}
    mcp_server.find_sequence(3, "5", "cyclin D human")
    assert calls[-1][2]["method_name"] == "uniprotCandidates"
    answers[("POST", "jobs/7/object_method")] = {"result": {"success": False, "error": "nope"}}
    with pytest.raises(ToolError, match="nope"):
        mcp_server.fetch_sequence(3, "5", "XX")
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3, "task_name": "phaser_simple_phil"}
    with pytest.raises(ToolError, match="ProvideSequence or ProvideAsuContents"):
        mcp_server.find_sequence(3, "5", "CDK4")


def test_list_tasks_matches_any_word_best_first(api):
    # Haiku searched "phaser molrep molecular replacement" as one phrase,
    # matched nothing, and never saw phaser_pipeline_phil
    _, answers = api
    answers[("GET", "task_lookup")] = {
        "molrep_pipe": {"TASKTITLE": "Molecular replacement - Molrep"},
        "phaser_pipeline_phil": {"TASKTITLE": "Phaser molecular replacement",
                                 "DESCRIPTION": "Places one or more components"},
        "mrparse": {"TASKTITLE": "MrParse", "DESCRIPTION": "Find search models"},
    }
    found = [t["task"] for t in mcp_server.list_tasks("phaser molrep molecular replacement")["tasks"]]
    assert sorted(found) == ["molrep_pipe", "phaser_pipeline_phil"]  # three words each
    found = [t["task"] for t in mcp_server.list_tasks("phaser components")["tasks"]]
    assert found == ["phaser_pipeline_phil"]
    found = [t["task"] for t in mcp_server.list_tasks("molecular replacement phaser")["tasks"]]
    assert found[0] == "phaser_pipeline_phil" and "mrparse" not in found


def test_stop_job_cancels_through_the_server_and_reports_the_status(api):
    # Opus had to kill process ids by hand to stop a MrBUMP run searching in
    # the wrong space group. The server's cancel action does it, guarded.
    calls, answers = api
    answers[("POST", "jobs/7/cancel")] = {"id": 7, "status": 4}
    answers[("GET", "jobs/7")] = {"project": 3, "number": "5", "task_name": "x", "status": 4,
                                  "float_values": {}, "char_values": {}}
    status = mcp_server.stop_job(3, "5")
    assert ("POST", "jobs/7/cancel", {}, None) in calls
    assert status["status"] == mcp_server.STATUS[4]


def test_stop_job_of_a_finished_job_passes_the_refusal_on(api):
    calls, answers = api
    answers[("POST", "jobs/7/cancel")] = mcp_server.ApiError("Job is not running or queued (status: Finished)")
    with pytest.raises(mcp_server.ApiError, match="not running or queued"):
        mcp_server.stop_job(3, "5")


def test_set_file_from_an_mrparse_model_brings_its_identity(api, monkeypatch):
    # The Phaser tasks' SEARCHSEQUENCEIDENTITY sat at its 0.9 default and an
    # agent aligned the sequences itself to set it (Eleanor's case, 2026-10-10).
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "projects/3/resolve_fileuse")] = {
        "project": "p", "baseName": "6p8e_B_19-297.pdb", "dbFileId": "f", "relPath": "CCP4_JOBS/job_9",
        "annotation": "PDB hit: 6p8e_B", "fullPath": "/x/6p8e_B_19-297.pdb"}
    answers[("GET", "jobs/7/parameters")] = {"parameters": [{"path": "inputData.XYZIN"},
                                                         {"path": "inputData.SEARCHSEQUENCEIDENTITY"}]}
    xml = ('<MrParse><Models count="1"><Model index="0" file="6p8e_B_19-297.pdb" identity="0.92"/></Models></MrParse>')
    monkeypatch.setattr(mcp_server, "_text", lambda path: xml if path.endswith("job_9/program.xml") else "")
    out = mcp_server.set_file(3, "5", "inputData.XYZIN", "mrparse[-1].XYZOUT[0]")
    assert out["also_set"] == {"inputData.SEARCHSEQUENCEIDENTITY": 0.92}
    sets = [c for c in calls if c[1] == "jobs/7/set_parameter"]
    assert sets[-1][2] == {"object_path": "inputData.SEARCHSEQUENCEIDENTITY", "value": 0.92}


def test_set_file_of_any_other_model_sets_nothing_else(api, monkeypatch):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "projects/3/resolve_fileuse")] = {
        "project": "p", "baseName": "PHASER.1.pdb", "dbFileId": "f", "relPath": "CCP4_JOBS/job_5",
        "annotation": "Positioned coordinates", "fullPath": "/x/PHASER.1.pdb"}
    monkeypatch.setattr(mcp_server, "_text", lambda path: "<PHASER/>")
    out = mcp_server.set_file(3, "5", "inputData.XYZIN", "[5].XYZOUT[0]")
    assert "also_set" not in out
    assert len([c for c in calls if c[1] == "jobs/7/set_parameter"]) == 1


def test_judge_job_is_short_by_default_and_full_when_asked(api):
    calls, answers = api
    full = {"status": "Finished", "judgement_version": "abc", "verdict": {
        "task": "servalcat_pipe", "outcome": "needs_building", "tone": "caution",
        "because": "RFREE < 0.40 or R1FREE < 0.40", "missing": [],
        "basis": "Our runs only. Threshold as recalled, NOT verified in this workspace. More words.",
        "clauses": [{"text": "RFREE < 0.40", "holds": True, "values": {"RFREE": 0.361}}],
        "results": {"RFREE": 0.361, "RWORK": 0.296, "CYCLES": 10},
        "meanings": {"RFREE": "long text " * 50}},
        "next": [{"task": "modelcraft", "inputs": {"XYZIN": "servalcat_pipe[-1].XYZOUT"},
                  "advice": "Build next. Judge by modelcraft's R-free. Then a third sentence nobody needs first."}]}
    answers[("GET", "jobs/7/judgement")] = full
    short = mcp_server.judge_job(3, "5")
    assert short["outcome"] == "needs_building" and short["decided_by"] == {"RFREE": 0.361}
    assert short["unverified"] is True
    assert "meanings" not in short and short["results"] == {"RFREE": 0.361, "RWORK": 0.296, "CYCLES": 10}
    assert short["next"][0]["task"] == "modelcraft" and short["next"][0]["inputs"] == {"XYZIN": "servalcat_pipe[-1].XYZOUT"}
    assert short["next"][0]["advice"] == "Build next. Judge by modelcraft's R-free."
    assert "verbose=True" in short["more"]
    assert mcp_server.judge_job(3, "5", verbose=True) == full


def test_progress_says_how_long_the_log_has_stood_still(api, monkeypatch):
    calls, answers = api
    answers[("GET", "projects/3/job_tree")] = {"job_tree": [
        {"id": 7, "number": "5", "status": 3, "task_name": "mrbump_basic", "children": []}]}
    monkeypatch.setattr(mcp_server, "_text", lambda path: "line 1\nline 2\n")
    mcp_server._LOG_SEEN.clear()
    clock = {"t": 1000.0}
    import time
    monkeypatch.setattr(time, "monotonic", lambda: clock["t"])
    first = mcp_server._progress(3, "5")
    assert first["log_unchanged_seconds"] == 0 and "possibly_stalled" not in first
    clock["t"] += 120
    assert mcp_server._progress(3, "5")["log_unchanged_seconds"] == 120
    clock["t"] += mcp_server.STALL_AFTER
    stalled = mcp_server._progress(3, "5")
    assert "possibly_stalled" in stalled and "stop_job" in stalled["possibly_stalled"]
    monkeypatch.setattr(mcp_server, "_text", lambda path: "line 1\nline 2\nline 3\n")
    assert mcp_server._progress(3, "5")["log_unchanged_seconds"] == 0


def _params(*paths):
    return {"parameters": [{"path": p, "label": p.rsplit(".", 1)[-1].replace("_", " ").title()} for p in paths]}


def test_a_bare_keyword_resolves_to_the_one_parameter_it_names(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "jobs/7/parameters")] = _params("inputData.XYZIN", "modelParameters.MIN_SPLITS",
                                                    "modelParameters.MAX_SPLITS", "controlParameters.NO_MOLS")
    out = mcp_server.set_parameter(3, "5", "MIN_SPLITS", 2)
    assert out["path"] == "modelParameters.MIN_SPLITS"
    assert ("POST", "jobs/7/set_parameter", {"object_path": "modelParameters.MIN_SPLITS", "value": 2}, None) in calls


def test_an_ambiguous_or_unknown_keyword_is_refused_with_help(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "jobs/7/parameters")] = _params("inputData.ENSEMBLES.select", "controlParameters.sgalternative.select")
    with pytest.raises(mcp_server.ApiError, match="2 parameters"):
        mcp_server.set_parameter(3, "5", "select", "ALL")
    assert mcp_server._resolve_path(7, "sgalternative.select") == "controlParameters.sgalternative.select"
    with pytest.raises(mcp_server.ApiError, match="No parameter 'MINSPLIT'"):
        mcp_server._resolve_path(7, "MINSPLIT")
    assert not any(c[1] == "jobs/7/set_parameter" for c in calls)


PHASER_INPUTS = {"parameters": [
    {"path": "inputData.F_SIGF", "class": "CObsDataFile", "label": "Reflections", "set": True},
    {"path": "inputData.ENSEMBLES", "class": "CEnsembleList", "set": False, "item_fields": {
        "label": {"class": "COneWord", "label": "Label"},
        "pdbItemList": {"class": "CList", "label": "Models", "item_fields": {
            "structure": {"class": "CPdbDataFile", "label": "Model"},
            "identity_to_target": {"class": "CFloat", "label": "Identity"}}}}},
    {"path": "inputData.SEQUENCES", "class": "CSequenceWithCopiesList", "set": False, "item_fields": {
        "seqFile": {"class": "CSeqDataFile", "label": "Sequence file"},
        "nCopies": {"class": "CInt", "label": "Copies"}}},
    {"path": "controlParameters.NCOPIES", "class": "CInt", "label": "Copies"},
    {"path": "outputData.XYZOUT", "class": "CPdbDataFile", "label": "Placed model"},
]}


def test_a_guessed_file_input_is_answered_with_the_real_ones(api, tmp_path):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3, "task_name": "phaser_pipeline_phil"}
    answers[("GET", "jobs/7/parameters")] = PHASER_INPUTS
    model = tmp_path / "beta.pdb"
    model.write_text("ATOM\n")
    with pytest.raises(mcp_server.ApiError) as refused:
        mcp_server.upload_file(3, "5", "inputData.SEARCHMODELS[0].structure", str(model))
    message = str(refused.value)
    assert "No parameter 'inputData.SEARCHMODELS' on this phaser_pipeline_phil job" in message
    assert "inputData.ENSEMBLES[i].pdbItemList[j].structure (Model)" in message
    assert "inputData.SEQUENCES[i].seqFile (Sequence file)" in message
    assert "inputData.F_SIGF (Reflections)" in message
    assert "outputData" not in message and "add_list_item" in message
    with pytest.raises(mcp_server.ApiError, match="ENSEMBLES"):
        mcp_server.set_file(3, "5", "STRUCTURE[0].structure", "[1].XYZOUT")
    assert not any(c[0] == "POST" for c in calls)


def test_a_bare_list_name_with_its_index_resolves(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "jobs/7/parameters")] = PHASER_INPUTS
    assert (mcp_server._resolve_path(7, "ENSEMBLES[0].pdbItemList[0].structure", files=True)
            == "inputData.ENSEMBLES[0].pdbItemList[0].structure")
    # a full path, or a field within a parameter, is the server's to check
    assert mcp_server._resolve_path(7, "inputData.ENSEMBLES[3].label") == "inputData.ENSEMBLES[3].label"
    assert mcp_server._resolve_path(7, "inputData.F_SIGF.annotation") == "inputData.F_SIGF.annotation"
    with pytest.raises(mcp_server.ApiError, match="without only_set"):
        mcp_server._resolve_path(7, "controlParameters.NCOPY")


def test_a_tool_asked_for_as_a_task_is_named_as_a_tool(api):
    calls, answers = api
    with pytest.raises(mcp_server.ApiError, match="'upload_file' is a tool, not a task"):
        mcp_server.create_job(3, "upload_file")
    assert not calls


def test_an_unknown_task_points_to_list_tasks(api):
    calls, answers = api
    answers[("POST", "projects/3/create_task")] = mcp_server.ApiError("No task named 'refine'")
    with pytest.raises(mcp_server.ApiError, match="list_tasks"):
        mcp_server.create_job(3, "refine")


def test_create_job_notes_the_jobs_never_run(api):
    calls, answers = api
    answers[("POST", "projects/3/create_task")] = {"new_job": {"id": 9, "project": 3, "number": "8",
                                                             "task_name": "refmac"}}
    answers[("GET", "jobs/9/parameters")] = {"parameters": []}
    answers[("GET", "projects/3/job_tree")] = {"job_tree": [
        {"id": 9, "number": "8", "status": 1, "task_name": "refmac"},
        {"id": 8, "number": "7", "status": 6, "task_name": "phaser_pipeline_phil"},
        {"id": 3, "number": "2", "status": 1, "task_name": "ProvideSequence"},
        {"id": 2, "number": "1", "status": 1, "task_name": "import_merged"}]}
    out = mcp_server.create_job(3, "refmac")
    assert out["note"].startswith("Jobs 1, 2 are Pending and never run")
    answers[("GET", "projects/3/job_tree")] = {"job_tree": [
        {"id": 9, "number": "8", "status": 1, "task_name": "refmac"}]}
    assert "note" not in mcp_server.create_job(3, "refmac")


def test_a_field_of_a_list_item_not_there_says_to_set_the_list_whole(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "jobs/7/parameters")] = {"parameters": [{"path": "inputData.ASU_CONTENT"}]}
    answers[("POST", "jobs/7/set_parameter")] = mcp_server.ApiError(
        "Parameter path 'ProvideAsuContents.inputData.ASU_CONTENT[0].name' not found")
    with pytest.raises(mcp_server.ApiError, match="add_list_item\\(job, 'inputData.ASU_CONTENT'\\)"):
        mcp_server.set_parameter(3, "5", "inputData.ASU_CONTENT[0].name", "beta")


def test_add_list_item_resolves_its_list_and_the_files_in_its_values(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "jobs/7/parameters")] = PHASER_INPUTS
    answers[("GET", "projects/3/resolve_fileuse")] = {"baseName": "beta.pdb", "fullPath": "/x/beta.pdb"}
    answers[("POST", "jobs/7/add_list_item")] = {"item": "inputData.ENSEMBLES[0].pdbItemList[0]"}
    out = mcp_server.add_list_item(3, "5", "ENSEMBLES[0].pdbItemList", {"structure": {"file": "[2].XYZOUT"}})
    assert out["item"] == "inputData.ENSEMBLES[0].pdbItemList[0]"
    post = next(c for c in calls if c[1] == "jobs/7/add_list_item")
    assert post[2] == {"object_path": "inputData.ENSEMBLES[0].pdbItemList",
                       "values": {"structure": {"baseName": "beta.pdb"}}}


def test_a_reference_set_as_a_file_inputs_value_is_resolved(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "jobs/7/parameters")] = PHASER_INPUTS
    answers[("GET", "projects/3/resolve_fileuse")] = {"baseName": "OBSOUT.mtz", "dbFileId": "f1",
                                                      "fullPath": "/x/OBSOUT.mtz"}
    mcp_server.set_parameter(3, "5", "inputData.F_SIGF", "[1].OBSOUT")
    post = next(c for c in calls if c[1] == "jobs/7/set_parameter")
    assert post[2] == {"object_path": "inputData.F_SIGF", "value": {"baseName": "OBSOUT.mtz", "dbFileId": "f1"}}
    # Text that only looks like one, for a parameter that is not a file, is left as it is
    calls.clear()
    mcp_server.set_parameter(3, "5", "controlParameters.NCOPIES", "2")
    post = next(c for c in calls if c[1] == "jobs/7/set_parameter")
    assert post[2]["value"] == "2"


def test_job_errors_of_a_running_job_says_it_has_not_ended(api):
    calls, answers = api
    answers[("GET", "projects/3/job_tree")] = {"job_tree": [
        {"id": 7, "number": "5", "status": 3, "task_name": "mrbump_basic", "children": []}]}
    answers[("GET", "jobs/7/diagnostic_xml")] = mcp_server.ApiError("Diagnostic file not found for job x")
    out = mcp_server.job_errors(3, "5")
    assert out["status"] == "Running" and out["errors"] == [] and "not ended" in out["note"]


def test_set_file_given_a_file_on_disk_points_to_upload_file(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "jobs/7/parameters")] = PHASER_INPUTS
    with pytest.raises(mcp_server.ApiError, match="upload_file"):
        mcp_server.set_file(3, "5", "inputData.F_SIGF", "/data/gamma/gamma_native.mtz")
    assert not any(c[1] == "projects/3/resolve_fileuse" for c in calls)


def test_waiting_on_a_job_never_started_returns_at_once(api, monkeypatch):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3, "number": "5", "task_name": "x", "status": 1}
    monkeypatch.setattr("time.sleep", lambda s: (_ for _ in ()).throw(AssertionError("slept")))
    out = mcp_server.wait_for_job(3, "5", max_seconds=1200)
    assert out["status"] == "Pending" and "run_job" in out["not_started"]
    out = mcp_server.wait_for_any(3, ["5"], max_seconds=1200)
    assert out["not_started"] == ["5"] and "run_job" in out["note"]


def test_wait_for_any_returns_when_one_job_ends(api, monkeypatch):
    calls, answers = api
    answers[("GET", "projects/3/job_tree")] = {"job_tree": [
        {"id": 7, "number": "5", "status": 3, "task_name": "mrbump_basic", "children": []},
        {"id": 9, "number": "6", "status": 6, "task_name": "slicendice", "children": []}]}
    answers[("GET", "jobs/7")] = {"project": 3, "number": "5", "task_name": "mrbump_basic", "status": 3}
    answers[("GET", "jobs/9")] = {"project": 3, "number": "6", "task_name": "slicendice", "status": 6}
    out = mcp_server.wait_for_any(3, ["5", "6"], max_seconds=0)
    assert out["ended"] == ["6"] and out["waited_out"] is False
    assert out["jobs"]["5"]["status"] == "Running" and out["jobs"]["6"]["status"] == "Finished"


def test_the_compact_verdict_keeps_every_number_read(api):
    calls, answers = api
    answers[("GET", "jobs/7/judgement")] = {"status": "Finished", "verdict": {
        "task": "mrparse", "outcome": "models_found", "because": "TOP_MODEL != null", "clauses": [],
        "results": {"TOP_MODEL": "PDB hit: 6fth_A", "TOP_MODEL_IDENTITY": 0.51, "TOP_MODEL_ELLG": 673.0, "DATABASE": None}},
        "next": []}
    short = mcp_server.judge_job(3, "5")
    assert short["results"] == {"TOP_MODEL": "PDB hit: 6fth_A", "TOP_MODEL_IDENTITY": 0.51, "TOP_MODEL_ELLG": 673.0}


def test_create_job_carries_the_identity_of_a_prefilled_mrparse_model(api, monkeypatch):
    calls, answers = api
    answers[("POST", "projects/3/create_task")] = {"new_job": {"id": 11, "project": 3, "number": "7", "task_name": "phaser_simple_phil"}}
    answers[("GET", "jobs/11/parameters")] = {"parameters": [
        {"path": "inputData.SEARCHSEQUENCEIDENTITY", "value": 0.9, "set": True},
        {"path": "inputData.XYZIN", "set": True, "value": {"file": "6fth_A_1-566.pdb", "fileId": "abc"}}]}
    answers[("GET", "projects/3/resolve_fileuse")] = {"baseName": "6fth_A_1-566.pdb", "relPath": "CCP4_JOBS/job_4", "dbFileId": "abc"}
    monkeypatch.setattr(mcp_server, "_text", lambda path: '<MrParse><Models><Model file="6fth_A_1-566.pdb" identity="0.51"/></Models></MrParse>'
                        if path.endswith("job_4/program.xml") else "")
    out = mcp_server.create_job(3, "phaser_simple_phil")
    assert out["job"] == "7" and out["also_set"] == {"inputData.SEARCHSEQUENCEIDENTITY": 0.51}


def test_a_job_that_ends_comes_back_with_its_verdict(api, monkeypatch):
    # gpt-oss never judged 23 finished jobs in round r1-baseline
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "number": "5", "task_name": "aimless_pipe", "status": 6, "project": 3}
    answers[("GET", "jobs/7/judgement")] = {"status": "Finished", "verdict": {
        "task": "aimless_pipe", "outcome": "check_symmetry", "because": "OTHER_LAUE_ACCEPTED != \"\"",
        "clauses": [], "results": {}},
        "next": [{"task": "ProvideAsuContents", "advice": "Then MR. It tests the space groups."},
                 {"advice": "Second."}, {"advice": "Third."}, {"advice": "Fourth."}]}
    monkeypatch.setattr("time.sleep", lambda s: None)
    out = mcp_server.wait_for_job(3, "5", max_seconds=5)
    assert out["verdict"]["outcome"] == "check_symmetry"
    assert out["verdict"]["next"][0]["task"] == "ProvideAsuContents" and len(out["verdict"]["next"]) == 3


def test_a_failed_job_is_pointed_to_job_errors(api, monkeypatch):
    _, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "number": "5", "task_name": "x", "status": 5, "project": 3}
    out = mcp_server.wait_for_job(3, "5", max_seconds=5)
    assert "job_errors" in out["verdict"]["note"]


def test_a_refusal_carries_the_servers_reason():
    assert mcp_server._reason({"error": "job_not_runnable", "status": 6,
                               "reason": "job 5 is finished; clone it and run the clone"}) == \
        "job_not_runnable: job 5 is finished; clone it and run the clone"
    assert mcp_server._reason({"error": "Use clone API first"}) == "Use clone API first"


def test_upload_into_a_finished_job_is_refused_with_the_way_on(api, tmp_path):
    _, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "number": "5", "task_name": "ProvideAsuContents", "status": 6, "project": 3}
    seq = tmp_path / "rnase.fasta"
    seq.write_text(">rnase\nDVSGTVCL\n")
    with pytest.raises(ToolError, match="clone_job"):
        mcp_server.upload_file(3, "5", "inputData.ASU_CONTENT[0].source", str(seq))


def test_a_file_given_as_text_is_answered_with_the_two_ways_to_give_one(api):
    _, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("POST", "jobs/7/set_parameter")] = mcp_server.ApiError(
        "inputData.HKLIN takes a file: give {\"dbFileId\": <id>} for a project file (what "
        "resolve_fileuse returns), {\"fullPath\": <path>} or an absolute path, not the text 'beta.mtz'")
    with pytest.raises(ToolError, match="upload_file") as err:
        mcp_server.set_parameter(3, "5", "inputData.HKLIN", "beta.mtz")
    assert "set_file" in str(err.value) and "resolve_fileuse" not in str(err.value)


@pytest.mark.parametrize("name, text, expected", [
    ("gamma.pir", ">P1;gamma\n\nMHHHHHHLVPRGSHM\nIPSITAY*\n", [("gamma", "MHHHHHHLVPRGSHMIPSITAY")]),
    ("vapd.pir", ">P1;VapD \n\nAIPEDKEY\nDVSG\n", [("VapD", "AIPEDKEYDVSG")]),
    ("beta.seq", ">Beta-lactamase\nHPETLVKV\nKDAEDQ\n>BLIP\nAGVMTGAK\n",
     [("Beta-lactamase", "HPETLVKVKDAEDQ"), ("BLIP", "AGVMTGAK")]),
    ("plain.seq", "MKV LLA\nGGT\n", [("sequence 1", "MKVLLAGGT")]),
])
def test_inspect_file_reads_a_sequence_file_and_says_how_to_load_it(tmp_path, name, text, expected):
    # gpt-oss typed sequences it could not see in 7 of 15 runs (round r1-baseline)
    path = tmp_path / name
    path.write_text(text)
    out = mcp_server.inspect_file(str(path))
    assert out["format"] == "sequence"
    assert [(s["name"], s["sequence"]) for s in out["sequences"]] == expected
    assert "inputData.SEQIN" in out["advice"] and "upload_file" in out["advice"]


UNMERGED_INPUTS = {"parameters": [
    {"path": "inputData.UNMERGEDFILES", "class": "CImportUnmergedList", "set": True, "value": [None],
     "item_fields": {"file": {"class": "CUnmergedDataFile", "label": "File"},
                     "crystalName": {"class": "CString"}, "dataset": {"class": "CString"}}}]}


def test_a_list_holding_one_empty_row_has_that_row_filled(api):
    # Adding beside aimless_pipe's empty row, then filling the empty row with
    # the same file, merged VapD with itself into P 1 (round r1-baseline)
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "jobs/7/parameters")] = UNMERGED_INPUTS
    out = mcp_server.add_list_item(3, "5", "inputData.UNMERGEDFILES", {"crystalName": "vapd"})
    assert out["item"] == "inputData.UNMERGEDFILES[0]" and out["length"] == 1
    assert out["files"] == ["inputData.UNMERGEDFILES[0].file"]
    assert not any(c[1] == "jobs/7/add_list_item" for c in calls)
    post = next(c for c in calls if c[1] == "jobs/7/set_parameter")
    assert post[2] == {"object_path": "inputData.UNMERGEDFILES[0].crystalName", "value": "vapd"}


def test_a_list_with_a_filled_row_gets_a_second(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    filled = {"parameters": [dict(UNMERGED_INPUTS["parameters"][0],
                                  value=[{"file": {"file": "a.mtz"}, "crystalName": "x"}])]}
    answers[("GET", "jobs/7/parameters")] = filled
    answers[("POST", "jobs/7/add_list_item")] = {"item": "inputData.UNMERGEDFILES[1]"}
    assert mcp_server.add_list_item(3, "5", "inputData.UNMERGEDFILES")["item"] == "inputData.UNMERGEDFILES[1]"


# -- round r2 (2026-12-02) --------------------------------------------------

def test_a_parameter_the_task_rebuilds_is_refused_with_the_routes(api):
    # gpt-oss built a BLIP ensemble on a phaser_simple_phil job, was told
    # "set", and Phaser searched for beta-lactamase alone (betablip_mr job 3)
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "number": "5", "project": 3,
                                  "task_name": "phaser_simple_phil", "status": 1}
    with pytest.raises(ToolError, match="phaser_pipeline_phil") as err:
        mcp_server.add_list_item(3, "5", "inputData.ENSEMBLES")
    assert "XYZIN_FIXED" in str(err.value)
    with pytest.raises(ToolError, match="builds it from inputData.XYZIN"):
        mcp_server.set_parameter(3, "5", "inputData.ENSEMBLES[1].label", "BLIP")
    assert not any(c[1].endswith(("add_list_item", "set_parameter")) for c in calls)


def test_a_job_given_its_own_files_is_told_to_run(api):
    # cdk4 (gpt-oss): "[2].SEQIN" on job 2 itself, three times, then gave up
    _, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "number": "5", "project": 3,
                                  "task_name": "ProvideAsuContents", "status": 1}
    with pytest.raises(ToolError, match="is this job itself") as err:
        mcp_server.set_file(3, "5", "inputData.SEQIN", "[5].SEQIN")
    assert "run_job" in str(err.value) and "ASU_CONTENT" in str(err.value)
    with pytest.raises(ToolError, match="is this job itself"):
        mcp_server.set_parameter(3, "5", "inputData.SEQIN", "[5].SEQIN")


def test_a_disk_path_given_to_set_parameter_is_uploaded_or_refused(api, tmp_path):
    # rnase_siras (gpt-oss): a truncated path was answered "set" and failed
    # only at validation; cdk1: a whole one was used where it lay
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "number": "5", "project": 3,
                                  "task_name": "import_merged", "status": 1}
    answers[("GET", "jobs/7/parameters")] = {"parameters": [
        {"path": "inputData.HKLIN", "class": "CGenericReflDataFile"}]}
    with pytest.raises(ToolError, match="no file"):
        mcp_server.set_parameter(3, "5", "inputData.HKLIN", "/Users/someone/ccp4i2-agent-evalu...")
    mtz = tmp_path / "data.mtz"
    mtz.write_bytes(b"MTZ ")
    out = mcp_server.set_parameter(3, "5", "inputData.HKLIN", str(mtz))
    assert "upload_file" in out["note"]
    assert any(c[1] == "jobs/7/upload_file_param" for c in calls)


def test_running_a_job_again_points_to_the_next_task(api):
    # hypf_mr_distant (gpt-oss): run_job on the solved MrBUMP job, told to
    # clone it, ran MrBUMP again instead of refining
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "number": "5", "project": 3, "task_name": "mrbump_basic",
                                  "status": 6}
    with pytest.raises(ToolError, match="create_job the next task"):
        mcp_server.run_job(3, "5")
    assert not any(c[1] == "jobs/7/run" for c in calls)


def test_a_fetched_sequence_says_what_comes_next(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3, "task_name": "ProvideAsuContents"}
    answers[("POST", "jobs/7/object_method")] = {"result": {"success": True, "index": 0}}
    answers[("GET", "jobs/7/parameters")] = {"parameters": [
        {"path": "inputData.ASU_CONTENT", "value": [{"name": "CDK4", "nCopies": 2, "sequence": "MAT"}]}]}
    out = mcp_server.fetch_sequence(3, "5", "P11802")
    assert "CDK4 x2" in out["then"] and "run_job" in out["then"] and "MAT" not in out["then"]
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3, "task_name": "ProvideSequence"}
    assert "ProvideAsuContents" in mcp_server.fetch_sequence(3, "5", "P11802")["then"]


def test_set_file_of_the_file_already_held_changes_nothing(api):
    # gpt-oss set one sequence file into ProvideAsuContents five times; each
    # set added a copy of TEM-1 and Phaser refused the composition (round r3)
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3, "task_name": "ProvideAsuContents"}
    answers[("GET", "projects/3/resolve_fileuse")] = {
        "project": "p", "baseName": "beta.seq", "dbFileId": "2f88f2a75a5c46639a398117f66dac1d"}
    answers[("GET", "jobs/7/parameters")] = {"parameters": [
        {"path": "inputData.SEQIN", "value": {"file": "beta.seq",
                                              "fileId": "2f88f2a7-5a5c-4663-9a39-8117f66dac1d"}},
        {"path": "inputData.ASU_CONTENT", "value": [{"name": "Beta", "nCopies": 1}]}]}
    out = mcp_server.set_file(3, "5", "inputData.SEQIN", "2f88f2a75a5c46639a398117f66dac1d")
    assert "nothing was changed" in out["note"]
    assert "Beta x1" in out["contents_now"]
    assert not any(c[0] == "POST" for c in calls)


def test_set_file_says_what_the_task_did_and_the_contents_now(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3, "task_name": "ProvideAsuContents"}
    answers[("GET", "projects/3/resolve_fileuse")] = {"project": "p", "baseName": "gere.fasta", "dbFileId": "f"}
    answers[("POST", "jobs/7/set_parameter")] = {"note": "1 chain from gere.fasta: 1 new row"}
    answers[("GET", "jobs/7/parameters")] = {"parameters": [
        {"path": "inputData.SEQIN"},
        {"path": "inputData.ASU_CONTENT", "value": [{"name": "Chain_gere", "nCopies": 1}]}]}
    out = mcp_server.set_file(3, "5", "inputData.SEQIN", "[1].SEQIN")
    assert out["note"] == "1 chain from gere.fasta: 1 new row"
    assert "Chain_gere x1" in out["contents_now"]


@pytest.mark.parametrize("typed, says", [
    ("P11802", "fetch_sequence"),
    ("MALK...", "upload_file"),
    ("#beta sequence\n>beta_lac\nMQDLYKSLN...", "upload_file"),
])
def test_a_typed_placeholder_or_accession_is_not_a_sequence(api, typed, says):
    # round r3: "P11802" (cdk4), "MALK..." (cdk1), "#beta sequence..." (betablip_mr_seq)
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3, "task_name": "ProvideAsuContents"}
    with pytest.raises(ToolError, match=says):
        mcp_server.set_parameter(3, "5", "inputData.ASU_CONTENT[0].sequence", typed)
    with pytest.raises(ToolError, match=says):
        mcp_server.add_list_item(3, "5", "inputData.ASU_CONTENT", {"name": "CDK4", "sequence": typed})
    assert not any(c[0] == "POST" for c in calls)


def test_a_typed_sequence_of_residue_letters_is_set(api):
    calls, answers = api
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3, "task_name": "ProvideAsuContents"}
    answers[("GET", "jobs/7/parameters")] = {"parameters": [{"path": "inputData.ASU_CONTENT", "value": [{}]}]}
    mcp_server.set_parameter(3, "5", "inputData.ASU_CONTENT[0].sequence", "MAHKQIYYSD\nKYFDEHYEY")
    assert any(c[:2] == ("POST", "jobs/7/set_parameter") for c in calls)


def test_a_nested_keyword_reads_back_as_set(api):
    # Phaser's keywords are listed under their whole path: set_parameter said
    # "now null, set false" for a limit that had taken (round r3, hypf job 20)
    _, answers = api
    path = ("controlParameters.phaser.phaser__keywords.phaser__keywords__resolution."
            "phaser__keywords__resolution__high")
    answers[("GET", "jobs/7")] = {"id": 7, "project": 3}
    answers[("GET", "jobs/7/parameters")] = {"parameters": [{"path": path, "value": 3.0, "set": True}]}
    out = mcp_server.set_parameter(3, "5", path, 3)
    assert out["now"] == 3.0 and out["set"] is True
