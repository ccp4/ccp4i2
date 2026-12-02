"""The Phaser pipelines record each refined chain's identity to the AU
contents (program.xml ModelSequence), so a placed homologue is rebuilt into
the target sequence rather than refined as the answer."""
import pytest

from ccp4i2.lib.utils.formats.model_coverage import model_sequence_summary

gemmi = pytest.importorskip("gemmi", reason="chain alignment needs gemmi")


def test_summary_takes_the_lowest_assigned_identity():
    summary = model_sequence_summary([("A", "rnase_A", 93.75), ("B", "rnase_A", 100.0), ("W", None, 0.0)])
    assert summary["min_identity"] == 93.8
    assert [c["id"] for c in summary["chains"]] == ["A", "B", "W"]
    assert summary["chains"][2]["kind"] is None


def test_summary_with_nothing_assigned():
    assert model_sequence_summary([])["min_identity"] is None
    assert model_sequence_summary([("A", None, 0.0)])["min_identity"] is None


def test_a_homologue_scores_below_the_target(tmp_path):
    """3a5e against RNase Sa: about 94%; the target against itself: 100."""
    from pathlib import Path
    from ccp4i2.agent.eval.config import DEMO_DATA
    from ccp4i2.agent.eval.scenario import read_sequence
    from ccp4i2.lib.utils.formats.model_coverage import chain_assignments
    target = read_sequence(DEMO_DATA / "rnase" / "rnase.fasta")
    kinds = [{"name": "rnase", "sequence": target, "copies": 2, "polymerType": "PROTEIN"}]
    homologue = chain_assignments(DEMO_DATA / "rnase" / "3a5e.pdb", kinds)
    assert homologue and all(kind == "rnase" for _, kind, _ in homologue)
    assert 85 < model_sequence_summary(homologue)["min_identity"] < 98
