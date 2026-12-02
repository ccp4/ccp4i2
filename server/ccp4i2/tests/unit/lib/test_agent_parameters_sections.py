"""A job's parameters include every section the task declares."""
import tempfile

from ccp4i2.agent.parameters import summarise
from ccp4i2.core.tasks import get_plugin_class


def test_a_tasks_own_section_is_listed():
    # slicendice keeps MIN_SPLITS in modelParameters; a fixed list of three
    # sections hid it, so set_parameter reported "set: false" though it had
    # taken and a query found nothing (an agent run, 2026-10-11).
    plugin = get_plugin_class("slicendice")(workDirectory=tempfile.mkdtemp(), name="s")
    paths = {e["path"] for e in summarise(plugin.container)}
    assert "modelParameters.MIN_SPLITS" in paths and "inputData.XYZIN" in paths
    assert {e["path"] for e in summarise(plugin.container, sections=("modelParameters",))} <= \
        {p for p in paths if p.startswith("modelParameters.")}
    assert [e["path"] for e in summarise(plugin.container, query="split")] == \
        ["modelParameters.MIN_SPLITS", "modelParameters.MAX_SPLITS"]


def test_a_models_atom_selection_is_listed_with_its_path():
    # coordinate_selector's whole purpose is XYZIN's selection, and nothing
    # listed it (round r3, cdk1: three selector jobs made and never run)
    plugin = get_plugin_class("coordinate_selector")(workDirectory=tempfile.mkdtemp(), name="c")
    entry = next(e for e in summarise(plugin.container) if e["path"] == "inputData.XYZIN")
    assert entry["selection"] == {"path": "inputData.XYZIN.selection.text", "value": ""}
    assert all("selection" not in e for e in summarise(plugin.container) if e["path"].startswith("outputData."))
