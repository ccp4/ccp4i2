"""Validity checks added after agent round r2 (2026-12-02): jobs that
validated clean and then could only fail."""
from ccp4i2.core.tasks import get_plugin_class


def _codes(plugin):
    return {(int(r.get("code") or 0), str(r.get("name", "")).rsplit(".", 1)[-1])
            for r in plugin.validity()._reports}


def test_pointless_reindex_needs_the_reference_its_choice_reads(tmp_path):
    # gere_mr job 7 and betablip_mr_seq jobs 6-7: REFERENCE left at
    # XYZIN_REF (or set to HKLIN_FOBS_REF) with no file; Pointless died
    plugin = get_plugin_class("pointless_reindexToMatch")(workDirectory=str(tmp_path), name="pt")
    assert (204, "XYZIN_REF") in _codes(plugin)
    plugin.container.controlParameters.REFERENCE.set("HKLIN_FOBS_REF")
    assert (204, "HKLIN_FOBS_REF") in _codes(plugin)
    plugin.container.controlParameters.REFERENCE.set("SPECIFY")
    assert (205, "CHOOSE_SPACEGROUP") in _codes(plugin)
    plugin.container.controlParameters.CHOOSE_SPACEGROUP.set("P 31 2 1")
    assert not {c for c, _ in _codes(plugin)} & {204, 205}
    plugin.container.controlParameters.REFERENCE.set("ANALYSE")
    assert not {c for c, _ in _codes(plugin)} & {204, 205}


def test_import_merged_obs_columns_are_labels_not_a_selector(tmp_path):
    # rnase_siras (gpt-oss): "/*/*/[FHG(+),SIGFHG(+),FHG(-),SIGFHG(-)]" in
    # HKLIN_OBS_COLUMNS, five failed imports
    plugin = get_plugin_class("import_merged")(workDirectory=str(tmp_path), name="imp")
    plugin.container.inputData.HKLIN_OBS_COLUMNS.set("/*/*/[FHG(+),SIGFHG(+),FHG(-),SIGFHG(-)]")
    reports = [r for r in plugin.validity()._reports if int(r.get("code") or 0) == 205]
    assert reports and '"FHG(+),SIGFHG(+),FHG(-),SIGFHG(-)"' in str(reports[0].get("details"))
    plugin.container.inputData.HKLIN_OBS_COLUMNS.set("FHG(+),SIGFHG(+),FHG(-),SIGFHG(-)")
    assert (205, "HKLIN_OBS_COLUMNS") not in _codes(plugin)
