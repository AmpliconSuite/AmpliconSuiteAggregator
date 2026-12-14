"""A renamed project keeps its Feature BED links when its output is aggregated again.

AmpliconRepository reaggregates a project's stored archive on every edit (adding
or removing samples), usually without a name map. After a rename, the merged
result table still names each feature's BED by the old sample, so before 8.4.0
every renamed sample came back with 'Feature BED file': 'Not Provided'.
"""

import pytest

from fixtures import featureless
from test_pipeline import members, run_cli, runs
from test_unknown_amp_mode import add_ac_region_files


def feature_beds(archive):
    return {r["Feature ID"]: r["Feature BED file"]
            for rows in runs(members(archive)).values() for r in rows}


@pytest.fixture
def renamed(tmp_path):
    source = tmp_path / "input"
    featureless.build_project(source)
    add_ac_region_files(source)
    names = tmp_path / "names.tsv"
    names.write_text("SYNTH_focal\tRenamed\n")
    archive = run_cli(tmp_path / "first", source, "--name_map", str(names))
    assert feature_beds(archive)["Renamed_amplicon1_ecDNA_1"] == (
        "consolidated_classification/project_classification_bed_files/"
        "Renamed_amplicon1_ecDNA_1_intervals.bed")
    return tmp_path, names, archive


def test_reaggregating_without_a_name_map_keeps_feature_beds(renamed):
    tmp_path, _names, first = renamed
    second = run_cli(tmp_path / "reaggregate", first)
    assert feature_beds(second) == feature_beds(first)
    assert members(second) == members(first)


def test_reaggregating_with_the_same_name_map_again_keeps_feature_beds(renamed):
    # The site rebuilds the name map from retained metadata on an edit with remap,
    # so the old name is mapped again although the archive already carries the new one.
    tmp_path, names, first = renamed
    second = run_cli(tmp_path / "remap-again", first, "--name_map", str(names))
    assert feature_beds(second) == feature_beds(first)


def test_a_feature_without_a_bed_stays_not_provided(tmp_path):
    source = tmp_path / "input"
    featureless.build_project(source)  # SYNTH_focal's BED was never written
    beds = feature_beds(run_cli(tmp_path / "out", source))
    assert beds["SYNTH_focal_amplicon1_ecDNA_1"] == "Not Provided"
