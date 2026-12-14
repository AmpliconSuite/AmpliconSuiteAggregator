"""Archives that keep AC's and AA's output in one flat directory.

AmpliconRepository's archives from before aggregator 6.0.0 store a project's
AC tables, BEDs and AA files together under results/other_files/<dir>/. Stage 3
claims such a directory as an AUX dir or as an AA results dir before it can see
the AC files, so no classification dir is registered. Stage 4 still finds the
result tables by walking the tree, but before 8.4.0 nothing consolidated the
rest: every 'Feature BED file' came back 'Not Provided', and an AA-claimed
directory lost its result tables, so the next aggregation failed outright.
"""

import json
import shutil
from pathlib import Path

import pytest

from fixtures import featureless
from test_pipeline import members, run_cli, runs
from test_unknown_amp_mode import add_ac_region_files


def flatten(source, dest, samples, aux):
    """Move every file of ``samples`` into one flat directory, as the old site stored them."""
    dest.mkdir(parents=True)
    for sample in samples:
        for path in sorted((source / sample).rglob("*")):
            if path.is_file() and not (dest / path.name).exists():
                shutil.move(str(path), dest / path.name)
        shutil.rmtree(source / sample)
    if aux:
        (dest / "AUX_DIR").write_text("")


def feature_beds(archive):
    return {r["Feature ID"]: r["Feature BED file"]
            for rows in runs(members(archive)).values() for r in rows}


@pytest.mark.parametrize("aux", [True, False], ids=["aux-dir", "aa-results-dir"])
def test_flat_archive_keeps_feature_beds_and_tables(tmp_path, aux):
    built = tmp_path / "built"
    featureless.build_project(built)
    add_ac_region_files(built)
    source = tmp_path / "input"
    # An AA-claimed dir holds one sample; an AUX dir can hold several.
    samples = ["SYNTH_focal", "SYNTH_noamp"] if aux else ["SYNTH_focal"]
    flatten(built, source / "results" / "other_files" / "flat", samples, aux)

    first = run_cli(tmp_path / "first", source)
    beds = feature_beds(first)
    assert beds["SYNTH_focal_amplicon1_ecDNA_1"] == (
        "consolidated_classification/project_classification_bed_files/"
        "SYNTH_focal_amplicon1_ecDNA_1_intervals.bed")
    contents = members(first)
    assert "results/consolidated_classification/project_result_table.tsv" in contents
    regions = json.loads(contents["results/run.json"])["unknown_amp_mode"]["regions"]
    assert [g["gene"] for g in regions["SYNTH_focal"][0]["genes"]] == ["CCND1"]

    # The output is an ordinary archive from here on: aggregating it again
    # succeeds, keeps the links, and settles to a fixed point.
    second = run_cli(tmp_path / "second", first)
    third = run_cli(tmp_path / "third", second)
    assert feature_beds(second) == beds
    assert json.loads(members(second)["results/run.json"]) == json.loads(contents["results/run.json"])
    assert third.read_bytes() == second.read_bytes()
