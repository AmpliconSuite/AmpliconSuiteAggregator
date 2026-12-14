"""AC's adjacent unknown amplification mode regions (unknown_N) in run.json."""

import json
from pathlib import Path

import pytest

from asa_unknown_amp_mode import (
    UNKNOWN_AMP_MODE_FORMAT, UNKNOWN_AMP_MODE_KEY, find_inputs, unknown_amp_mode_regions,
)
from fixtures import featureless
from test_pipeline import members, run_cli, runs

GENE_COLUMNS = ["sample_name", "amplicon_number", "feature", "gene", "gene_cn",
                "truncated", "is_canonical_oncogene", "ncbi_id"]


def gene_list(path, rows, columns=GENE_COLUMNS):
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(columns)]
    lines += ["\t".join(str(r.get(c, "NA")) for c in columns) for r in rows]
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def gene(sample, amp, feature, name, cn=10.5, onc=False, truncated="None", ncbi="NM_1"):
    return {"sample_name": sample, "amplicon_number": f"amplicon{amp}", "feature": feature,
            "gene": name, "gene_cn": cn, "truncated": truncated,
            "is_canonical_oncogene": str(onc), "ncbi_id": ncbi}


def bed(dirpath, sample, amp, feature, intervals):
    dirpath.mkdir(parents=True, exist_ok=True)
    path = dirpath / f"{sample}_amplicon{amp}_{feature}_intervals.bed"
    path.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in intervals))
    return str(path)


def row(sample, amp, feature_id, classification):
    return {"Sample name": sample, "AA amplicon number": amp,
            "Feature ID": feature_id, "Classification": classification}


S = "S1"
ECDNA = row(S, 1, "S1_amplicon1_ecDNA_1", "ecDNA")


def test_no_regions(tmp_path):
    gl = gene_list(tmp_path / "p_gene_list.tsv", [gene(S, 1, "ecDNA_1", "EGFR", onc=True)])
    block = unknown_amp_mode_regions([gl], [], [ECDNA])
    assert block == {"format": UNKNOWN_AMP_MODE_FORMAT, "regions": {}, "report": {
        "gene_lists_read": 1, "gene_lists_skipped": [], "beds_skipped": [], "regions": 0,
        "regions_without_bed": 0, "regions_without_genes": 0, "empty_dropped": 0,
        "dropped_without_parent": []}}


def test_one_region_under_its_ecdna(tmp_path):
    gl = gene_list(tmp_path / "p_gene_list.tsv", [
        gene(S, 1, "ecDNA_1", "EGFR", onc=True),
        gene(S, 1, "unknown_1", "FGF3", cn=7.25, truncated="5p"),
        gene(S, 1, "unknown_1", "CCND1", onc=True, ncbi="NM_053056"),
    ])
    b = bed(tmp_path / "beds", S, 1, "unknown_1", [("chr11", 100, 300), ("chr11", 500, 600)])
    block = unknown_amp_mode_regions([gl], [b], [ECDNA], relative_to=str(tmp_path))
    assert block["regions"] == {S: [{
        "amplicon_number": 1, "feature": "unknown_1",
        "parent_feature_ids": ["S1_amplicon1_ecDNA_1"],
        "bed_file": "beds/S1_amplicon1_unknown_1_intervals.bed", "size_bp": 300,
        "genes": [
            {"gene": "CCND1", "gene_cn": 10.5, "truncated": None,
             "is_canonical_oncogene": True, "ncbi_id": "NM_053056"},
            {"gene": "FGF3", "gene_cn": 7.25, "truncated": "5p",
             "is_canonical_oncogene": False, "ncbi_id": "NM_1"},
        ],
    }]}
    assert block["report"]["regions"] == 1


def test_every_ecdna_and_bfb_of_the_amplicon_is_a_parent(tmp_path):
    gl = gene_list(tmp_path / "p_gene_list.tsv", [gene(S, 2, "unknown_1", "MYC", onc=True)])
    rows = [row(S, 2, "S1_amplicon2_ecDNA_2", "ecDNA"), row(S, 2, "S1_amplicon2_ecDNA_1", "ecDNA"),
            row(S, 2, "S1_amplicon2_BFB_1", "BFB"),
            # Not parents: FAN spans the whole amplicon, and other amplicons don't count.
            row(S, 2, "S1_amplicon2_FAN_1", "FAN"), row(S, 2, "S1_amplicon2_Linear_1", "Linear"),
            row(S, 3, "S1_amplicon3_ecDNA_1", "ecDNA"), row("S2", 2, "S2_amplicon2_ecDNA_1", "ecDNA")]
    block = unknown_amp_mode_regions([gl], [], rows)
    assert block["regions"][S][0]["parent_feature_ids"] == [
        "S1_amplicon2_BFB_1", "S1_amplicon2_ecDNA_1", "S1_amplicon2_ecDNA_2"]


def test_region_without_ecdna_or_bfb_is_dropped(tmp_path):
    # AC demoted the amplicon to No-FSCNA but left its unknown_1 files behind.
    gl = gene_list(tmp_path / "p_gene_list.tsv", [gene(S, 3, "unknown_1", "KRAS", onc=True)])
    b = bed(tmp_path / "beds", S, 3, "unknown_1", [("chr12", 1, 50)])
    rows = [ECDNA, row(S, 3, "S1_amplicon3_Linear_1", "Linear")]
    block = unknown_amp_mode_regions([gl], [b], rows)
    assert block["regions"] == {}
    assert block["report"]["dropped_without_parent"] == ["S1 amplicon3 unknown_1"]


def test_sample_outside_the_project_is_dropped(tmp_path):
    # e.g. a sample removed with --exclude_samples: no feature rows, no parents.
    gl = gene_list(tmp_path / "p_gene_list.tsv", [gene("gone", 1, "unknown_1", "MYC")])
    block = unknown_amp_mode_regions([gl], [], [ECDNA])
    assert block["regions"] == {}
    assert block["report"]["dropped_without_parent"] == ["gone amplicon1 unknown_1"]


def test_empty_region_is_dropped(tmp_path):
    # AC writes an empty BED when nothing lies outside the ecDNA.
    b = bed(tmp_path / "beds", S, 1, "unknown_1", [])
    block = unknown_amp_mode_regions([], [b], [ECDNA])
    assert block["regions"] == {}
    assert block["report"]["empty_dropped"] == 1


def test_gene_free_region_with_intervals_is_kept(tmp_path):
    b = bed(tmp_path / "beds", S, 1, "unknown_1", [("chr8", 0, 1000)])
    block = unknown_amp_mode_regions([], [b], [ECDNA])
    assert block["regions"][S][0]["genes"] == []
    assert block["regions"][S][0]["size_bp"] == 1000
    assert block["report"]["regions_without_genes"] == 1


def test_gene_list_without_beds_still_gives_genes(tmp_path):
    gl = gene_list(tmp_path / "p_gene_list.tsv", [gene(S, 1, "unknown_1", "CDK4", onc=True)])
    block = unknown_amp_mode_regions([gl], [], [ECDNA])
    region = block["regions"][S][0]
    assert (region["bed_file"], region["size_bp"]) == (None, None)
    assert [g["gene"] for g in region["genes"]] == ["CDK4"]
    assert block["report"]["regions_without_bed"] == 1


def test_malformed_gene_list_is_skipped_not_fatal(tmp_path):
    bad = tmp_path / "bad_gene_list.tsv"
    bad.write_bytes(b"sample_name\tamplicon_number\tfeature\tgene\nS1\tamplicon1\tunknown_1\tMY\x00C\n")
    headless = gene_list(tmp_path / "headless_gene_list.tsv", [], columns=["sample", "gene"])
    good = gene_list(tmp_path / "good_gene_list.tsv", [gene(S, 1, "unknown_1", "MYC")])
    block = unknown_amp_mode_regions([str(bad), headless, good], [], [ECDNA],
                                     relative_to=str(tmp_path))
    assert [g["gene"] for g in block["regions"][S][0]["genes"]] == ["MYC"]
    assert block["report"]["gene_lists_read"] == 1
    assert block["report"]["gene_lists_skipped"] == [
        {"file": "bad_gene_list.tsv", "error": "file contains NUL bytes"},
        {"file": "headless_gene_list.tsv",
         "error": "missing column(s): sample_name, amplicon_number, feature"},
    ]


def test_malformed_bed_is_skipped_not_fatal(tmp_path):
    gl = gene_list(tmp_path / "p_gene_list.tsv", [gene(S, 1, "unknown_1", "MYC")])
    b = tmp_path / "S1_amplicon1_unknown_1_intervals.bed"
    b.write_text("chr8\tstart\tend\n")
    block = unknown_amp_mode_regions([gl], [str(b)], [ECDNA])
    assert block["regions"][S][0]["bed_file"] is None
    assert len(block["report"]["beds_skipped"]) == 1


def test_old_layout_per_sample_gene_lists_without_ncbi_id(tmp_path):
    # Older archives carry one gene list per sample, sometimes twice, and older
    # AC writes no ncbi_id column.
    cols = GENE_COLUMNS[:-1]
    rows = [gene(S, 1, "unknown_1", "MYC", onc=True)]
    first = gene_list(tmp_path / "a" / "S1_gene_list.tsv", rows, columns=cols)
    copy = gene_list(tmp_path / "b" / "S1_gene_list.tsv", rows, columns=cols)
    b1 = bed(tmp_path / "a", S, 1, "unknown_1", [("chr8", 0, 10)])
    b2 = bed(tmp_path / "b", S, 1, "unknown_1", [("chr8", 0, 10)])
    gls, beds = find_inputs(str(tmp_path))
    assert gls == [first, copy] and beds == [b1, b2]
    block = unknown_amp_mode_regions(gls, beds, [ECDNA], relative_to=str(tmp_path))
    assert block["regions"][S] == [{
        "amplicon_number": 1, "feature": "unknown_1",
        "parent_feature_ids": ["S1_amplicon1_ecDNA_1"],
        "bed_file": "a/S1_amplicon1_unknown_1_intervals.bed", "size_bp": 10,
        "genes": [{"gene": "MYC", "gene_cn": 10.5, "truncated": None,
                   "is_canonical_oncogene": True, "ncbi_id": None}],
    }]


def test_sample_name_containing_amplicon(tmp_path):
    name = "S_amplicon9_x"
    b = bed(tmp_path, name, 2, "unknown_1", [("chr1", 0, 5)])
    block = unknown_amp_mode_regions([], [b], [row(name, 2, f"{name}_amplicon2_ecDNA_1", "ecDNA")])
    assert list(block["regions"]) == [name]


# ── Through the CLI ──────────────────────────────────────────────────────────

def add_ac_region_files(source):
    """Give the featureless fixture's samples AC gene lists and BED files."""
    focal_cls = Path(source) / "SYNTH_focal" / "SYNTH_focal_classification"
    gene_list(focal_cls / "SYNTH_focal_gene_list.tsv", [
        gene("SYNTH_focal", 1, "ecDNA_1", "EGFR", onc=True),
        gene("SYNTH_focal", 1, "unknown_1", "CCND1", onc=True),
    ])
    beds = focal_cls / "SYNTH_focal_classification_bed_files"
    bed(beds, "SYNTH_focal", 1, "ecDNA_1", [("chr7", 54000000, 55000000)])
    bed(beds, "SYNTH_focal", 1, "unknown_1", [("chr11", 69000000, 70000000)])
    # An amplicon AC dropped: its unknown_1 BED remains, with no feature row.
    filtered_cls = Path(source) / "SYNTH_filtered" / "SYNTH_filtered_classification"
    bed(filtered_cls / "SYNTH_filtered_classification_bed_files",
        "SYNTH_filtered", 2, "unknown_1", [("chr1", 0, 100)])


@pytest.mark.parametrize("rename", [False, True])
def test_run_json_carries_regions_under_final_names(tmp_path, rename):
    source = tmp_path / "input"
    featureless.build_project(source)
    add_ac_region_files(source)
    options = []
    focal = "SYNTH_focal"
    if rename:
        focal = "Renamed"
        names = tmp_path / "names.tsv"
        names.write_text("SYNTH_focal\tRenamed\n")
        options = ["--name_map", str(names)]
    first = run_cli(tmp_path / "first", source, *options)
    contents = members(first)
    block = json.loads(contents["results/run.json"])[UNKNOWN_AMP_MODE_KEY]
    [region] = block["regions"][focal]
    assert list(block["regions"]) == [focal]
    assert region["parent_feature_ids"] == [f"{focal}_amplicon1_ecDNA_1"]
    assert [g["gene"] for g in region["genes"]] == ["CCND1"]
    assert region["size_bp"] == 1000000
    assert f"results/{region['bed_file']}" in contents
    assert block["report"]["dropped_without_parent"] == ["SYNTH_filtered amplicon2 unknown_1"]
    # Feature rows are untouched: no row for the region.
    assert not any("unknown" in str(r["Feature ID"])
                   for rows in runs(contents).values() for r in rows)
    # Reaggregating the output gives the same regions.
    again = members(run_cli(tmp_path / "reaggregate", first))
    assert json.loads(again["results/run.json"])[UNKNOWN_AMP_MODE_KEY] == block
    if not rename:  # see test_reaggregating_a_renamed_project_keeps_feature_beds
        assert again == contents


@pytest.mark.xfail(strict=True, reason=(
    "Known, not yet fixed: after --name_map, the consolidated result table still names "
    "the feature BED by the old sample name, so reaggregating the output resolves "
    "'Feature BED file' to 'Not Provided'."))
def test_reaggregating_a_renamed_project_keeps_feature_beds(tmp_path):
    source = tmp_path / "input"
    featureless.build_project(source)
    add_ac_region_files(source)
    names = tmp_path / "names.tsv"
    names.write_text("SYNTH_focal\tRenamed\n")
    first = run_cli(tmp_path / "first", source, "--name_map", str(names))
    second = run_cli(tmp_path / "reaggregate", first)

    def feature_bed(archive):
        return {r["Feature ID"]: r["Feature BED file"]
                for rows in runs(members(archive)).values() for r in rows}
    assert feature_bed(first)["Renamed_amplicon1_ecDNA_1"] != "Not Provided"
    assert feature_bed(second) == feature_bed(first)
