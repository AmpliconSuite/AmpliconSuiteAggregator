"""
AmpliconClassifier's adjacent unknown amplification mode regions.

When AC finds ecDNA or BFB in an amplicon, it puts the amplicon's other
copy-number-filtered segments in a feature named ``unknown_1``. AC writes a
BED file (``<sample>_amplicon<N>_unknown_1_intervals.bed``) and
``_gene_list.tsv`` rows for it, but no result-table row, so nothing built from
the result table shows those genes.

The region is not a feature in its own right. It belongs to the ecDNA/BFB
feature(s) of the same amplicon (its parents), and a region whose amplicon has
no ecDNA/BFB feature is dropped: AC can leave a BED behind after demoting the
amplicon. So is an empty one: AC writes an empty BED when nothing of the
amplicon lies outside its ecDNA/BFB.

``unknown_amp_mode_regions`` turns AC's files into per-amplicon records. The
aggregator calls it while building run.json, and AmpliconRepository can call
the same function on a stored archive to backfill projects built before it
existed. Nothing here raises on bad input: a malformed file is skipped and
named in the report.
"""

from __future__ import annotations

import csv
import io
import os
import re
from typing import Dict, Iterable, List, Optional, Tuple

# Key in run.json, and the format of the block stored under it. Bump the
# format when a record's shape changes.
UNKNOWN_AMP_MODE_KEY = "unknown_amp_mode"
UNKNOWN_AMP_MODE_FORMAT = 1

# The result-table classifications that can carry a region.
PARENT_CLASSES = ("ecDNA", "BFB")

GENE_LIST_SUFFIX = "_gene_list.tsv"
_REGION_FEATURE = re.compile(r"^unknown_\d+$")
_REGION_BED = re.compile(
    r"^(?P<sample>.+)_amplicon(?P<amp>\d+)_(?P<feature>unknown_\d+)_intervals\.bed$")
_REQUIRED_GENE_COLUMNS = ("sample_name", "amplicon_number", "feature", "gene")


def is_region_bed(path: str) -> bool:
    return _REGION_BED.match(os.path.basename(path)) is not None


def find_inputs(root: str) -> Tuple[List[str], List[str]]:
    """Every gene list and region BED under ``root``, sorted."""
    gene_lists, beds = [], []
    for dirpath, _dirs, files in os.walk(root):
        for fname in files:
            path = os.path.join(dirpath, fname)
            if fname.endswith(GENE_LIST_SUFFIX):
                gene_lists.append(path)
            elif is_region_bed(fname):
                beds.append(path)
    return sorted(gene_lists), sorted(beds)


def _amplicon_number(value) -> Optional[int]:
    text = str(value).strip()
    if text.startswith("amplicon"):
        text = text[len("amplicon"):]
    try:
        return int(text)
    except ValueError:
        return None


def _gene_cn(value) -> Optional[float]:
    try:
        cn = float(value)
    except (TypeError, ValueError):
        return None
    return cn if cn == cn else None  # NaN -> None


def _optional(value) -> Optional[str]:
    if value is None:
        return None
    text = str(value).strip()
    return text if text and text not in ("NA", "None", "nan") else None


def _read_gene_list(path: str) -> List[dict]:
    """Rows of one gene list. Raises ValueError if the file can't be used."""
    with open(path, "rb") as fh:
        raw = fh.read()
    if b"\x00" in raw:
        raise ValueError("file contains NUL bytes")
    text = raw.decode("utf-8", errors="replace")
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    missing = [c for c in _REQUIRED_GENE_COLUMNS if c not in (reader.fieldnames or [])]
    if missing:
        raise ValueError(f"missing column(s): {', '.join(missing)}")
    return list(reader)


def _bed_size(path: str) -> int:
    """Total length of a BED's intervals. Raises ValueError if malformed."""
    total = 0
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                raise ValueError(f"line has fewer than 3 columns: {line.strip()[:60]!r}")
            try:
                start, end = int(fields[1]), int(fields[2])
            except ValueError:
                raise ValueError(f"non-integer coordinates: {line.strip()[:60]!r}")
            total += max(0, end - start)
    return total


def _parents_by_amplicon(feature_rows: Iterable[dict]) -> Dict[Tuple[str, int], List[str]]:
    parents: Dict[Tuple[str, int], List[str]] = {}
    for row in feature_rows:
        if str(row.get("Classification", "")).strip() not in PARENT_CLASSES:
            continue
        amp = _amplicon_number(row.get("AA amplicon number"))
        if amp is None:
            continue
        key = (str(row.get("Sample name")), amp)
        parents.setdefault(key, []).append(str(row.get("Feature ID")))
    return {k: sorted(set(v)) for k, v in parents.items()}


def unknown_amp_mode_regions(gene_list_paths: Iterable[str],
                             bed_paths: Iterable[str],
                             feature_rows: Iterable[dict],
                             relative_to: Optional[str] = None) -> dict:
    """
    Build the run.json block for a project's adjacent unknown amplification
    mode regions.

    ``feature_rows`` are run.json feature rows (``Sample name``,
    ``AA amplicon number``, ``Feature ID``, ``Classification``); they decide
    which samples belong to the project and which features are parents.
    Sample names in the files must be the project's final names. BED paths
    are stored relative to ``relative_to`` when it is given.

    Returns ``{"format", "regions": {sample: [record, ...]}, "report"}``.
    A record is ``{amplicon_number, feature, parent_feature_ids, genes,
    bed_file, size_bp}``; ``bed_file`` and ``size_bp`` are None when there is
    no usable BED.
    """
    parents = _parents_by_amplicon(feature_rows)
    report = {"gene_lists_read": 0, "gene_lists_skipped": [], "beds_skipped": [],
              "regions": 0, "regions_without_bed": 0, "regions_without_genes": 0,
              "empty_dropped": 0,
              "dropped_without_parent": []}

    def shown(path: str) -> str:
        return os.path.relpath(path, relative_to) if relative_to else path

    # (sample, amplicon, feature) -> {gene: record}
    genes: Dict[Tuple[str, int, str], Dict[str, dict]] = {}
    for path in sorted(gene_list_paths):
        try:
            rows = _read_gene_list(path)
        except (OSError, ValueError, csv.Error) as exc:
            report["gene_lists_skipped"].append({"file": shown(path), "error": str(exc)})
            continue
        report["gene_lists_read"] += 1
        for row in rows:
            feature = str(row.get("feature") or "").strip()
            if not _REGION_FEATURE.match(feature):
                continue
            amp = _amplicon_number(row.get("amplicon_number"))
            gene = str(row.get("gene") or "").strip()
            if amp is None or not gene:
                continue
            key = (str(row.get("sample_name")).strip(), amp, feature)
            # Old layouts carry the same row in more than one gene list; the
            # first one read (sorted paths) wins.
            genes.setdefault(key, {}).setdefault(gene, {
                "gene": gene,
                "gene_cn": _gene_cn(row.get("gene_cn")),
                "truncated": _optional(row.get("truncated")),
                "is_canonical_oncogene":
                    str(row.get("is_canonical_oncogene", "")).strip() == "True",
                "ncbi_id": _optional(row.get("ncbi_id")),
            })

    beds: Dict[Tuple[str, int, str], Tuple[str, Optional[int]]] = {}
    for path in sorted(bed_paths):
        match = _REGION_BED.match(os.path.basename(path))
        if not match:
            continue
        key = (match["sample"], int(match["amp"]), match["feature"])
        if key in beds:
            continue
        try:
            size = _bed_size(path)
        except (OSError, ValueError) as exc:
            report["beds_skipped"].append({"file": shown(path), "error": str(exc)})
            continue
        beds[key] = (shown(path), size)

    regions: Dict[str, List[dict]] = {}
    for key in sorted(set(genes) | set(beds)):
        sample, amp, feature = key
        parent_ids = parents.get((sample, amp))
        if not parent_ids:
            report["dropped_without_parent"].append(f"{sample} amplicon{amp} {feature}")
            continue
        bed_file, size_bp = beds.get(key, (None, None))
        region_genes = [genes[key][g] for g in sorted(genes.get(key, {}))]
        if not region_genes and not size_bp:
            # AC writes an empty unknown_1 BED when nothing of the amplicon
            # lies outside its ecDNA/BFB. That is no region.
            report["empty_dropped"] += 1
            continue
        regions.setdefault(sample, []).append({
            "amplicon_number": amp,
            "feature": feature,
            "parent_feature_ids": parent_ids,
            "genes": region_genes,
            "bed_file": bed_file,
            "size_bp": size_bp,
        })
        report["regions"] += 1
        report["regions_without_bed"] += bed_file is None
        report["regions_without_genes"] += not region_genes

    return {"format": UNKNOWN_AMP_MODE_FORMAT, "regions": regions, "report": report}
