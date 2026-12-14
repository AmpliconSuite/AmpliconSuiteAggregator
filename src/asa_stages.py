"""
asa_stages.py
The Aggregator class — pipeline orchestration and all stage implementations.

Imports shared constants, data structures, and utilities from asa_aggregator.py.

Stages:
  2  — Extraction engine
  3  — Discovery engine
  4  — result_table parser + sample registry reconciliation  (this segment)
  5  — Output tree builder
  6  — run.json constructor
  F  — Finalise (tarball creation)
"""

from __future__ import annotations

import csv
import io
import json
import time
import os
import posixpath
import shutil
import sys
import tarfile
import zipfile
from collections import defaultdict
from typing import Dict, Iterable, List, Optional, Set, Tuple

import pandas as pd

from asa_aggregator import (
    # constants
    ARCHIVE_EXTENSIONS, EXCLUSION_SUFFIXES, AA_DIR_INCLUDE_SUFFIXES, MISC_AA_SUFFIXES,
    LEGACY_CNV_BED_SUFFIX, AMPLICON_FILE_EXT_MAP, CORAL_HEADER_PREFIX,
    AMPLICON_FILE_DISCOVERY_SUFFIXES,
    AC_MERGE_TARGETS, SAMPLE_COLUMN_SPECS, RUN_JSON_COLUMNS, AGG_CSV_COLUMNS, LIST_COLUMNS,
    AC_NA, PLACEHOLDER_NA_COLUMNS,
    NOT_PROVIDED, EXTRACTION_DIR, RESULTS_DIR, RECOVERED_CNVKIT_DIR,
    AC_PROFILES_SUFFIX, AC_RESULT_TABLE_SUFFIX,
    # data structures
    SampleRecord,
    # utilities
    rchop, not_provided, parse_list_field, read_name_map,
    feature_id_belongs_to, amplicon_file_belongs_to,
    is_valid_aa_results_dir, is_classification_dir,
    is_aa_summary_content, is_coral_summary_content,
    make_tarball, safe_copy_file, safe_copytree, relative_to_results,
    convert_cnvkit_cns_to_bed, extract_tool_versions, compress_reconstruct_logs,
    gzip_files_in_dir,
)

from asa_aggregator import __version__
from asa_unknown_amp_mode import (
    UNKNOWN_AMP_MODE_KEY, is_region_bed, unknown_amp_mode_regions,
)


# ---------------------------------------------------------------------------
# Aggregator class
# ---------------------------------------------------------------------------

class Aggregator:
    """
    Orchestrates the full aggregation pipeline.

    Instance attributes (set in __init__, used across stages):
      input_paths       — validated list of input archive/directory paths
      project_name      — prefix for consolidated classification files and output archive
      name_map          — { old_sname -> new_sname } rename dict
      exclude_samples   — { sname } dropped from the output entirely (Stage 4 +
                          Stage 5); empty set means "keep everything"
      unmatched_exclusions — sorted names in exclude_samples that matched no
                          sample in the input; a caller that took the list from
                          a user should surface these rather than report success
      no_cleanup        — when True, temp dirs are preserved after completion
      work_dir          — absolute cwd at construction time
      extract_dir       — <work_dir>/extracted_from_zips/
      results_dir       — <work_dir>/results/
      samples_dir       — <results_dir>/samples/
      classif_dir       — <results_dir>/consolidated_classification/
      other_dir         — <results_dir>/other_files/
      sample_registry   — { sname -> SampleRecord }  (populated by Stage 3)
      classification_dirs — [ dirpath ]               (populated by Stage 3; pruned by
                            _resolve_ac_generations() at the start of Stage 4 to drop
                            superseded reclassification generations)
      aux_dirs          — [ dirpath ]                 (populated by Stage 3)
      _files_dirs       — { cls_dir -> files_subdir } (populated by Stage 3)
      _floating_cnv_beds — { sname -> path }          (populated by Stage 3)
      _stray_cns        — [ (sname_or_None, fname, path) ] (populated by Stage 3;
                            plain .cns segment files found outside any cnvkit dir,
                            adopted into a synthetic cnvkit dir by
                            _adopt_stray_cns_files(), which resolves the name)
      _classification_result_tables — { cls_dir -> result_table_path } (populated by Stage 3)
      superseded_classification_dirs — [ dirpath ]    (populated by _resolve_ac_generations();
                            dirs excluded as an older/superseded AC reclassification generation)
      completed         — True only after successful _finalise()
    """

    # Below this many samples, print per-item discovery and build lines.
    # Above it, suppress them and show periodic progress instead.
    VERBOSE_THRESHOLD: int = 20

    def __init__(
        self,
        input_paths: List[str],
        project_name: str,
        name_map_file: Optional[str] = None,
        no_cleanup: bool = False,
        work_dir: Optional[str] = None,
        exclude_samples: Optional[Iterable[str]] = None,
    ):
        self.input_paths = input_paths
        self.project_name = project_name
        self.name_map = read_name_map(name_map_file)
        # Names are compared verbatim against AC's own sample names, so only
        # surrounding whitespace is forgiven — a caller passing user input
        # should not have it silently case-folded into matching something else.
        self.exclude_samples: Set[str] = {
            s.strip() for s in (exclude_samples or []) if s and s.strip()
        }
        self.unmatched_exclusions: List[str] = []
        self.no_cleanup = no_cleanup
        self.completed = False
        self._start_time: float = time.perf_counter()
        self.aggregated_filename: str = os.path.join(
            os.path.abspath(work_dir) if work_dir else os.path.abspath("."),
            f"{self.project_name}.tar.gz"
        )

        self.work_dir    = os.path.abspath(work_dir) if work_dir else os.path.abspath(".")
        self.extract_dir = os.path.join(self.work_dir, EXTRACTION_DIR)
        self.results_dir = os.path.join(self.work_dir, RESULTS_DIR)
        self.samples_dir = os.path.join(self.results_dir, "samples")
        self.classif_dir = os.path.join(self.results_dir, "consolidated_classification")
        self.other_dir   = os.path.join(self.results_dir, "other_files")

        self.sample_registry:    Dict[str, SampleRecord] = {}
        self.classification_dirs: List[str] = []
        self.aux_dirs:            List[str] = []
        self._files_dirs:         Dict[str, str] = {}
        self._floating_cnv_beds:  Dict[str, str] = {}
        self._stray_cns:          List[Tuple[Optional[str], str, str]] = []
        self._classification_result_tables: Dict[str, str] = {}
        self.superseded_classification_dirs: List[str] = []
        # Memoised AC-version lookups. Both are pure functions of a path, and
        # both were being recomputed several times per classification dir:
        # _sniff_ac_version_for_generation is called once for ranking and
        # again for every log message that describes a generation, and the
        # log scan underneath it re-reads AC's whole log each time. Only the
        # tiny derived strings are cached — never the parsed result tables,
        # which are far too large to hold for a big cohort.
        self._ac_version_cache: Dict[str, Optional[str]] = {}
        self._cls_log_version_cache: Dict[str, Optional[str]] = {}

        self._run_pipeline()

    # ------------------------------------------------------------------
    # Pipeline orchestration
    # ------------------------------------------------------------------

    def _run_pipeline(self) -> None:
        try:
            self._setup_work_dirs()
            self._stage2_extract()
            self._stage3_discover()
            self._stage4_parse_result_tables()
            self._stage5_build_output_tree()
            self._apply_deep_rename()
            self._stage6_build_run_json()
            self._finalise()
            self.completed = True
        except SystemExit:
            self._cleanup(failure=True)
            raise
        except Exception:
            import traceback
            sys.stderr.write("\nUnexpected error during aggregation:\n")
            traceback.print_exc()
            self._cleanup(failure=True)

    # ------------------------------------------------------------------
    # Cross-stage helpers
    # ------------------------------------------------------------------

    def _setup_work_dirs(self) -> None:
        for d in [self.extract_dir, self.results_dir]:
            if os.path.exists(d):
                print(f"Warning: '{d}' already exists — removing it now.")
                shutil.rmtree(d)
        for d in [self.extract_dir, self.results_dir,
                  self.samples_dir, self.classif_dir, self.other_dir]:
            os.makedirs(d, exist_ok=True)
        print("Working directories initialised.")
        print(f"  Extraction dir : {self.extract_dir}")
        print(f"  Results dir    : {self.results_dir}")

    def _cleanup(self, failure: bool = False) -> None:
        if self.no_cleanup:
            print("--no_cleanup set: leaving working directories in place.")
            return
        if os.path.exists(self.extract_dir):
            shutil.rmtree(self.extract_dir, ignore_errors=True)
        if os.path.exists(self.results_dir):
            shutil.rmtree(self.results_dir, ignore_errors=True)

    def _abort(self, message: str) -> None:
        sys.stderr.write(f"FATAL: {message}\n")
        self._cleanup(failure=True)
        sys.exit(1)

    # ==================================================================
    # Stage 2 — Extraction engine
    # ==================================================================

    def _stage2_extract(self) -> None:
        print("\n--- Stage 2: Extraction ---")
        self._input_size_bytes = 0
        for path in self.input_paths:
            abs_path_size = os.path.abspath(path)
            if os.path.isfile(abs_path_size):
                self._input_size_bytes += os.path.getsize(abs_path_size)
            elif os.path.isdir(abs_path_size):
                for dirpath, _, fnames in os.walk(abs_path_size):
                    for fn in fnames:
                        try:
                            self._input_size_bytes += os.path.getsize(os.path.join(dirpath, fn))
                        except OSError:
                            pass
        input_mb = self._input_size_bytes / (1024 * 1024)
        print(f"  Input size: {input_mb:.2f} MB ({len(self.input_paths)} source(s))")
        for path in self.input_paths:
            abs_path = os.path.abspath(path)
            if os.path.isdir(abs_path):
                self._copy_input_dir(abs_path)
            elif os.path.isfile(abs_path):
                self._extract_archive(abs_path, self.extract_dir)
            else:
                print(f"Warning: input path does not exist or is not accessible: {abs_path}")

        pass_num = 0
        while True:
            pass_num += 1
            nested = self._find_nested_archives()
            if not nested:
                break
            print(f"  Nested archive pass {pass_num}: found {len(nested)} archive(s) to expand.")
            for archive_path in nested:
                dest_dir = os.path.dirname(archive_path)
                self._extract_archive(archive_path, dest_dir)
                try:
                    os.remove(archive_path)
                except OSError as e:
                    print(f"  Warning: could not remove nested archive {archive_path}: {e}")

        print(f"  Extraction complete. Working tree: {self.extract_dir}")

    def _copy_input_dir(self, src_dir: str) -> None:
        basename = os.path.basename(src_dir.rstrip("/"))
        dest = self._unique_dest(self.extract_dir, basename)
        print(f"  Copying directory: {src_dir} -> {dest}")
        try:
            shutil.copytree(src_dir, dest,
                            ignore=shutil.ignore_patterns(".*", "__MACOSX"))
        except Exception as e:
            print(f"  Warning: error copying directory {src_dir}: {e}")

    def _extract_archive(self, archive_path: str, dest_parent: str) -> Optional[str]:
        fname = os.path.basename(archive_path)
        if fname.endswith(".tar.gz"):
            stem = fname[:-7]
        elif fname.endswith(".tar"):
            stem = fname[:-4]
        elif fname.endswith(".zip"):
            stem = fname[:-4]
        else:
            print(f"  Warning: unrecognised archive type, skipping: {archive_path}")
            return None

        dest = self._unique_dest(dest_parent, stem)
        os.makedirs(dest, exist_ok=True)
        try:
            if archive_path.endswith(".zip"):
                with zipfile.ZipFile(archive_path, "r") as zf:
                    keep = self._filter_members(zf.namelist(), archive_path)
                    zf.extractall(dest, members=sorted(keep))
            else:
                with tarfile.open(archive_path, "r:*") as tf:
                    all_members = tf.getmembers()
                    keep = self._filter_members([m.name for m in all_members],
                                                archive_path)
                    # A link whose *target* escapes is unsafe even when its own
                    # name is fine — a later member could be written through it.
                    members = [m for m in all_members
                               if m.name in keep
                               and not ((m.issym() or m.islnk())
                                        and self._is_unsafe_member(m.linkname))]
                    tf.extractall(dest, members=members)
            dest = self._unwrap_redundant_dir(dest, dest_parent, stem)
            print(f"  Extracted: {archive_path} -> {dest}")
            return dest
        except Exception as e:
            print(f"  Warning: failed to extract {archive_path}: {e}")
            if os.path.exists(dest) and not os.listdir(dest):
                shutil.rmtree(dest, ignore_errors=True)
            return None

    @staticmethod
    def _is_ignored_member(name: str) -> bool:
        """
        Routine, expected exclusions: macOS artifacts and hidden files/dirs.
        Discovery ignores these anyway, so they are dropped silently — this
        is long-standing behaviour, not a safety check.
        """
        if not name:
            return True
        if name.startswith("__MACOSX"):
            return True
        for part in name.replace("\\", "/").split("/"):
            if part in ("", ".", ".."):
                continue
            if part.startswith("."):
                return True
        return False

    @staticmethod
    def _is_unsafe_member(name: str) -> bool:
        """
        True if extracting this member would write *outside* the extraction
        directory — the tar/zip path-traversal escape (CVE-2007-4559, "Zip
        Slip"). We ingest arbitrary user-supplied archives, and an
        unfiltered extractall lets a crafted one overwrite anything the
        process can write (note os.path.join(dest, "/etc/passwd") is just
        "/etc/passwd", so absolute member names escape too).

        Containment is decided by *normalising* the path, not by banning the
        '..' token: "foo/../bar/file" resolves to "bar/file", stays inside
        the tree, and is therefore allowed. Only a path that still escapes
        after normalisation ("../evil", "a/../../evil", "/etc/passwd") is
        rejected. This keeps unconventionally-built-but-benign archives
        working while still closing the hole.

        tarfile's filter='data' does this natively from Python 3.12; we
        support 3.9+, so it is enforced here for both tar and zip. Callers
        pass symlink/hardlink targets through this too, so a link cannot
        point out of the tree and have a later member written through it.
        """
        if not name:
            return False
        normalized = name.replace("\\", "/")
        if normalized.startswith("/") or (len(normalized) > 1
                                          and normalized[1] == ":"):
            return True
        resolved = posixpath.normpath(normalized)
        return resolved == ".." or resolved.startswith("../")

    def _filter_members(self, names: List[str], archive_path: str) -> set:
        """
        Partition member names into those to extract and those to drop.
        Returns the set of names to keep.

        Unsafe (escaping) members are reported loudly: silently discarding
        input is exactly the failure mode that makes a security filter
        dangerous to add, so if this ever fires on a real archive the user
        finds out rather than quietly getting an incomplete aggregation.
        """
        unsafe = [n for n in names if self._is_unsafe_member(n)]
        if unsafe:
            print(f"  Warning: {len(unsafe)} member(s) of {archive_path} "
                  f"would extract outside the destination directory and were "
                  f"SKIPPED (possible path-traversal or absolute paths):")
            for n in unsafe[:5]:
                print(f"    {n}")
            if len(unsafe) > 5:
                print(f"    ... and {len(unsafe) - 5} more")
        unsafe_set = set(unsafe)
        return {n for n in names
                if n not in unsafe_set and not self._is_ignored_member(n)}

    def _unwrap_redundant_dir(self, dest: str, dest_parent: str,
                              stem: str) -> str:
        """
        Collapse a redundant self-similar wrapper directory produced when one
        of our own tarballs is re-extracted, returning the path to use as the
        extracted dir.

        make_tarball roots every archive it writes at the source dir's
        basename, so a tarball we emitted — e.g. DMS273_cnvkit_output.tar.gz
        holding DMS273_cnvkit_output/... or bfbarchitect_outputs.tar.gz
        holding bfbarchitect_outputs/... — expands, inside its own
        stem-named extraction dir, to DMS273_cnvkit_output/DMS273_cnvkit_output/.
        Left alone this accrues one more nesting level on every
        reaggregation (and, worse, misdirects discovery to the empty outer
        wrapper). When the sole extracted entry is a directory whose name
        equals the archive stem — the exact signature of that round-trip —
        hoist it up to dest_parent and drop the wrapper so re-emitted
        archives stay byte-for-byte structurally identical across passes.

        Gated to name == stem so genuine first-pass inputs (whose inner dir,
        if any, is named for the sample/cohort, not the archive) are never
        touched.
        """
        try:
            entries = [e for e in os.listdir(dest) if not e.startswith(".")]
        except OSError:
            return dest
        if entries != [stem] or not os.path.isdir(os.path.join(dest, stem)):
            return dest

        inner = os.path.join(dest, stem)
        hold = self._unique_dest(dest_parent, stem + ".__unwrap__")
        os.rename(inner, hold)
        shutil.rmtree(dest, ignore_errors=True)
        final = self._unique_dest(dest_parent, stem)
        os.rename(hold, final)
        return final

    def _find_nested_archives(self) -> List[str]:
        archives = []
        for root, dirs, files in os.walk(self.extract_dir):
            dirs[:] = [d for d in dirs
                       if not d.startswith(".") and d != "__MACOSX"]
            for fname in files:
                if any(fname.endswith(ext) for ext in ARCHIVE_EXTENSIONS):
                    archives.append(os.path.join(root, fname))
        return archives

    @staticmethod
    def _unique_dest(parent: str, name: str) -> str:
        candidate = os.path.join(parent, name)
        if not os.path.exists(candidate):
            return candidate
        counter = 2
        while True:
            candidate = os.path.join(parent, f"{name}_{counter}")
            if not os.path.exists(candidate):
                return candidate
            counter += 1

    # ==================================================================
    # Stage 3 — Discovery engine
    # ==================================================================

    def _stage3_discover(self) -> None:
        print("\n--- Stage 3: Discovery ---")
        self._files_dirs = {}
        self._floating_cnv_beds = {}
        self._stray_cns = []

        for root, dirs, files in os.walk(self.extract_dir, topdown=True):
            dirs[:] = [d for d in dirs
                       if not d.startswith(".") and d != "__MACOSX"]

            # 3a. Classify sub-directories
            for dname in list(dirs):
                dpath = os.path.join(root, dname)
                try:
                    dcontents = set(os.listdir(dpath))
                except OSError:
                    dcontents = set()

                if "AUX_DIR" in dcontents:
                    if len(self.sample_registry) <= self.VERBOSE_THRESHOLD:
                        print(f"  AUX dir found: {dpath}")
                    self.aux_dirs.append(dpath)
                    dirs.remove(dname)
                    continue

                if dname.endswith("_AA_results"):
                    if is_valid_aa_results_dir(dpath):
                        sname = rchop(dname, "_AA_results")
                        self._register_aa_results_dir(sname, dpath)
                        dirs.remove(dname)
                        continue
                    else:
                        print(f"  Warning: '{dpath}' looks like _AA_results "
                              f"but failed validation — will descend.")
                        continue

                if is_valid_aa_results_dir(dpath):
                    print(f"  Warning: '{dpath}' passes AA validation but "
                          f"is not named _AA_results — registering anyway.")
                    sname = self._sname_from_summary(dpath) or dname
                    self._register_aa_results_dir(sname, dpath)
                    dirs.remove(dname)
                    continue

                if (dname.endswith("_cnvkit_output") or dname.endswith("_cnvkit_outputs")
                        or dname in ("cnvkit_output", "cnvkit_outputs")):
                    if dname in ("cnvkit_output", "cnvkit_outputs"):
                        # CoRAL-style bare dirname (no sample prefix) — there's no
                        # AmpliconSuite-pipeline wrapper to prefix it, so the sample
                        # name comes from the enclosing dir instead, e.g.
                        # CoRAL_runs/[sname]/cnvkit_output/
                        sname = os.path.basename(root)
                    else:
                        suffix = ("_cnvkit_outputs" if dname.endswith("_cnvkit_outputs")
                                  else "_cnvkit_output")
                        sname = rchop(dname, suffix)
                    self._register_cnvkit_dir(sname, dpath)
                    dirs.remove(dname)
                    continue

                is_cls, _profiles, _rt = is_classification_dir(dpath)
                if is_cls:
                    self.classification_dirs.append(dpath)
                    self._classification_result_tables[dpath] = _rt
                    if len(self.sample_registry) <= self.VERBOSE_THRESHOLD:
                        print(f"  Classif dir  : {dpath}")
                    files_sub = os.path.join(dpath, "files")
                    if os.path.isdir(files_sub):
                        self._files_dirs[dpath] = files_sub
                    dirs.remove(dname)
                    self._walk_classification_dir(dpath)
                    continue

            # 3b. Scan files at this level
            for fname in files:
                fpath = os.path.join(root, fname)
                if fname.startswith("."):
                    continue

                matched = False
                for suffix in MISC_AA_SUFFIXES:
                    if fname.endswith(suffix):
                        sname = rchop(fname, suffix)
                        rec = self._get_or_create_record(sname)
                        self._register_misc_file(rec, suffix, fpath)
                        matched = True
                        break

                if not matched:
                    if fname.endswith(".log") and root != self.extract_dir:
                        # AmpliconSuite-pipeline writes a short [name].log
                        # sibling and, on newer versions, a fuller
                        # [name].run.log with the same content plus the
                        # AA/CNVkit subprocess output (and, with it, the
                        # AmpliconArchitect version line the short log lacks).
                        if fname.endswith(".run.log"):
                            sname = fname[:-len(".run.log")]
                        else:
                            sname = fname[:-4]
                        # Accept our own output-side naming as well as
                        # AmpliconSuite-pipeline's: on reaggregation the
                        # sibling is [sname]_reconstruction_results/, so
                        # matching only _AA_results silently dropped
                        # [sname].log (and with it the AmpliconArchitect
                        # version banner) on every round-trip.
                        if any(os.path.isdir(os.path.join(root, f"{sname}{sfx}"))
                               for sfx in ("_AA_results",
                                           "_reconstruction_results")):
                            rec = self._get_or_create_record(sname)
                            if not rec.pipeline_log:
                                rec.pipeline_log = fpath
                            self._extract_log_versions(rec, fpath)

                    if fname.endswith("_CNV_CALLS.bed") or fname.endswith(LEGACY_CNV_BED_SUFFIX):
                        parent_name = os.path.basename(root)
                        if not (parent_name.endswith("_cnvkit_output")
                                or parent_name.endswith("_cnvkit_outputs")):
                            sname = self._cnv_bed_sample_name(
                                fname, parent_name,
                                known_snames=set(self.sample_registry.keys()))
                            if sname not in self._floating_cnv_beds:
                                self._floating_cnv_beds[sname] = fpath
                                if len(self.sample_registry) <= self.VERBOSE_THRESHOLD:
                                    print(f"  Floating CNV : {sname} -> {fpath}")

                    # A .cns loose in the tree (recognised cnvkit dirs are
                    # pruned in 3a, so anything reaching here is outside one)
                    self._register_stray_cns(fname, fpath)

        # 3b-ii. Scan AC files/ subdirs for CNV bed files, summary files, and
        # per-amplicon files. This is what makes classification-time copies
        # of graph/cycles/plot files (AC's files/ directory) populate the
        # structured amplicon_files dict, rather than only being reachable
        # via Stage 5's blind-copy fallback (_pull_aa_files_from_files_dirs).
        for files_dir in self._files_dirs.values():
            try:
                for fname in os.listdir(files_dir):
                    if fname.startswith("."):
                        continue
                    fpath = os.path.join(files_dir, fname)
                    if fname.endswith("_CNV_CALLS.bed") or fname.endswith(LEGACY_CNV_BED_SUFFIX):
                        sname = self._cnv_bed_sample_name(
                            fname, known_snames=set(self.sample_registry.keys()))
                        if sname not in self._floating_cnv_beds:
                            self._floating_cnv_beds[sname] = fpath
                            if len(self.sample_registry) <= self.VERBOSE_THRESHOLD:
                                print(f"  Floating CNV : {sname} -> {fpath}")
                        continue
                    if self._register_summary_file(fname, fpath):
                        continue
                    self._register_amplicon_file(fname, fpath)
            except OSError:
                pass

        # 3c. Attach floating CNV beds to records that lack one
        for sname, bed_path in self._floating_cnv_beds.items():
            rec = self._get_or_create_record(sname)
            if not rec.cnv_calls_bed:
                rec.cnv_calls_bed = bed_path

        # 3d. Adopt loose .cns files into synthetic cnvkit dirs (must run
        # after the walk so a real cnvkit dir anywhere in the tree wins)
        self._adopt_stray_cns_files()

        n_samples = len(self.sample_registry)
        print(f"  Discovery complete: {n_samples} sample(s) inferred, "
              f"{len(self.classification_dirs)} classification dir(s), "
              f"{len(self.aux_dirs)} AUX dir(s).")
        if n_samples > self.VERBOSE_THRESHOLD:
            print(f"  (Per-item discovery lines suppressed for >{self.VERBOSE_THRESHOLD} samples)")

    def _walk_classification_dir(self, cls_dir: str) -> None:
        for root, dirs, files in os.walk(cls_dir, topdown=True):
            dirs[:] = [d for d in dirs
                       if not d.startswith(".") and d != "__MACOSX"]
            for dname in list(dirs):
                dpath = os.path.join(root, dname)
                if dname == "files":
                    dirs.remove(dname)
                    continue
                if dname.endswith("_AA_results") and is_valid_aa_results_dir(dpath):
                    sname = rchop(dname, "_AA_results")
                    self._register_aa_results_dir(sname, dpath)
                    dirs.remove(dname)
                    continue
                if (dname.endswith("_cnvkit_output") or dname.endswith("_cnvkit_outputs")
                        or dname in ("cnvkit_output", "cnvkit_outputs")):
                    if dname in ("cnvkit_output", "cnvkit_outputs"):
                        sname = os.path.basename(root)
                    else:
                        suffix = ("_cnvkit_outputs" if dname.endswith("_cnvkit_outputs")
                                  else "_cnvkit_output")
                        sname = rchop(dname, suffix)
                    self._register_cnvkit_dir(sname, dpath)
                    dirs.remove(dname)
                    continue
            for fname in files:
                if fname.startswith("."):
                    continue
                fpath = os.path.join(root, fname)

                matched = False
                for suffix in MISC_AA_SUFFIXES:
                    if fname.endswith(suffix):
                        sname = rchop(fname, suffix)
                        rec = self._get_or_create_record(sname)
                        self._register_misc_file(rec, suffix, fpath)
                        matched = True
                        break
                if matched:
                    continue

                # Summary file (flat classification dir — all sample files at top level)
                if self._register_summary_file(fname, fpath):
                    continue

                # Per-amplicon files sitting flat alongside classification TSVs
                if self._register_amplicon_file(fname, fpath):
                    continue

                # A .cns copied in flat alongside them
                if self._register_stray_cns(fname, fpath):
                    continue

                # CNV BED files (no parent-dir fallback — we're inside a classification dir)
                if fname.endswith("_CNV_CALLS.bed") or fname.endswith(LEGACY_CNV_BED_SUFFIX):
                    sname = self._cnv_bed_sample_name(
                        fname, parent_dir_name="",
                        known_snames=set(self.sample_registry.keys()))
                    if sname not in self._floating_cnv_beds:
                        self._floating_cnv_beds[sname] = fpath

    def _register_aa_results_dir(self, sname: str, dpath: str) -> None:
        rec = self._get_or_create_record(sname)
        if rec.aa_results_dir:
            print(f"  Warning: duplicate _AA_results dir for '{sname}', "
                  f"keeping first: {rec.aa_results_dir}")
            return
        rec.aa_results_dir = dpath
        if len(self.sample_registry) <= self.VERBOSE_THRESHOLD:
            print(f"  AA results   : {sname} -> {dpath}")
        try:
            for fname in os.listdir(dpath):
                fpath = os.path.join(dpath, fname)
                if os.path.isdir(fpath):
                    # CoRAL has no AmpliconSuite-pipeline wrapper, so its
                    # cnvkit_output dir sometimes sits *inside* the results
                    # dir (which is itself claimed wholesale here off loose
                    # summary/graph/cycles files) rather than beside it —
                    # AA's canonical _AA_results/ never nests one.
                    if (fname in ("cnvkit_output", "cnvkit_outputs")
                            or fname.endswith("_cnvkit_output")
                            or fname.endswith("_cnvkit_outputs")):
                        self._register_cnvkit_dir(sname, fpath)
                    continue
                if fname == f"{sname}.log":
                    # The AA tool's own log (inside the results dir, as
                    # opposed to AmpliconSuite-pipeline's sibling [name].log
                    # outside it) reliably opens with an "AmpliconArchitect
                    # version ..." banner line, even when no pipeline-level
                    # sibling log exists at all.
                    self._extract_log_versions(rec, fpath)
                if self._register_summary_file(fname, fpath, sname=sname):
                    continue
                if (fname.endswith("_CNV_CALLS.bed") or fname.endswith(LEGACY_CNV_BED_SUFFIX)) and fname.startswith(sname):
                    if not rec.cnv_calls_bed:
                        rec.cnv_calls_bed = fpath
                    continue
                if (fname.endswith("_CNV_CALLS_unfiltered_gains.bed")
                        and fname.startswith(sname)
                        and not rec.cnv_calls_unfiltered_gains_bed):
                    rec.cnv_calls_unfiltered_gains_bed = fpath
                    continue
                # CoRAL drops [sname].cns straight in here rather than in a
                # cnvkit dir — adopted after the walk, see
                # _adopt_stray_cns_files().
                if self._register_stray_cns(fname, fpath, sname=sname):
                    continue
                self._register_amplicon_file(fname, fpath, sname=sname)
        except OSError as e:
            print(f"  Warning: could not index files in {dpath}: {e}")

    def _extract_log_versions(self, rec: SampleRecord, fpath: str) -> None:
        """
        Scrape AmpliconArchitect / AmpliconSuite-pipeline version banner
        lines out of a log file, filling in whichever of rec.aa_version /
        rec.amplicon_suite_pipeline_version is still unset. First log found
        with a given version line wins; called from multiple discovery
        sites (nested AA-tool log, sibling pipeline log) since neither
        source is guaranteed to carry both lines. Also opportunistically
        fills rec.ac_version if this particular log happens to carry an
        AmpliconClassifier banner too (e.g. a combined-invocation pipeline
        log) — but this isn't AC version's primary source, see Stage 4's
        _scan_classification_log_version() and result_table.tsv's own
        "AC version" column, which take priority.
        """
        if rec.aa_version and rec.amplicon_suite_pipeline_version:
            return
        try:
            with open(fpath, errors="ignore") as fh:
                text = fh.read()
        except OSError:
            return
        aa_v, pipeline_v, ac_v = extract_tool_versions(text)
        if aa_v and not rec.aa_version:
            rec.aa_version = aa_v
        if pipeline_v and not rec.amplicon_suite_pipeline_version:
            rec.amplicon_suite_pipeline_version = pipeline_v
        if ac_v and not rec.ac_version:
            rec.ac_version = ac_v

    @staticmethod
    def _descend_redundant_cnvkit_dir(dpath: str) -> str:
        """
        Collapse a cnvkit dir that wraps nothing but another cnvkit dir.

        Aggregated output from before 8.0.0 rooted [sname]_cnvkit_output.tar.gz
        at whatever the *source* dir was called. For CoRAL that is the bare
        'cnvkit_output/', so re-extracting such an archive yields
        [sname]_cnvkit_output/cnvkit_output/<files> — a level of nesting that
        _unwrap_redundant_dir cannot remove, because its name == stem gate
        only matches the AA shape ([sname]_cnvkit_output/[sname]_cnvkit_output/).

        Rather than move files around on disk, just point discovery at the
        real inner dir; Stage 5 then re-emits it rooted at the canonical
        [sname]_cnvkit_output/, which heals the layout in a single pass.
        Loops so arbitrarily deep legacy nesting flattens in one go.
        """
        seen = set()
        while dpath not in seen:
            seen.add(dpath)
            try:
                entries = [e for e in os.listdir(dpath) if not e.startswith(".")]
            except OSError:
                return dpath
            if len(entries) != 1:
                return dpath
            inner = os.path.join(dpath, entries[0])
            if not os.path.isdir(inner):
                return dpath
            if not (entries[0] in ("cnvkit_output", "cnvkit_outputs")
                    or entries[0].endswith(("_cnvkit_output", "_cnvkit_outputs"))):
                return dpath
            dpath = inner
        return dpath

    def _register_cnvkit_dir(self, sname: str, dpath: str) -> None:
        dpath = self._descend_redundant_cnvkit_dir(dpath)
        rec = self._get_or_create_record(sname)
        if rec.cnvkit_dir:
            print(f"  Warning: duplicate cnvkit dir for '{sname}', "
                  f"keeping first: {rec.cnvkit_dir}")
            return
        rec.cnvkit_dir = dpath
        if len(self.sample_registry) <= self.VERBOSE_THRESHOLD:
            print(f"  cnvkit dir   : {sname} -> {dpath}")
        try:
            entries = os.listdir(dpath)
        except OSError:
            entries = []
        for fname in entries:
            if fname.endswith("_CNV_CALLS.bed") or fname.endswith(LEGACY_CNV_BED_SUFFIX):
                rec.cnv_calls_bed = os.path.join(dpath, fname)
                break
        if not rec.cnv_calls_bed:
            # CoRAL has no AmpliconSuite-pipeline wrapper, so nothing runs
            # cnvkit's raw .cns segments through the CNV_CALLS.bed
            # conversion step AA's pipeline does — recover it from the
            # plain (non-.call, non-.bintest) .cns file if present. We only
            # use the plain .cns: .call.cns is a poor source of CNV calls,
            # and .bintest.cns is bin-level test output, not segments.
            plain_cns = next(
                (f for f in entries if f.endswith(".cns")
                 and not f.endswith(".call.cns") and not f.endswith(".bintest.cns")),
                None)
            if plain_cns:
                dest = os.path.join(dpath, f"{sname}_CNV_CALLS.bed")
                try:
                    convert_cnvkit_cns_to_bed(os.path.join(dpath, plain_cns), dest)
                    rec.cnv_calls_bed = dest
                    print(f"  Generated CNV_CALLS.bed for '{sname}' from {plain_cns} "
                          f"(no CNV_CALLS.bed found in cnvkit dir)")
                except (OSError, ValueError, IndexError) as e:
                    print(f"  Warning: failed to convert {plain_cns} to "
                          f"CNV_CALLS.bed for '{sname}': {e}")

    def _register_amplicon_file(self, fname: str, fpath: str,
                                 sname: Optional[str] = None) -> bool:
        """
        Register a per-amplicon file (pdf/png/cycles/graph/cycles_png/
        cycles_pdf) on the owning SampleRecord and run tool-detection
        content sniffing on .txt files. Shared by canonical-dir indexing
        (sname known), flat-file discovery, and the files/-dir scan (sname
        parsed from the filename in both of the latter cases).

        Returns True if fname matched the "_amplicon"-file pattern at all
        (whether or not registration actually succeeded), so callers can
        treat this as "recognised, stop trying other matchers" — mirrors
        the original inline logic's unconditional `continue`.
        """
        if "_amplicon" not in fname:
            return False
        for suffix, key in AMPLICON_FILE_DISCOVERY_SUFFIXES:
            if not fname.endswith(suffix):
                continue
            candidate = sname
            if candidate is None:
                amp_idx = fname.find("_amplicon")
                if amp_idx <= 0:
                    break
                candidate = fname[:amp_idx]
            num = self._parse_amplicon_num(fname, candidate)
            # Require an exact shape ({sname}_amplicon{N}{suffix}) — not
            # just "contains _amplicon and ends with a recognised suffix".
            # Other per-amplicon-numbered artifacts (e.g. BFBArchitect's
            # {sname}_amplicon{N}_whole_graph_BFB_cycles.txt) also end in a
            # recognised suffix but carry extra text in between; without
            # this check they'd collide with the real per-amplicon file
            # under the same dict key.
            if num is not None and fname == f"{candidate}_amplicon{num}{suffix}":
                rec = self._get_or_create_record(candidate)
                rec.amplicon_files.setdefault(num, {}).setdefault(key, fpath)
                if key in ("cycles", "graph"):
                    self._detect_tool_from_amplicon_txt(rec, fpath, key)
            break
        return True

    def _register_stray_cns(self, fname: str, fpath: str,
                             sname: Optional[str] = None) -> bool:
        """
        Note a plain CNVkit .cns segment file that is *not* sitting inside a
        recognised cnvkit dir, for later adoption by
        _adopt_stray_cns_files(). Only the plain .cns is of interest —
        .call.cns is a poor source of CNV calls and .bintest.cns is
        bin-level test output, matching _register_cnvkit_dir()'s own choice.

        Returns True if fname was a .cns at all, so callers can stop trying
        other matchers for this file (mirrors _register_amplicon_file()).
        """
        if not fname.endswith(".cns"):
            return False
        if fname.endswith(".call.cns") or fname.endswith(".bintest.cns"):
            return True
        # Sample-name resolution is deferred to _adopt_stray_cns_files():
        # the filename alone is not enough (see .cs.rmdup below), and the
        # registry it has to be matched against is not complete until the
        # walk finishes.
        self._stray_cns.append((sname, fname, fpath))
        return True

    @staticmethod
    def _cns_sample_name(fname: str, parent_dir_name: str = "",
                          known_snames: Optional[set] = None) -> str:
        """
        Derive a sample name from a .cns filename, mirroring
        _cnv_bed_sample_name()'s handling of AmpliconSuite-pipeline's
        `.cs.rmdup` infix:

          [sname].cns                  -> sname
          [sname].cs.rmdup.cns         -> sname
          [instr_id].cs.rmdup.cns      -> parent_dir_name, when instr_id is
                                          not itself a known sample
        """
        prefix = rchop(fname, ".cns")
        CS_RMDUP = ".cs.rmdup"
        has_cs_rmdup = prefix.endswith(CS_RMDUP)
        candidate = prefix[:-len(CS_RMDUP)] if has_cs_rmdup else prefix
        if known_snames and candidate in known_snames:
            return candidate
        if has_cs_rmdup and parent_dir_name:
            return parent_dir_name
        return candidate

    def _adopt_stray_cns_files(self) -> None:
        """
        Adopt loose .cns files into a synthetic [sname]_cnvkit_output/ dir so
        that a package whose CNVkit output did not arrive in a cnvkit dir
        still produces the canonical per-sample schema — an
        [sname]_cnvkit_output.tar.gz plus a recovered [sname]_CNV_CALLS.bed —
        instead of "Not Provided" for both, and instead of the .cns being
        dropped entirely (it is not in AA_DIR_INCLUDE_SUFFIXES, so it is not
        carried through as part of the reconstruction results dir either).

        CoRAL is the motivating case: with no AmpliconSuite-pipeline wrapper
        to impose a layout, it writes [sname].cns straight into the sample's
        results dir. Adoption is deferred until the walk has finished because
        a real cnvkit dir found anywhere else for the same sample must win,
        and that is not known until then.

        The .cns is hardlinked when the filesystem allows, so adoption costs
        no extra space and leaves the original untouched when Stage 5 gzips
        the staged copy in place. Everything downstream — the .cns → BED
        conversion, gzipping, tarball rooting — then runs through exactly the
        same _register_cnvkit_dir()/Stage 5 path as a real cnvkit dir.

        Adoption only ever fills a gap for a sample that already exists in the
        registry; it never invents one. A loose .cns whose name resolves to
        nothing known is left alone, since the alternative is a phantom sample
        conjured out of a stray file. Names are resolved with the same
        .cs.rmdup-aware logic as CNV beds (_cnv_bed_sample_name) — AS-p writes
        [sname].cs.rmdup.cns, so a plain rchop(".cns") would miss the sample it
        belongs to and register the segments against "[sname].cs.rmdup".
        """
        adopted = 0
        known = set(self.sample_registry.keys())
        for hint, fname, cns_path in self._stray_cns:
            if hint is not None:
                sname = hint
            else:
                sname = self._cns_sample_name(
                    fname, os.path.basename(os.path.dirname(cns_path)), known)
            rec = self.sample_registry.get(sname)
            if rec is None or rec.cnvkit_dir:
                continue
            staged_dir = os.path.join(self.extract_dir, RECOVERED_CNVKIT_DIR,
                                      f"{sname}_cnvkit_output")
            dest = os.path.join(staged_dir, os.path.basename(cns_path))
            try:
                os.makedirs(staged_dir, exist_ok=True)
                if not os.path.exists(dest):
                    try:
                        os.link(cns_path, dest)
                    except OSError:
                        safe_copy_file(cns_path, dest)
            except OSError as e:
                print(f"  Warning: could not stage {cns_path} for '{sname}': {e}")
                continue
            self._register_cnvkit_dir(sname, staged_dir)
            adopted += 1

        if adopted:
            print(f"  Recovered {adopted} loose .cns file(s) into synthetic "
                  f"cnvkit dirs (no cnvkit output dir was present for them).")

    def _register_summary_file(self, fname: str, fpath: str,
                                sname: Optional[str] = None) -> bool:
        """
        Register a summary file (AA's `_summary.txt` or CoRAL's older
        `_amplicon_summary.txt`) on the owning SampleRecord, validating
        content and running tool-detection sniffing. Shared by
        canonical-dir indexing (sname known) and flat-file discovery
        (sname parsed from the filename).

        Returns True if fname matched a summary-file suffix at all
        (whether or not its content validated), so callers can stop
        trying other matchers for this file.
        """
        if fname.endswith("_amplicon_summary.txt"):
            suffix = "_amplicon_summary.txt"
        elif fname.endswith("_summary.txt"):
            suffix = "_summary.txt"
        else:
            return False

        candidate = sname if sname is not None else rchop(fname, suffix)
        try:
            with open(fpath) as fh:
                lines = [fh.readline() for _ in range(5)]
        except OSError:
            return True

        is_coral = is_coral_summary_content(lines)
        if not (is_aa_summary_content(lines[0]) or is_coral):
            return True

        rec = self._get_or_create_record(candidate)
        if not rec.aa_summary_file:
            rec.aa_summary_file = fpath
        if is_coral:
            rec.reconstruction_tool = "CoRAL"
        return True

    def _detect_tool_from_amplicon_txt(self, rec: SampleRecord, fpath: str,
                                        key: str) -> None:
        """
        Peek a per-amplicon graph.txt/cycles.txt for CoRAL content signals:
        the future `#CoRAL` header line, or (cycles.txt only) a `Path=`
        walk line / "subpath constraints" section — both CoRAL-only per
        AC's own AA/CoRAL parsing distinction. No-ops once a sample is
        already tagged CoRAL.
        """
        if rec.reconstruction_tool == "CoRAL":
            return
        try:
            with open(fpath) as fh:
                first_line = fh.readline()
                if first_line.startswith(CORAL_HEADER_PREFIX):
                    rec.reconstruction_tool = "CoRAL"
                    return
                if key != "cycles":
                    return
                for line in (first_line, *fh):
                    if line.startswith("Path=") or "subpath constraints" in line:
                        rec.reconstruction_tool = "CoRAL"
                        return
        except OSError:
            pass

    def _register_misc_file(self, rec: SampleRecord, suffix: str, fpath: str) -> None:
        if suffix in ("_AA_CNV_SEEDS.bed", "_CNV_SEEDS.bed"):
            if not rec.aa_cnv_seeds_bed:    rec.aa_cnv_seeds_bed = fpath
        elif suffix == "_CNV_CALLS_unfiltered_gains.bed":
            if not rec.cnv_calls_unfiltered_gains_bed: rec.cnv_calls_unfiltered_gains_bed = fpath
        elif suffix == "_finish_flag.txt":
            if not rec.finish_flag:         rec.finish_flag = fpath
        elif suffix == "_run_metadata.json":
            if not rec.run_metadata_json:   rec.run_metadata_json = fpath
        elif suffix == "_sample_metadata.json":
            if not rec.sample_metadata_json: rec.sample_metadata_json = fpath
        elif suffix == "_timing_log.txt":
            if not rec.timing_log:          rec.timing_log = fpath

    def _get_or_create_record(self, sname: str) -> SampleRecord:
        if sname not in self.sample_registry:
            self.sample_registry[sname] = SampleRecord(name=sname)
        return self.sample_registry[sname]

    @staticmethod
    def _sname_from_summary(dirpath: str) -> Optional[str]:
        try:
            for fname in os.listdir(dirpath):
                # Check the longer CoRAL suffix first — it ends in the same
                # "_summary.txt" tail, so checking that one first would chop
                # "_amplicon" off the sample name too.
                if fname.endswith("_amplicon_summary.txt"):
                    return rchop(fname, "_amplicon_summary.txt")
                if fname.endswith("_summary.txt"):
                    return rchop(fname, "_summary.txt")
        except OSError:
            pass
        return None

    @staticmethod
    def _parse_amplicon_num(fname: str, sname: str) -> Optional[int]:
        stem = fname
        if stem.startswith(sname + "_amplicon"):
            stem = stem[len(sname) + len("_amplicon"):]
        elif "_amplicon" in stem:
            stem = stem.split("_amplicon", 1)[1]
        else:
            return None
        num_str = ""
        for ch in stem:
            if ch.isdigit():
                num_str += ch
            else:
                break
        try:
            return int(num_str)
        except ValueError:
            return None

    @staticmethod
    def _cnv_bed_sample_name(fname: str, parent_dir_name: str = "",
                              known_snames: Optional[set] = None) -> str:
        """
        Derive a sample name from a CNV BED filename.

        Strategy: strip the bed suffix, then strip the '.cs.rmdup' infix if
        present — everything before that is treated as the sample name.
        Sample names may legally contain dots, so we do NOT split on the first dot.

        Handled patterns:
          [sname]_CNV_CALLS.bed                       -> sname
          [sname].cs.rmdup_CNV_CALLS.bed              -> sname
          [sname]_uncorr_CN.bed              (legacy) -> sname
          [sname].cs.rmdup_uncorr_CN.bed     (legacy) -> sname
          [instr_id].cs.rmdup_CNV_CALLS.bed
            where instr_id is not a known sample      -> parent_dir_name (directory fallback)
            e.g. /path/SAMPLE/ERR3345421.cs.rmdup_CNV_CALLS.bed -> "SAMPLE"

        Note: inside a [sname]_cnvkit_output/ dir, sname is already known from
        the directory name so _cnv_bed_sample_name is not used — any file ending
        in _CNV_CALLS.bed or LEGACY_CNV_BED_SUFFIX is accepted directly.
        """
        # Strip bed suffix
        if fname.endswith(LEGACY_CNV_BED_SUFFIX):
            prefix = rchop(fname, LEGACY_CNV_BED_SUFFIX)
        else:
            prefix = rchop(fname, "_CNV_CALLS.bed")

        # Strip .cs.rmdup infix if present
        CS_RMDUP = ".cs.rmdup"
        has_cs_rmdup = prefix.endswith(CS_RMDUP)
        if has_cs_rmdup:
            candidate = prefix[:-len(CS_RMDUP)]
        else:
            candidate = prefix

        # If candidate matches a known sample, return it
        if known_snames and candidate in known_snames:
            return candidate

        # .cs.rmdup with unrecognised prefix — the prefix is likely an instrument
        # read ID; use the parent directory name as the sample name instead
        if has_cs_rmdup and parent_dir_name:
            return parent_dir_name

        return candidate

    # ==================================================================
    # Stage 4 — result_table parser + sample registry reconciliation
    # ==================================================================

    def _resolve_ac_generations(self) -> None:
        """
        Detect when the same cohort was classified more than once — e.g. an
        initial per-sample AC pass, later redone wholesale as a single
        reclassification with a newer AC — and drop the superseded
        generation's classification dir(s) from self.classification_dirs
        entirely, before Stage 4 parses any result_table.tsv or Stage 5
        merges any AC_MERGE_TARGETS file.

        Without this, two classification dirs covering the same samples
        would each contribute their own copy of every merged AC output
        (result_table.tsv, amplicon_classification_profiles.tsv, etc.),
        silently doubling row counts in the physical merged files even
        though Stage 4's own dict-based sample lookup happens to end up
        with only one copy per sample (whichever dir os.walk visited
        last — an accident of traversal order, not a real decision).

        Resolution is per-sample, not per-group: for every Sample name
        claimed by more than one classification dir, the claimants are
        ranked and the highest-ranked one "wins" that sample. Ranking:
          1. AC version, parsed from the table's own "AC version" column
             when present and non-NA, else scraped from the dir's own AC
             log (_scan_classification_log_version) — a dir with no such
             column/log at all (pre-AC-2.0 schema) ranks below any dir
             that has one.
          2. File mtime of the result_table.tsv, as a tiebreak only, for
             when the version signal is equal or unavailable on both
             sides.
        A dir that never wins any of its own contested samples is fully
        superseded and is dropped from self.classification_dirs entirely
        (the common "reclassified the whole cohort" case — e.g. many
        single-sample dirs all superseded by one newer pooled dir covering
        all of them). A dir that wins some contested samples but loses
        others is a genuine partial-overlap case — that's left alone
        beyond a loud warning: silently splicing rows at that granularity
        risks mixing two different classification runs' answers for the
        same sample, so it's surfaced for manual review rather than
        resolved here.
        """
        if len(self.classification_dirs) < 2:
            return

        # cls_dir -> (result_table_path, {sample names it covers})
        dir_info: Dict[str, Tuple[str, set]] = {}
        for cls_dir in self.classification_dirs:
            rt_path = self._classification_result_tables.get(cls_dir)
            if not rt_path or not os.path.isfile(rt_path):
                continue
            try:
                samples = set(
                    pd.read_csv(rt_path, sep="\t", usecols=["Sample name"],
                                dtype=str)["Sample name"].dropna().unique()
                )
            except Exception as e:
                print(f"  Warning: could not pre-scan {rt_path} for AC "
                      f"reclassification detection: {e}")
                continue
            if samples:
                dir_info[cls_dir] = (rt_path, samples)

        if len(dir_info) < 2:
            return

        sample_to_dirs: Dict[str, List[str]] = defaultdict(list)
        for cls_dir, (_, samples) in dir_info.items():
            for sname in samples:
                sample_to_dirs[sname].append(cls_dir)

        contested_dirs = {d for dirs in sample_to_dirs.values() if len(dirs) > 1
                           for d in dirs}
        if not contested_dirs:
            return

        rank_cache: Dict[str, Tuple[Tuple[int, ...], float]] = {
            d: self._classification_generation_rank(dir_info[d][0])
            for d in contested_dirs
        }

        winner_for_sample: Dict[str, str] = {
            sname: max(dirs, key=lambda d: rank_cache[d])
            for sname, dirs in sample_to_dirs.items() if len(dirs) > 1
        }

        to_drop: set = set()
        partial: List[str] = []
        for d in sorted(contested_dirs):
            contested_claimed = [s for s in dir_info[d][1] if s in winner_for_sample]
            wins = [s for s in contested_claimed if winner_for_sample[s] == d]
            if not wins:
                to_drop.add(d)
            elif len(wins) < len(contested_claimed):
                partial.append(d)

        for d in sorted(to_drop):
            beaten_by = sorted({winner_for_sample[s] for s in dir_info[d][1]
                                 if s in winner_for_sample})
            beaten_desc = ", ".join(
                f"'{b}' ({self._describe_classification_generation(dir_info[b][0])})"
                for b in beaten_by
            )
            desc_d = self._describe_classification_generation(dir_info[d][0])
            print(f"  Classification dir '{d}' ({desc_d}) is superseded by "
                  f"{beaten_desc} for all {len(dir_info[d][1])} sample(s) — "
                  f"excluding it from aggregation.")

        for d in partial:
            desc_d = self._describe_classification_generation(dir_info[d][0])
            lost = sorted(s for s in dir_info[d][1]
                           if winner_for_sample.get(s) not in (None, d))
            print(f"  Warning: classification dir '{d}' ({desc_d}) is "
                  f"superseded for {len(lost)} of its {len(dir_info[d][1])} "
                  f"sample(s) but authoritative for the rest — partial "
                  f"overlap can't be resolved automatically at file "
                  f"granularity; keeping it in full and leaving the "
                  f"contested sample(s) ({', '.join(lost[:5])}"
                  f"{', ...' if len(lost) > 5 else ''}) for manual review.")

        if to_drop:
            self.superseded_classification_dirs.extend(sorted(to_drop))
            self.classification_dirs = [d for d in self.classification_dirs
                                         if d not in to_drop]
            self._files_dirs = {d: v for d, v in self._files_dirs.items()
                                 if d not in to_drop}

    def _sniff_ac_version_for_generation(self, rt_path: str) -> Optional[str]:
        """
        AC version for an entire classification generation (not a single
        sample): the result table's own "AC version" column when present
        and non-NA, else scraped from the dir's own AC log. None if
        neither source has it — the pre-AC-2.0 schema this whole check
        exists to rank below any dir that does.

        Memoised: called once per dir for ranking and again for each
        describe-this-generation log line.
        """
        if rt_path in self._ac_version_cache:
            return self._ac_version_cache[rt_path]
        result = self._sniff_ac_version_uncached(rt_path)
        self._ac_version_cache[rt_path] = result
        return result

    def _sniff_ac_version_uncached(self, rt_path: str) -> Optional[str]:
        try:
            header = pd.read_csv(rt_path, sep="\t", nrows=0).columns
        except Exception:
            header = []
        if "AC version" in header:
            try:
                col = pd.read_csv(rt_path, sep="\t", usecols=["AC version"],
                                   dtype=str, keep_default_na=False)["AC version"]
                for v in col:
                    if not not_provided(v):
                        return v
            except Exception:
                pass
        return self._scan_classification_log_version(os.path.dirname(rt_path))

    @staticmethod
    def _version_sort_key(version: Optional[str], width: int = 5) -> Tuple[int, ...]:
        """
        Fixed-width numeric sort key for a dotted version string, so e.g.
        "2.0" and "2.0.0" compare equal instead of one being treated as a
        prefix-shorter (and therefore "lesser") tuple. A missing version
        sorts below every real version via an all-negative key of the
        same width.
        """
        if not version:
            return tuple([-1] * width)
        parts = []
        for chunk in version.strip().split(".")[:width]:
            digits = "".join(ch for ch in chunk if ch.isdigit())
            parts.append(int(digits) if digits else 0)
        parts += [0] * (width - len(parts))
        return tuple(parts)

    def _classification_generation_rank(self, rt_path: str) -> Tuple[Tuple[int, ...], float]:
        """(version_sort_key, mtime) — version first, mtime only as a tiebreak."""
        version = self._sniff_ac_version_for_generation(rt_path)
        try:
            mtime = os.path.getmtime(rt_path)
        except OSError:
            mtime = 0.0
        return (self._version_sort_key(version), mtime)

    def _describe_classification_generation(self, rt_path: str) -> str:
        version = self._sniff_ac_version_for_generation(rt_path)
        return f"AC {version}" if version else "no AC version info"

    def _stage4_parse_result_tables(self) -> None:
        """
        Find and parse all *_result_table.tsv files within the classification
        dirs discovered in Stage 3.  This is the authoritative source of:
          - the canonical sample name list
          - per-feature metadata (classification, location, oncogenes, etc.)

        After parsing, every result_table row is attached to the matching
        SampleRecord in self.sample_registry.  Records inferred by Stage 3
        that do NOT appear in any result_table are recovered with a synthetic
        no-feature row (see _recover_featureless_samples).  Samples that appear
        in result_tables but have NO Stage 3 discovery data get a stub
        SampleRecord so later stages can still produce partial output.

        self.feature_rows is set to a flat list of dicts — one per feature row
        across all result tables — preserving the 'sample_N' grouping key used
        in run.json.
        """
        print("\n--- Stage 4: Result table parsing ---")

        self._resolve_ac_generations()

        # { 'sample_N' -> [ row_dict, ... ] }  preserves run.json index keys
        self.run_json_groups: Dict[str, List[dict]] = {}

        # Flat ordered list of (sample_key, sname, row_dict) for easy iteration
        self.all_feature_rows: List[Tuple[str, str, dict]] = []

        # { sname -> classification dir } for samples whose result_table.tsv
        # turned out to be header-only; consumed by
        # _recover_featureless_samples() to resolve their AC version.
        self._featureless_cls_dirs: Dict[str, str] = {}

        sample_counter = 1
        found_any = False

        # Search classification dirs first, then fall back to a broader walk
        # of the entire extraction tree (handles result tables that landed
        # outside a recognised classification dir).
        search_dirs = list(self.classification_dirs)
        if not search_dirs:
            search_dirs = [self.extract_dir]

        seen_result_tables: List[str] = []

        for search_root in search_dirs:
            for root, dirs, files in os.walk(search_root):
                dirs[:] = [d for d in dirs
                           if not d.startswith(".") and d != "__MACOSX"]
                for fname in files:
                    if not fname.endswith("_result_table.tsv"):
                        continue
                    if fname.startswith("."):
                        continue
                    rt_path = os.path.join(root, fname)
                    if rt_path in seen_result_tables:
                        continue
                    seen_result_tables.append(rt_path)
                    self._parse_single_result_table(rt_path, sample_counter)
                    # Advance counter by however many new sample keys were added
                    sample_counter = len(self.run_json_groups) + 1
                    found_any = True

        # Result tables found only by the fallback walk sit outside any
        # recognised classification dir. Archives stored by the pre-6.0.0
        # site keep AC's and AA's output in one flat dir, which Stage 3 claims
        # as an AA results dir or an AUX dir before it can see the AC files.
        # Consolidation reads these dirs instead (_ac_source_dirs), so their
        # BEDs, gene lists and tables reach consolidated_classification/.
        self._loose_ac_dirs: List[str] = (
            [] if self.classification_dirs else
            sorted({os.path.dirname(p) for p in seen_result_tables}))

        if not found_any:
            self._abort(
                "No *_result_table.tsv files found. "
                "Ensure AmpliconClassifier has been run before aggregating."
            )

        # Reconcile: recover Stage 3 discoveries that no result table mentions.
        # Runs before the flatten below so the synthetic rows participate in
        # Stages 5 and 6 exactly like real ones.
        self._recover_featureless_samples()

        # Drop excluded samples once the sample list is complete — after
        # recovery, so a sample that only exists by way of recovery can still
        # be excluded, and before the flatten below, so nothing downstream
        # ever sees it.
        self._apply_sample_exclusions()

        # Flatten into self.all_feature_rows for Stage 5 / 6 iteration
        self.all_feature_rows = []
        for skey, rows in self.run_json_groups.items():
            for row in rows:
                self.all_feature_rows.append((skey, row["Sample name"], row))

        rt_snames = {sname for _, sname, _ in self.all_feature_rows}

        # Reconcile: create stub records for result_table samples with no Stage 3 data
        for sname in rt_snames:
            if sname not in self.sample_registry:
                print(f"  Warning: sample '{sname}' found in result_table "
                      f"but no AA/cnvkit data was discovered for it.")
                self.sample_registry[sname] = SampleRecord(name=sname)

        total_features = len(self.all_feature_rows)
        total_samples  = len(rt_snames)
        print(f"  Parsed {total_features} feature row(s) across "
              f"{total_samples} sample(s) from "
              f"{len(seen_result_tables)} result_table file(s).")

    def _apply_sample_exclusions(self) -> None:
        """
        Remove every trace of the samples named in --exclude_samples.

        This runs against the *input* sample names, before --name_map is
        applied in Stage 5b — you exclude a sample by the name it arrives
        under, not the name it would have left under.

        Dropping the sample here, from the authoritative list, is what makes
        the rest free: Stage 5 builds sample directories by walking
        sample_registry, and Stage 6 builds run.json and
        aggregated_results.csv by walking run_json_groups, so neither needs to
        know anything about exclusion.  Only the consolidated classification
        merge needs its own filter (see _merge_ac_* below), because those
        tables come from cohort-wide AC files that hold rows for samples this
        aggregation is not otherwise touching.

        run.json's sample_N keys are renumbered contiguously afterwards, so
        the output is indistinguishable from aggregating the surviving inputs
        on their own.
        """
        if not self.exclude_samples:
            return

        print("\n--- Sample exclusion ---")

        present = {rows[0]["Sample name"]
                   for rows in self.run_json_groups.values() if rows}
        present |= set(self.sample_registry)

        # A name that matched nothing is worth saying out loud rather than
        # reporting a successful removal that removed nothing.
        self.unmatched_exclusions = sorted(self.exclude_samples - present)
        for sname in self.unmatched_exclusions:
            print(f"  Warning: '{sname}' was marked for exclusion but does not "
                  f"appear in this input.")

        kept_groups = [rows for rows in self.run_json_groups.values()
                       if not (rows and rows[0]["Sample name"] in self.exclude_samples)]
        dropped = len(self.run_json_groups) - len(kept_groups)
        self.run_json_groups = {f"sample_{i}": rows
                                for i, rows in enumerate(kept_groups, 1)}

        for sname in list(self.sample_registry):
            if sname in self.exclude_samples:
                del self.sample_registry[sname]

        if not self.run_json_groups:
            self._abort("Every sample in the input was excluded — "
                        "there is nothing left to aggregate.")

        print(f"  Excluded {dropped} sample(s); "
              f"{len(self.run_json_groups)} remain.")

    # ------------------------------------------------------------------
    # Exclusion helpers, shared by the Stage 5 classification merges
    # ------------------------------------------------------------------

    def _excluded_column_specs(self, suffix: str) -> List[Tuple[object, bool]]:
        """
        The (column, is_feature_id) specs that identify a sample in the merge
        target `suffix` — empty when nothing is being excluded, or when this
        file carries no sample column at all (AC's own .log).
        """
        if not self.exclude_samples:
            return []
        return [(col, is_fid) for spec_suffix, col, is_fid in SAMPLE_COLUMN_SPECS
                if spec_suffix == suffix]

    def _value_names_excluded_sample(self, value: str, is_feature_id: bool) -> bool:
        if is_feature_id:
            return any(feature_id_belongs_to(value, sname)
                       for sname in self.exclude_samples)
        return value in self.exclude_samples

    def _headerless_line_excluded(self, line: str,
                                   specs: List[Tuple[object, bool]]) -> bool:
        """
        Whether a line of a headerless merge target names an excluded sample.
        Specs for such a file address the column by integer index; a short
        line (or a blank one) simply has nothing to match and is kept.
        """
        fields = line.rstrip("\n").split("\t")
        for col, is_feature_id in specs:
            if not isinstance(col, int) or col >= len(fields):
                continue
            if self._value_names_excluded_sample(fields[col], is_feature_id):
                return True
        return False

    def _file_belongs_to_excluded_sample(self, fname: str) -> bool:
        """For the flat per-amplicon classification subdirectories."""
        if not self.exclude_samples:
            return False
        return any(amplicon_file_belongs_to(fname, sname)
                   for sname in self.exclude_samples)

    def _recover_featureless_samples(self) -> None:
        """
        Give a synthetic placeholder feature row to any discovered sample that
        AC classified but left out of its result_table.tsv entirely.

        AC writes a one-row `NA` placeholder for a sample when AA found *no*
        amplicons, and that row is the only reason such samples survive Stage
        4 (the authoritative sample list). But when AA *did* find amplicons and
        AC then filtered every one of them out as non-focal, AC emits a
        header-only result_table.tsv with no rows at all. Before 8.2.0 those
        samples were dropped from the project — the sample vanished outright
        rather than appearing with zero features, even though its AA output was
        complete and its per-sample AC log still got merged into the project
        log. That silent gap is easy to miss in a large cohort and reads as
        data loss when someone counts samples afterwards.

        Both situations mean the same thing to a reader — "analysed, no
        reportable focal amplification" — so both get the same representation.
        Recovered samples keep their full reconstruction results, so a
        downstream reader can still see the amplicons AA called even though AC
        classified none of them as focal.

        Only records carrying substantive discovered data (an AA/CoRAL results
        dir or a cnvkit dir) are recovered, so this cannot conjure a phantom
        sample out of an incidental registry entry.
        """
        table_snames = {rows[0]["Sample name"]
                        for rows in self.run_json_groups.values() if rows}

        # Sorted for determinism: sample_N keys must not depend on filesystem
        # walk order, or reaggregating the same input renumbers run.json.
        recovered = []
        for sname in sorted(self.sample_registry):
            if sname in table_snames:
                continue
            rec = self.sample_registry[sname]
            if not (rec.aa_results_dir or rec.cnvkit_dir):
                continue
            self._resolve_versions_without_row(rec, sname)
            skey = f"sample_{len(self.run_json_groups) + 1}"
            self.run_json_groups[skey] = [self._make_placeholder_feature_row(sname)]
            recovered.append(sname)

        if recovered:
            print(f"  Recovered {len(recovered)} sample(s) with AA/cnvkit data but no "
                  f"result_table.tsv row (AC classified no focal features); "
                  f"emitting a no-feature placeholder row for each:")
            for sname in recovered:
                print(f"    {sname}")

    def _resolve_versions_without_row(self, rec: SampleRecord, sname: str) -> None:
        """
        Fill in a recovered sample's tool versions.

        _parse_single_result_table() normally resolves these from the sample's
        own result_table row, which a recovered sample has none of. The same
        priority order still applies with that first source simply absent:
        Stage 3's log scraping (already applied to rec) outranks
        run_metadata.json for AA/pipeline, and AC's own classification-dir log
        outranks it for AC — run_metadata.json's "AC_version" is a write-once
        snapshot from AA run time that goes stale whenever a cohort is
        reclassified later.
        """
        cls_dir = self._featureless_cls_dirs.get(sname)
        if cls_dir and not rec.ac_source_dir:
            rec.ac_source_dir = cls_dir
        if cls_dir and not rec.ac_version:
            rec.ac_version = self._scan_classification_log_version(cls_dir)

        meta_aa, meta_paa, meta_ac = self._read_run_metadata_versions(rec)
        if not rec.aa_version and meta_aa:
            rec.aa_version = meta_aa
        if not rec.amplicon_suite_pipeline_version and meta_paa:
            rec.amplicon_suite_pipeline_version = meta_paa
        if not rec.ac_version and meta_ac:
            rec.ac_version = meta_ac

    def _make_placeholder_feature_row(self, sname: str) -> dict:
        """
        Build the single placeholder row representing a sample with no
        reportable features, matching the shape AC itself writes for a
        zero-amplicon sample.

        Only identity, `NA` feature fields, and reference version are set:
        Stage 6's _resolve_paths() rebuilds every path column from the
        SampleRecord, LIST_COLUMNS default to [] when absent, and
        RUN_JSON_COLUMNS fills anything still missing with NOT_PROVIDED — so
        naming more columns here would only duplicate that logic.
        """
        row = {
            "Sample name": sname,
            "Feature ID": f"{sname}_{AC_NA}",
        }
        for col in PLACEHOLDER_NA_COLUMNS:
            row[col] = AC_NA
        ref = self._project_reference_version()
        if ref is not None:
            row["Reference version"] = ref
        return row

    def _project_reference_version(self) -> Optional[str]:
        """
        The reference genome shared by the rows parsed so far, or None if the
        project has no unambiguous one.

        A placeholder row carries no reference of its own, but leaving the
        field unset would make a recovered sample the only one in the project
        reporting `Not Provided`. Stage 6 aborts on more than one distinct
        reference, so when a single value exists it is the project's.
        """
        refs = {
            row.get("Reference version")
            for rows in self.run_json_groups.values() for row in rows
        }
        refs = {r for r in refs if r and not not_provided(r) and r != AC_NA}
        return refs.pop() if len(refs) == 1 else None

    def _parse_single_result_table(self, rt_path: str, start_counter: int) -> None:
        """
        Read one *_result_table.tsv, group rows by 'Sample name', and merge
        them into self.run_json_groups.

        Duplicate sample names (across multiple result tables) are handled by
        keeping the last-seen set of rows and printing a light warning.

        Also resolves per-sample tool versions here. aa_version/
        amplicon_suite_pipeline_version, in priority order:
          1. The table's own "AA version"/"AS-p version" columns (written by
             AC's make_results_table.py from run_metadata.json). Only
             reliably non-"NA" when AC ran as part of a single combined
             AmpliconSuite-pipeline.py --run_AA --run_AC invocation, or when
             make_results_table.py is new enough to backfill them itself.
          2. The sample's own run_metadata.json, read directly (see
             _read_run_metadata_versions()) — often populated even when (1)
             is "NA" (older make_results_table.py releases don't know about
             newer run_metadata.json key names), and always preserved
             (MISC_AA_SUFFIXES) regardless of ASA version. Safe to prefer
             over log scraping here because AA never gets "re-run
             separately" the way AC classification does — there's no
             equivalent staleness risk to worry about (see ac_version
             below).

        ac_version priority is deliberately different — see the inline
        comment where it's resolved below — because run_metadata.json's own
        "AC_version" field is a write-once snapshot from AA/pipeline run
        time that goes stale the moment a cohort gets reclassified with a
        newer/different AC later (a common real-world workflow), so it
        must rank below both the row column and the classification-dir log
        scan (_scan_classification_log_version()), which are always tied to
        the actual run that produced the result_table.tsv being parsed.
        """
        print(f"  Reading: {rt_path}")
        try:
            df = pd.read_csv(rt_path, sep="\t", dtype=str, keep_default_na=False)
        except Exception as e:
            print(f"  Warning: could not read {rt_path}: {e} — skipping.")
            return

        if "Sample name" not in df.columns:
            print(f"  Warning: 'Sample name' column missing in {rt_path} — skipping.")
            return

        # Normalise NaN-like values to our sentinel string
        df = df.where(df != "", other=NOT_PROVIDED)

        cls_dir = os.path.dirname(rt_path)

        # A header-only table means AC ran but kept no feature for the sample
        # it covers. There is nothing to group over, so note the dir against
        # the sample the filename names and let _recover_featureless_samples()
        # synthesise the row (and pick the AC version out of this dir's log).
        if df.empty:
            rt_sname = rchop(os.path.basename(rt_path), AC_RESULT_TABLE_SUFFIX)
            self._featureless_cls_dirs.setdefault(rt_sname, cls_dir)
            return

        log_ac_version: Optional[str] = None  # lazily scanned, at most once per table

        # Find the reverse mapping sname -> existing sample_key so we can
        # overwrite on duplicate rather than creating a second key.
        existing_key_for: Dict[str, str] = {}
        for skey, rows in self.run_json_groups.items():
            if rows:
                existing_key_for[rows[0]["Sample name"]] = skey

        counter = start_counter
        for sname, group in df.groupby("Sample name", sort=False):
            sname = str(sname)  # guard: ensure key is always a string (e.g. numeric sample names)
            rows = group.to_dict(orient="records")
            # Also normalise the Sample name field inside each row
            for row in rows:
                row["Sample name"] = str(row["Sample name"])
            if sname in existing_key_for:
                print(f"  Warning: duplicate sample name '{sname}' — "
                      f"overwriting earlier result_table rows.")
                self.run_json_groups[existing_key_for[sname]] = rows
            else:
                skey = f"sample_{counter}"
                self.run_json_groups[skey] = rows
                counter += 1
            if len(self.sample_registry) <= self.VERBOSE_THRESHOLD:
                print(f"    {sname}: {len(rows)} feature row(s)")

            # Look up (don't create) — a sample with a result_table row but
            # no Stage 3 discovery data gets a stub record later, in
            # _stage4_parse_result_tables' reconciliation pass, which prints
            # a warning; creating it here would silently swallow that check.
            rec = self.sample_registry.get(sname)
            if rec is not None:
                if not rec.ac_source_dir:
                    rec.ac_source_dir = cls_dir
                row0 = rows[0]
                meta_aa, meta_paa, meta_ac = self._read_run_metadata_versions(rec)

                row_aa = row0.get("AA version")
                if not not_provided(row_aa):
                    rec.aa_version = row_aa
                elif meta_aa:
                    rec.aa_version = meta_aa

                row_paa = row0.get("AS-p version")
                if not not_provided(row_paa):
                    rec.amplicon_suite_pipeline_version = row_paa
                elif meta_paa:
                    rec.amplicon_suite_pipeline_version = meta_paa

                # ac_version priority deliberately differs from aa/pipeline:
                # both the row column and the classification-dir log scan
                # are tied to the *same* classification run that produced
                # this result_table.tsv, so either is trustworthy. But
                # run_metadata.json's "AC_version" is a write-once snapshot
                # from AA/pipeline run time — valid only if AC happened to
                # run inline with that same invocation, which is exactly
                # when the row column is *also* already correct (redundant
                # when right). Reclassifying an existing AA cohort with a
                # newer/different AC later — common, and exactly what
                # produced e.g. the TCGA_cutoff_passed data — leaves that
                # JSON field stale, so it must rank below the log scan.
                row_ac = row0.get("AC version")
                if not not_provided(row_ac):
                    rec.ac_version = row_ac
                else:
                    if log_ac_version is None:
                        log_ac_version = self._scan_classification_log_version(cls_dir) or ""
                    if log_ac_version:
                        rec.ac_version = log_ac_version
                    elif meta_ac:
                        rec.ac_version = meta_ac

    def _scan_classification_log_version(self, cls_dir: str) -> Optional[str]:
        """
        Look directly inside a classification dir (top-level only — this is
        what keeps bfbarchitect's nested per-amplicon visualization logs,
        which also end in '.log', out of scope) for AC's own log and scrape
        its "AmpliconClassifier X.Y.Z" banner line. Used as the AC version
        fallback when result_table.tsv's own "AC version" column is "NA".

        Memoised per directory — AC logs can be large and this is reached
        from both generation ranking and per-sample version resolution.
        """
        if cls_dir in self._cls_log_version_cache:
            return self._cls_log_version_cache[cls_dir]
        result = self._scan_classification_log_version_uncached(cls_dir)
        self._cls_log_version_cache[cls_dir] = result
        return result

    @staticmethod
    def _scan_classification_log_version_uncached(cls_dir: str) -> Optional[str]:
        try:
            entries = sorted(os.listdir(cls_dir))
        except OSError:
            return None
        for fname in entries:
            if not fname.endswith(".log") or fname.startswith("."):
                continue
            fpath = os.path.join(cls_dir, fname)
            if not os.path.isfile(fpath):
                continue
            try:
                with open(fpath, errors="ignore") as fh:
                    text = fh.read()
            except OSError:
                continue
            _, _, ac_v = extract_tool_versions(text)
            if ac_v:
                return ac_v
        return None

    @staticmethod
    def _read_run_metadata_versions(
            rec: SampleRecord) -> Tuple[Optional[str], Optional[str], Optional[str]]:
        """
        Read AA/AmpliconSuite-pipeline/AC versions directly out of a
        sample's own [sname]_run_metadata.json, written by
        AmpliconSuite-pipeline at AA run time. This is often more reliable
        than result_table.tsv's own version columns — those depend on
        make_results_table.py knowing how to read this same file, and older
        releases don't recognize newer key names or lack AC-version
        fallback logic entirely — and the JSON itself is always preserved
        (MISC_AA_SUFFIXES) regardless of ASA version, unlike a log file that
        may or may not have survived. Mirrors AC's own field-preference
        order: the newer "AmpliconSuite-pipeline_version" key overrides the
        older "PAA_version" key when both are present; "AA_version" carries
        a full "AmpliconArchitect version X" banner string, so only its
        last whitespace-separated token is kept. "AC_version" is populated
        here only when AC ran as part of a combined AmpliconSuite-pipeline
        --run_AC invocation (the same case that populates the result_table
        columns) — a separately-run AC never rewrites this file, so this
        field goes stale (keeps whatever AC ran inline at AA-run time, if
        any) the moment a cohort is later reclassified with a different AC.
        Callers must treat the returned ac_version as lower-priority than
        anything tied to the *current* classification run (the row column,
        or _scan_classification_log_version()) for exactly that reason.
        Returns (aa_version, pipeline_version, ac_version); any may be None.
        """
        if not rec.run_metadata_json:
            return None, None, None
        try:
            with open(rec.run_metadata_json) as fh:
                meta = json.load(fh)
        except (OSError, ValueError):
            return None, None, None

        aa_v = None
        raw_aa = meta.get("AA_version")
        if raw_aa and not not_provided(raw_aa):
            aa_v = raw_aa.split()[-1]

        pipeline_v = None
        for key in ("PAA_version", "AmpliconSuite-pipeline_version"):
            raw = meta.get(key)
            if raw and not not_provided(raw):
                pipeline_v = raw

        ac_v = None
        raw_ac = meta.get("AC_version")
        if raw_ac and not not_provided(raw_ac):
            ac_v = raw_ac

        return aa_v, pipeline_v, ac_v

    # ==================================================================
    # Stage stubs — implemented in subsequent segments
    # ==================================================================


    # ==================================================================
    # Stage 5 — Output tree builder
    # ==================================================================

    def _stage5_build_output_tree(self) -> None:
        """
        Build the physical results/ tree:

          results/samples/[sname]/
              [sname]_reconstruction_results/  (uncompressed dir; AA or CoRAL)
              [sname]_cnvkit_output.tar.gz
              [sname]_CNV_CALLS.bed          (uncompressed copy)
              [sname]_run_metadata.json      (if found)
              [sname]_sample_metadata.json   (if found)
              [sname]_AA_CNV_SEEDS.bed       (if found)
              [sname]_CNV_CALLS_unfiltered_gains.bed  (if found)
              [sname]_finish_flag.txt        (if found)
              [sname]_timing_log.txt         (if found)
              [sname].log                    (if found)

          results/consolidated_classification/
              [project_name]_amplicon_classification_profiles.tsv
              [project_name]_annotated_cycles_files/
              [project_name]_classification_bed_files/
              [project_name]_ecDNA_context_calls.tsv
              [project_name]_ecDNA_counts.tsv
              [project_name]_fan_calls.tsv              (AC2+)
              [project_name]_feature_basic_properties.tsv
              [project_name]_feature_complexity.tsv     (AC2+; pre-AC2: _feature_entropy.tsv)
              [project_name]_feature_similarity_scores.tsv  (AC2+)
              [project_name]_gene_list.tsv
              [project_name]_lncRNA_list.tsv            (AC2+)
              [project_name]_result_table.tsv
              [project_name].log                        (AC's own log; source of ac_version)
              [project_name]_SV_summaries/
              bfbarchitect_outputs.tar.gz               (AC2+; unprefixed, compressed)

          results/other_files/
              [AUX dir contents copied here]
        """
        print("\n--- Stage 5: Building output tree ---")

        # Authoritative sample name list comes from result_table parsing
        rt_snames = sorted({sname for _, sname, _ in self.all_feature_rows})
        n_total = len(rt_snames)
        verbose = n_total <= self.VERBOSE_THRESHOLD

        for i, sname in enumerate(rt_snames, 1):
            self._build_sample_dir(sname)
            if verbose:
                print(f"  Built sample dir: {sname}")
            elif i % 10 == 0 or i == n_total:
                print(f"  Progress: {i}/{n_total} sample dirs built...")

        self._build_consolidated_classification()
        self._copy_aux_dirs()

        print("  Output tree construction complete.")

        # Recovery summary
        n_aa  = sum(1 for s in rt_snames
                    if (rec := self.sample_registry.get(s)) and rec.aa_dir_dest)
        n_cnv = sum(1 for s in rt_snames
                    if (rec := self.sample_registry.get(s)) and rec.cnv_bed_dest)
        print(f"  Reconstruction results identified : {n_aa}/{n_total}")
        print(f"  CNV calls identified  : {n_cnv}/{n_total}")

    # ------------------------------------------------------------------
    # Stage 5a — per-sample directory
    # ------------------------------------------------------------------

    def _build_sample_dir(self, sname: str) -> None:
        """
        Create results/samples/[sname]/ and populate it with tarballs,
        an uncompressed CNV BED copy, and all misc files.
        """
        rec = self.sample_registry.get(sname)
        if rec is None:
            # Should not happen — Stage 4 always creates a stub
            rec = SampleRecord(name=sname)
            self.sample_registry[sname] = rec

        sample_out = os.path.join(self.samples_dir, sname)
        os.makedirs(sample_out, exist_ok=True)

        # ---- AA results directory (uncompressed copy) ------------------
        rec.aa_dir_dest = self._copy_aa_results_dir(sname, rec, sample_out)
        if rec.aa_dir_dest:
            compress_reconstruct_logs(rec.aa_dir_dest)

        # ---- cnvkit tarball ---------------------------------------------
        rec.cnvkit_tarball = self._build_cnvkit_tarball(sname, rec, sample_out)

        # ---- Uncompressed CNV BED copy ----------------------------------
        rec.cnv_bed_dest = self._copy_cnv_bed(sname, rec, sample_out)

        # ---- Miscellaneous files ----------------------------------------
        misc_map = [
            (rec.run_metadata_json,    f"{sname}_run_metadata.json"),
            (rec.sample_metadata_json, f"{sname}_sample_metadata.json"),
            (rec.aa_cnv_seeds_bed,                   f"{sname}_AA_CNV_SEEDS.bed"),
            (rec.cnv_calls_unfiltered_gains_bed,     f"{sname}_CNV_CALLS_unfiltered_gains.bed"),
            (rec.finish_flag,          f"{sname}_finish_flag.txt"),
            (rec.timing_log,           f"{sname}_timing_log.txt"),
            (rec.pipeline_log,         f"{sname}.log"),
        ]
        for src, dest_name in misc_map:
            if src and os.path.isfile(src):
                dest = os.path.join(sample_out, dest_name)
                safe_copy_file(src, dest)

    def _copy_aa_results_dir(self, sname: str, rec: SampleRecord,
                              sample_out: str) -> Optional[str]:
        """
        Copy reconstruction results into
        sample_out/[sname]_reconstruction_results/ (uncompressed).

        Priority:
          1. Use rec.aa_results_dir (canonical dir) — copy tree directly.
          2. Synthesise a [sname]_reconstruction_results/ dir from individual
             files, renaming each to the canonical
             [sname]_amplicon{N}{ext}/[sname]_summary.txt convention rather
             than preserving source basenames — source tools (e.g. CoRAL)
             may not follow AA's bare-filename convention, and Stage 6's
             resolver assumes the canonical form:
             a. amplicon_files (pdf, png, cycles, graph, cycles_png,
                cycles_pdf) from rec
             b. aa_summary_file from rec
             c. Fall back to files/ subdir of any classification dir for this sample
          3. If nothing found, return None.
        """
        dest_dir = os.path.join(sample_out, f"{sname}_reconstruction_results")

        if rec.aa_results_dir and os.path.isdir(rec.aa_results_dir):
            safe_copytree(rec.aa_results_dir, dest_dir,
                          inclusions=AA_DIR_INCLUDE_SUFFIXES)
            self._canonicalize_reconstruction_files(dest_dir, sname)
            return dest_dir

        # Synthesise from individual files
        os.makedirs(dest_dir, exist_ok=True)
        found_any = False

        for amp_num, file_dict in rec.amplicon_files.items():
            for key, src in file_dict.items():
                if src and os.path.isfile(src):
                    ext = AMPLICON_FILE_EXT_MAP.get(key)
                    if not ext:
                        continue
                    dest = os.path.join(dest_dir, f"{sname}_amplicon{amp_num}{ext}")
                    shutil.copy2(src, dest)
                    found_any = True

        if rec.aa_summary_file and os.path.isfile(rec.aa_summary_file):
            shutil.copy2(rec.aa_summary_file,
                        os.path.join(dest_dir, f"{sname}_summary.txt"))
            found_any = True

        if not found_any:
            found_any = self._pull_aa_files_from_files_dirs(sname, dest_dir)

        if found_any:
            return dest_dir

        shutil.rmtree(dest_dir, ignore_errors=True)
        print(f"  Warning: no reconstruction results found for '{sname}' — Reconstruction directory: Not Provided")
        return None

    def _canonicalize_reconstruction_files(self, dest_dir: str, sname: str) -> None:
        """
        Rename per-amplicon plot/cycles/graph files and the summary file,
        in place, to the canonical [sname]_amplicon{N}{ext} /
        [sname]_summary.txt shape Stage 6's resolver expects. Only needed
        after the canonical-dir copytree (path 1 above) — the
        synthesise-from-files path (path 2) already writes canonical names
        directly. Source tools (e.g. CoRAL) may use non-canonical
        basenames — the infixed "_graph.png"/"_cycles.png" spellings, or
        the older "_amplicon_summary.txt" — which copytree preserves
        as-is; without this pass those files resolve to Not Provided in
        run.json even though they were copied successfully.
        """
        try:
            entries = os.listdir(dest_dir)
        except OSError:
            return
        for fname in entries:
            fpath = os.path.join(dest_dir, fname)
            if not os.path.isfile(fpath):
                continue
            if fname.endswith("_amplicon_summary.txt") or fname.endswith("_summary.txt"):
                canonical = f"{sname}_summary.txt"
                if fname != canonical and not os.path.exists(os.path.join(dest_dir, canonical)):
                    os.rename(fpath, os.path.join(dest_dir, canonical))
                continue
            if "_amplicon" not in fname:
                continue
            for suffix, key in AMPLICON_FILE_DISCOVERY_SUFFIXES:
                if not fname.endswith(suffix):
                    continue
                num = self._parse_amplicon_num(fname, sname)
                ext = AMPLICON_FILE_EXT_MAP.get(key)
                if num is None or not ext or fname != f"{sname}_amplicon{num}{suffix}":
                    break
                canonical = f"{sname}_amplicon{num}{ext}"
                if fname != canonical and not os.path.exists(os.path.join(dest_dir, canonical)):
                    os.rename(fpath, os.path.join(dest_dir, canonical))
                break

    def _pull_aa_files_from_files_dirs(self, sname: str, staging: str) -> bool:
        """
        Search all known files/ subdirs inside classification dirs for AA files
        belonging to sname (matching [sname]_amplicon*, [sname]_summary.txt).
        Copy matches into staging/.  Returns True if anything was copied.
        """
        found = False
        for files_dir in self._files_dirs.values():
            if not os.path.isdir(files_dir):
                continue
            try:
                for fname in os.listdir(files_dir):
                    if fname.startswith("."):
                        continue
                    if not (fname.startswith(sname + "_amplicon")
                            or fname == f"{sname}_summary.txt"):
                        continue
                    src = os.path.join(files_dir, fname)
                    if os.path.isfile(src):
                        shutil.copy2(src, staging)
                        found = True
            except OSError as e:
                print(f"  Warning: could not read files dir {files_dir}: {e}")
        return found

    def _build_cnvkit_tarball(self, sname: str, rec: SampleRecord,
                               sample_out: str) -> Optional[str]:
        """
        Build [sname]_cnvkit_output.tar.gz in sample_out.

        If rec.cnvkit_dir exists, tar it (minus excluded suffixes).
        Otherwise, return None — cnvkit directory will be Not Provided.
        """
        tar_name = f"{sname}_cnvkit_output.tar.gz"
        tar_dest = os.path.join(sample_out, tar_name)

        if rec.cnvkit_dir and os.path.isdir(rec.cnvkit_dir):
            # Compress .cns files in place before tarring, consistent with
            # the old aggregator behaviour. Note this also gzips .call.cns,
            # which EXCLUSION_SUFFIXES then drops from the tarball entirely.
            gzip_files_in_dir(rec.cnvkit_dir, ".cns")
            # Always root the archive at the canonical [sname]_cnvkit_output/,
            # never at the source basename — CoRAL's is bare 'cnvkit_output/',
            # which is what made this tarball non-idempotent before 8.0.0.
            make_tarball(rec.cnvkit_dir, tar_dest,
                         root_name=f"{sname}_cnvkit_output")
            return tar_dest

        print(f"  Warning: no cnvkit dir found for '{sname}' — cnvkit directory: Not Provided")
        return None

    def _copy_cnv_bed(self, sname: str, rec: SampleRecord,
                      sample_out: str) -> Optional[str]:
        """
        Copy the _CNV_CALLS.bed file uncompressed into sample_out.
        This uncompressed copy is what CNV BED file in run.json points to.
        Returns the destination path, or None if no BED was found.
        """
        if not rec.cnv_calls_bed or not os.path.isfile(rec.cnv_calls_bed):
            return None

        dest = os.path.join(sample_out, f"{sname}_CNV_CALLS.bed")
        safe_copy_file(rec.cnv_calls_bed, dest)
        return dest

    # ------------------------------------------------------------------
    # Stage 5b — consolidated classification
    # ------------------------------------------------------------------

    def _build_consolidated_classification(self) -> None:
        """
        Merge all AC output files from all classification dirs into
        results/consolidated_classification/ using [project_name] as prefix.
        """
        print(f"  Building consolidated classification for project '{self.project_name}'...")

        if not self._ac_source_dirs:
            print("  Warning: no classification dirs found — "
                  "consolidated_classification/ will be empty.")
            return
        if not self.classification_dirs:
            print(f"  No classification dirs; consolidating from the "
                  f"{len(self._loose_ac_dirs)} dir(s) that hold the result tables.")

        for target in AC_MERGE_TARGETS:
            suffix   = target["suffix"]
            has_hdr  = target["has_header"]
            is_dir   = target["is_dir"]
            out_name = (f"{self.project_name}{suffix}"
                        if target.get("prefix_output", True) else suffix)

            if is_dir:
                if target.get("compress"):
                    self._merge_ac_compressed_dir(suffix, out_name + ".tar.gz")
                    continue
                out_path = os.path.join(self.classif_dir, out_name)
                os.makedirs(out_path, exist_ok=True)
                self._merge_ac_subdirs(suffix, out_path,
                                       rescue_suffix=target.get("rescue_suffix", ""))
            else:
                out_path = os.path.join(self.classif_dir, out_name)
                self._merge_ac_tsvs(suffix, out_path, has_header=has_hdr)

    @property
    def _ac_source_dirs(self) -> List[str]:
        """Where consolidation reads AC output: the classification dirs, or,
        when Stage 3 found none, the dirs holding the result tables Stage 4
        parsed."""
        return self.classification_dirs or getattr(self, "_loose_ac_dirs", [])

    def _merge_ac_tsvs(self, suffix: str, out_path: str,
                        has_header: Optional[bool]) -> None:
        """
        Concatenate all TSV files with the given suffix found across all
        classification dirs into out_path.

        - has_header=True:  union-merge by column name (see
                            _merge_ac_tsvs_with_header) so files with
                            differing schemas — different AC versions, or
                            different --verbose_classification /
                            --bfbarchitect flag combinations within the same
                            AC version — merge safely instead of silently
                            corrupting under a mismatched header.
        - has_header=False: straight concatenation, no header logic.
        - has_header=None:  file is optional; skip silently if none found.
        """
        sources = self._find_ac_files(suffix)

        if not sources:
            if has_header is not None:
                # True = expected; warn only for expected files
                if has_header is True:
                    print(f"  Warning: no files found for '{suffix}' — "
                          f"output file will not be created.")
            return

        if has_header:
            self._merge_ac_tsvs_with_header(sources, out_path, suffix)
            return

        # Headerless targets are matched by column index. Only
        # _ecDNA_context_calls.tsv has a spec; AC's own .log has none and is
        # copied through untouched.
        specs = self._excluded_column_specs(suffix)
        lines_written = 0
        lines_dropped = 0
        with open(out_path, "w") as out_fh:
            for src_path in sources:
                try:
                    with open(src_path, "r") as in_fh:
                        raw_lines = in_fh.readlines()
                except OSError as e:
                    print(f"  Warning: could not read {src_path}: {e}")
                    continue
                for line in raw_lines:
                    if specs and self._headerless_line_excluded(line, specs):
                        lines_dropped += 1
                        continue
                    out_fh.write(line)
                    lines_written += 1

        if lines_dropped:
            print(f"  Dropped {lines_dropped} excluded-sample line(s) from "
                  f"{os.path.basename(out_path)}")

        print(f"  Merged {len(sources)} file(s) -> {os.path.basename(out_path)} "
              f"({lines_written} data line(s))")

    def _merge_ac_tsvs_with_header(self, sources: List[str], out_path: str,
                                    suffix: str) -> None:
        """
        Union-merge headered TSVs by column name using pandas.  Files whose
        columns don't exactly match get their missing columns filled with an
        empty string rather than having their data rows appended under a
        header they don't match (which is what naive line-based concatenation
        would silently do).  Column order follows first-seen order, with any
        columns unique to later files appended at the end.
        """
        dfs = []
        seen_columns: Optional[frozenset] = None
        for src_path in sources:
            try:
                df = pd.read_csv(src_path, sep="\t", dtype=str, keep_default_na=False)
            except Exception as e:
                print(f"  Warning: could not read {src_path}: {e}")
                continue
            cols = frozenset(df.columns)
            if seen_columns is None:
                seen_columns = cols
            elif cols != seen_columns:
                print(f"  Warning: column mismatch in '{src_path}' "
                      f"for suffix '{suffix}' — union-merging by column name.")
            dfs.append(df)

        if not dfs:
            return

        merged = pd.concat(dfs, ignore_index=True, sort=False).fillna("")

        specs = self._excluded_column_specs(suffix)
        if specs:
            before = len(merged)
            for col, is_feature_id in specs:
                if col not in merged.columns:
                    continue
                keep = ~merged[col].astype(str).map(
                    lambda v, fid=is_feature_id:
                        self._value_names_excluded_sample(v, fid))
                merged = merged[keep]
            if len(merged) != before:
                print(f"  Dropped {before - len(merged)} excluded-sample row(s) "
                      f"from {os.path.basename(out_path)}")

        merged.to_csv(out_path, sep="\t", index=False)
        print(f"  Merged {len(dfs)} file(s) -> {os.path.basename(out_path)} "
              f"({len(merged)} data line(s))")

    def _merge_ac_subdirs(self, suffix: str, out_dir: str,
                           rescue_suffix: str = "") -> None:
        """
        Copy all files from every subdirectory matching suffix across all
        classification dirs into the flat output directory out_dir.
        Filename collisions are handled by appending a numeric suffix.

        If no matching subdirs are found and rescue_suffix is set, falls back
        to _rescue_amplicon_files() to gather scattered files from classification
        dirs, their files/ subdirs, and all known AA results dirs.
        """
        sources = self._find_ac_dirs(suffix)
        if not sources:
            if rescue_suffix:
                self._rescue_amplicon_files(rescue_suffix, out_dir)
            return

        files_copied = 0
        files_excluded = 0
        for src_dir in sources:
            try:
                for fname in os.listdir(src_dir):
                    src_file = os.path.join(src_dir, fname)
                    if not os.path.isfile(src_file):
                        continue
                    if self._file_belongs_to_excluded_sample(fname):
                        files_excluded += 1
                        continue
                    dest_file = self._unique_dest(out_dir, fname)
                    shutil.copy2(src_file, dest_file)
                    files_copied += 1
            except OSError as e:
                print(f"  Warning: could not read subdir {src_dir}: {e}")

        print(f"  Merged {len(sources)} dir(s) -> {os.path.basename(out_dir)}/ "
              f"({files_copied} file(s))"
              + (f", {files_excluded} skipped as excluded" if files_excluded else ""))

    def _merge_ac_compressed_dir(self, suffix: str, archive_name: str) -> None:
        """
        Like _merge_ac_subdirs, but emit the merged directory as a single
        compressed archive_name inside consolidated_classification/ rather
        than a loose subdirectory. Used for AC's bfbarchitect_outputs/, which
        can be large.

        Merging happens in a temporary directory named after suffix (so the
        archive extracts to that dir name), which is tarred and removed.
        Nothing is emitted if no source subdirs are found.

        On reaggregation the previously emitted archive is auto-expanded by
        Stage 2's nested-archive pass (and its redundant stem wrapper
        collapsed by _unwrap_redundant_dir) back into a plain suffix/ dir
        before discovery, so this merges + recompresses uniformly whether the
        input arrived raw or already compressed (mirrors how per-sample
        cnvkit dirs round-trip). The copy below walks recursively and
        flattens every file regardless of depth — depth-agnostic as a
        safety net, so the emitted member list stays identical even if a
        source dir ever carries extra nesting (bfbarchitect_outputs is a flat
        set of uniquely named files, so flattening loses no structure).
        """
        sources = self._find_ac_dirs(suffix)
        if not sources:
            return

        tmp_dir = os.path.join(self.classif_dir, suffix)
        os.makedirs(tmp_dir, exist_ok=True)
        files_copied = 0
        for src_dir in sources:
            try:
                for root, _, fnames in os.walk(src_dir):
                    for fname in fnames:
                        if fname.startswith("."):
                            continue
                        if self._file_belongs_to_excluded_sample(fname):
                            continue
                        src_file = os.path.join(root, fname)
                        dest_file = self._unique_dest(tmp_dir, fname)
                        shutil.copy2(src_file, dest_file)
                        files_copied += 1
            except OSError as e:
                print(f"  Warning: could not read subdir {src_dir}: {e}")

        archive_path = os.path.join(self.classif_dir, archive_name)
        make_tarball(tmp_dir, archive_path, exclusions=())
        shutil.rmtree(tmp_dir, ignore_errors=True)

        print(f"  Merged {len(sources)} dir(s) -> {archive_name} "
              f"({files_copied} file(s), compressed)")

    def _rescue_amplicon_files(self, file_suffix: str, out_dir: str) -> None:
        """
        Fallback when no AC output subdir was found for a dir-type merge target.
        Searches classification dirs, their files/ subdirs, and all known AA
        results dirs for files matching *_amplicon*<file_suffix>, then copies
        them flat into out_dir.
        """
        search_dirs: List[str] = (
            list(self._ac_source_dirs)
            + list(self._files_dirs.values())
            + [rec.aa_results_dir for rec in self.sample_registry.values()
               if rec.aa_results_dir and os.path.isdir(rec.aa_results_dir)]
        )

        found = 0
        seen: set = set()
        for search_dir in search_dirs:
            try:
                for fname in os.listdir(search_dir):
                    if fname.startswith("."):
                        continue
                    if "_amplicon" not in fname or not fname.endswith(file_suffix):
                        continue
                    if self._file_belongs_to_excluded_sample(fname):
                        continue
                    src = os.path.join(search_dir, fname)
                    if not os.path.isfile(src) or src in seen:
                        continue
                    seen.add(src)
                    shutil.copy2(src, self._unique_dest(out_dir, fname))
                    found += 1
            except OSError:
                continue

        if found:
            print(f"  Rescued {found} scattered file(s) -> "
                  f"{os.path.basename(out_dir)}/ (suffix: {file_suffix})")

    def _find_ac_files(self, suffix: str) -> List[str]:
        """
        Return sorted list of file paths ending with suffix found directly
        inside any known classification dir. Top level only — subdirs are
        not recursed into, which is what keeps nested per-amplicon artifacts
        (e.g. bfbarchitect's *_BFB_visualization.log) out of the '.log'
        merge target.
        """
        found = []
        seen = set()
        for cls_dir in self._ac_source_dirs:
            try:
                for fname in os.listdir(cls_dir):
                    if fname.endswith(suffix) and not fname.startswith("."):
                        fpath = os.path.join(cls_dir, fname)
                        if os.path.isfile(fpath) and fpath not in seen:
                            found.append(fpath)
                            seen.add(fpath)
            except OSError:
                continue
        return sorted(found)

    def _find_ac_dirs(self, suffix: str) -> List[str]:
        """
        Return sorted list of directory paths ending with suffix found directly
        inside any known classification dir.
        """
        found = []
        seen = set()
        for cls_dir in self._ac_source_dirs:
            try:
                for dname in os.listdir(cls_dir):
                    if dname.endswith(suffix) and not dname.startswith("."):
                        dpath = os.path.join(cls_dir, dname)
                        if os.path.isdir(dpath) and dpath not in seen:
                            found.append(dpath)
                            seen.add(dpath)
            except OSError:
                continue
        return sorted(found)

    # ------------------------------------------------------------------
    # Stage 5c — AUX dirs
    # ------------------------------------------------------------------

    def _copy_aux_dirs(self) -> None:
        """Copy each AUX_DIR-marked directory wholesale into other_files/."""
        for aux_dir in self.aux_dirs:
            dname = os.path.basename(aux_dir)
            dest  = self._unique_dest(self.other_dir, dname)
            print(f"  Copying AUX dir: {aux_dir} -> {dest}")
            safe_copytree(aux_dir, dest)

    # ==================================================================
    # Stage stubs — implemented in subsequent segments
    # ==================================================================


    # ==================================================================
    # Deep rename — applied after Stage 5, before Stage 6
    # ==================================================================

    def _apply_deep_rename(self) -> None:
        """
        When a name_map is provided, physically rename every file and directory
        that carries the old sample name, then patch the relevant TSV column
        values in consolidated_classification/.

        Must run after Stage 5 (output tree built) and before Stage 6 (path
        resolution), so that _resolve_paths sees files under the new names.
        """
        if not self.name_map:
            return

        print("\n--- Deep rename ---")
        for old_sname, new_sname in self.name_map.items():
            if old_sname == new_sname:
                continue
            self._rename_sample_dir(old_sname, new_sname)
            self._rename_in_classif_subdirs(old_sname, new_sname)

        self._patch_classif_tsvs()

    def _rename_sample_dir(self, old_sname: str, new_sname: str) -> None:
        """
        Rename results/samples/[old]/ → results/samples/[new]/ and every
        file/dir inside whose name starts with old_sname.  Also renames files
        inside the reconstruction results subdirectory.  Updates the
        SampleRecord paths.
        """
        old_dir = os.path.join(self.samples_dir, old_sname)
        new_dir = os.path.join(self.samples_dir, new_sname)
        if not os.path.isdir(old_dir):
            print(f"  Warning: sample dir not found for '{old_sname}', skipping rename.")
            return

        os.rename(old_dir, new_dir)
        print(f"  Renamed sample dir: {old_sname} -> {new_sname}")

        # Rename entries directly inside the sample dir
        for entry in os.listdir(new_dir):
            if not entry.startswith(old_sname):
                continue
            new_entry = new_sname + entry[len(old_sname):]
            os.rename(os.path.join(new_dir, entry),
                      os.path.join(new_dir, new_entry))
            # If this is the reconstruction results dir, rename files inside it too
            if new_entry == f"{new_sname}_reconstruction_results":
                aa_dir = os.path.join(new_dir, new_entry)
                if os.path.isdir(aa_dir):
                    for aa_file in os.listdir(aa_dir):
                        if aa_file.startswith(old_sname):
                            os.rename(os.path.join(aa_dir, aa_file),
                                      os.path.join(aa_dir,
                                                   new_sname + aa_file[len(old_sname):]))

        # Update SampleRecord destination paths
        rec = self.sample_registry.get(old_sname)
        if rec:
            if rec.aa_dir_dest:
                rec.aa_dir_dest = os.path.join(new_dir, f"{new_sname}_reconstruction_results")
            if rec.cnv_bed_dest:
                rec.cnv_bed_dest = os.path.join(new_dir, f"{new_sname}_CNV_CALLS.bed")
            if rec.cnvkit_tarball:
                rec.cnvkit_tarball = os.path.join(
                    new_dir, f"{new_sname}_cnvkit_output.tar.gz")

    def _rename_in_classif_subdirs(self, old_sname: str, new_sname: str) -> None:
        """
        Rename per-sample files (e.g. [old]_amplicon1_annotated_cycles.txt)
        inside the three flat classification subdirectories.
        """
        classif_subdirs = [
            f"{self.project_name}_annotated_cycles_files",
            f"{self.project_name}_classification_bed_files",
            f"{self.project_name}_SV_summaries",
        ]
        for subdir_name in classif_subdirs:
            subdir = os.path.join(self.classif_dir, subdir_name)
            if not os.path.isdir(subdir):
                continue
            for fname in os.listdir(subdir):
                if fname.startswith(old_sname):
                    os.rename(os.path.join(subdir, fname),
                              os.path.join(subdir, new_sname + fname[len(old_sname):]))

    def _renamed_value(self, val: str, is_feature_id: bool) -> str:
        """
        Apply the name map to one cell that holds a sample name (or a Feature
        ID built from one).  Returns val unchanged when no mapping applies.

        Feature IDs are matched with feature_id_belongs_to() rather than a
        bare "[old]_" prefix test, so renaming HCC827 in a cohort that also
        holds HCC827_res cannot rewrite the other sample's Feature IDs.
        """
        for old_sname, new_sname in self.name_map.items():
            if old_sname == new_sname:
                continue
            if is_feature_id:
                if feature_id_belongs_to(val, old_sname):
                    return new_sname + val[len(old_sname):]
            elif val == old_sname:
                return new_sname
        return val

    def _patch_classif_tsvs(self) -> None:
        """
        Apply all name_map renames to the sample-name columns of every merged
        TSV in consolidated_classification/, per SAMPLE_COLUMN_SPECS — the
        same table --exclude_samples filters on, so the two operations can
        never disagree about where a sample name lives.
        """
        # Group specs by file so each file is read/written only once
        file_specs: Dict[str, list] = defaultdict(list)
        for suffix, col, is_feature_id in SAMPLE_COLUMN_SPECS:
            fname = f"{self.project_name}{suffix}"
            file_specs[fname].append((col, is_feature_id))

        for fname, specs in file_specs.items():
            fpath = os.path.join(self.classif_dir, fname)
            if not os.path.isfile(fpath):
                continue
            # A file addressed by integer index is one AC writes without a
            # header (_ecDNA_context_calls.tsv); it has to be patched
            # positionally, since there are no field names to key on.
            if any(isinstance(col, int) for col, _ in specs):
                self._patch_headerless_tsv(fpath, specs)
            else:
                self._patch_headed_tsv(fpath, specs)

    def _patch_headed_tsv(self, fpath: str, specs: List[Tuple[object, bool]]) -> None:
        fname = os.path.basename(fpath)
        try:
            with open(fpath, "r", newline="") as fh:
                lines = fh.readlines()
        except OSError as e:
            print(f"  Warning: could not read {fname} for renaming: {e}")
            return

        if not lines:
            return

        reader = csv.DictReader(io.StringIO("".join(lines)), delimiter="\t")
        fieldnames = reader.fieldnames
        if not fieldnames:
            return
        rows = list(reader)

        for row in rows:
            for col, is_feature_id in specs:
                if col not in row:
                    continue
                row[col] = self._renamed_value(row[col], is_feature_id)

        try:
            with open(fpath, "w", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=fieldnames,
                                        delimiter="\t", extrasaction="ignore",
                                        lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            print(f"  Patched {fname}")
        except OSError as e:
            print(f"  Warning: could not write {fname} after renaming: {e}")

    def _patch_headerless_tsv(self, fpath: str,
                              specs: List[Tuple[object, bool]]) -> None:
        """
        Rename inside a headerless merged table by column index.

        Before 8.3.0 no headerless file was patched at all, so a --name_map
        run left _ecDNA_context_calls.tsv still carrying the old sample names
        in its Feature ID column while every other table had moved on.
        """
        fname = os.path.basename(fpath)
        try:
            with open(fpath, "r", newline="") as fh:
                lines = fh.readlines()
        except OSError as e:
            print(f"  Warning: could not read {fname} for renaming: {e}")
            return

        out_lines = []
        changed = False
        for line in lines:
            stripped = line.rstrip("\n")
            if not stripped:
                out_lines.append(line)
                continue
            fields = stripped.split("\t")
            for col, is_feature_id in specs:
                if not isinstance(col, int) or col >= len(fields):
                    continue
                new_val = self._renamed_value(fields[col], is_feature_id)
                if new_val != fields[col]:
                    fields[col] = new_val
                    changed = True
            out_lines.append("\t".join(fields) + "\n")

        if not changed:
            return

        try:
            with open(fpath, "w", newline="") as fh:
                fh.writelines(out_lines)
            print(f"  Patched {fname}")
        except OSError as e:
            print(f"  Warning: could not write {fname} after renaming: {e}")

    # ==================================================================
    # Stage 6 — run.json constructor
    # ==================================================================

    def _stage6_build_run_json(self) -> None:
        """
        Build results/run.json and results/aggregated_results.csv.

        For each feature row in self.run_json_groups:
          - Parse list-valued fields (Location, Oncogenes, All genes)
          - Re-resolve all stale file paths to new locations in results/
          - Apply sample name remapping if configured
          - Write the structured run.json
          - Write a flat aggregated_results.csv alongside
        """
        print("\n--- Stage 6: Building run.json ---")

        ref_genomes: set = set()
        processed = 0

        for skey, rows in self.run_json_groups.items():
            # enumerate (rather than looking the row back up by value) because
            # two feature rows in one sample can compare equal: list.index()
            # would then return the first match every time, rewriting that one
            # twice and leaving its twin without canonical column ordering.
            # It is also O(n) per row, i.e. O(n^2) per sample.
            for row_idx, row in enumerate(rows):
                processed += 1
                sname = str(row["Sample name"])  # guard against numeric sample names
                row["Sample name"] = sname
                rec = self.sample_registry.get(sname)

                # ── Parse list-valued fields ──────────────────────────────
                for col in LIST_COLUMNS:
                    if col in row:
                        row[col] = parse_list_field(row[col])
                    else:
                        row[col] = []

                # ── Reference genome consistency check ───────────────────
                ref = row.get("Reference version", NOT_PROVIDED)
                if not not_provided(ref):
                    ref_genomes.add(ref)
                    if len(ref_genomes) > 1:
                        self._abort(
                            f"Multiple reference genomes detected: {ref_genomes}. "
                            "AmpliconRepository only supports single-reference projects."
                        )

                # ── Amplicon number (integer coercion) ────────────────────
                try:
                    row["AA amplicon number"] = int(row["AA amplicon number"])
                except (ValueError, TypeError, KeyError):
                    pass

                # ── Numeric field coercions ───────────────────────────────
                for num_col in ("Complexity score", "Captured interval length",
                                "Feature median copy number",
                                "Feature maximum copy number"):
                    try:
                        row[num_col] = float(row[num_col])
                    except (ValueError, TypeError, KeyError):
                        pass

                # ── Path re-resolution ────────────────────────────────────
                self._resolve_paths(row, rec)

                # ── Sample name remapping ─────────────────────────────────
                if sname in self.name_map:
                    new_sname = self.name_map[sname]
                    feature_id = str(row.get("Feature ID", ""))
                    if feature_id.startswith(sname + "_"):
                        row["Feature ID"] = new_sname + feature_id[len(sname):]
                    row["Sample name"] = new_sname
                elif self.name_map:
                    print(f"  Warning: sample '{sname}' not found in name_map.")

                # ── Ensure canonical column order ─────────────────────────
                ordered = {}
                for col in RUN_JSON_COLUMNS:
                    ordered[col] = row.get(col, NOT_PROVIDED)
                rows[row_idx] = ordered  # `rows` is self.run_json_groups[skey]

                if processed % 100 == 0:
                    print(f"  Processed {processed} feature rows...")

        # Number samples by their final names, after remapping. Discovery order
        # can change when separate input tables become one consolidated table
        # on reaggregation; sorting JSON keys alone cannot fix those assignments.
        ordered_groups = sorted(self.run_json_groups.values(),
                                key=lambda rows: rows[0]["Sample name"])
        self.run_json_groups = {f"sample_{i}": rows
                                for i, rows in enumerate(ordered_groups, 1)}

        # ── Write run.json ────────────────────────────────────────────────
        run_json = {"runs": self.run_json_groups}
        regions = self._unknown_amp_mode_block()
        if regions is not None:
            run_json[UNKNOWN_AMP_MODE_KEY] = regions
        run_json_path = os.path.join(self.results_dir, "run.json")
        with open(run_json_path, "w") as fh:
            json.dump(run_json, fh, indent=2, sort_keys=True)
        print(f"  Wrote run.json  ({processed} feature rows, "
              f"{len(self.run_json_groups)} sample key(s))")

        # ── Write aggregated_results.csv ──────────────────────────────────
        # List fields rendered as Python repr strings e.g. ['EGFR', 'MYC'].
        # Columns are AGG_CSV_COLUMNS subset in spec order (no AA/cnvkit dir).
        # Rows sorted by: Sample name, AA amplicon number, Feature ID.
        all_flat_rows = [row for rows in self.run_json_groups.values() for row in rows]
        all_flat_rows.sort(key=lambda r: (
            str(r.get("Sample name", "")),
            int(r.get("AA amplicon number", 0)) if str(r.get("AA amplicon number", "")).isdigit() else 0,
            str(r.get("Feature ID", "")),
        ))
        csv_path = os.path.join(self.results_dir, "aggregated_results.csv")
        with open(csv_path, "w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(AGG_CSV_COLUMNS)
            for row in all_flat_rows:
                cells = []
                for col in AGG_CSV_COLUMNS:
                    v = row.get(col, NOT_PROVIDED)
                    cells.append(str(v) if isinstance(v, list) else
                                 ("" if v is None else str(v)))
                writer.writerow(cells)
        print(f"  Wrote aggregated_results.csv")

    # ------------------------------------------------------------------
    # Stage 6 helpers
    # ------------------------------------------------------------------

    def _unknown_amp_mode_block(self) -> Optional[dict]:
        """
        AC's adjacent unknown amplification mode regions, from the
        consolidated gene list and BED dir (already under final sample names,
        since deep rename runs before Stage 6).

        Returns None, and run.json leaves the key out, if the regions could
        not be worked out at all. A missing key then means "not known", the
        same as for an archive built before this existed. It never aborts
        the aggregation.
        """
        try:
            gene_list = os.path.join(self.classif_dir,
                                     f"{self.project_name}_gene_list.tsv")
            bed_dir = os.path.join(self.classif_dir,
                                   f"{self.project_name}_classification_bed_files")
            beds = ([os.path.join(bed_dir, f) for f in os.listdir(bed_dir)
                     if is_region_bed(f)] if os.path.isdir(bed_dir) else [])
            block = unknown_amp_mode_regions(
                [gene_list] if os.path.isfile(gene_list) else [], beds,
                (row for rows in self.run_json_groups.values() for row in rows),
                relative_to=self.results_dir)
        except Exception as exc:  # never fail an aggregation over this
            print(f"  Warning: could not read adjacent unknown amplification mode "
                  f"regions ({type(exc).__name__}: {exc}); run.json leaves them out.")
            return None
        rep = block["report"]
        print(f"  Adjacent unknown amplification mode regions: {rep['regions']} "
              f"({rep['regions_without_bed']} without a BED, "
              f"{len(rep['dropped_without_parent'])} dropped without an ecDNA/BFB parent)")
        for skipped in rep["gene_lists_skipped"] + rep["beds_skipped"]:
            print(f"  Warning: skipped {skipped['file']}: {skipped['error']}")
        return block

    def _resolve_paths(self, row: dict, rec: Optional[SampleRecord]) -> None:
        """
        Re-resolve all stale file path fields in a feature row dict.
        Modifies row in-place.  All resolved paths are expressed relative
        to self.results_dir.

        Uses the post-rename name (effective_sname) when constructing
        filenames, so that deep-renamed samples resolve correctly.
        """
        sname = row.get("Sample name", "")
        # After deep rename, files on disk carry the new name
        effective_sname = self.name_map.get(sname, sname)
        amp_num_raw = row.get("AA amplicon number")
        try:
            amp_num = int(amp_num_raw)
        except (ValueError, TypeError):
            amp_num = None

        # ── Feature BED file ─────────────────────────────────────────────
        # Resolve from consolidated_classification bed files dir.
        # If the stored basename still uses the old name, translate it.
        feat_bed_basename = os.path.basename(
            str(row.get("Feature BED file", "")))
        if effective_sname != sname and feat_bed_basename.startswith(sname):
            feat_bed_basename = effective_sname + feat_bed_basename[len(sname):]
        bed_files_dir = os.path.join(
            self.classif_dir,
            f"{self.project_name}_classification_bed_files")
        row["Feature BED file"] = self._resolve_from_dir(
            feat_bed_basename, bed_files_dir)
        # AC names a feature's BED after its Feature ID. Deep rename renames
        # the BED and patches the Feature ID, but the result table keeps AC's
        # original path, so reaggregating a renamed project's output finds
        # the old name in the path and no file under it. Fall back to the
        # name AC would have given it under the final sample name.
        if not_provided(row["Feature BED file"]):
            feature_id = str(row.get("Feature ID", ""))
            if effective_sname != sname and feature_id.startswith(sname + "_"):
                feature_id = effective_sname + feature_id[len(sname):]
            if feature_id and not not_provided(feature_id):
                row["Feature BED file"] = self._resolve_from_dir(
                    f"{feature_id}_intervals.bed", bed_files_dir)

        # ── CNV BED file ─────────────────────────────────────────────────
        # Always use the uncompressed copy placed by Stage 5.
        if rec and rec.cnv_bed_dest and os.path.isfile(rec.cnv_bed_dest):
            row["CNV BED file"] = relative_to_results(
                rec.cnv_bed_dest, self.results_dir)
        else:
            row["CNV BED file"] = NOT_PROVIDED

        # ── Graph PNG file ───────────────────────────────────────────────
        row["Graph PNG file"] = self._resolve_amplicon_file(
            rec, amp_num, "png", effective_sname)

        # ── Graph PDF file ───────────────────────────────────────────────
        row["Graph PDF file"] = self._resolve_amplicon_file(
            rec, amp_num, "pdf", effective_sname)

        # ── Cycles PNG file ──────────────────────────────────────────────
        row["Cycles PNG file"] = self._resolve_amplicon_file(
            rec, amp_num, "cycles_png", effective_sname)

        # ── Cycles PDF file ──────────────────────────────────────────────
        row["Cycles PDF file"] = self._resolve_amplicon_file(
            rec, amp_num, "cycles_pdf", effective_sname)

        # ── Cycles file ──────────────────────────────────────────────────
        row["Cycles file"] = self._resolve_amplicon_file(
            rec, amp_num, "cycles", effective_sname)

        # ── Graph file ───────────────────────────────────────────────────
        row["Graph file"] = self._resolve_amplicon_file(
            rec, amp_num, "graph", effective_sname)

        # ── Run metadata JSON ────────────────────────────────────────────
        row["Run metadata JSON"] = self._resolve_misc_path(
            rec, "run_metadata_json", effective_sname, "_run_metadata.json")

        # ── Sample metadata JSON ─────────────────────────────────────────
        row["Sample metadata JSON"] = self._resolve_misc_path(
            rec, "sample_metadata_json", effective_sname, "_sample_metadata.json")

        # ── Reconstruction tool ──────────────────────────────────────────
        row["Reconstruction tool"] = rec.reconstruction_tool if rec else NOT_PROVIDED

        # ── AA / AmpliconSuite-pipeline / AC versions ────────────────────
        row["AmpliconArchitect version"] = (
            rec.aa_version if rec and rec.aa_version else NOT_PROVIDED)
        row["AmpliconSuite-pipeline version"] = (
            rec.amplicon_suite_pipeline_version
            if rec and rec.amplicon_suite_pipeline_version else NOT_PROVIDED)
        row["AmpliconClassifier version"] = (
            rec.ac_version if rec and rec.ac_version else NOT_PROVIDED)

        # ── Reconstruction directory ─────────────────────────────────────
        if rec and rec.aa_dir_dest and os.path.isdir(rec.aa_dir_dest):
            row["Reconstruction directory"] = relative_to_results(
                rec.aa_dir_dest, self.results_dir)
        else:
            row["Reconstruction directory"] = NOT_PROVIDED

        # ── cnvkit directory ─────────────────────────────────────────────
        if rec and rec.cnvkit_tarball and os.path.isfile(rec.cnvkit_tarball):
            row["cnvkit directory"] = relative_to_results(
                rec.cnvkit_tarball, self.results_dir)
        else:
            row["cnvkit directory"] = NOT_PROVIDED

    def _resolve_from_dir(self, basename: str, search_dir: str) -> str:
        """
        Look for a file with the given basename inside search_dir.
        Returns a results-relative path, or NOT_PROVIDED.
        """
        if not basename or not_provided(basename):
            return NOT_PROVIDED
        candidate = os.path.join(search_dir, basename)
        if os.path.isfile(candidate):
            return relative_to_results(candidate, self.results_dir)
        return NOT_PROVIDED

    def _resolve_amplicon_file(self, rec: Optional[SampleRecord],
                                amp_num: Optional[int],
                                key: str, sname: str) -> str:
        """
        Resolve a per-amplicon file (pdf, png, cycles, graph, cycles_png,
        cycles_pdf) for a given amplicon number. Looks for the file inside
        rec.aa_dir_dest (the uncompressed reconstruction results dir), under
        the canonical filename Stage 5 renames everything to.
        Returns a results-relative path, or NOT_PROVIDED.
        """
        if rec is None or amp_num is None or not rec.aa_dir_dest:
            return NOT_PROVIDED
        ext = AMPLICON_FILE_EXT_MAP.get(key)
        if not ext:
            return NOT_PROVIDED
        path = os.path.join(rec.aa_dir_dest, f"{sname}_amplicon{amp_num}{ext}")
        if os.path.isfile(path):
            return relative_to_results(path, self.results_dir)
        return NOT_PROVIDED

    def _resolve_misc_path(self, rec: Optional[SampleRecord],
                            attr: str, sname: str, suffix: str) -> str:
        """
        Resolve a miscellaneous file (metadata JSON, etc.) that was copied
        into the sample dir by Stage 5.
        Falls back to checking the sample dir directly by expected filename.
        Returns a results-relative path, or NOT_PROVIDED.
        """
        if rec is None:
            return NOT_PROVIDED

        # Primary: use the path recorded on the SampleRecord
        src = getattr(rec, attr, None)
        if src and os.path.isfile(src):
            # File lives in the extraction tree; check if there's a copy in
            # the sample dir (placed by Stage 5 misc copy loop).
            sample_dir = os.path.join(self.samples_dir, sname)
            dest = os.path.join(sample_dir, f"{sname}{suffix}")
            if os.path.isfile(dest):
                return relative_to_results(dest, self.results_dir)
            # Fall back to the extraction tree path (unusual but safe)
            return relative_to_results(src, self.results_dir)

        return NOT_PROVIDED

    # ==================================================================
    # Finalise — create output archive and clean up
    # ==================================================================

    def _finalise(self) -> None:
        """
        Tar the entire results/ tree into [project_name].tar.gz and
        remove working directories (unless --no_cleanup).
        """
        print("\n--- Finalise: Creating output archive ---")
        output_archive = os.path.join(self.work_dir,
                                      f"{self.project_name}.tar.gz")
        print(f"  Writing: {output_archive}")
        make_tarball(self.results_dir, output_archive)
        output_bytes = os.path.getsize(output_archive)
        output_mb = output_bytes / (1024 * 1024)
        input_bytes = getattr(self, "_input_size_bytes", 0)
        print(f"  Output archive: {output_mb:.2f} MB")
        if input_bytes > 0:
            input_mb = input_bytes / (1024 * 1024)
            ratio = output_bytes / input_bytes
            print(f"  Size change: {input_mb:.2f} MB -> {output_mb:.2f} MB "
                  f"({ratio:.2f}x, {(1 - ratio) * 100:.1f}% reduction)")
        self._cleanup(failure=False)
        elapsed = time.perf_counter() - self._start_time
        minutes, seconds = divmod(elapsed, 60)
        if minutes >= 1:
            print(f"  Total time: {int(minutes)}m {seconds:.1f}s")
        else:
            print(f"  Total time: {elapsed:.1f}s")
        print(f"  Done.")
