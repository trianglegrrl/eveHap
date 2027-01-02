"""docs/thresholds.md (the README's Thresholds section until TASKS.md D7) lists every
threshold eveHap keeps as a constant, with its value (TASKS.md D6). Each numeric
module-level or class constant is either a threshold, with the text the page gives it, or named below as not one, with the
reason; a new constant fails until it is put in one or the other. Values written inline
and function defaults are not seen."""

from __future__ import annotations

import ast
import importlib
import math
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).parents[1]
SECTION = (ROOT / "docs" / "thresholds.md").read_text()

#: Numbers the page writes in words
WORDS = {1: "one", 2: "two", 3: "three"}
SUPERSCRIPTS = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")

#: Threshold constant -> (its value, the text the Thresholds section gives it). The text
#: is a format string filled with the value (or a function of it), so that changing the
#: value here without changing docs/thresholds.md fails; a text without a field states the value
#: in words, or only refers to it
THRESHOLDS: dict[str, tuple[Any, str | Callable[[Any], str]]] = {
    "adapters.alignments.MIN_BASE_QUALITY": (20, "| Q{} |"),
    "core.damage.MIN_MAPPING_QUALITY": (20, "| Q{} |"),
    "adapters.bam.DEFAULT_MIN_DEPTH": (1, "| {} read |"),
    "adapters.bam.MAX_RCRS_DIFFERENCE": (0.25, "| Over {:.0%} of the positions shown, once 200"),
    "adapters.bam.MIN_JUDGED_POSITIONS": (200, "once {} or more are shown |"),
    "adapters.contigs.MIN_ELONGATION": (10, "| {} to 16,568 bases |"),
    "adapters.vcf_calls.MIN_MAJOR_ALLELE_FRACTION": (0.9, "fixed at {}"),
    "adapters.consensus.UNANIMOUS": (1.0, "Below {}, one discordant read"),
    "adapters.consensus.ONE_DISCORDANT_READ_MIN_DEPTH": (4, "from {} reads up"),
    "core.profile.HETEROPLASMY_THRESHOLD": (0.1, "| {:.0%} |"),
    "core.mixed_sites.MIN_HETEROPLASMY_DEPTH": (10, "| {} reads and 3 reads |"),
    "core.mixed_sites.MIN_MINOR_ALLELE_READS": (3, "| 10 reads and {} reads |"),
    "core.mixed_sites.LOW_DEPTH": (10, "| fewer than {} reads |"),
    "core.minor_haplotype.MIN_MINOR_SITES": (3, "| {} minor alleles |"),
    "core.minor_haplotype.MIN_MINOR_SUPPORT": (3, "| {} and 75% of the minor alleles |"),
    "core.minor_haplotype.MIN_MINOR_SUPPORT_SHARE": (0.75, "| 3 and {:.0%} of the minor alleles |"),
    "adapters.bam_indel_regions.MIN_INDEL_SHARE": (0.15, "| {:.0%} and 2 reads |"),
    "adapters.bam_indel_regions.MIN_INDEL_READS": (2, "| 15% and {} reads |"),
    "adapters.bam_indel_regions.SINGLE_READ_DEPTH": (2, "1 read when depth is {} or less"),
    "adapters.bam_indel_regions.READ_ANCHOR": (5, "| {} bases |"),
    "adapters.bam_indel_regions.JOINED_REGION_GAP": (
        10,
        "| {} positions | Indel regions this close or closer are read as one while the joined"
        " region is no wider than 30 bases",
    ),
    "adapters.bam_indel_regions.MAX_REGION_WIDTH": (30, "| {} and 60 bases |"),
    "adapters.bam_indel_regions.JOINED_REGION_WIDTH": (60, "| 30 and {} bases |"),
    "adapters.bam_indels.MAX_SPELLED_INDELS": (6, "| {} indels |"),
    "adapters.bam_insertion_evidence.MAX_REPEAT_UNIT": (4, "| {} bases |"),
    "adapters.region_alleles.MATCH_SCORE": (2, "match {}, mismatch"),
    "adapters.region_alleles.MISMATCH_SCORE": (-1, "mismatch {}, gap"),
    "adapters.region_alleles.OPEN_GAP_SCORE": (-10, "gap {}, extension"),
    "adapters.region_alleles.EXTEND_GAP_SCORE": (-0.5, "extension {} |"),
    "adapters.region_alleles.MAX_GAPLESS_MISMATCHES": (3, "| {} mismatches |"),
    "core.tree_spellings.CLUSTER_REACH": (3, "| {} bases from an indel |"),
    "core.length_variants.UNIT_COST": (400, "| cost {} a repeat unit; 2000 and 2667 |"),
    "core.length_variants.UNSEEN_TRANSITION_COST": (2000, "a repeat unit; {} and 2667 |"),
    "core.length_variants.UNSEEN_COST": (2667, "a repeat unit; 2000 and {} |"),
    "core.length_variants.MOST_UNREAD": (2, "| {} unread bases, 18 inserted bases |"),
    "core.length_variants.MOST_INSERTED": (18, "| 2 unread bases, {} inserted bases |"),
    "core.length_variants.KEPT_WHOLE_FROM": (3, "| an insertion of {} bases kept whole |"),
    "core.unaligned.REACH": (12, "| {} bases either side, 64 spellings, 200 positions |"),
    "core.unaligned.MOST_SPELLINGS": (
        64,
        "| 12 bases either side, {} spellings, 200 positions |",
    ),
    "core.unaligned.WIDEST": (200, "| 12 bases either side, 64 spellings, {} positions |"),
    "adapters.vcf_callers.AF_SUM_TOLERANCE": (0.01, lambda v: f"| {1 + v:.2f} |"),
    "core.damage.DEFAULT_END_POSITIONS": (3, "| {} bases |"),
    "adapters.fasta_columns.FRAGMENT_END_MARGIN": (40, "| {} bases, 8 matching |"),
    "adapters.fasta_columns.MARGIN_SEED": (8, "| 40 bases, {} matching |"),
    "adapters.fasta.FRAGMENT_FRACTION": (0.5, "| under {:.0%} of the genome |"),
    "adapters.fasta_reading.MAX_RECORD_BASES": (10_000_000, "| {:,} bases |"),
    "adapters.fasta_reading.MAX_FILE_RECORDS": (1_000_000, "| {:,} records |"),
    "adapters.fasta_alignment.MAX_ALIGNED_CELLS": (300_000_000, "| {:,} cells |"),
    "adapters.fasta.FASTAAdapter.NAIVE_DIFF_THRESHOLD": (100, "| {} differences |"),
    "adapters.fasta_placement.COMPLETE_GENOME_SLACK": (
        50,
        lambda v: f"| {16_569 - v:,} bases or more |",
    ),
    "adapters.fasta_placement.ANCHOR_LENGTH": (20, "| {} bases, 10 anchors |"),
    "adapters.fasta_placement.MIN_ANCHORS": (10, "| 20 bases, {} anchors |"),
    "adapters.fasta_placement.INDEL_SLACK": (50, "within {} bases"),
    "adapters.fasta_placement.MIN_CHECKED_BASES": (50, "| {} bases, 0.5 per base |"),
    "adapters.fasta_placement.MIN_LOCAL_SCORE": (0.5, "| 50 bases, {} per base |"),
    "adapters.fasta_placement.LOCAL_MATCH_SCORE": (1, "| local match {}, mismatch"),
    "adapters.fasta_placement.LOCAL_MISMATCH_SCORE": (-1, "local match 1, mismatch {}, gap"),
    "adapters.fasta_placement.LOCAL_OPEN_GAP_SCORE": (-4, "mismatch -1, gap {}, extension"),
    "adapters.fasta_placement.LOCAL_EXTEND_GAP_SCORE": (-1, "gap -4, extension {} |"),
    "adapters.fasta_placement.MAX_JUDGED_BASES": (2000, "| {:,} bases; 2 and 3 genomes |"),
    "adapters.fasta_placement.MAX_JUDGED_LENGTH": (33_138, "2 genomes ({:,})"),
    "adapters.fasta_placement.MAX_UNANCHORED_LENGTH": (49_707, "3 genomes ({:,})"),
    "adapters.fasta_reference_coding.CODING_START": (577, "| positions {} to"),
    "adapters.fasta_reference_coding.CODING_END": (16_023, "to {:,} | The coding region"),
    "core.roots.MAX_REDUNDANT_FRACTION": (0.005, "| {:.1%} |"),
    "core.roots.MIN_ROOT_VOTES": (10, "| {} substitutions, 20% |"),
    "core.roots.MAX_CONTRARY_VOTE_SHARE": (0.2, "| 10 substitutions, {:.0%} |"),
    "core.mitoleaf_json.MAX_TREE_DEPTH": (300, "| {} levels, 100,000 nodes |"),
    "core.mitoleaf_json.MAX_TREE_NODES": (100_000, "| 300 levels, {:,} nodes |"),
    "core.classifier.MIN_INFORMATIVE_SITES": (20, "| {} sites |"),
    "core.scorer.KulczynskiScorer.DEFAULT_WEIGHT": (5.0, "| weight {:g} |"),
    "core.derived_weights.HEAVIEST_WEIGHT": (10.0, "| weight {:g}, weight 1 |"),
    "core.derived_weights.LIGHTEST_WEIGHT": (1.0, "| weight 10, weight {:g} |"),
    "core.classifier.WEIGHTS_MIN_READ_DEPTH": (5.0, "| mean read depth {:g}x |"),
    "core.backoff.TIE_TOLERANCE": (
        1e-9,
        lambda v: "| 10" + str(round(math.log10(v))).translate(SUPERSCRIPTS) + " |",
    ),
    "core.branch_evidence.MIN_BRANCH_SUPPORT": (1, "| {} site |"),
    "core.branch_evidence.TOLERATED_CONFLICTS": (1, "| {} conflict, 3 supports |"),
    "core.branch_evidence.MIN_SUPPORT_WITH_CONFLICT": (3, "| 1 conflict, {} supports |"),
    "core.complete_input.MIN_COMPLETE_COVERAGE": (
        0.99,
        "| {:.0%} of the genome, mean read depth 15x |",
    ),
    "core.complete_input.MIN_COMPLETE_READ_DEPTH": (
        15.0,
        "| 99% of the genome, mean read depth {:g}x |",
    ),
    "core.indel_events.TOLERATED_STATES_AGAINST": (1, "| {} base of an indel |"),
    "core.backoff.MIN_SUPPORT_BELOW_UNOBSERVED": (2, lambda v: f"needs {WORDS[v]} of its own"),
    "core.branch_evidence.STABLE_CONFLICT_BRANCHES": (10, "| fewer than {} branches |"),
    "core.branch_evidence.MIN_READS_FOR_DAMAGE_LIKE_SUPPORT": (
        2,
        lambda v: f"needs at least {WORDS[v]} reads",
    ),
    "core.branch_evidence.MAX_DAMAGE_LIKE_END_DISTANCE": (20, "within {} bases of a read end"),
    "core.backoff.MIN_ROOT_ANCESTRAL_SITES": (2, "| {} sites, 95% |"),
    "core.kept_sites.MIN_KEPT_SHARE": (0.95, "| 2 sites, {:.0%} |"),
    "core.backoff.MAX_ROOT_DIFFERENCES": (33, "| {} differences |"),
    "core.backoff.REFERENCE_FALLBACK_MAX_PRIVATE": (3, "| {} private variants |"),
    "core.root_damage.DAMAGE_SHARE": (0.8, "| {:.0%} |"),
    "core.reported.HIGH_QUALITY_SCORE": (0.9, "| score {} and 0.7 |"),
    "core.reported.MEDIUM_QUALITY_SCORE": (0.7, "| score 0.9 and {} |"),
    "core.reported.BACKED_OFF_MAX_CONFIDENCE": (0.899, "| {} |"),
    "core.reported.CONFIDENCE_PRINT_STEP": (0.001, "one printed step ({})"),
    "core.reported.HOTSPOT_BRANCHES": (20, "| {} branches |"),
    "core.reported.COVERAGE_FACTORS": (
        ((0.5, 1.0), (0.25, 0.7), (0.1, 0.5), (0.0, 0.3)),
        lambda v: "multiplied by "
        + ", ".join(f"{factor} at {share:.0%} or more" for share, factor in v[:-1])
        + f", {v[-1][1]} below",
    ),
    "core.reported.LOW_COVERAGE": (0.5, "| coverage below {:.0%} |"),
    "core.damage.ANCIENT_EXCESS": (0.03, "| {:.0%} |"),
    "core.damage.Z_95": (1.96, "z = {}"),
    "core.damage.MIN_TERMINAL_BASES": (50, "| {} bases |"),
    "core.damage.INTERIOR_OFFSET": (10, "| {} bases from both ends |"),
    "core.damage.DEFAULT_MAX_READS": (10_000, "| {:,} reads |"),
    "core.damage.ESTIMATE_POSITIONS": (5, "| {} positions |"),
    "core.library_fit.FIT_FLOOR": (0.03, "| {:.0%} and 10 bases |"),
    "core.library_fit.MIN_FIT_BASES": (10, "| 3% and {} bases |"),
    "adapters.array_coordinates.MIN_FIT_BASES": (20, "| {} bases | Single-base calls"),
    "adapters.array_coordinates.FIT_MARGIN": (0.10, lambda v: f"| {v * 100:.0f} points |"),
    "adapters.array_coordinates.MIN_MATCH": (0.80, "| {:.0%} | Below this share of bases"),
    "adapters.microarray.FIRST_SHIFTED_POSITION": (310, "| {} | First position the old"),
    "adapters.hsd_line.LONGEST_RUN": (9, "| {} positions | In an HSD line, a dash"),
}

#: Numeric constants that are not thresholds, and why
NOT_THRESHOLDS = {
    # A weights file someone gives (TASKS.md H12, docs/cli.md)
    "tree_weights.LAST_POSITION": "the length of the rCRS",
    "tree_weights.MAX_WEIGHTS_BYTES": "how much of a file is read",
    "tree_weights.SHOWN": "printing",
    "adapters.microarray.NAMES_SHOWN": "printing",
    "adapters.hsd_notes.SKIPPED_SHOWN": "printing",
    "adapters.hsd_notes.PLACEHOLDER": "the rCRS's position without a base, not a limit",
    "core.length_variants._NEVER": "the cost of a cell no alignment has reached, not a limit",
    "adapters.microarray.HEAD_LINES": "how much of a file is read to tell its format",
    # How numbers are printed (docs/outputs.md)
    "output.result.CONFIDENCE_DECIMALS": "printing",
    "core.reported.DEFAULT_TOP_N": "how many alternatives JSON output lists (--top-n)",
    "output.result.COVERAGE_DECIMALS": "printing",
    "output.result.DEPTH_DECIMALS": "printing",
    "output.result.DEPTH_DIGITS": "printing",
    "output.result._ONE_BYTE": "printing",
    "output.result._BMP_END": "printing",
    "adapters.contigs.CONTIGS_SHOWN": "printing",
    "adapters.vcf.CONTIGS_SHOWN_IN_ERRORS": "printing",
    "adapters.samples.SAMPLES_SHOWN_IN_ERRORS": "printing",
    "core.roots.DIFFERENCES_SHOWN": "printing",
    "notice.SHORT_COMMIT": "printing",
    # Facts, file formats and codes, not choices
    "reference_fasta.LONGEST_RCRS": "CircularMapper's elongation is shorter than the genome",
    "core.profile.MTDNA_LENGTH": "the length of rCRS",
    "adapters.vcf_text.VCF_FIXED_COLUMNS": "the VCF format",
    "adapters.vcf_text.GZIP_FLAGS_AT": "the gzip format",
    "adapters.vcf_text.GZIP_EXTRA_FLAG": "the gzip format",
    "adapters.vcf_text.GZIP_EXTRA_AT": "the gzip format",
    "adapters.vcf_text.GZIP_HEAD_BYTES": "how much of a file is read to tell its compression",
    "adapters.vcf_text.LINE_LIMIT": "how long a line is read to say what is wrong with a VCF",
    "adapters.vcf_records.GZIP_CHECK_BYTES": "how much is read to name a gzip fault; no result",
    "adapters.vcf_records.PIECE_BYTES": "how much of it is read at a time",
    "adapters.vcf_records.GZIP_END_ZEROS": "the gzip format",
    "adapters.vcf_cells.FORMAT_COLUMN": "the VCF format",
    "adapters.vcf_text.VCF_REQUIRED_COLUMNS": "the VCF format",
    "adapters.vcf_text.GT_ALLELE_MAX": "the VCF format",
    "adapters.vcf_text.GT_ALLELE_WRAP": "the VCF format",
    "adapters.vcf_callers.MUTSERVE_TWO_ALT_ALLELES": "mutserve's format",
    "adapters.hsd.MIN_HSD_COLUMNS": "the HSD format",
    "formats.HSD_POLYS_FROM": "the HSD format",
    "adapters.bam._CIGAR_INS": "the SAM format",
    "adapters.bam_indels.DELETION": "an index",
    "adapters.bam._NO_READ": "a sentinel",
    "adapters.bam_indels.NO_READ": "a sentinel",
    "adapters.htslib_quiet.HTSLIB_SILENT": "an htslib log level",
    "exit_codes.EXIT_OK": "an exit code",
    "exit_codes.EXIT_INPUT_FAILED": "an exit code",
    "exit_codes.EXIT_USAGE": "an exit code",
    "exit_codes.EXIT_REFERENCE_DATA": "an exit code",
    "exit_codes.EXIT_INTERRUPTED": "an exit code",
    "exit_codes.EXIT_BROKEN_PIPE": "an exit code",
    "output.output_path.PERMISSION_BITS": "file modes",
    "output.output_path.NEW_FILE_MODE": "file modes",
    # Where a FASTA alignment is cut into pieces: speed and memory. Not proved never to
    # change a result: the pieces score as the whole on the tested sets (F1)
    "adapters.fasta_alignment.SPLIT_SPACING": "alignment pieces",
    "adapters.fasta_alignment.CUT_RUN": "alignment pieces",
    "adapters.fasta_alignment.UNGAPPED_MAX_MISMATCHES": "follows from the alignment scores",
    "adapters.fasta_alignment.GENOME_COPIES": "alignment pieces",
    # How much is read at a time: speed and memory, never a result
    "adapters.vcf_calls.GENOTYPE_CALLS_KEPT": "how many worked answers are remembered",
    "adapters.hsd.RANGES_KEPT": "how many range columns are remembered as read",
    "adapters.vcf_records.ALT_NOTES_KEPT": "how many worked answers are remembered",
    "adapters.fasta_reading.READ_CHUNK": "chunk size",
    "adapters.vcf.SAMPLES_PER_PASS": "chunk size",
    "workers.UNITS_AHEAD_PER_WORKER": "how much work is queued ahead",
    # A worker whose parent was killed (TASKS.md R30): neither decides a call
    "worker_parent.LOOK_EVERY_S": "how often an orphaned worker looks for its new parent",
    "worker_parent.ORPHAN_EXIT": "an orphaned worker's exit status, which nothing reads",
    "worker_run.UNIT_RECORDS": "chunk size",
    "worker_run.UNIT_BASES": "chunk size",
    "worker_run.UNITS_PER_WORKER": "how finely a file is cut for the workers",
    "output.provenance._CHUNK": "chunk size",
    "formats.SNIFF_BYTES": "format detection: how much is read to tell the format",
    "formats.SNIFF_LINES": "format detection: how much is read to tell the format",
    # evehap download: network safeguards (E2), not results
    "download_pins.BYTES_PER_MB": "download",
    "downloads.DOWNLOAD_TIMEOUT": "download",
    "download_pins.READ_CHUNK_BYTES": "download",
    "downloads.DOWNLOAD_DEADLINE": "download",
    "downloads.STALE_PART_SECONDS": "download",
    "download_pins.MAX_TREE_JSON_BYTES": "download",
    "download_pins.MAX_MOTIFS_JSON_BYTES": "download",
    "download_pins.MAX_CSV_BYTES": "download",
    "tree_fetch.MAX_URL_BYTES": "download",
    "tree_fetch.MAX_COMMIT_REPLY": "download",
    "tree_fetch.ARCHIVE_COMPRESSIONS": "download: zipfile's codes for stored and deflated",
    "tree_store.MAX_MANIFEST_BYTES": "how much of a tree's manifest is read",
    "tree_store.SHORT_COMMIT": "naming a downloaded mitoLeaf tree by its commit",
}


def _is_number(value: object) -> bool:
    if isinstance(value, tuple):
        return bool(value) and all(_is_number(item) for item in value)
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _constant_names(body: list[ast.stmt]) -> list[str]:
    """The upper-case names ``body`` assigns."""
    names = []
    for node in body:
        targets = node.targets if isinstance(node, ast.Assign) else []
        if isinstance(node, ast.AnnAssign) and node.value is not None:
            targets = [node.target]
        names += [t.id for t in targets if isinstance(t, ast.Name) and t.id.lstrip("_").isupper()]
    return names


def _value(name: str) -> object:
    """The value of ``module.NAME`` or ``module.Class.NAME`` below ``evehap``."""
    module, _, rest = name.partition(".")
    parts = rest.split(".")
    package = ROOT / "evehap"
    while parts and (package / module.replace(".", "/") / f"{parts[0]}.py").exists():
        module = f"{module}.{parts.pop(0)}"
    value: object = importlib.import_module(f"evehap.{module}")
    for part in parts:
        value = getattr(value, part)
    return value


def _numeric_constants() -> list[str]:
    """Every module-level or class constant of the evehap package whose value is a
    number or a tuple of numbers, as ``module.NAME`` or ``module.Class.NAME`` below
    ``evehap``."""
    found = []
    package = ROOT / "evehap"
    for path in sorted(package.rglob("*.py")):
        module = ".".join(path.relative_to(package).with_suffix("").parts)
        body = ast.parse(path.read_text()).body
        names = [f"{module}.{name}" for name in _constant_names(body)]
        for node in body:
            if isinstance(node, ast.ClassDef):
                names += [f"{module}.{node.name}.{n}" for n in _constant_names(node.body)]
        found += [name for name in names if _is_number(_value(name))]
    return found


def test_every_numeric_constant_is_a_threshold_or_named_as_not_one() -> None:
    unsorted = set(_numeric_constants()) - set(THRESHOLDS) - set(NOT_THRESHOLDS)
    assert not unsorted, f"say in docs/thresholds.md or NOT_THRESHOLDS: {sorted(unsorted)}"


def test_no_listed_constant_is_gone() -> None:
    assert set(THRESHOLDS) | set(NOT_THRESHOLDS) <= set(_numeric_constants())


@pytest.mark.parametrize("name", sorted(THRESHOLDS))
def test_the_thresholds_section_gives_the_value_the_program_uses(name: str) -> None:
    value, template = THRESHOLDS[name]
    assert _value(name) == value
    text = template(value) if callable(template) else template.format(value)
    assert text in SECTION, f"{name} = {value}: no {text!r} in docs/thresholds.md"
