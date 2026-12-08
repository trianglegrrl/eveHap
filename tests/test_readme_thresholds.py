"""The README's Thresholds section lists every threshold eveHap keeps as a constant, with
its value (TASKS.md D6). Each numeric module-level or class constant is either a
threshold, with the text the README gives it, or named below as not one, with the
reason; a new constant fails until it is put in one or the other. Values written inline
and function defaults are not seen."""

from __future__ import annotations

import ast
import importlib
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[1]
README = (ROOT / "README.md").read_text()
SECTION = README[README.index("## Thresholds\n") : README.index("\n## Reference sequences")]

#: Threshold constant -> (its value, the text the Thresholds section gives it)
THRESHOLDS: dict[str, tuple[object, str]] = {
    "adapters.alignments.MIN_BASE_QUALITY": (20, "| Q20 |"),
    "core.damage.MIN_MAPPING_QUALITY": (20, "| Q20 |"),
    "adapters.bam.DEFAULT_MIN_DEPTH": (1, "| 1 read |"),
    "adapters.vcf_calls.MIN_MAJOR_ALLELE_FRACTION": (0.9, "fixed at 0.9"),
    "adapters.consensus.UNANIMOUS": (1.0, "Below 1.0, one discordant read"),
    "adapters.consensus.ONE_DISCORDANT_READ_MIN_DEPTH": (4, "from 4 reads up"),
    "core.profile.HETEROPLASMY_THRESHOLD": (0.1, "| 10% |"),
    "core.mixed_sites.MIN_HETEROPLASMY_DEPTH": (10, "| 10 reads and 3 reads |"),
    "core.mixed_sites.MIN_MINOR_ALLELE_READS": (3, "| 10 reads and 3 reads |"),
    "core.mixed_sites.LOW_DEPTH": (10, "| fewer than 10 reads |"),
    "adapters.bam_indels.MIN_INDEL_SHARE": (0.15, "| 15% and 2 reads |"),
    "adapters.bam_indels.MIN_INDEL_READS": (2, "| 15% and 2 reads |"),
    "adapters.bam_indels.SINGLE_READ_DEPTH": (2, "1 read when depth is 2 or less"),
    "adapters.bam_indels.READ_ANCHOR": (5, "| 5 bases |"),
    "adapters.bam_indels.JOINED_REGION_GAP": (10, "| 10 positions |"),
    "adapters.bam_indels.MAX_REGION_WIDTH": (30, "| 30 and 60 bases |"),
    "adapters.bam_indels.JOINED_REGION_WIDTH": (60, "| 30 and 60 bases |"),
    "adapters.bam_indels.MAX_SPELLED_INDELS": (6, "| 6 indels |"),
    "adapters.bam_insertion_evidence.MAX_REPEAT_UNIT": (4, "| 4 bases |"),
    "adapters.region_alleles.MATCH_SCORE": (2, "match 2, mismatch -1, gap -10, extension -0.5"),
    "adapters.region_alleles.MISMATCH_SCORE": (-1, "match 2, mismatch -1"),
    "adapters.region_alleles.OPEN_GAP_SCORE": (-10, "gap -10"),
    "adapters.region_alleles.EXTEND_GAP_SCORE": (-0.5, "extension -0.5"),
    "adapters.region_alleles.MAX_GAPLESS_MISMATCHES": (3, "| 3 mismatches |"),
    "core.tree_spellings.CLUSTER_REACH": (3, "| 3 bases from an indel |"),
    "adapters.vcf_callers.AF_SUM_TOLERANCE": (0.01, "| 1.01 |"),
    "core.damage.DEFAULT_END_POSITIONS": (3, "| 3 bases |"),
    "adapters.fasta.FRAGMENT_END_MARGIN": (40, "| 40 bases, 8 matching |"),
    "adapters.fasta.MARGIN_SEED": (8, "| 40 bases, 8 matching |"),
    "adapters.fasta.FRAGMENT_FRACTION": (0.5, "| half the genome |"),
    "adapters.fasta.MAX_RECORD_BASES": (10_000_000, "| 10,000,000 bases |"),
    "adapters.fasta_placement.COMPLETE_GENOME_SLACK": (50, "| 16,569 ± 50 bases |"),
    "adapters.fasta_placement.ANCHOR_LENGTH": (20, "| 20 bases, 10 anchors |"),
    "adapters.fasta_placement.MIN_ANCHORS": (10, "| 20 bases, 10 anchors |"),
    "adapters.fasta_placement.INDEL_SLACK": (50, "within 50 bases"),
    "adapters.fasta_placement.MIN_CHECKED_BASES": (50, "| 50 bases, 0.5 per base |"),
    "adapters.fasta_placement.MIN_LOCAL_SCORE": (0.5, "| 50 bases, 0.5 per base |"),
    "adapters.fasta_placement.MAX_JUDGED_BASES": (2000, "| 2,000 bases; 2 and 3 genomes |"),
    "adapters.fasta_placement.MAX_JUDGED_LENGTH": (33_138, "| 2,000 bases; 2 and 3 genomes |"),
    "adapters.fasta_placement.MAX_UNANCHORED_LENGTH": (
        49_707,
        "| 2,000 bases; 2 and 3 genomes |",
    ),
    "core.roots.MAX_REDUNDANT_FRACTION": (0.005, "| 0.5% |"),
    "core.mitoleaf_json.MAX_TREE_DEPTH": (300, "| 300 levels, 100,000 nodes |"),
    "core.mitoleaf_json.MAX_TREE_NODES": (100_000, "| 300 levels, 100,000 nodes |"),
    "core.classifier.MIN_INFORMATIVE_SITES": (20, "| 20 sites |"),
    "core.backoff.TIE_TOLERANCE": (1e-9, "| 10⁻⁹ |"),
    "core.backoff.MIN_BRANCH_SUPPORT": (1, "| 1 site |"),
    "core.backoff.TOLERATED_CONFLICTS": (1, "| 1 conflict, 3 supports |"),
    "core.backoff.MIN_SUPPORT_WITH_CONFLICT": (3, "| 1 conflict, 3 supports |"),
    "core.backoff.MIN_SUPPORT_BELOW_UNOBSERVED": (2, "needs two of its own"),
    "core.backoff.STABLE_CONFLICT_BRANCHES": (10, "| fewer than 10 branches |"),
    "core.backoff.MIN_READS_FOR_DAMAGE_LIKE_SUPPORT": (2, "needs at least two reads"),
    "core.backoff.MAX_DAMAGE_LIKE_END_DISTANCE": (20, "within 20 bases of a read end"),
    "core.backoff.MIN_ROOT_ANCESTRAL_SITES": (2, "| 2 sites, 95% |"),
    "core.backoff.MIN_KEPT_SHARE": (0.95, "| 2 sites, 95% |"),
    "core.backoff.MAX_ROOT_DIFFERENCES": (33, "| 33 differences |"),
    "core.root_damage.DAMAGE_SHARE": (0.8, "| 80% |"),
    "core.reported.HIGH_QUALITY_SCORE": (0.9, "| score 0.9 and 0.7 |"),
    "core.reported.MEDIUM_QUALITY_SCORE": (0.7, "| score 0.9 and 0.7 |"),
    "core.reported.BACKED_OFF_MAX_CONFIDENCE": (0.899, "| 0.899 |"),
    "core.reported.CONFIDENCE_PRINT_STEP": (0.001, "| 0.899 |"),
    "core.reported.HOTSPOT_BRANCHES": (20, "| 20 branches |"),
    "core.reported.COVERAGE_FACTORS": (
        ((0.5, 1.0), (0.25, 0.7), (0.1, 0.5), (0.0, 0.3)),
        "multiplied by 1.0 at 50% or more, 0.7 at 25% or more, 0.5 at 10% or more, 0.3 below",
    ),
    "core.reported.LOW_COVERAGE": (0.5, "| coverage below 50% |"),
    "core.scorer.KulczynskiScorer.DEFAULT_WEIGHT": (5.0, "| weight 5 |"),
    "adapters.fasta.FASTAAdapter.NAIVE_DIFF_THRESHOLD": (100, "| 100 differences |"),
    "core.damage.ANCIENT_EXCESS": (0.03, "| 3% |"),
    "core.damage.Z_95": (1.96, "95% interval"),
    "core.damage.MIN_TERMINAL_BASES": (50, "| 50 bases |"),
    "core.damage.INTERIOR_OFFSET": (10, "| 10 bases from both ends |"),
    "core.damage.DEFAULT_MAX_READS": (10_000, "| 10,000 reads |"),
    "core.damage.ESTIMATE_POSITIONS": (5, "| 5 positions |"),
    "core.library_fit.FIT_FLOOR": (0.03, "| 3% and 10 bases |"),
    "core.library_fit.MIN_FIT_BASES": (10, "| 3% and 10 bases |"),
}

#: Numeric constants that are not thresholds, and why
NOT_THRESHOLDS = {
    # How numbers are printed (README: Output Formats)
    "output.result.CONFIDENCE_DECIMALS": "printing",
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
    "core.profile.MTDNA_LENGTH": "the length of rCRS",
    "adapters.vcf_text.VCF_FIXED_COLUMNS": "the VCF format",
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
    # How much is read at a time: speed and memory, never a result
    "adapters.fasta.READ_CHUNK": "chunk size",
    "adapters.vcf.SAMPLES_PER_PASS": "chunk size",
    "output.provenance._CHUNK": "chunk size",
    "formats.SNIFF_BYTES": "format detection: how much is read to tell the format",
    "formats.SNIFF_LINES": "format detection: how much is read to tell the format",
    # evehap download: network safeguards (E2), not results
    "downloads.BYTES_PER_MB": "download",
    "downloads.DOWNLOAD_TIMEOUT": "download",
    "downloads.METADATA_TIMEOUT": "download",
    "downloads.METADATA_DEADLINE": "download",
    "downloads.READ_CHUNK_BYTES": "download",
    "downloads.DOWNLOAD_DEADLINE": "download",
    "downloads.STALE_PART_SECONDS": "download",
    "downloads.MAX_FASTA_BYTES": "download",
    "downloads.MAX_TREE_JSON_BYTES": "download",
    "downloads.MAX_MOTIFS_JSON_BYTES": "download",
    "downloads.MAX_CSV_BYTES": "download",
    # Not reachable from the command line
    "core.pruning.EXCELLENT_SCORE": "pruned scoring, which classify does not use",
    "core.pruning.MIN_SCORED_BEFORE_STOP": "pruned scoring, which classify does not use",
    "adapters.bam.ESTIMATE_QUALITY": "adaptive quality, off and not an option",
    "adapters.bam.ADAPTIVE_THRESHOLDS": "adaptive quality, off and not an option",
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
    assert not unsorted, f"say in the README's Thresholds or NOT_THRESHOLDS: {sorted(unsorted)}"


def test_no_listed_constant_is_gone() -> None:
    assert set(THRESHOLDS) | set(NOT_THRESHOLDS) <= set(_numeric_constants())


@pytest.mark.parametrize("name", sorted(THRESHOLDS))
def test_the_thresholds_section_gives_the_value_the_program_uses(name: str) -> None:
    value, text = THRESHOLDS[name]
    assert _value(name) == value
    assert text in SECTION, f"{name} = {value}: no {text!r} in the README's Thresholds"
