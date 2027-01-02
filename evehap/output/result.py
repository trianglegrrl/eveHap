"""Result data structures for eveHap."""

import math
import re
from collections.abc import Callable
from dataclasses import dataclass, field
from decimal import ROUND_FLOOR, Decimal, localcontext
from typing import TYPE_CHECKING, Any

from evehap.core.unprintable import is_unprintable
from evehap.output.provenance import PROVENANCE_COLUMNS, Provenance

if TYPE_CHECKING:
    from evehap.core.minor_haplotype import MixedSite
    from evehap.core.phylotree import Mutation


# The codes a mixed site raises: reads or a genotype that show a mixture, or an ambiguity
# code written in the input (FASTA, HSD)
HETEROPLASMY = "HETEROPLASMY"
AMBIGUOUS_BASE = "AMBIGUOUS_BASE"

# QC warning codes and messages
QC_WARNINGS = {
    "LOW_COVERAGE": "Coverage below 50% - the score is scaled down",
    "LOW_DEPTH": (
        "Mean read depth over the observed positions below 10x - single reads may be "
        "errors; low_depth_positions counts the positions read by fewer than 10 reads"
    ),
    HETEROPLASMY: (
        "Sites where the reads disagree or a genotype has two alleles: a site not called "
        "was left out of classification, a called one with a minor allele was scored on "
        "its major allele. For reads, only sites at least 10 reads deep with at least 3 "
        "reads of the minor allele count (mixed_sites; shallower sites not called are "
        "unresolved_mixed_sites)"
    ),
    AMBIGUOUS_BASE: (
        "Ambiguity codes (R, Y and the other two- and three-base codes) in the sequence "
        "were left out of classification"
    ),
    "HOTSPOT_VARIANT": (
        "Polys at recurrent hotspots (Haplogrep's list: 309.1C, 315.1C, 16519C and others) "
        "were left out of classification"
    ),
    "NO_DATA": "No mtDNA position observed - no haplogroup called",
    "NO_CALLED_RECORDS": (
        "The VCF has no called mtDNA record (with --callable-bed, none in the BED) - no "
        "haplogroup called. A sample identical to rCRS produces the same file; supply an "
        "all-sites VCF or gVCF to call it (a callable-regions BED does not: it says where "
        "calls can be trusted, not that the sample was sequenced)"
    ),
    "NO_MATCH": "No haplogroup in the tree matched the observed positions - no haplogroup called",
    "OUT_OF_RANGE_RECORDS": "VCF records outside rCRS positions 1-16569 were skipped",
    "REVERSE_COMPLEMENTED": (
        "The FASTA record is the reverse complement of the genome; it was read turned"
    ),
    "CODING_REGION_IS_REFERENCE": (
        "Every position of the FASTA record's coding region (577-16023) was read and is "
        "the reference's (rCRS), with no base inserted or deleted. Nothing about the call "
        "is changed: it is right for the sequence as written. Such a record is more often "
        "a copy of the reference, a consensus filled in from the reference, or a "
        "control-region sequence padded with it, than a genome of the reference's own "
        "haplogroup (H2a2a1), which it may still be: check how the sequence was made "
        "before relying on the call"
    ),
    "ROTATED": (
        "The FASTA record starts elsewhere than rCRS position 1 and runs past 16569; it "
        "was read around the origin"
    ),
    "FRAGMENT_ENDS_ONLY": (
        "No base of the FASTA record was far enough from its ends to be read: a "
        "fragment's ends are not read up to the first 40 bases in a row aligned without "
        "a gap (their alignment is uncertain), so nothing was left to classify"
    ),
    "BACKED_OFF": (
        "The best-scoring haplogroup's own defining sites were not observed (or were tied "
        "with other branches); the call is the deepest ancestor the data supports"
    ),
    "HSD_NO_RANGE": (
        "The HSD line gives no range: only its listed polymorphisms are read as observed"
    ),
    "HSD_LOWER_CASE": (
        "A lower-case base in the HSD line was read by eveHap's default: unclear and not "
        "scored unless it is a transversion; --notation phylotree or empop reads one way"
    ),
    "HSD_CAPITAL_D": (
        "A capital D in the HSD line was read as a deletion; ISFG and EMPOP mean A, G or T "
        "by it; --notation phylotree or empop reads one way"
    ),
    "HSD_TWO_BASES": (
        "Two different tokens at one position of the HSD line were both kept: a state the "
        "called haplogroup expects counts for it; any other is listed as private, unless it "
        "is the rCRS base or an excluded hotspot"
    ),
    "HSD_UNALIGNED_INDEL": (
        "An insertion or deletion of the HSD line is written another way than the tree "
        "writes the same bases; the line is not re-aligned, so a mutation of the tree may "
        "go unmatched and the call be shallower"
    ),
    "HSD_SKIPPED_POLYS": (
        "HSD polymorphisms that could not be read, or lie outside 1-16569, were skipped"
    ),
    "POOLED_SAMPLES": (
        "The BAM/CRAM read groups name several samples: their reads were classified "
        "together as one, named after the file"
    ),
    "SAMPLE_NAME_IS_FILE_NAME": (
        "The BAM/CRAM read groups' sample name (SM) is a file name: it ends, in any case, "
        "in .fastq or .fq (alone or with .gz, .bz2 or .zst), .bam, .sam or .cram. sample_id "
        "is that name, as the file gives it; to report the sample, set SM in the read groups "
        "(samtools addreplacerg) and classify again, or rename sample_id in the output"
    ),
    "ARRAY_SKIPPED_ROWS": (
        "Array rows on the mtDNA chromosome whose position is not a number or lies outside "
        "1-16569 were skipped (stderr says how many)"
    ),
    "ARRAY_HALF_CALLS": (
        "Array genotypes with one base and one missing allele (A-, AN, G and 0) were read as "
        "the one base (stderr says how many)"
    ),
    "ARRAY_COORDINATES_SHIFTED": (
        "The array export's mtDNA positions fit another sequence than rCRS (the Yoruba "
        "sequence of hg18 and hg19 chrM, in older exports) and were moved to rCRS (stderr "
        "names the table and the share of bases that match rCRS under each)"
    ),
    "ARRAY_COORDINATES_UNKNOWN": (
        "The array export has too few mtDNA bases to tell whether its positions are on rCRS "
        "or the Yoruba sequence, and some lie at 310 or above, where the two differ: they "
        "were read as rCRS"
    ),
    "ARRAY_REFERENCE_MISMATCH": (
        "Fewer than 80% of the array export's mtDNA bases match rCRS under any known "
        "coordinate table: its positions or alleles may be on another reference or strand"
    ),
    "TOO_FEW_SITES": "Too few informative tree positions observed - no haplogroup called",
    "UNWEIGHTED_LOW_DEPTH": (
        "Reads with a mean depth below 5x on a mitoLeaf tree: scored with every mutation "
        "weighing the same, not with the weights derived from the tree; weights_sha256 is "
        "empty on this row. A row no score decided (TOO_FEW_SITES, no data) does not "
        "carry it"
    ),
    "LOW_DEPTH_WEIGHTS": (
        "Reads with a mean depth below 5x on the rsrs tree: scored with Haplogrep's weights "
        "file as it is distributed (weights-rsrs.txt), not with the weights that follow "
        "the tree's branch counts; weights_sha256 on this row is that file's. A row no "
        "score decided (TOO_FEW_SITES, no data) does not carry it"
    ),
    "ROOT_ASSUMED": (
        "The tree has no node equal to the RSRS, so it was rooted at its top node; "
        "ancestors and back-off follow the file's own rooting"
    ),
    "LIBRARY_MISMATCH": (
        "With --damage-filter: the read-end damage fits the other library type than "
        "--library-type (see evehap damage); the filter used --library-type as given"
    ),
    "ROOT_TOO_DISTANT": (
        "The sample is on neither branch just below the root, but differs from the root, "
        "for the share of the genome it shows, at more sites than any branch of the tree "
        "changes: it is unlike any lineage the "
        "tree knows (an outgroup or archaic sequence, another species, a mixture) - no "
        "haplogroup called"
    ),
    "DAMAGE_SUSPECTED": (
        "Refused as too far from the root (ROOT_TOO_DISTANT), but at least 80% of the "
        "read sample's differences from the root are C>T or G>A, the changes ancient-DNA "
        "damage makes, and the run did not use --damage-filter: rerun with --damage-filter "
        "(and the matching --library-type)"
    ),
    "ROOT_PARTLY_SHOWN": (
        "The call is the root, but only some of the sites that confirm it (sites of the "
        "branches just below it that their descendants keep) were observed: its score "
        "and quality are capped below high, as for a backed-off call"
    ),
    "REFERENCE_HAPLOGROUP_FALLBACK": (
        "The sample is the reference (rCRS) but for at most three private variants "
        "(extra_mutations), so the call is the reference's own haplogroup (H2a2a1), which "
        "expects no mutation: the best-scoring haplogroup and every ancestor of it were "
        "unsupported, and the reference's haplogroup passed the back-off's tests. Its "
        "score is about a half and its quality is never high; best_haplogroups names the "
        "haplogroups that ranked first. It means the input shows almost nothing but the "
        "reference: true of a sample near rCRS, and also of a partial sequence filled in "
        "with rCRS or a variant-only VCF of a few regions, which should be given "
        "--callable-bed so that only the positions it covers are read"
    ),
    "NO_SUPPORTED_NODE": (
        "No haplogroup on the best-scoring path has an observed defining site, or the "
        "path reached the root and it is not confirmed (fewer than two sites of a branch "
        "just below it, among those the branch's descendants keep, were observed in the "
        "root's state) - no haplogroup called"
    ),
}

#: Decimals a confidence is printed with in every format and rounded to before it is
#: labelled (TASKS.md G13; ``format_confidence``, ``evehap.core.reported``)
CONFIDENCE_DECIMALS = 3

#: Decimals a coverage is printed with in every format (``format_coverage``). A coverage
#: is k / 16,569 for a whole number of positions k, 6.0e-5 apart: five decimals (a step
#: of 1e-5) print every k differently, so 16,568 positions (0.99994) never read as 1,
#: one (0.00006) never as 0, and none below the LOW_COVERAGE threshold (0.5) at it. Four
#: (a step of 1.7 positions) printed 8,284 positions, under 0.5 and warned of, as 0.5000.
COVERAGE_DECIMALS = 5
#: Decimals a mean read depth is printed with in every format, rounded down
#: (``format_depth``). A mean has no lattice as a coverage has, so rounding to nearest
#: could print a mean just under the LOW_DEPTH threshold (10) as 10.00; rounded down it
#: never reaches it. Two decimals: a mean of whole read counts per position, so 0.01x
#: is finer than any QC decision made on it.
DEPTH_DECIMALS = 2
#: Significant digits ``format_depth`` rounds with: the largest float has 309 digits
#: before the point, and the default 28 made quantize raise for a depth of 1e29 or more
DEPTH_DIGITS = 309 + DEPTH_DECIMALS

# Haplogroup reported when no call can be made
NO_CALL = "NA"

# Row status (TASKS.md B6): the sample was classified (a no-call too), or could not be
# read or classified (the row's ``error`` says why)
STATUS_OK = "ok"
STATUS_ERROR = "error"

# What kind of call a row is (TASKS.md G2): a best-scoring node, an ancestor the back-off
# settled on (BACKED_OFF), or no haplogroup
CALL_CALLED = "called"
CALL_ANCESTOR = "resolved_to_ancestor"
CALL_NO_CALL = "no_call"


@dataclass(frozen=True)
class CallEvidence:
    """The states that define a call, and how the sample bears on them (TASKS.md G2).

    The path is what the call differs from the root at, net of changes reverted on the
    way (back mutations); the branch is the call's own (the states it changes from its
    parent). A state is supporting when observed as the
    call expects, conflicting when observed otherwise; a damage-like observation against
    it on few reads counts as not observed, as the back-off counts it.
    """

    path_sites: int
    path_observed: int
    path_supporting: int
    path_conflicting: int
    branch_sites: int
    branch_observed: int
    branch_supporting: int
    branch_conflicting: int


#: The evidence fields of a row, in TSV order: CallEvidence's, then ``tied_nodes``
EVIDENCE_FIELDS = (
    "path_sites",
    "path_observed",
    "path_supporting",
    "path_conflicting",
    "branch_sites",
    "branch_observed",
    "branch_supporting",
    "branch_conflicting",
    "tied_nodes",
)


#: ``minor_verdict`` when the minor alleles form a second haplotype (TASKS.md H3;
#: ``evehap.core.minor_haplotype``, which imports it from here)
SECOND_HAPLOTYPE = "second_haplotype"

#: The minor summary's fields (TASKS.md H3), in TSV order, last in a row
MINOR_FIELDS = (
    "minor_haplogroup",
    "minor_support",
    "minor_conflict",
    "minor_verdict",
    "damage_removed_mixed_sites",
)


# Text and TSV shown for a coverage that was not measured: every VCF's (vcf.py never
# measures it), an all-sites VCF's and a gVCF's included
UNKNOWN_COVERAGE_TEXT = "not measured for VCF input"
UNKNOWN_COVERAGE_TSV = ""


@dataclass(frozen=True)
class HaplogroupResult:
    """Complete result of haplogroup classification.

    Attributes:
        sample_id: Sample identifier
        haplogroup: Best haplogroup assignment
        confidence: The call's score in [0, 1], printed as ``score`` (JSON also keeps it as
            ``confidence``). A similarity, not a probability: how well the sample matches
            the call, scaled down for low coverage (``evehap.core.reported``)
        quality: 'high', 'medium' or 'low', read from the printed score by fixed
            thresholds (``evehap.core.reported.quality``)
        expected_mutations: Mutations expected for haplogroup
        found_mutations: Mutations found in sample
        missing_mutations: Expected but not found
        extra_mutations: Found but not expected (private mutations): substitutions,
            deleted positions one by one, and inserted bases (TASKS.md G16)
        method: Classification method ('kulczynski'; 'none' for a no-call)
        alternative_haplogroups: Other candidates with scores
        coverage_fraction: Fraction of mtDNA covered; None if not measured (variant-only
            VCF)
        mean_depth: Mean read depth
        warnings: QC warnings
        damage_filtered: True if the read-level damage filter ran (BAM input)
        damage_masked_bases: Read bases the damage filter ignored; None if it did not run
        backed_off_from: When the call backed off (warning BACKED_OFF), where the back-off
            started: the common ancestor of the haplogroups tied for the best score (the
            best-scoring haplogroup itself if there is no tie) when the call is above it,
            else the best-scoring haplogroup, first in the scorer's order (a tie resolved
            at its common ancestor); None otherwise
        best_haplogroups: When the call is not a best-scoring haplogroup (warning
            BACKED_OFF or REFERENCE_HAPLOGROUP_FALLBACK), every haplogroup tied for the
            best score; empty otherwise
        backed_off_to: When the back-off reached the root and it is not confirmed (NA,
            warning NO_SUPPORTED_NODE), or is confirmed but the sample is too far from it
            (NA, warning ROOT_TOO_DISTANT; TASKS.md A26, A32), the root; None otherwise.
            Such a row also has ``best_haplogroups``, and ``backed_off_from`` unless the
            back-off started at the root (the best-scoring node is the root).
        status: STATUS_OK if the sample was classified (``NA`` included), STATUS_ERROR if
            the input or sample could not be read or classified
        error: Why, when ``status`` is STATUS_ERROR; None otherwise
        input: The input file the row came from, as given on the command line
        tree: The tree used: ``rcrs``, ``rsrs``, or a custom tree's path as given on the
            command line (TASKS.md D1); set on failed rows too
        mixed_sites: Sites behind HETEROPLASMY or AMBIGUOUS_BASE
            (``evehap.core.mixed_sites``); None on a failed row
        unresolved_mixed_sites: Read sites left out of scoring as mixed, too shallow or
            with too few minor-allele reads to be heteroplasmy; None on a failed row
        low_depth_positions: Observed positions read by fewer reads than LOW_DEPTH's
            threshold; None without read depth
        call_status: CALL_CALLED, CALL_ANCESTOR or CALL_NO_CALL; empty when not known
            (a failed row, or a result built by hand)
        evidence: The called node's CallEvidence; None for a no-call
        tied_nodes: Nodes tied for the best score; None when no node was scored
        provenance: What the run was made with (TASKS.md G5); set on failed rows too
        mixed_site_list: The sites ``mixed_sites`` counts, with their alleles
            (``evehap.core.minor_haplotype``, TASKS.md H3); None on a failed row
        minor_haplogroup: The call of the minor alleles read as one haplotype; None when
            not classified (too few measured mixed sites, or input that measures none)
        minor_support: Measured minor bases ``minor_haplogroup`` carries; None when not
            classified
        minor_conflict: Measured minor bases it does not carry; None when not classified
        minor_verdict: ``second_haplotype``, ``not_shown``, ``too_few_sites`` or
            ``not_measured``, or ``error`` when the summary failed; None on a failed row
        damage_removed_mixed_sites: With ``--damage-filter``, sites that would have been
            mixed sites but for the damage-type minority bases it left out; None otherwise
    """

    # Unhashable, as it was before it was frozen (TASKS.md I4)
    __hash__ = None  # type: ignore[assignment]

    sample_id: str = ""
    haplogroup: str = ""
    confidence: float = 0.0
    quality: str = "low"

    expected_mutations: list["Mutation"] = field(default_factory=list)
    found_mutations: list["Mutation"] = field(default_factory=list)
    missing_mutations: list["Mutation"] = field(default_factory=list)
    extra_mutations: list["Mutation"] = field(default_factory=list)

    method: str = ""
    alternative_haplogroups: list[tuple[str, float]] = field(default_factory=list)

    coverage_fraction: float | None = 0.0
    mean_depth: float | None = None
    warnings: list[str] = field(default_factory=list)

    damage_filtered: bool = False
    damage_masked_bases: int | None = None
    backed_off_from: str | None = None
    best_haplogroups: list[str] = field(default_factory=list)
    backed_off_to: str | None = None
    status: str = STATUS_OK
    error: str | None = None
    input: str | None = None
    tree: str | None = None
    mixed_sites: int | None = None
    unresolved_mixed_sites: int | None = None
    low_depth_positions: int | None = None
    call_status: str = ""
    evidence: CallEvidence | None = None
    tied_nodes: int | None = None
    provenance: Provenance | None = None
    mixed_site_list: tuple["MixedSite", ...] | None = None
    minor_haplogroup: str | None = None
    minor_support: int | None = None
    minor_conflict: int | None = None
    minor_verdict: str | None = None
    damage_removed_mixed_sites: int | None = None

    @classmethod
    def failed(cls, sample_id: str, error: str) -> "HaplogroupResult":
        """The row of an input or sample that could not be read or classified: no
        haplogroup, status STATUS_ERROR and the reason (TASKS.md B6).

        Args:
            sample_id: The sample's id; empty when no sample was read (the file failed)
            error: Why, naming the file
        """
        return cls(sample_id=sample_id, status=STATUS_ERROR, error=error)

    @classmethod
    def no_call(
        cls, sample_id: str, warning: str, coverage_fraction: float | None = 0.0
    ) -> "HaplogroupResult":
        """A result with no haplogroup: ``NA``, confidence 0, quality low.

        Args:
            sample_id: Sample identifier
            warning: QC warning code saying why (a key of QC_WARNINGS)
            coverage_fraction: Reported coverage; None if not measured
        """
        return cls(
            sample_id=sample_id,
            haplogroup=NO_CALL,
            confidence=0.0,
            quality="low",
            method="none",
            coverage_fraction=coverage_fraction,
            warnings=[warning],
            call_status=CALL_NO_CALL,
        )

    def to_dict(self) -> dict[str, Any]:
        """Convert to dictionary for JSON serialization.

        Returns:
            Dictionary representation of the result; a failed row has every field but
            ``input``, ``sample_id``, ``tree``, ``status`` and ``error`` null, and ``warnings``
            empty; ``sample_id`` is null too when the whole file failed
        """
        if self.status == STATUS_ERROR:
            empty = dict.fromkeys(self._ok_dict())
            return {
                **empty,
                "input": self.input,
                "tree": self.tree,
                "warnings": [],
                "sample_id": self.sample_id or None,
                "status": self.status,
                "error": self.error,
                "provenance": self._provenance_dict(),
            }
        return self._ok_dict()

    def _provenance_dict(self) -> dict[str, str | None] | None:
        return None if self.provenance is None else self.provenance.to_dict()

    def _ok_dict(self) -> dict[str, Any]:
        """The dictionary of a classified row."""
        return {
            "input": self.input,
            "sample_id": self.sample_id,
            "haplogroup": self.haplogroup,
            "score": float(format_confidence(self.confidence)),
            # The same number under its 0.x name, kept for readers of older output
            "confidence": float(format_confidence(self.confidence)),
            "quality": self.quality,
            "method": self.method,
            "tree": self.tree,
            "coverage_fraction": _number(self.coverage_fraction, format_coverage),
            "mean_depth": _number(self.mean_depth, format_depth),
            "expected_mutations": [m.canonical for m in self.expected_mutations],
            "found_mutations": [m.canonical for m in self.found_mutations],
            "missing_mutations": [m.canonical for m in self.missing_mutations],
            "extra_mutations": [m.canonical for m in self.extra_mutations],
            "alternative_haplogroups": self.alternative_haplogroups,
            "warnings": self.warnings,
            "backed_off_from": self.backed_off_from,
            "best_haplogroups": self.best_haplogroups,
            "backed_off_to": self.backed_off_to,
            "damage_filtered": self.damage_filtered,
            "damage_masked_bases": self.damage_masked_bases,
            "status": self.status,
            "error": self.error,
            "mixed_sites": self.mixed_sites,
            "unresolved_mixed_sites": self.unresolved_mixed_sites,
            "low_depth_positions": self.low_depth_positions,
            "call_status": self.call_status or None,
            **self._evidence_values(),
            "mixed_site_list": self._mixed_site_dicts(),
            **self._minor_values(),
            "provenance": self._provenance_dict(),
        }

    def _mixed_site_dicts(self) -> list[dict[str, Any]] | None:
        if self.mixed_site_list is None:
            return None
        return [site.to_dict() for site in self.mixed_site_list]

    def _minor_values(self) -> dict[str, Any]:
        """MINOR_FIELDS and their values (TASKS.md H3)."""
        return {
            "minor_haplogroup": self.minor_haplogroup,
            "minor_support": self.minor_support,
            "minor_conflict": self.minor_conflict,
            "minor_verdict": self.minor_verdict,
            "damage_removed_mixed_sites": self.damage_removed_mixed_sites,
        }

    def _evidence_values(self) -> dict[str, int | None]:
        """EVIDENCE_FIELDS and their values (None where there is no evidence)."""
        values: dict[str, int | None] = dict.fromkeys(EVIDENCE_FIELDS)
        if self.evidence is not None:
            values.update(vars(self.evidence))
        values["tied_nodes"] = self.tied_nodes
        return values

    def to_tsv_row(self) -> str:
        """Convert to TSV row string.

        Returns:
            Tab-separated values string; a failed row has only ``input``, ``sample_id``
            (empty when the whole file failed), ``tree``, ``status`` and ``error`` filled. Every
            field is one line without tabs (``one_line``; ``as_typed_line`` for
            AS_TYPED_COLUMNS), and one a spreadsheet would run is quoted (``not_a_formula``)
        """
        return "\t".join(
            not_a_formula(as_typed_line(field) if column in AS_TYPED_COLUMNS else one_line(field))
            for column, field in zip(TSV_COLUMNS, self._tsv_fields(), strict=True)
        )

    def _tsv_fields(self) -> list[str]:
        """The TSV fields as they are, before ``one_line``."""
        if self.status == STATUS_ERROR:
            fields = dict.fromkeys(TSV_COLUMNS, "")
            failed = {
                "input": self.input or "",
                "sample_id": self.sample_id,
                "tree": self.tree or "",
                "status": self.status,
                "error": self.error or "",
                **self._provenance_fields(),
            }
            return list({**fields, **failed}.values())
        return [
            self.input or "",
            self.sample_id,
            self.haplogroup,
            format_confidence(self.confidence),
            self.quality,
            (
                UNKNOWN_COVERAGE_TSV
                if self.coverage_fraction is None
                else format_coverage(self.coverage_fraction)
            ),
            "" if self.mean_depth is None else format_depth(self.mean_depth),
            self.method,
            self.tree or "",
            ";".join(self.warnings) if self.warnings else "",
            self.status,
            "",
            _count(self.mixed_sites),
            _count(self.unresolved_mixed_sites),
            _count(self.low_depth_positions),
            "true" if self.damage_filtered else "false",
            _count(self.damage_masked_bases),
            self.call_status,
            *(_count(value) for value in self._evidence_values().values()),
            *self._provenance_fields().values(),
            *("" if value is None else str(value) for value in self._minor_values().values()),
        ]

    def _provenance_fields(self) -> dict[str, str]:
        """PROVENANCE_COLUMNS and their TSV values: empty without a provenance."""
        values = self._provenance_dict() or {}
        return {name: values.get(name) or "" for name in PROVENANCE_COLUMNS}

    @staticmethod
    def tsv_header() -> str:
        """Get TSV header row.

        Returns:
            Tab-separated header string
        """
        return "\t".join(TSV_COLUMNS)


# TSV columns, in order; ``status`` and ``error`` were added last (TASKS.md B6), ``input``
# first (B3, B6), ``tree`` after ``method`` (D1), ``score`` was ``confidence`` (G1); the columns after ``error`` were added
# after it (G2, G4, G5, G12), and the minor summary's after the provenance (H3), so that a
# reader counting columns keeps working
TSV_COLUMNS = (
    "input",
    "sample_id",
    "haplogroup",
    "score",
    "quality",
    "coverage",
    "depth",
    "method",
    "tree",
    "warnings",
    "status",
    "error",
    "mixed_sites",
    "unresolved_mixed_sites",
    "low_depth_positions",
    "damage_filtered",
    "damage_masked_bases",
    "call_status",
    *EVIDENCE_FIELDS,
    *PROVENANCE_COLUMNS,
    *MINOR_FIELDS,
)


#: TSV columns printed as typed, only tabs and line breaks replaced (``as_typed_line``):
#: a path or a sample name keeps its runs of spaces, as JSON does
AS_TYPED_COLUMNS = frozenset({"input", "sample_id", "tree"})

#: What ``str.splitlines`` breaks a line at, and a tab: each becomes one space
_LINE_BREAK_OR_TAB = re.compile("[\t\n\r\v\f\x1c\x1d\x1e\x85\u2028\u2029]")


#: Each character ``printable`` looks at: one outside printable ASCII. Whether it is
#: written out is ``is_unprintable``'s rule (Unicode category)
_NOT_PRINTABLE_ASCII = re.compile("[^\x20-\x7e]")

#: The surrogates ``os.fsdecode`` makes of the bytes 0x80 to 0xFF
_ESCAPED_BYTES = range(0xDC80, 0xDD00)

#: Characters below this are written ``\\xNN``, as one byte; above _BMP_END, ``\\UNNNNNNNN``
_ONE_BYTE = 0x80
_BMP_END = 0xFFFF


def _written_out(match: "re.Match[str]") -> str:
    """The character matched, as it is if it prints (``is_unprintable``); else
    ``\\xNN`` for an ASCII control character or the byte a surrogate stands for,
    ``\\uNNNN`` or ``\\UNNNNNNNN`` for any other."""
    char = match.group()
    if not is_unprintable(char):
        return char
    code = ord(char)
    if code in _ESCAPED_BYTES:
        return f"\\x{code - 0xDC00:02x}"
    if code < _ONE_BYTE:
        return f"\\x{code:02x}"
    return f"\\u{code:04x}" if code <= _BMP_END else f"\\U{code:08x}"


def printable(text: str) -> str:
    """``text`` with each character a terminal would act on or hide written out
    (``is_unprintable``: Unicode categories Cc, Cf, Cs, Zl, Zp). A path that is not
    valid UTF-8 (possible on Linux) raised UnicodeEncodeError in TSV and text, losing
    every row, and an ESC in one reached the terminal; a right-to-left
    override made a name read backwards. A byte that is not UTF-8 and an
    ASCII control character print as ``\\xNN``; JSON escapes them itself."""
    return _NOT_PRINTABLE_ASCII.sub(_written_out, text)


def as_typed_line(text: str | None) -> str:
    """``text`` (a path as typed) for a TSV field or a text line: each tab or line break
    becomes a space, a byte that is not UTF-8 is written out (``printable``), and
    nothing else changes (``one_line`` also collapses runs of spaces, which a path may
    hold)."""
    return printable(_LINE_BREAK_OR_TAB.sub(" ", text or ""))


#: First characters that make a spreadsheet run a cell as a formula, whatever follows
FORMULA_STARTS = ("=", "@", "\t", "\r")
#: First characters that start a formula only when what follows is one: a cell starting
#: with them is quoted only if it is not a plain number and holds FORMULA_CHARACTERS
SIGN_STARTS = ("+", "-")
FORMULA_CHARACTERS = frozenset("(!|=@")
_PLAIN_NUMBER = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?")


def not_a_formula(field: str) -> str:
    """``field`` for TSV with a ``'`` before it if a spreadsheet would run it as a formula
    (TASKS.md G7): it starts with FORMULA_STARTS (``=1+1``, ``@SUM(A1)``), or with ``+`` or
    ``-`` and is not a plain number but holds a FORMULA_CHARACTERS (``+cmd|'/C calc'!A0``).
    ``-1``, ``-x`` and ``+ctrl`` are kept as they are, so joins on a sample id still match.
    JSON and text print every field as it is."""
    if field.startswith(FORMULA_STARTS):
        return f"'{field}"
    if (
        field.startswith(SIGN_STARTS)
        and not _PLAIN_NUMBER.fullmatch(field)
        and FORMULA_CHARACTERS & set(field)
    ):
        return f"'{field}"
    return field


def one_line(text: str | None) -> str:
    """``text`` for a TSV field or a text line: tabs and line breaks become spaces, and
    a byte that is not UTF-8 is written out (``printable``)."""
    return printable(" ".join((text or "").split()))


def format_coverage(coverage_fraction: float) -> str:
    """A coverage as every output prints it (TSV, JSON, text): a fraction to
    COVERAGE_DECIMALS decimals."""
    return f"{coverage_fraction:.{COVERAGE_DECIMALS}f}"


def coverage_text(coverage_fraction: float | None) -> str:
    """Coverage for text output: ``format_coverage``, or unknown when it was not measured."""
    if coverage_fraction is None:
        return UNKNOWN_COVERAGE_TEXT
    return format_coverage(coverage_fraction)


def format_depth(mean_depth: float) -> str:
    """A mean read depth as every output prints it: DEPTH_DECIMALS decimals, rounded down
    (from its shortest decimal form, so 2.3 is 2.30, not 2.29); empty, as an unknown
    depth is, for one that is not finite (inf raised and lost every row)."""
    if not math.isfinite(mean_depth):
        return ""
    step = Decimal(1).scaleb(-DEPTH_DECIMALS)
    with localcontext() as context:
        context.prec = DEPTH_DIGITS
        return str(Decimal(repr(mean_depth)).quantize(step, rounding=ROUND_FLOOR))


def _count(value: int | None) -> str:
    """A count for TSV: empty when there is none."""
    return "" if value is None else str(value)


def _number(value: float | None, formatter: Callable[[float], str]) -> float | None:
    """``value`` for JSON, as ``formatter`` prints it, still a number; None stays None,
    and a value the formatter prints as nothing (one that is not finite) is None."""
    shown = None if value is None else formatter(value)
    return float(shown) if shown else None


def finite_json(value: Any) -> Any:
    """``value`` (a row's ``to_dict``, or a part of one) with every float that is not
    finite replaced by None: JSON has no NaN or Infinity, and Python's writer prints them."""
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {key: finite_json(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [finite_json(item) for item in value]
    return value


#: Why a back-off that reached the root stopped there, for text output, by the warning
#: that says so (TASKS.md A26, A32); any other warning means the root was not confirmed
STOPPED_AT_REASONS = {"ROOT_TOO_DISTANT": "confirmed, but the sample is too far from it"}
STOPPED_AT_UNCONFIRMED = "not confirmed"


def backoff_text_lines(result: HaplogroupResult) -> list[str]:
    """Text output's lines on the back-off: where it started, the best-scoring
    haplogroups, and where it stopped at the root and why (the root was not confirmed, or
    was confirmed and refused: STOPPED_AT_REASONS); only those the row has."""
    lines = []
    if result.backed_off_from:
        lines.append(f"  Backed off from: {as_typed_line(result.backed_off_from)}")
    if result.best_haplogroups:
        lines.append(f"  Best-scoring: {as_typed_line(', '.join(result.best_haplogroups))}")
    if result.backed_off_to:
        reason = next(
            (STOPPED_AT_REASONS[w] for w in result.warnings if w in STOPPED_AT_REASONS),
            STOPPED_AT_UNCONFIRMED,
        )
        lines.append(f"  Back-off stopped at: {as_typed_line(result.backed_off_to)} ({reason})")
    return lines


def second_haplotype_text(result: HaplogroupResult) -> str | None:
    """Text output's line on the minor alleles, when they form a second haplotype
    (TASKS.md H3)."""
    if result.minor_verdict != SECOND_HAPLOTYPE:
        return None
    carried = result.minor_support or 0
    total = carried + (result.minor_conflict or 0)
    return (
        f"  Second haplotype: {as_typed_line(result.minor_haplogroup)} "
        f"(carries {carried} of {total} minor alleles)"
    )


def damage_text(result: HaplogroupResult) -> str | None:
    """Text output's line on the read-level damage filter, when it ran (TASKS.md G12)."""
    if not result.damage_filtered:
        return None
    return f"  Damage filter: {result.damage_masked_bases or 0:,} damage-type read bases ignored"


def format_confidence(confidence: float) -> str:
    """A confidence as every output prints it (TSV, JSON, text, the progress line, the QC
    report): CONFIDENCE_DECIMALS decimals, the step a placed call's confidence is rounded
    to and labelled from, so a capped 0.899 never reads as 0.900 (TASKS.md G13)."""
    return f"{confidence:.{CONFIDENCE_DECIMALS}f}"
