"""VCF adapter for eveHap.

Extracts mtDNA allele profiles from VCF variant call files.
Uses pysam's VariantFile for efficient parsing of VCF/BCF files.
"""

import errno
import os
import shlex
from collections import Counter
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import (
    TYPE_CHECKING,
    Any,
    Dict,
    FrozenSet,
    Iterator,
    List,
    NamedTuple,
    Optional,
    Sequence,
    Set,
    Tuple,
)

import pysam

from evehap.adapters.base import InputAdapter, SampleProfile
from evehap.adapters.contigs import MTDNA_CONTIGS as KNOWN_MTDNA_CONTIGS
from evehap.adapters.contigs import is_mtdna_name, mtdna_candidates, refuse_rsrs
from evehap.adapters.deletions import right_align_deleted
from evehap.adapters.htslib_quiet import htslib_silenced
from evehap.adapters.samples import SelectedSample, describe_error, select_samples
from evehap.adapters.vcf_callers import caller_from_header
from evehap.adapters.vcf_calls import (
    HETEROPLASMIC,
    MIXED_GENOTYPE,
    UNOBSERVED,
    SiteCall,
    allele_observations,
    heteroplasmic_observation,
    inserted_bases,
    interpret_sample,
    numeric_depth,
    record_passes,
    site_depth,
)
from evehap.adapters.vcf_coverage import (
    block_end,
    callable_regions,
    mask_unobserved,
    meets,
    new_observed,
    note_observed,
    observed_positions,
    observes,
)
from evehap.adapters.vcf_text import (  # noqa: F401 (GZIP_MAGIC: fasta.py imports it here)
    GZIP_MAGIC,
    VCF_FIXED_COLUMNS,
    record_fault,
    text_lines,
    undeclared_formats,
)
from evehap.core.minor_haplotype import MEASURES_ALLELE_SHARES, MIXED_WITHOUT_FRACTIONS
from evehap.core.polys import UNKNOWN_BASE
from evehap.core.profile import MTDNA_LENGTH, VCF_FORMAT, AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError

if TYPE_CHECKING:
    from evehap.core.damage import DamageFilter

# Contig names recognised as mtDNA, in order of preference after the requested one: the
# list every reader shares (TASKS.md B9)
MTDNA_CONTIGS = list(KNOWN_MTDNA_CONTIGS)

# How many contig names to quote in an error message
CONTIGS_SHOWN_IN_ERRORS = 10

#: How a VCF names its samples, said of one that names none (TASKS.md M7)
NO_SAMPLES = (
    "a VCF names each sample in a column after FORMAT on its #CHROM line; give a VCF with "
    "the samples' genotypes, not a sites-only VCF"
)

# File names read as VCF
VCF_SUFFIXES = (".vcf", ".vcf.gz", ".vcf.bgz", ".bcf")

#: Bases a REF is compared with rCRS on; N and ambiguity codes are not compared
PLAIN_BASES = frozenset("ACGT")

#: The kinds of entry in an ALT's key (``_alt_key``): a base replaced or deleted, bases
#: inserted
_BASE = "base"
_INSERTED = "inserted"
AltKey = FrozenSet[Tuple[str, int, str]]

# Warning raised on the result when records outside rCRS 1-16569 were skipped
OUT_OF_RANGE_WARNING = "OUT_OF_RANGE_RECORDS"


# Samples read in one pass over the records (TASKS.md B3): a multi-sample VCF is read
# this many profiles at a time, so memory does not grow with the number of samples
SAMPLES_PER_PASS = 64


class FileReading(NamedTuple):
    """What one pass over a VCF's mtDNA records found, for every sample."""

    filtered: int
    out_of_range: int
    #: True if any record is a reference block (``vcf_coverage``, TASKS.md H1)
    gvcf: bool


class RecordCounts(NamedTuple):
    """How many of the sample's mtDNA records were skipped or called."""

    filtered: int
    called: int
    out_of_range: int
    conflicting: int


@dataclass
class _SampleState:
    """One sample's profile while the records are read, and the calls kept until the
    end (``_finish``); ``error`` stops the sample being read."""

    index: int
    profile: AlleleProfile
    variant_positions: Dict[int, List[AlleleObservation]] = field(default_factory=dict)
    #: The ALTs of the sample's GT 0 records, and of its records calling an ALT
    alts: "_Alts" = field(default_factory=lambda: _Alts())
    called: int = 0
    error: Optional[str] = None
    #: The first FORMAT DP of the sample that is not a depth, which is not used, as the
    #: warning names it (``_depth_as_written``)
    odd_depth: Optional[str] = None
    #: The positions the sample's records and reference blocks observe (``note_observed``)
    observed: bytearray = field(default_factory=new_observed)
    #: Called records whose REF meets the callable-regions BED and whose call observes
    #: something (``observes``)
    called_in_bed: int = 0


class VCFAdapter(InputAdapter):
    """Adapter for VCF variant call files.

    Extracts allele profiles from VCF by:
    1. Skipping records whose FILTER is not PASS (unless include_filtered)
    2. Calling the major allele from FORMAT AD, or a known caller's allele fraction
       (vcf_callers.py), else from GT
    3. Leaving heteroplasmic and ambiguous sites unobserved (see vcf_calls.py)

    Positions not in a plain VCF are assumed to match the reference. In a gVCF, or with
    a callable-regions BED, only the positions observed are (``vcf_coverage``).
    """

    def __init__(
        self,
        reference_path: str,
        sample_id: Optional[str] = None,
        mt_contig: str = "MT",
        include_filtered: bool = False,
        callable_bed: Optional[str] = None,
        callable_positions: Optional[FrozenSet[int]] = None,
    ) -> None:
        """Initialize VCF adapter.

        Args:
            reference_path: Path to reference FASTA (rCRS)
            sample_id: Sample to extract (None = first sample)
            mt_contig: mtDNA contig name in VCF (default: MT)
            include_filtered: Read records whose FILTER is not PASS (default: skip them)
            callable_bed: A BED of the positions the calls cover; only they are
                observed (``vcf_coverage.read_callable_bed``)
            callable_positions: Those positions already read (1-based), in place of
                ``callable_bed``, so a run reads its BED once

        Raises:
            InputError: If the BED is not one or has no interval on the mtDNA, both a BED
                and positions are given, or the positions are none or not all in 1-16569
        """
        self.reference_path = reference_path
        self.sample_id = sample_id
        self.mt_contig = mt_contig
        self.include_filtered = include_filtered
        self.callable_positions = callable_regions(callable_bed, callable_positions)

    def can_handle(self, file_path: str) -> bool:
        """Check if file is a VCF."""
        return file_path.endswith(VCF_SUFFIXES)

    @property
    def format_name(self) -> str:
        """Return format name."""
        return VCF_FORMAT

    def list_samples(self, file_path: str) -> List[str]:
        """List all samples in the VCF file.

        Args:
            file_path: Path to VCF file

        Returns:
            List of sample IDs
        """
        vcf_path = Path(file_path)
        if not vcf_path.exists():
            raise FileNotFoundError(f"VCF file not found: {file_path}")

        with _open_vcf(file_path) as vcf:
            return list(vcf.header.samples)

    def extract_profile(
        self,
        file_path: str,
        damage_filter: Optional["DamageFilter"] = None,
        **kwargs: Any,
    ) -> AlleleProfile:
        """Extract profile from VCF.

        Positions not in the VCF are read as reference by the classifier;
        positions with a record but no usable call are marked unobserved.

        Args:
            file_path: Path to VCF file
            damage_filter: Optional damage filter (not typically used for VCF)

        Returns:
            AlleleProfile extracted from the VCF

        Raises:
            FileNotFoundError: If VCF or reference file doesn't exist
            ValueError: If sample not found in VCF
        """
        self._check_paths(file_path)
        with _open_vcf(file_path) as vcf:
            # Determine sample to extract
            samples = list(vcf.header.samples)
            if not samples:
                raise InputError("VCF file contains no samples")

            if self.sample_id is None:
                target_sample = samples[0]
            else:
                if self.sample_id not in samples:
                    raise InputError(
                        f"Sample '{self.sample_id}' not found in VCF. "
                        f"Available samples: {samples[:5]}..."
                    )
                target_sample = self.sample_id

            sample_idx = samples.index(target_sample)
            (state,) = self._read_profiles(vcf, [(sample_idx, target_sample)])
        if state.error is not None:
            raise InputError(state.error)
        return state.profile

    def extract_profiles(
        self, file_path: str, damage_filter: Optional["DamageFilter"] = None
    ) -> Iterator[SampleProfile]:
        """Every sample of the VCF (or the adapter's ``sample_id`` only), in header order
        (TASKS.md B3). The records are read once per SAMPLES_PER_PASS samples, so memory
        holds that many profiles at most. A sample that cannot be read is yielded with
        its error.

        Raises:
            FileNotFoundError: If the VCF or the reference does not exist
            ValueError: If the VCF has no samples, none with the adapter's ``sample_id``,
                or cannot be read
        """
        self._check_paths(file_path)
        selected = select_samples(
            file_path, self.list_samples(file_path), self.sample_id, NO_SAMPLES
        )
        for start in range(0, len(selected), SAMPLES_PER_PASS):
            yield from self._read_batch(file_path, selected[start : start + SAMPLES_PER_PASS])

    def _read_batch(self, file_path: str, batch: Sequence[SelectedSample]) -> List[SampleProfile]:
        """The profiles of ``batch``, from one pass over the records."""
        wanted = [(s.file_index, s.sample_id) for s in batch if s.error is None]
        with _open_vcf(file_path) as vcf:
            read = self._read_profiles(vcf, wanted)
            undeclared = undeclared_formats(vcf.header)
            notes = _undeclared_notes(file_path, undeclared) + _depth_notes(
                file_path, read, vcf.header, undeclared
            )
            states = iter(read)
        reads = []
        for sample in batch:
            if sample.error is not None:
                reads.append(SampleProfile(sample.sample_id, error=sample.error, notes=notes))
                continue
            state = next(states)
            profile = state.profile if state.error is None else None
            reads.append(SampleProfile(sample.sample_id, profile, state.error, notes))
        return reads

    def _check_paths(self, file_path: str) -> None:
        """Raise FileNotFoundError if the VCF or the reference does not exist, and
        InputError if the VCF is a directory or not a regular file (a pipe, socket or
        device), as ``evehap.inputs.not_a_file`` says for the command line."""
        path = Path(file_path)
        if not path.exists():
            raise FileNotFoundError(f"VCF file not found: {file_path}")
        if path.is_dir():
            raise InputError(f"{file_path}: is a directory, not an input file")
        if not path.is_file():
            # A gVCF's records before its first block are read again from the file
            # (``_note_earlier``), which a pipe cannot give: the read would wait forever
            raise InputError(f"{file_path}: not a regular file (a pipe, socket or device)")
        if not Path(self.reference_path).exists():
            raise FileNotFoundError(f"Reference file not found: {self.reference_path}")

    def _read_profiles(
        self, vcf: pysam.VariantFile, targets: Sequence[Tuple[int, str]]
    ) -> List[_SampleState]:
        """Read the profiles of the samples ``targets`` (index in the header, id) in one
        pass over the mtDNA records.

        A variant-only VCF says nothing about positions without a record; they are
        ASSUMED to be reference (assumes_full_coverage), not measured. A gVCF's blocks
        and a callable-regions BED say which are observed (``vcf_coverage``, TASKS.md
        H1). Records with a missing genotype are not assumed: they are marked unobserved.

        Raises:
            ValueError: If the header declares the mtDNA contig with another length than
                rCRS, or no record is on an mtDNA contig (see ``_mtdna_records``)
        """
        states = [_SampleState(index, self._new_profile(sample_id)) for index, sample_id in targets]
        # Find mtDNA contig in VCF (raises if the header declares only other contigs)
        mt_contig = self._find_mtdna_contig(vcf)
        caller = caller_from_header(vcf.header)
        reading = self._read_records(vcf, mt_contig, caller, states)
        for state in states:
            if state.error is None:
                self._finish_state(state, caller, reading)
        return states

    def _finish_state(self, state: _SampleState, caller: str, reading: FileReading) -> None:
        """``_finish`` the sample; if it raises, set the sample's error, not the batch's."""
        try:
            self._finish(state, caller, reading)
        except Exception as e:  # per sample: the others go on (TASKS.md B3)
            state.error = describe_error(e)

    def _new_profile(self, sample_id: str) -> AlleleProfile:
        """An empty profile for a sample, before its records are read."""
        profile = AlleleProfile(
            sample_id=sample_id, source_format=self.format_name, assumes_full_coverage=True
        )
        # Insertions are VCF records like any variant: absent means not inserted
        profile.observes_insertions = True
        profile.coverage_is_measured = False
        return profile

    def _read_records(
        self,
        vcf: pysam.VariantFile,
        mt_contig: Optional[str],
        caller: str,
        states: Sequence[_SampleState],
    ) -> FileReading:
        """Add each sample's calls on the mtDNA contig to its state.

        Only variant observations are kept; a position with no record is read as
        reference by the classifier (``assumes_full_coverage``). Records reaching
        outside rCRS 1-16569 are skipped: they say nothing about this genome.

        Returns:
            Records skipped because their FILTER is not PASS, records skipped as out of
            range, and whether any record is a reference block (a gVCF)

        Raises:
            _UnreadableRecord: For a record with another number of samples than the header
            InputError: If any record's REF is not rCRS's bases (``_ref_refusal``), or a
                reference block's END is not in POS..16569
        """
        filtered = 0
        out_of_range = 0
        gvcf = False
        end_declared = "END" in vcf.header.info
        # Which records (their order among the mtDNA records) were read before the first
        # block: what they observe is noted only once the file is known to be a gVCF, by
        # reading them again, so a plain VCF pays nothing for it and holds no record
        before_block: List[Tuple[int, int]] = []
        samples = len(vcf.header.samples)
        rcrs = rcrs_sequence()
        mismatches = 0
        first_mismatch: Optional[Tuple[str, int, str, str]] = None
        for order, record in enumerate(self._mtdna_records(vcf, mt_contig)):
            if len(record.samples) != samples:
                # htslib reads a record of 8 columns (no FORMAT, no sample) with no
                # sample at all; reading one from it raised IndexError
                raise _UnreadableRecord(record.chrom)
            if not _in_genome(record):
                out_of_range += 1
                continue
            expected = _ref_mismatch(record, rcrs)
            if expected is not None:  # counted through the file, then refused
                mismatches += 1
                first_mismatch = first_mismatch or (
                    record.chrom,
                    record.pos,
                    _ref(record).upper(),
                    expected,
                )
                continue
            end = block_end(record, gvcf, end_declared)
            if end is not None and not gvcf:
                gvcf = True
                self._note_earlier(vcf, mt_contig, before_block, caller, states)
                before_block = []
            if not self.include_filtered and not record_passes(record):
                # The caller rejected the site: neither allele is trusted
                filtered += 1
                for state in states:
                    for position in _ref_span(record):
                        state.profile.mark_unobserved(position)
                continue
            for state in states:
                if state.error is None:
                    self._read_state(record, caller, state, end, gvcf)
            if not gvcf:
                before_block.append((order, record.pos))
        if first_mismatch is not None:
            raise _ref_refusal(os.fsdecode(vcf.filename), first_mismatch, mismatches)
        return FileReading(filtered, out_of_range, gvcf)

    def _note_earlier(
        self,
        vcf: pysam.VariantFile,
        mt_contig: Optional[str],
        orders: Sequence[Tuple[int, int]],
        caller: str,
        states: Sequence[_SampleState],
    ) -> None:
        """Note what the records read before the first block (``orders``: their order
        among ``vcf``'s mtDNA records, and POS) observe for each sample, reading them
        again from the file.

        Raises:
            InputError: If a record read again is not the one read first, or the file
                ends before it: the file changed while it was read
        """
        if not orders:
            return
        path = os.fsdecode(vcf.filename)
        wanted = dict(orders)
        found = 0
        with _open_vcf(path) as again:
            for order, record in enumerate(self._mtdna_records(again, mt_contig)):
                if order > orders[-1][0]:
                    break
                if order not in wanted:
                    continue
                if record.pos != wanted[order]:
                    break
                self._note_record(record, caller, states)
                found += 1
        if found != len(wanted):
            raise InputError(f"{path} changed while it was read")

    def _note_record(
        self, record: pysam.VariantRecord, caller: str, states: Sequence[_SampleState]
    ) -> None:
        """Note what ``record`` observes for each sample (``note_observed``)."""
        for state in states:
            if state.error is not None:
                continue
            try:
                sample = record.samples[state.index]
                call = interpret_sample(record, sample, caller)
                if call is not None:
                    note_observed(state.observed, record, sample, call, None)
            except Exception as e:  # per sample: the others go on (TASKS.md B3)
                state.error = describe_error(e)

    def _read_state(
        self,
        record: pysam.VariantRecord,
        caller: str,
        state: _SampleState,
        end: Optional[int],
        gvcf: bool,
    ) -> None:
        """Apply one record's call for the sample (``end``: a reference block's END, else
        None), and note what it observes once the file is known to be a gVCF (``gvcf``); a
        record the sample's call cannot be read from sets its error (``describe_error``:
        a bug is named as one)."""
        try:
            sample = record.samples[state.index]
            depth = sample.get("DP")
            if state.odd_depth is None and depth is not None and numeric_depth(depth) is None:
                state.odd_depth = _depth_as_written(record, state.index, depth)
            call = self._read_sample(
                record,
                sample,
                caller,
                state.profile,
                state.variant_positions,
                state.alts,
            )
            if call is not None:
                state.called += 1
                if call.measured and self._reads_call_at(record):
                    state.profile.metadata[MEASURES_ALLELE_SHARES] = True
                if gvcf:
                    note_observed(state.observed, record, sample, call, end)
                if meets(record, self.callable_positions) and observes(call, sample, record):
                    state.called_in_bed += 1
        except Exception as e:  # per sample: the others go on (TASKS.md B3)
            state.error = describe_error(e)

    def _finish(self, state: _SampleState, caller: str, reading: FileReading) -> None:
        """Add the sample's merged calls to its profile, with the record counts.

        A position where called records name different alleles is unobserved, and so
        are the positions of an ALT that one record refuses (GT 0) and another calls;
        such an ALT's inserted bases are an unknown insertion. In a gVCF or with a BED,
        a position not observed is unobserved, and the coverage is measured.
        """
        profile = state.profile
        profile.metadata["vcf_caller"] = caller
        called_at: Dict[int, AlleleObservation] = {}
        unmerged = set()
        for position, observations in state.variant_positions.items():
            merged = _merge(observations)
            if merged is None:
                unmerged.add(position)
            else:
                called_at[position] = merged
        refused, insertions = state.alts.disputed()
        for position in refused:
            called_at.pop(position, None)
        for position in unmerged | refused:
            profile.mark_unobserved(position)
        # A disputed insertion is not known: inserted bases, or none, may be the truth
        anchors = set()
        for anchor, bases in insertions:
            profile.add_unknown_insertion(anchor, bases)
            anchors.add(anchor)
        conflicting = len(unmerged | refused | anchors)
        observed = observed_positions(
            state.observed if reading.gvcf else None, self.callable_positions
        )
        if observed is not None:
            called_at = mask_unobserved(profile, called_at, observed)
        # A plain VCF whose sample has no called record in the BED says nothing of it: the
        # BED says where calls can be trusted, not that this sample was sequenced
        no_record = not reading.gvcf and not state.called_in_bed
        # Deletions at their 3'-most placement, where the tree's are compared
        placed = right_align_deleted(
            called_at, rcrs_sequence(), True, frozenset(profile.unobserved_positions)
        )
        for obs in placed.values():
            profile.add_observation(obs)
        counts = RecordCounts(reading.filtered, state.called, reading.out_of_range, conflicting)
        profile.metadata["vcf_filtered_records"] = counts.filtered
        profile.metadata["vcf_called_records"] = counts.called
        profile.metadata["vcf_out_of_range_records"] = counts.out_of_range
        profile.metadata["vcf_conflicting_positions"] = counts.conflicting
        if counts.out_of_range:
            profile.input_warnings.append(OUT_OF_RANGE_WARNING)
        # With no called mtDNA record there is nothing to assume reference from:
        # the profile observes nothing and the classifier reports a no-call.
        profile.assumes_full_coverage = counts.called > 0
        if observed is not None and no_record:
            profile.assumes_full_coverage = False
            profile.coverage_is_measured = False
        elif profile.coverage_is_measured and profile.coverage_fraction() == 0:
            # A gVCF or BED that observes nothing of the sample
            profile.assumes_full_coverage = False

    def _reads_call_at(self, record: pysam.VariantRecord) -> bool:
        """Whether the call reads ``record``: always without ``--callable-bed``, else
        only within it (``meets``), so that allele shares outside the BED measure nothing
        (owner, 2026-12-10, L4)."""
        return self.callable_positions is None or meets(record, self.callable_positions)

    def _read_sample(
        self,
        record: pysam.VariantRecord,
        sample: Any,
        caller: str,
        profile: AlleleProfile,
        variant_positions: Dict[int, List[AlleleObservation]],
        alts: "_Alts",
    ) -> Optional[SiteCall]:
        """Apply one record's call for the sample to the profile and variant positions;
        ``alts`` are the ALTs refused and called so far: a reference call adds each of
        the record's ALTs to the refused, an ALT call its ALT to the called.

        Returns:
            None if the sample's genotype is missing (``.`` or ``./.``), else its call
        """
        call = interpret_sample(record, sample, caller)
        if call is None:
            # No-call: the position is unobserved, never read as reference
            for position in _ref_span(record):
                profile.mark_unobserved(position)
            return None

        ref = _ref(record)
        alleles = (ref,) + tuple(record.alts or ())
        if call.kind in (HETEROPLASMIC, MIXED_GENOTYPE):
            depth = site_depth(sample, len(alleles))
            site = heteroplasmic_observation(
                record.pos, alleles, call.fractions, self.format_name, depth
            )
            profile.add_heteroplasmic_site(site, _ref_span(record))
            if call.kind == MIXED_GENOTYPE:
                bare = profile.metadata.get(MIXED_WITHOUT_FRACTIONS, frozenset())
                profile.metadata[MIXED_WITHOUT_FRACTIONS] = bare | {record.pos}
        elif call.kind == UNOBSERVED:
            for position in _ref_span(record):
                profile.mark_unobserved(position)
        elif call.allele_index > 0:
            observations = allele_observations(
                record.pos,
                ref,
                alleles[call.allele_index],
                call.fraction,
                numeric_depth(sample.get("DP")),
                record.qual,
                self.format_name,
            )
            _keep_called(profile, observations, variant_positions)
            alts.note(True, record.pos, ref, alleles[call.allele_index])
            insertion = inserted_bases(record.pos, ref, alleles[call.allele_index])
            if insertion is not None and set(insertion[1].upper()) <= set("ACGT"):
                profile.add_insertion(*insertion)
            elif insertion is not None:
                profile.add_unknown_insertion(*insertion)
        else:
            # GT 0: the sample does not carry this record's ALT. Kept so that another
            # record calling that same ALT disagrees with it (TASKS.md A23); a record
            # calling another ALT does not, because a split multi-allelic site
            # (bcftools norm -m-) writes GT 0 in the records of the other ALTs. Nor
            # does one calling a longer or shorter ALT that shares bases with it:
            # overlapping records (1000 Genomes chrMT) give a sample with 16189C GT 1
            # at one of 16189 T>C or 16183 ACCCCCT>CCCCCCC, and GT 0 at the other
            for alt in record.alts or ():
                alts.note(False, record.pos, ref, alt)
        return call

    def _mtdna_names(self) -> Tuple[str, ...]:
        """Contig names accepted as mtDNA: the requested one first, then the common ones."""
        return tuple(dict.fromkeys([self.mt_contig, *MTDNA_CONTIGS]))

    def _find_mtdna_contig(self, vcf: pysam.VariantFile) -> Optional[str]:
        """Find the mtDNA contig name declared in the VCF header: a known name
        (``mtdna_candidates``, TASKS.md B9); a contig named RSRS is refused.

        Args:
            vcf: Open VariantFile

        Returns:
            Contig name, or None when the header declares no mtDNA contig (the
            records are then matched by name, see ``_mtdna_records``)

        Raises:
            ValueError: If the header declares the mtDNA contig with a length other
                than rCRS
        """
        declared = {str(name): contig.length for name, contig in vcf.header.contigs.items()}
        refuse_rsrs(os.fsdecode(vcf.filename), declared)
        # By name only: a VCF header has no checksum to tell rCRS from another 16,569-bp
        # sequence, such as the RSRS
        candidates = mtdna_candidates(declared, self.mt_contig, by_length=False)
        if not candidates:
            return None
        _check_contig_length(candidates[0], declared[candidates[0]])
        return candidates[0]

    def _mtdna_records(
        self, vcf: pysam.VariantFile, contig: Optional[str]
    ) -> Iterator[pysam.VariantRecord]:
        """Yield the records on the mtDNA contig.

        Uses the index when there is one. Without an index (plain ``.vcf``, unindexed
        ``.vcf.gz`` or BCF) the whole file is read and filtered on the contig name, so
        all three forms of the same file give the same records.

        Args:
            vcf: Open VariantFile
            contig: mtDNA contig from the header, or None if the header declares none

        Raises:
            ValueError: If the header declares no mtDNA contig and no record is on a
                recognised mtDNA contig, while the header declares other contigs or
                the file has records on them
        """
        if contig is not None and vcf.index is not None:
            # An index lists only contigs that have records
            if contig in vcf.index:
                try:
                    yield from vcf.fetch(contig)
                except ValueError as e:  # pysam's "error in vcf_parse": a bad record
                    raise _UnreadableRecord(contig) from e
            return

        names = {contig} if contig is not None else set(self._mtdna_names())

        def on_mtdna(chrom: str) -> bool:
            # Undeclared: any name that is the mtDNA's (another case, the accession)
            return chrom in names or (contig is None and is_mtdna_name(chrom))

        other_contigs: List[str] = []
        found_mtdna = False
        for record in _every_record(vcf):
            if on_mtdna(record.chrom):
                found_mtdna = True
                yield record
            elif record.chrom not in other_contigs:
                other_contigs.append(record.chrom)

        declared = list(vcf.header.contigs.keys())
        if not found_mtdna and contig is None:
            refuse_rsrs(os.fsdecode(vcf.filename), other_contigs)
        if not found_mtdna and contig is None and (other_contigs or declared):
            raise InputError(
                f"{os.fsdecode(vcf.filename)}: no mtDNA contig: no record is on an mtDNA "
                "contig and the header declares none by name. "
                f"Declared contigs: {declared[:CONTIGS_SHOWN_IN_ERRORS]}; "
                f"contigs with records: {other_contigs[:CONTIGS_SHOWN_IN_ERRORS]}; "
                f"expected one of {list(self._mtdna_names())}. Call the variants against "
                "rCRS (chrM of hg38, MT of GRCh37)"
            )


class _UnreadableRecord(Exception):
    """A record that htslib could not parse, pysam's ValueError: met through the index
    among ``contig``'s records, or reading the whole file (``contig`` None). Without an
    index pysam raises OSError for some faults, ValueError for others (a record with no
    sample column)."""

    def __init__(self, contig: Optional[str]) -> None:
        super().__init__(contig)
        self.contig = contig


def _every_record(vcf: pysam.VariantFile) -> Iterator[pysam.VariantRecord]:
    """Every record of ``vcf`` in file order.

    Raises:
        _UnreadableRecord: For a record pysam refuses with ValueError
    """
    records = iter(vcf)
    while True:
        try:
            record = next(records)
        except StopIteration:
            return
        except ValueError as e:  # pysam's "Error(s) reading record: ..."
            raise _UnreadableRecord(None) from e
        yield record


@contextmanager
def _open_vcf(file_path: str) -> Iterator[pysam.VariantFile]:
    """Open a VCF, htslib silenced while it is open (TASKS.md B12).

    htslib logs to stderr whatever -q says: "Could not retrieve index file" for a
    bgzipped VCF or a BCF without one (none is needed: ``_mtdna_records`` reads the whole
    file), and a line for each record it cannot parse. A file that cannot be opened, or a
    record that cannot be read in the block, raises ValueError naming the file in plain
    words instead of pysam's message.
    """
    try:
        with htslib_silenced():  # a failure still raises in Python
            try:
                vcf = pysam.VariantFile(file_path)
            except (OSError, ValueError) as e:
                raise InputError(_unopenable(file_path, e)) from e
            with vcf:
                yield vcf
    except _UnreadableRecord as e:
        raise _record_error(file_path, e.contig) from e
    except OSError as e:
        if e.errno is not None:  # the file system's, not pysam's parse error
            raise
        raise _record_error(file_path, None) from e


def _record_error(file_path: str, contig: Optional[str]) -> InputError:
    """The error for a record htslib could not read, naming it when ``record_fault``
    finds it among ``contig``'s records (every record's for None)."""
    fault = record_fault(file_path, contig) or "it is malformed, or the file is truncated"
    return InputError(
        f"{file_path}: a VCF record cannot be read: {fault}; check the file with bcftools "
        f"view {shlex.quote(file_path)} > /dev/null"
    )


def _undeclared_notes(file_path: str, names: Sequence[str]) -> Tuple[str, ...]:
    """A warning for each FORMAT field in ``names`` that the header does not declare
    (htslib's own warning is silenced, TASKS.md B12)."""
    return tuple(
        f"{file_path}: FORMAT field {name!r} is not declared in the header; htslib reads "
        "it as text, so a number in it (such as a depth) is not used"
        for name in names
    )


def _depth_notes(
    file_path: str, states: Sequence[_SampleState], header: Any, undeclared: Sequence[str]
) -> Tuple[str, ...]:
    """A warning naming the first FORMAT DP that is not a depth (text, several values, or
    a number below zero, infinite or NaN), which is not used; none if DP is undeclared,
    which ``_undeclared_notes`` already says."""
    odd = next((s.odd_depth for s in states if s.odd_depth is not None), None)
    if odd is None or "DP" in undeclared:
        return ()
    field = header.formats["DP"]
    return (
        f"{file_path}: FORMAT DP {odd} is not a depth (one number of zero or "
        f"more; the header declares DP Type={field.type}, Number={field.number}); it is not "
        "used",
    )


def _depth_as_written(record: pysam.VariantRecord, index: int, depth: Any) -> str:
    """The sample's FORMAT DP ``depth`` as the record writes it, text in quotes: ``30,40``,
    not Python's ``30.0,40.0``. From htslib's text of the record, which is the
    file's except that a Float too large for 32 bits is ``inf``; ``_as_written`` if that
    has no DP for the sample."""
    columns = str(record).rstrip("\n").split("\t")
    keys = columns[8].split(":") if len(columns) > 8 else []
    values = columns[9 + index].split(":") if len(columns) > 9 + index else []
    written = values[keys.index("DP")] if "DP" in keys[: len(values)] else _as_written(depth)
    return f"'{written}'" if isinstance(depth, str) else written


def _as_written(value: Any) -> str:
    """A FORMAT value as the VCF writes it: several values comma-separated (``.`` for a
    missing one); never a Python tuple."""
    if isinstance(value, tuple):
        return ",".join("." if item is None else str(item) for item in value)
    return str(value)


def _unopenable(file_path: str, error: Exception) -> str:
    """Why pysam could not open ``file_path``, in plain words: pysam quotes the path as
    a byte string and says nothing of a sample named twice, which htslib refuses."""
    if isinstance(error, OSError) and error.errno not in (None, errno.ENOEXEC):
        return f"{file_path}: cannot be opened: {error.strerror}"
    duplicated = _duplicated_samples(file_path)
    if duplicated:
        return (
            f"{file_path}: the VCF header names sample {duplicated[0]!r} more than once; "
            "rename the copies so that each sample column has its own name (bcftools "
            "reheader -s)"
        )
    return (
        f"{file_path}: not a VCF or BCF file, or its header is malformed or truncated; "
        f"check it with bcftools view -h {shlex.quote(file_path)} > /dev/null"
    )


def _duplicated_samples(file_path: str) -> List[str]:
    """The sample names given more than once on a text or gzipped VCF's #CHROM line, in
    order; none if that line cannot be read."""
    line = ""
    try:
        for line in text_lines(file_path):
            if not line.startswith("##"):
                break
    except (OSError, EOFError):
        return []
    if not line.startswith("#CHROM"):
        return []
    names = line.rstrip("\n").split("\t")[VCF_FIXED_COLUMNS:]
    return [name for name, n in Counter(names).items() if n > 1]


def _check_contig_length(name: str, length: Optional[int]) -> None:
    """Refuse an mtDNA contig whose declared length is not rCRS's.

    Positions on another mtDNA reference (hg19's chrM is the Yoruba sequence
    NC_001807, 16571 bp) are shifted against rCRS and would be read as wrong alleles.
    """
    if length is not None and length != MTDNA_LENGTH:
        raise InputError(
            f"The VCF declares mtDNA contig {name!r} with length {length}, not "
            f"{MTDNA_LENGTH} (rCRS, NC_012920). Coordinates on another mtDNA reference, "
            "such as hg19 chrM (Yoruba, NC_001807, 16571 bp), are shifted against rCRS. "
            "Call the variants against rCRS or lift them over first."
        )


def _ref_mismatch(record: pysam.VariantRecord, rcrs: str) -> Optional[str]:
    """rCRS's bases under the record's REF if the REF differs from them (the VCF was
    called against another sequence: the RSRS differs at about 52 positions, and every
    position it does not list would be read as rCRS's base); None if it agrees. N and
    ambiguity codes on either side are not compared (rCRS has N at 3107)."""
    ref = _ref(record).upper()
    expected = rcrs[record.pos - 1 : record.pos - 1 + len(ref)]
    for given, base in zip(ref, expected, strict=True):
        if given != base and given in PLAIN_BASES and base in PLAIN_BASES:
            return expected
    return None


def _ref_refusal(path: str, first: Tuple[str, int, str, str], count: int) -> InputError:
    """The refusal of a VCF with ``count`` records whose REF is not rCRS's, ``first``
    (contig, position, REF, rCRS's bases) the first of them."""
    chrom, pos, ref, expected = first
    others = f" ({count} records differ)" if count > 1 else ""
    return InputError(
        f"{path}: the REF of the record at {chrom}:{pos} is {ref}, but rCRS has {expected} "
        f"there{others}: the VCF was not called against rCRS (NC_012920). Call the variants "
        "against rCRS (chrM of hg38, MT of GRCh37), or lift the calls over from hg19/Yoruba "
        "chrM to rCRS."
    )


def _in_genome(record: pysam.VariantRecord) -> bool:
    """True if the record's REF lies within rCRS 1-16569."""
    return record.pos >= 1 and record.pos + len(_ref(record)) - 1 <= MTDNA_LENGTH


def _keep_called(
    profile: AlleleProfile,
    observations: Sequence[AlleleObservation],
    variant_positions: Dict[int, List[AlleleObservation]],
) -> None:
    """Add each of ``observations`` to ``variant_positions`` by position; one calling N
    marks its position unobserved instead (an ALT of N was scored as a base
    against the tree, where a no-call is not)."""
    for obs in observations:
        if obs.major_allele == UNKNOWN_BASE:
            profile.mark_unobserved(obs.position)
        else:
            variant_positions.setdefault(obs.position, []).append(obs)


@dataclass
class _Alts:
    """The ALTs of a sample's GT 0 records (``refused``) and of its records calling an
    ALT (``called``), by ``_alt_key``, with the positions each was written at."""

    refused: Set[AltKey] = field(default_factory=set)
    called: Set[AltKey] = field(default_factory=set)
    positions: Dict[AltKey, Set[int]] = field(default_factory=dict)

    def note(self, called: bool, pos: int, ref: str, alt: str) -> None:
        """Add ``alt`` of a record with this REF, called or refused."""
        key = _alt_key(pos, ref, alt)
        if not key:
            return
        (self.called if called else self.refused).add(key)
        written = allele_observations(pos, ref, alt, 1.0, None, None, "")
        self.positions.setdefault(key, set()).update(obs.position for obs in written)

    def disputed(self) -> Tuple[Set[int], List[Tuple[int, str]]]:
        """The positions, as written, and the insertions (anchor, bases) of every ALT
        one record refuses and another calls."""
        both = self.refused & self.called
        positions = {p for key in both for p in self.positions[key]}
        insertions = [(a, b) for key in both for kind, a, b in key if kind == _INSERTED]
        return positions, insertions


def _alt_key(pos: int, ref: str, alt: str) -> AltKey:
    """What calling ``alt`` at a record with this REF says, the same however it is
    padded or wherever in a repeat it is written: (``_BASE``, position, allele) for each
    base it replaces or deletes, deletions at their 3'-most placement
    (``right_align_deleted``), and (``_INSERTED``, anchor, bases) for the bases it
    inserts (``inserted_bases``)."""
    written = allele_observations(pos, ref, alt, 1.0, None, None, "")
    placed = right_align_deleted({obs.position: obs for obs in written}, rcrs_sequence(), True)
    key = {(_BASE, obs.position, obs.major_allele) for obs in placed.values()}
    insertion = inserted_bases(pos, ref, alt)
    if insertion is not None:
        key.add((_INSERTED, insertion[0], insertion[1].upper()))
    return frozenset(key)


def _ref_span(record: pysam.VariantRecord) -> range:
    """Positions covered by the record's REF allele."""
    return range(record.pos, record.pos + len(_ref(record)))


def _ref(record: pysam.VariantRecord) -> str:
    """The record's REF allele.

    Raises:
        ValueError: If the record has none (htslib parses a VCF line without REF)
    """
    if record.ref is None:
        raise InputError(f"VCF record at {record.chrom}:{record.pos} has no REF allele")
    return record.ref


def _merge(observations: List[AlleleObservation]) -> Optional[AlleleObservation]:
    """One observation from the records called at a position, or None if they disagree.

    Records naming the same allele (duplicates) are one call with the highest fraction.
    Records naming different alleles (73 A>G and 73 A>T, or an SNP inside a called
    deletion) cannot both hold, so the position is not called; it is not heteroplasmy.
    (A GT 0 record for the called allele is checked by the caller.)
    """
    called = {allele for obs in observations for allele in obs.alleles}
    if len(called) != 1:
        return None
    best = max(observations, key=lambda obs: max(obs.alleles.values()))
    return best
