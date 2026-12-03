"""Read and classify each input file given to ``evehap classify``.

Format detection, the adapter for a format, and the per-file classification with its
progress lines on stderr. Moved out of ``evehap.cli``, which re-exports ``detect_format``
and ``get_adapter``.
"""

from pathlib import Path
from typing import Any, Dict, Optional

import click

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.hsd import HSDAdapter
from evehap.adapters.microarray import MicroarrayAdapter
from evehap.adapters.vcf import VCFAdapter
from evehap.core.classifier import Classifier
from evehap.core.damage import DamageFilter
from evehap.core.library_fit import CANNOT_TELL, fit_library
from evehap.output.result import HaplogroupResult, format_confidence

# Warning code: the damage fits the other library type than --library-type (TASKS.md H6)
LIBRARY_MISMATCH = "LIBRARY_MISMATCH"

# The bundled rCRS, used when no reference path is given
BUNDLED_REFERENCE = Path(__file__).parent / "data" / "reference" / "rCRS.fasta"


def detect_format(file_path: str) -> str:
    """Detect input file format from extension.

    Args:
        file_path: Path to input file

    Returns:
        Format name ('bam', 'vcf', 'fasta', 'hsd', 'microarray')
    """
    path = Path(file_path)
    suffix = path.suffix.lower()

    if suffix in (".bam", ".cram"):
        return "bam"
    elif suffix in (".vcf", ".bcf") or path.name.lower().endswith((".vcf.gz", ".vcf.bgz")):
        return "vcf"
    elif suffix in (".fasta", ".fa", ".fna"):
        return "fasta"
    elif suffix == ".hsd":
        return "hsd"
    elif suffix in (".txt", ".csv"):
        return "microarray"
    else:
        return "unknown"


def get_adapter(
    format_name: str,
    reference_path: Optional[str] = None,
    sample_id: Optional[str] = None,
    include_filtered: bool = False,
    bam_options: Optional[Dict[str, Any]] = None,
):
    """Get the appropriate adapter for a format.

    Args:
        format_name: Format name
        reference_path: Path to reference FASTA
        sample_id: Sample ID for multi-sample files (VCF, HSD)
        include_filtered: VCF only: read records whose FILTER is not PASS
        bam_options: BAM only: BAMAdapter keyword arguments (min_depth,
            min_major_fraction)

    Returns:
        InputAdapter instance
    """
    ref_path = reference_path or str(BUNDLED_REFERENCE)

    if format_name == "bam":
        return BAMAdapter(reference_path=ref_path, **(bam_options or {}))
    elif format_name == "vcf":
        return VCFAdapter(
            reference_path=ref_path, sample_id=sample_id, include_filtered=include_filtered
        )
    elif format_name == "fasta":
        return FASTAAdapter(reference_path=ref_path)
    elif format_name == "hsd":
        return HSDAdapter(reference_path=ref_path)
    elif format_name == "microarray":
        return MicroarrayAdapter()
    else:
        raise ValueError(f"Unknown format: {format_name}")


def classify_file(
    input_file: str,
    input_format: str,
    adapter_args: tuple,
    classifier: Classifier,
    dmg_filter: Optional[DamageFilter],
    quiet: bool,
) -> Optional[HaplogroupResult]:
    """Classify one input file, or None, with the reason on stderr, if it cannot be."""
    if not quiet:
        click.echo(f"Processing: {input_file}", err=True)
    try:
        fmt = input_format if input_format != "auto" else detect_format(input_file)
        if fmt == "unknown":
            click.echo(f"  Warning: Cannot detect format for {input_file}", err=True)
            return None
        adapter = get_adapter(fmt, *adapter_args)
        profile = adapter.extract_profile(input_file, damage_filter=dmg_filter)
        result = classifier.classify(profile)
        if dmg_filter is not None:
            warn_on_library_mismatch(input_file, dmg_filter.library, result, quiet)
    except Exception as e:
        click.echo(f"  Error: {e}", err=True)
        return None
    if not quiet:
        _echo_result(result)
    return result


def _echo_result(result: HaplogroupResult) -> None:
    """The per-sample progress lines: the damage filter's count and the call."""
    if result.damage_filtered:
        click.echo(
            f"  Damage filter: {result.damage_masked_bases:,} terminal read bases ignored",
            err=True,
        )
    click.echo(
        f"  → {result.haplogroup} "
        f"(confidence: {format_confidence(result.confidence)}, quality: {result.quality})",
        err=True,
    )


def warn_on_library_mismatch(
    path: str, library: str, result: HaplogroupResult, quiet: bool
) -> None:
    """Add LIBRARY_MISMATCH and, unless ``quiet``, say so on stderr when the damage fits
    the other library type (TASKS.md H6). A warning only: the filter keeps the library it
    was given, and a fit that cannot tell says nothing. Like the other per-sample lines
    (the call, the damage filter's count) the stderr line follows -q; the code stays in
    the result, as BACKED_OFF and the other QC codes do. A fit that could not be measured
    is reported whatever -q says: nothing else records it. Any failure of the fit is caught
    here: the sample is already classified, and the outer handler would drop its call."""
    try:
        fitted = fit_library(path).verdict
    except Exception as e:  # advisory pass: the note names the error
        click.echo(f"  Warning: library fit not measured: {e}", err=True)
        return
    if fitted in (CANNOT_TELL, library):
        return
    result.warnings.append(LIBRARY_MISMATCH)
    if quiet:
        return
    click.echo(
        f"  Warning: {result.sample_id}: the damage fits a {fitted} library, not "
        f"--library-type {library}; filtered as {library} (see evehap damage)",
        err=True,
    )
