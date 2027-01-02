"""A guard on errors that do not say what to do (TASKS.md M7).

An error site is a ``raise`` of an exception (a re-raise of a name too, but not a bare
``raise``), a call of ``exit``, ``fail`` or ``abort`` on anything (``sys.exit``,
``ctx.fail``), or the builtin ``exit`` or ``quit``. SITES counts them by function
(module:function). A function with an error site is covered when a trigger in
``tests/error_triggers/`` raises there (its ``sites``, checked by running it), and is
otherwise in EXEMPT with the reason it has no trigger.

The tests fail when a function's number of sites changes, when a function with a site
has neither a trigger nor a reason, and when a trigger does not raise where it says
(a frame is credited only where the exception starts, or at a ``raise <name>`` re-raise). A
function is covered by one trigger even if it has other sites: the counts make a new
site in it seen, not tested. Errors a reader returns as a row's text, rather than
raises, are not sites; their triggers are in ``tests/error_triggers/`` all the same.
"""

from __future__ import annotations

import ast
import sys
from collections.abc import Iterator
from pathlib import Path
from types import CodeType, FrameType, TracebackType
from typing import Any

import pytest
from click.testing import CliRunner

from evehap.cli import main
from tests.error_triggers import TRIGGERS, Trigger

PACKAGE = Path(__file__).parent.parent / "evehap"

#: Error sites per function, as inventoried for M7 (2026-12-10)
SITES = {
    "adapters/alignments.py:find_rcrs_contig": 1,
    "adapters/alignments.py:_refuse_if_read": 2,
    "adapters/alignments.py:check_rcrs_contig": 3,
    "adapters/alignments.py:_cram_layout": 1,
    "adapters/alignments.py:_opened_cram": 1,
    "adapters/alignments.py:_probe": 2,
    "adapters/alignments.py:_bam_read_errors": 1,
    "adapters/alignments.py:_decoding_errors": 2,
    "adapters/alignments.py:_require_contig": 2,
    "adapters/bam.py:_count_coverage": 1,
    "adapters/bam.py:_add_past_end": 1,
    "adapters/bam.py:_refuse_if_not_rcrs": 2,
    "adapters/bam.py:BAMAdapter.__init__": 2,
    "adapters/bam.py:BAMAdapter.extract_profile": 2,
    "adapters/bam.py:BAMAdapter._count_indels": 1,
    "adapters/contigs.py:refuse_rsrs": 1,
    "adapters/fasta.py:FASTAAdapter._check_paths": 2,
    "adapters/fasta.py:FASTAAdapter._check_reference": 2,
    "adapters/fasta.py:FASTAAdapter._load_sample_sequence": 1,
    "adapters/fasta.py:FASTAAdapter._fasta_records": 1,
    "adapters/fasta.py:FASTAAdapter.list_sequences": 1,
    "adapters/fasta_alignment.py:_check_pieces": 1,
    "adapters/fasta_engines.py:_described": 1,
    "adapters/fasta_engines.py:describe": 1,
    "adapters/fasta_engines.py:comparing.compared": 1,
    "adapters/fasta_engines.py:unreached": 1,
    "adapters/fasta_switch.py:default_engine": 1,
    "adapters/engine_lines.py:counting": 1,
    "adapters/vcf_engines.py:describe_state": 1,
    "adapters/vcf_engines.py:comparing.compared": 1,
    "adapters/vcf_engines.py:unreached": 1,
    "adapters/vcf_switch.py:default_engine": 1,
    "adapters/fasta_alignment.py:_align_piece": 1,
    "adapters/fasta_placement.py:_check_unanchored_length": 3,
    "adapters/fasta_placement.py:_judged_reverse": 1,
    "adapters/fasta_reading.py:_each": 2,
    "adapters/hsd.py:parse_polymorphism": 1,
    "adapters/hsd.py:parse_range": 2,
    "adapters/hsd.py:_refuse_lost_dash": 1,
    "adapters/hsd.py:deleted_positions": 1,
    "adapters/hsd.py:HSDAdapter.list_samples": 1,
    "adapters/hsd.py:HSDAdapter.extract_profile": 3,
    "adapters/hsd.py:HSDAdapter.chosen_rows": 1,
    "adapters/hsd.py:HSDAdapter._profile": 1,
    "adapters/hsd_notation.py:checked": 1,
    "adapters/microarray.py:MicroarrayAdapter._read": 4,
    "adapters/region_alleles.py:_index": 1,
    "adapters/region_alleles.py:_pair": 1,
    "adapters/samples.py:select_samples": 2,
    "adapters/vcf.py:VCFAdapter.list_samples": 1,
    "adapters/vcf.py:VCFAdapter.extract_profile": 3,
    "adapters/vcf.py:VCFAdapter._check_paths": 4,
    "adapters/vcf.py:VCFAdapter._rcrs_records": 2,
    "adapters/vcf.py:VCFAdapter._note_earlier": 1,
    "adapters/vcf.py:VCFAdapter._mtdna_records": 1,
    "adapters/vcf.py:VCFAdapter._refuse_no_mtdna": 1,
    "adapters/vcf_records.py:_every_record": 1,
    "adapters/vcf_records.py:_open_vcf": 2,
    "adapters/vcf_records.py:_opened": 4,
    "adapters/vcf_records.py:_close": 1,
    "adapters/vcf_records.py:_check_contig_length": 1,
    "adapters/vcf_records.py:_ref": 1,
    "adapters/vcf_coverage.py:block_end": 1,
    "adapters/vcf_coverage.py:read_callable_bed": 1,
    "adapters/vcf_coverage.py:callable_regions": 4,
    "adapters/vcf_coverage.py:_interval": 4,
    "api.py:_checked_path": 2,
    "api.py:_refuse_bad_keywords": 1,
    "cli.py:_validate_method": 1,
    "cli.py:_exit_reference_data": 1,
    "cli.py:_checked_options": 2,
    "cli.py:_check_outputs_distinct": 2,
    "run.py:_provenance": 1,
    "run.py:_read_options": 1,
    "run.py:_tree_path": 2,
    "run.py:_check_root": 2,
    "run.py:_reference_path": 1,
    "run.py:_tree_type_for": 2,
    "run.py:_weights_path": 1,
    "run.py:_load_phylotree": 2,
    "run.py:_check_reference": 1,
    "cli.py:_write_results": 2,
    "run.py:_require_reads": 1,
    "cli.py:info": 2,
    "cli.py:_info_tree": 1,
    "cli.py:_info_input": 1,
    "cli.py:_first_profile": 2,
    "cli.py:damage": 2,
    "core/ancestry.py:_phylogenetic_root": 1,
    "core/ancestry.py:common_ancestor": 2,
    "core/backoff.py:place": 1,
    "core/classifier.py:Classifier.__init__": 1,
    "core/classifier.py:check_method": 2,
    "core/damage.py:count_reads": 2,
    "core/damage.py:require_measured": 1,
    "core/derived_weights.py:weight_of": 1,
    "core/expected.py:make_polarity": 1,
    "core/expected.py:_against_reference": 1,
    "core/hotspots.py:_parse": 1,
    "core/library.py:check_library": 1,
    "core/mitoleaf_json.py:tree_from_bytes": 5,
    "core/mitoleaf_polys.py:parse_mitoleaf_poly": 1,
    "core/names.py:normalise_name": 1,
    "core/native_scorer.py:<module>": 1,
    "core/phylotree.py:Phylotree.load": 1,
    "core/phylotree.py:Phylotree.load_mitoleaf": 1,
    "core/phylotree.py:Phylotree.require_polys": 1,
    "core/phylotree.py:Phylotree.load_xml": 1,
    "core/phylotree.py:_xml_root": 2,
    "core/phylotree.py:Phylotree._parse_haplogroup_element": 3,
    "core/phylotree.py:Phylotree._add_defining_mutation": 1,
    "core/polys.py:_build": 2,
    "core/polys.py:parse_poly": 1,
    "core/profile.py:AlleleObservation.__post_init__": 3,
    "core/profile.py:AlleleObservation.major_allele": 1,
    "core/profile.py:AlleleProfile.copy_with": 1,
    "core/profile.py:AlleleProfile.add_insertion": 2,
    "core/profile.py:AlleleProfile.add_unknown_insertion": 2,
    "core/profile_facts.py:_checked": 1,
    "core/shared_observations.py:_refuse_unless_plain": 1,
    "core/reported.py:placed_result": 1,
    "core/roots.py:rcrs_sequence": 2,
    "core/roots.py:redundant_substitutions": 1,
    "core/roots.py:root_votes": 1,
    "core/roots.py:choose_root": 2,
    "core/roots.py:check_stated_root": 1,
    "core/roots.py:verify_polarity": 1,
    "core/scorer.py:default_engine": 1,
    "core/weights.py:load_mutation_weights": 1,
    "debug.py:DebugGroup.invoke": 3,
    "download_checks.py:check_body": 3,
    "download_http.py:_bounded": 1,
    "download_http.py:_SameOriginRedirectHandler.redirect_request": 2,
    "downloads.py:get_resource_path": 1,
    "downloads.py:_check_received": 2,
    "downloads.py:_check_deadline": 1,
    "downloads.py:_stream_body": 1,
    "downloads.py:_check_pinned": 1,
    "downloads.py:_check_encoding": 1,
    "downloads.py:_check_declared": 1,
    "downloads.py:download": 1,
    "downloads.py:_download_all": 1,
    "downloads.py:_refuse_references": 1,
    "downloads.py:_refuse_ignored": 1,
    "downloads.py:_chosen_resources": 1,
    "downloads.py:_check_updates": 2,
    "inputs.py:refuse_sample_id": 1,
    "inputs.py:refuse_include_filtered": 1,
    "inputs.py:refuse_notation": 1,
    "inputs.py:check_callable_bed": 2,
    "inputs.py:get_adapter": 2,
    "worker_handover.py:handed_bytes": 1,
    "worker_handover.py:Opened.__reduce__": 1,
    "notice.py:bundled_sources": 3,
    "output/output_path.py:check_output_path": 4,
    "output/output_path.py:_write_target": 2,
    "output/output_path.py:_aliased": 1,
    "output/output_path.py:write_output": 1,
    "reference_fasta.py:rcrs_name": 3,
    "skill_install.py:install_skill": 3,
    "skill_install.py:_check_parent": 2,
    "skill_install.py:_check_target": 4,
    # Downloading a tree and finding it by name (TASKS.md H11, 2026-12-29)
    "data_dir.py:data_dir": 1,
    "download_http.py:_SchemeRedirectHandler.redirect_request": 1,
    "downloads.py:_outdir": 1,
    "tree_commands.py:_refuse_beside": 1,
    "tree_commands.py:run_request": 2,
    "tree_commands.py:tree_request": 3,
    "tree_fetch.py:_check_mitoleaf": 1,
    "tree_fetch.py:_check_tree": 2,
    "tree_fetch.py:_tree_member": 2,
    "tree_fetch.py:checked_sha256": 1,
    "tree_fetch.py:checked_url": 3,
    "tree_fetch.py:checked_version": 1,
    "tree_fetch.py:fetch_url_tree": 2,
    "tree_fetch.py:read_url": 2,
    "tree_fetch.py:resolve_commit": 1,
    "tree_fetch.py:tree_file_name": 2,
    "tree_fetch.py:tree_from_archive": 1,
    "tree_fetch.py:_member_bytes": 3,
    "tree_fetch.py:_checked_weights": 1,
    "tree_weights.py:_content": 2,
    "tree_weights.py:checked_text": 2,
    "tree_weights.py:_line_weight": 4,
    "tree_weights.py:weights_of_text": 2,
    "tree_weights.py:_read_once": 2,
    "tree_weights.py:recorded_weights": 1,
    "tree_weights.py:check_fit": 1,
    "run.py:_check_weights": 3,
    "tree_store.py:_pinned_tree": 1,
    "tree_store.py:_require_pinned": 1,
    "run.py:check_options": 1,
    "tree_store.py:resolve_tree": 1,
}

API_ONLY = "Python API only: the CLI checks this first, or does not call it"
INVARIANT = "an invariant: reaching it is a bug, and the CLI reports it as one"
BUNDLED = "bundled data: fails only on a broken installation, and says to reinstall"
DOWNLOAD = "a download: needs a server (tests/test_download_*.py)"
TREE_DOWNLOAD = (
    "a download: needs a server (tests/test_download_url.py, "
    "tests/test_download_tree_version.py)"
)
FASTA_COMPARISON = (
    "the comparison of the two FASTA readers (TASKS.md R13), which the tests and "
    "scripts/compare_fasta_engines.py use and no command imports (tests/test_fasta_engines.py)"
)
VCF_COMPARISON = (
    "the comparison of the two VCF readers (TASKS.md R17), which the tests and "
    "scripts/compare_vcf_engines.py use and no command imports (tests/test_vcf_engines.py)"
)
NO_TRIGGER = "reached by the CLI; no trigger yet: "
NO_HOME = NO_TRIGGER + "a machine with no home directory (tests/test_tree_by_name.py)"
VANISHED_TREE = NO_TRIGGER + "the --tree file removed after the CLI found it (a race)"
CRAM = NO_TRIGGER + "a CRAM and its reference"
SECOND_READ = NO_TRIGGER + "a read failure after _count_coverage read the reads (bam-no-index)"
CUSTOM_TREE = (
    NO_TRIGGER + "a custom --tree written so (tests/test_tree_input_errors.py, tests/test_core/)"
)

#: Functions with an error site and no trigger, and why
EXEMPT = {
    "adapters/alignments.py:_refuse_if_read": NO_TRIGGER + "reads beside an rCRS contig",
    "adapters/alignments.py:_cram_layout": CRAM,
    "adapters/alignments.py:_opened_cram": CRAM,
    "adapters/alignments.py:_decoding_errors": CRAM,
    "adapters/alignments.py:_require_contig": CRAM,
    "adapters/bam.py:_add_past_end": SECOND_READ,
    "adapters/bam.py:BAMAdapter._count_indels": SECOND_READ,
    "adapters/bam.py:BAMAdapter.__init__": API_ONLY,
    "adapters/fasta.py:FASTAAdapter._check_paths": API_ONLY,
    "adapters/fasta.py:FASTAAdapter._check_reference": API_ONLY,
    "adapters/fasta.py:FASTAAdapter._load_sample_sequence": API_ONLY,
    "adapters/fasta.py:FASTAAdapter._fasta_records": API_ONLY,
    "adapters/fasta.py:FASTAAdapter.list_sequences": API_ONLY,
    "adapters/fasta_alignment.py:_align_piece": INVARIANT,
    "adapters/fasta_engines.py:_described": FASTA_COMPARISON,
    "adapters/fasta_engines.py:describe": FASTA_COMPARISON,
    "adapters/fasta_engines.py:comparing.compared": FASTA_COMPARISON,
    "adapters/fasta_engines.py:unreached": FASTA_COMPARISON,
    "adapters/fasta_switch.py:default_engine": (
        "EVEHAP_FASTA, an internal switch for the tests and the proof (TASKS.md R13), names no "
        "reader: the CLI reports the message as an unexpected error (tests/test_fasta_engines.py)"
    ),
    "adapters/engine_lines.py:counting": VCF_COMPARISON,
    "adapters/vcf_engines.py:describe_state": VCF_COMPARISON,
    "adapters/vcf_engines.py:comparing.compared": VCF_COMPARISON,
    "adapters/vcf_engines.py:unreached": VCF_COMPARISON,
    "adapters/vcf_switch.py:default_engine": (
        "EVEHAP_VCF, an internal switch for the tests and the proof (TASKS.md R17), names no "
        "reader: the CLI reports the message as an unexpected error (tests/test_vcf_engines.py)"
    ),
    "adapters/hsd.py:HSDAdapter.list_samples": API_ONLY,
    "adapters/hsd_notation.py:checked": API_ONLY,
    "adapters/hsd.py:HSDAdapter.extract_profile": API_ONLY,
    "adapters/hsd.py:HSDAdapter.chosen_rows": API_ONLY,
    "worker_handover.py:handed_bytes": (
        "in a worker process: the open file it was handed does not hold the bytes the run "
        "wrote, which takes the descriptor's number coming to mean another file "
        "(tests/test_workers_start.py)"
    ),
    "worker_handover.py:Opened.__reduce__": INVARIANT,
    "adapters/region_alleles.py:_index": INVARIANT,
    "adapters/region_alleles.py:_pair": INVARIANT,
    "adapters/vcf.py:VCFAdapter.list_samples": API_ONLY,
    "adapters/vcf.py:VCFAdapter.extract_profile": API_ONLY,
    "adapters/vcf.py:VCFAdapter._check_paths": API_ONLY,
    "adapters/vcf.py:VCFAdapter._note_earlier": NO_TRIGGER + "the file changes while it is read",
    "adapters/vcf_records.py:_every_record": "an internal signal, reported as vcf-bad-record",
    "adapters/vcf.py:VCFAdapter._mtdna_records": (
        "an internal signal (_UnreadableRecord), as vcf-bad-record raises for an unindexed VCF; no "
        "trigger yet for a bad record in an indexed one"
    ),
    "adapters/vcf_records.py:_close": NO_TRIGGER
    + "pysam raising when it closes a file whose block read without an error. No input "
    "was found that does: a read error met once at 19 points of a file on four pysam "
    "versions showed while reading or opening, never only at close "
    "(tests/test_vcf_plain_gzip.py makes close raise)",
    "adapters/vcf_records.py:_ref": NO_TRIGGER + "a record with no REF that htslib reads",
    "adapters/vcf_coverage.py:callable_regions": API_ONLY,
    "api.py:_checked_path": API_ONLY,
    "api.py:_refuse_bad_keywords": API_ONLY,
    "run.py:_weights_path": BUNDLED,
    "run.py:_reference_path": BUNDLED,
    "run.py:_check_reference": BUNDLED,
    "reference_fasta.py:rcrs_name": BUNDLED,
    "core/ancestry.py:_phylogenetic_root": INVARIANT,
    "core/ancestry.py:common_ancestor": INVARIANT,
    "core/backoff.py:place": INVARIANT,
    "core/classifier.py:Classifier.__init__": API_ONLY,
    "core/derived_weights.py:weight_of": API_ONLY,
    "core/expected.py:make_polarity": INVARIANT,
    "core/expected.py:_against_reference": CUSTOM_TREE,
    "core/hotspots.py:_parse": BUNDLED,
    "core/library.py:check_library": API_ONLY,
    "core/mitoleaf_polys.py:parse_mitoleaf_poly": CUSTOM_TREE,
    "core/names.py:normalise_name": CUSTOM_TREE,
    "core/native_scorer.py:<module>": (
        NO_TRIGGER + "an install without its compiled module: the import of evehap itself "
        "fails, before any command (tests/test_rust_extension.py, in a process of its own)"
    ),
    "core/phylotree.py:Phylotree.load": VANISHED_TREE,
    "core/phylotree.py:Phylotree.load_mitoleaf": VANISHED_TREE,
    "core/phylotree.py:Phylotree.load_xml": VANISHED_TREE,
    "core/phylotree.py:Phylotree._parse_haplogroup_element": CUSTOM_TREE,
    "core/phylotree.py:Phylotree._add_defining_mutation": CUSTOM_TREE,
    "core/polys.py:_build": CUSTOM_TREE,
    "core/polys.py:parse_poly": CUSTOM_TREE,
    "core/profile.py:AlleleObservation.__post_init__": INVARIANT,
    "core/profile.py:AlleleObservation.major_allele": INVARIANT,
    "core/profile.py:AlleleProfile.copy_with": INVARIANT,
    "core/profile.py:AlleleProfile.add_insertion": INVARIANT,
    "core/profile.py:AlleleProfile.add_unknown_insertion": INVARIANT,
    "core/profile_facts.py:_checked": INVARIANT,
    "core/shared_observations.py:_refuse_unless_plain": INVARIANT,
    "core/reported.py:placed_result": INVARIANT,
    "core/roots.py:rcrs_sequence": BUNDLED,
    "core/roots.py:redundant_substitutions": CUSTOM_TREE,
    "core/roots.py:root_votes": CUSTOM_TREE,
    "core/roots.py:check_stated_root": CUSTOM_TREE,
    "core/roots.py:verify_polarity": CUSTOM_TREE,
    "core/scorer.py:default_engine": (
        "EVEHAP_SCORER, an internal switch for the tests and the proof (TASKS.md R12), names no "
        "engine: the CLI reports the message as an unexpected error (tests/test_scorer_engines.py)"
    ),
    "core/weights.py:load_mutation_weights": API_ONLY,
    "debug.py:DebugGroup.invoke": "Ctrl-C and a closed pipe exit quietly; a bug says to report it",
    "download_checks.py:check_body": DOWNLOAD,
    "download_http.py:_bounded": DOWNLOAD,
    "download_http.py:_SameOriginRedirectHandler.redirect_request": DOWNLOAD,
    "downloads.py:get_resource_path": API_ONLY,
    "downloads.py:_check_received": DOWNLOAD,
    "downloads.py:_check_deadline": DOWNLOAD,
    "downloads.py:_stream_body": DOWNLOAD,
    "downloads.py:_check_pinned": DOWNLOAD,
    "downloads.py:_check_encoding": DOWNLOAD,
    "downloads.py:_check_declared": DOWNLOAD,
    "downloads.py:download": DOWNLOAD,
    "downloads.py:_download_all": DOWNLOAD,
    "downloads.py:_check_updates": DOWNLOAD,
    "downloads.py:_outdir": NO_HOME,
    "data_dir.py:data_dir": NO_HOME,
    "tree_store.py:resolve_tree": NO_HOME,
    "download_http.py:_SchemeRedirectHandler.redirect_request": TREE_DOWNLOAD,
    "tree_commands.py:run_request": TREE_DOWNLOAD,
    "tree_fetch.py:_check_mitoleaf": TREE_DOWNLOAD,
    "tree_fetch.py:_check_tree": TREE_DOWNLOAD,
    "tree_fetch.py:_tree_member": TREE_DOWNLOAD,
    "tree_fetch.py:fetch_url_tree": TREE_DOWNLOAD,
    "tree_fetch.py:read_url": TREE_DOWNLOAD,
    "tree_fetch.py:resolve_commit": TREE_DOWNLOAD,
    "tree_fetch.py:tree_from_archive": TREE_DOWNLOAD,
    "tree_fetch.py:_member_bytes": TREE_DOWNLOAD,
    "tree_fetch.py:_checked_weights": "a download: needs a server (tests/test_download_weights.py)",
    "notice.py:bundled_sources": BUNDLED,
    "output/output_path.py:_aliased": NO_TRIGGER + "an output whose directory cannot be listed",
    "output/output_path.py:write_output": NO_TRIGGER + "a write that fails (a full disk)",
}


#: Methods that exit with an error, on any receiver (sys.exit, ctx.fail, ctx.abort)
EXIT_METHODS = {"exit", "fail", "abort"}
#: Builtins that exit
EXIT_BUILTINS = {"exit", "quit"}


def _site_lines() -> dict[str, list[tuple[int, int]]]:
    """The lines of each error site, by function (module:function)."""
    lines: dict[str, list[tuple[int, int]]] = {}
    for path in sorted(PACKAGE.rglob("*.py")):
        module = path.relative_to(PACKAGE).as_posix()
        for scope, node in _walk(ast.parse(path.read_text()), []):
            if isinstance(node, (ast.Raise, ast.Call)) and _is_site(node):
                key = f"{module}:{'.'.join(scope) or '<module>'}"
                lines.setdefault(key, []).append((node.lineno, node.end_lineno or node.lineno))
    return lines


def _walk(node: ast.AST, scope: list[str]) -> Iterator[tuple[list[str], ast.AST]]:
    """Every node under ``node``, with the names of the classes and functions it is in."""
    for child in ast.iter_child_nodes(node):
        yield scope, child
        named = isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef))
        inner = scope + [child.name] if named else scope  # type: ignore[attr-defined]
        yield from _walk(child, inner)


def _is_site(node: ast.AST) -> bool:
    """Whether ``node`` raises an exception, or calls exit, fail or abort on anything
    (sys.exit, ctx.fail), or the builtin exit or quit."""
    if isinstance(node, ast.Raise):
        return node.exc is not None
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
        return node.func.attr in EXIT_METHODS
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
        return node.func.id in EXIT_BUILTINS
    return False


def _site_of(code: CodeType) -> str:
    """The function (module:function) ``code`` is."""
    module = Path(code.co_filename).relative_to(PACKAGE.resolve()).as_posix()
    return f"{module}:{code.co_qualname.replace('.<locals>', '')}"


def _reraise_lines() -> dict[str, set[int]]:
    """The lines of each bare ``raise <name>`` re-raise, by function: an exception raised
    deeper and thrown again from there."""
    lines: dict[str, set[int]] = {}
    for path in sorted(PACKAGE.rglob("*.py")):
        module = path.relative_to(PACKAGE).as_posix()
        for scope, node in _walk(ast.parse(path.read_text()), []):
            if isinstance(node, ast.Raise) and isinstance(node.exc, ast.Name):
                key = f"{module}:{'.'.join(scope) or '<module>'}"
                lines.setdefault(key, set()).add(node.lineno)
    return lines


def _deeper_in_package(traceback: TracebackType | None, package: str) -> bool:
    """Whether the exception came up from a package frame below this one."""
    deeper = traceback.tb_next if traceback is not None else None
    while deeper is not None:
        if deeper.tb_frame.f_code.co_filename.startswith(package):
            return True
        deeper = deeper.tb_next
    return False


def _raised_sites(trigger: Trigger, tmp_path: Path) -> set[str]:
    """The functions where running ``trigger`` raises, re-raises or exits at an error
    site. A package frame is credited at a site's line only if the exception did not come
    up from a deeper package frame (``raise X(helper())`` whose helper raises is the
    helper's), or if the site there is a bare ``raise <name>`` re-raise."""
    package = str(PACKAGE.resolve())
    seen: set[tuple[CodeType, int, bool]] = set()

    def local(frame: FrameType, event: str, arg: Any) -> Any:
        if event == "exception":
            seen.add((frame.f_code, frame.f_lineno, _deeper_in_package(arg[2], package)))
        return local

    def tracer(frame: FrameType, event: str, arg: Any) -> Any:
        if not frame.f_code.co_filename.startswith(package):
            return None
        frame.f_trace_lines = False
        return local

    args = trigger.build(tmp_path)
    previous = sys.gettrace()
    sys.settrace(tracer)
    try:
        CliRunner().invoke(main, args)
    finally:
        sys.settrace(previous)
    lines, reraises = _site_lines(), _reraise_lines()
    return {
        _site_of(code)
        for code, line, deeper in seen
        if any(start <= line <= end for start, end in lines.get(_site_of(code), []))
        and (not deeper or line in reraises.get(_site_of(code), set()))
    }


def _covered() -> set[str]:
    return {site for trigger in TRIGGERS for site in trigger.sites}


def test_every_error_site_is_inventoried() -> None:
    counts = {key: len(found) for key, found in _site_lines().items()}
    assert counts == SITES


def test_every_function_with_an_error_site_has_a_trigger_or_a_reason() -> None:
    assert set(_site_lines()) - _covered() - set(EXEMPT) == set()


def test_no_function_with_a_trigger_is_exempt() -> None:
    assert _covered() & set(EXEMPT) == set()


def test_every_exempt_function_has_an_error_site() -> None:
    assert set(EXEMPT) - set(SITES) == set()


def test_every_trigger_names_where_it_raises() -> None:
    assert [t.name for t in TRIGGERS if not t.sites] == []


@pytest.mark.parametrize(
    "trigger",
    [pytest.param(t, id=t.name, marks=[pytest.mark.slow] if t.slow else []) for t in TRIGGERS],
)
def test_the_trigger_raises_where_it_says(trigger: Trigger, tmp_path: Path) -> None:
    assert set(trigger.sites) <= _raised_sites(trigger, tmp_path)


def test_the_guard_sees_a_raise_of_an_input_error() -> None:
    assert _is_site(ast.parse("raise InputError('x')").body[0])


def test_the_guard_sees_a_re_raise_of_a_name() -> None:
    assert _is_site(ast.parse("raise first").body[0])


def test_the_guard_does_not_count_a_bare_raise() -> None:
    assert not _is_site(ast.parse("raise").body[0])


def test_the_guard_sees_a_sys_exit() -> None:
    assert _is_site(ast.parse("sys.exit(1)").body[0].value)  # type: ignore[attr-defined]


def test_the_guard_sees_a_ctx_fail() -> None:
    assert _is_site(ast.parse("ctx.fail('x')").body[0].value)  # type: ignore[attr-defined]


@pytest.mark.parametrize(
    "call",
    [
        "click.get_current_context().fail('x')",
        "context.exit(1)",
        "ctx.abort()",
        "exit(1)",
        "quit()",
    ],
)
def test_the_guard_sees_any_exit_call(call: str) -> None:
    assert _is_site(ast.parse(call).body[0].value)  # type: ignore[attr-defined]


def test_the_guard_does_not_count_another_call() -> None:
    assert not _is_site(ast.parse("ctx.echo('x')").body[0].value)  # type: ignore[attr-defined]


def _helper_that_raises() -> str:
    raise ValueError("deeper")


def test_an_exception_from_a_deeper_frame_is_seen_as_such() -> None:
    try:
        raise ValueError(_helper_that_raises())
    except ValueError as error:
        traceback = error.__traceback__
    assert _deeper_in_package(traceback, __file__)


def test_an_exception_raised_here_is_not_seen_as_deeper() -> None:
    try:
        raise ValueError("here")
    except ValueError as error:
        traceback = error.__traceback__
    assert not _deeper_in_package(traceback, __file__)
