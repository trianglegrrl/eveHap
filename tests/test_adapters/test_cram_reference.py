"""CRAM decoding: the reference lookup override and a reference that does not match.

While a CRAM is decoded, ``REF_PATH`` and ``REF_CACHE`` point at an empty directory so
htslib never downloads a reference or writes to the user's cache (TASKS.md B15). The
override was a plain save-and-restore: two CRAMs open at once and closed in the order
they were opened left the variables pointing at a deleted temporary directory, and
threads could interleave the same way.
"""

from __future__ import annotations

import os
import threading
from contextlib import ExitStack
from pathlib import Path

import pysam
import pytest

from evehap.adapters.alignments import open_alignments, rcrs_md5
from tests.truth.bam_writer import write_damaged_bam
from tests.truth.haplotype import all_haplotypes, rcrs_sequence

USER_REF_PATH = "/user/ref/path/%s"
USER_REF_CACHE = "/user/ref/cache/%s"
THREADS = 8
ROUNDS = 5


@pytest.fixture
def user_lookup(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("REF_PATH", USER_REF_PATH)
    monkeypatch.setenv("REF_CACHE", USER_REF_CACHE)


def _lookup() -> tuple:
    return os.environ.get("REF_PATH"), os.environ.get("REF_CACHE")


def _fasta(path: Path, sequence: str) -> Path:
    path.write_text(f">chrM\n{sequence}\n")
    pysam.faidx(str(path))
    return path


def _cram(tmp_path: Path, name: str, sequence: str) -> Path:
    """A CRAM of simulated reads encoded against ``sequence`` (named chrM); htslib
    writes that sequence's M5 into the header. The reference is deleted."""
    raw = write_damaged_bam(tmp_path / f"{name}.raw.bam", all_haplotypes("rcrs")["J1c2"], depth=2.0)
    sq = {"SN": "chrM", "LN": len(sequence)}
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [sq]}
    bam = tmp_path / f"{name}.bam"
    with pysam.AlignmentFile(str(raw)) as src, pysam.AlignmentFile(
        str(bam), "wb", header=header
    ) as out:
        for read in src:
            out.write(
                pysam.AlignedSegment.from_dict({**read.to_dict(), "ref_name": "chrM"}, out.header)
            )
    ref = _fasta(tmp_path / f"{name}.fa", sequence)
    cram = tmp_path / f"{name}.cram"
    pysam.samtools.view("-C", "-T", str(ref), "-o", str(cram), str(bam), catch_stdout=False)
    pysam.index(str(cram))
    for path in (ref, Path(f"{ref}.fai")):
        path.unlink()
    return cram


class TestReferenceLookup:
    def test_lookup_points_at_an_empty_directory_while_decoding(
        self, tmp_path: Path, user_lookup: None
    ) -> None:
        """Fails if the override is removed: htslib would use the user's REF_PATH (by
        default a download from the EBI) and write to their REF_CACHE."""
        cram = _cram(tmp_path, "rcrs", rcrs_sequence())
        with open_alignments(str(cram)) as handle:
            path, cache = _lookup()
            assert handle.is_cram
            assert path != USER_REF_PATH and cache != USER_REF_CACHE
            directory = Path(path.replace("%s", ""))
            assert directory.is_dir()
            assert not (directory / rcrs_md5()).exists()
        assert _lookup() == (USER_REF_PATH, USER_REF_CACHE)

    def test_out_of_order_close_restores_the_lookup(
        self, tmp_path: Path, user_lookup: None
    ) -> None:
        """Two CRAMs open at once, closed first-opened first: the second stayed open
        without the override, then restored the first's deleted directory."""
        cram = _cram(tmp_path, "rcrs", rcrs_sequence())
        first, second = ExitStack(), ExitStack()
        first.enter_context(open_alignments(str(cram)))
        second.enter_context(open_alignments(str(cram)))
        first.close()
        assert _lookup() != (USER_REF_PATH, USER_REF_CACHE)
        second.close()
        assert _lookup() == (USER_REF_PATH, USER_REF_CACHE)

    def test_threads_restore_the_lookup(self, tmp_path: Path, user_lookup: None) -> None:
        cram = _cram(tmp_path, "rcrs", rcrs_sequence())
        errors: list = []
        barrier = threading.Barrier(THREADS)

        def work() -> None:
            barrier.wait()
            for _ in range(ROUNDS):
                try:
                    with open_alignments(str(cram)) as handle:
                        sum(1 for _ in handle.fetch("chrM"))
                        if _lookup()[0] == USER_REF_PATH:
                            errors.append("user REF_PATH visible while decoding")
                except Exception as e:  # noqa: BLE001 - reported below
                    errors.append(repr(e))

        threads = [threading.Thread(target=work) for _ in range(THREADS)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        assert not errors
        assert _lookup() == (USER_REF_PATH, USER_REF_CACHE)

    def test_an_error_inside_the_block_restores_the_lookup(
        self, tmp_path: Path, user_lookup: None
    ) -> None:
        cram = _cram(tmp_path, "rcrs", rcrs_sequence())
        with pytest.raises(RuntimeError):
            with open_alignments(str(cram)):
                raise RuntimeError("boom")
        assert _lookup() == (USER_REF_PATH, USER_REF_CACHE)

    def test_unset_lookup_is_unset_again(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.delenv("REF_PATH", raising=False)
        monkeypatch.delenv("REF_CACHE", raising=False)
        cram = _cram(tmp_path, "rcrs", rcrs_sequence())
        with open_alignments(str(cram)):
            pass
        assert _lookup() == (None, None)
