"""CRAM decoding: the reference lookup override and a reference that does not match.

While a CRAM is decoded, ``REF_PATH`` and ``REF_CACHE`` point at an empty directory so
htslib never downloads a reference or writes to the user's cache (TASKS.md B15). The
override was a plain save-and-restore: two CRAMs open at once and closed in the order
they were opened left the variables pointing at a deleted temporary directory, and
threads could interleave the same way. A CRAM whose reference differed from the one used
to decode it failed with htslib's "truncated file".
"""

from __future__ import annotations

import hashlib
import os
import threading
from contextlib import ExitStack
from pathlib import Path

import pysam
import pytest

from evehap.adapters.alignments import open_alignments, rcrs_md5
from evehap.adapters.bam import BAMAdapter
from evehap.core.damage import DamageFilter
from tests.truth.bam_writer import write_damaged_bam
from tests.truth.haplotype import all_haplotypes, rcrs_sequence

USER_REF_PATH = "/user/ref/path/%s"
USER_REF_CACHE = "/user/ref/cache/%s"
# Every this many bases the "other" reference differs from rCRS
CHANGE_EVERY = 50
THREADS = 8
ROUNDS = 5


@pytest.fixture
def user_lookup(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("REF_PATH", USER_REF_PATH)
    monkeypatch.setenv("REF_CACHE", USER_REF_CACHE)


def _lookup() -> tuple:
    return os.environ.get("REF_PATH"), os.environ.get("REF_CACHE")


def _other_sequence() -> str:
    """rCRS with every CHANGE_EVERY-th base changed: same length, another sequence."""
    swap = {"A": "C", "C": "G", "G": "T", "T": "A"}
    return "".join(
        swap.get(b, "A") if i % CHANGE_EVERY == 0 else b for i, b in enumerate(rcrs_sequence())
    )


def _fasta(path: Path, sequence: str) -> Path:
    path.write_text(f">chrM\n{sequence}\n")
    pysam.faidx(str(path))
    return path


def _cram(
    tmp_path: Path, name: str, sequence: str, embed: bool = False, depth: float = 2.0
) -> Path:
    """A CRAM of simulated reads encoded against ``sequence`` (named chrM); htslib
    writes that sequence's M5 into the header, and with ``embed`` the sequence itself.
    The reference is deleted."""
    raw = write_damaged_bam(
        tmp_path / f"{name}.raw.bam", all_haplotypes("rcrs")["J1c2"], depth=depth
    )
    sq = {"SN": "chrM", "LN": len(sequence)}
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [sq]}
    bam = tmp_path / f"{name}.bam"
    with (
        pysam.AlignmentFile(str(raw)) as src,
        pysam.AlignmentFile(str(bam), "wb", header=header) as out,
    ):
        for read in src:
            out.write(
                pysam.AlignedSegment.from_dict({**read.to_dict(), "ref_name": "chrM"}, out.header)
            )
    ref = _fasta(tmp_path / f"{name}.fa", sequence)
    cram = tmp_path / f"{name}.cram"
    embedding = ["--output-fmt-option", "embed_ref=1"] if embed else []
    pysam.samtools.view(
        *embedding, "-C", "-T", str(ref), "-o", str(cram), str(bam), catch_stdout=False
    )
    pysam.index(str(cram))
    for path in (ref, Path(f"{ref}.fai")):
        path.unlink()
    return cram


def _strip_m5(cram: Path) -> Path:
    """Rewrite the header without M5 or UR (as ``samtools reheader`` can)."""
    header = cram.parent / f"{cram.stem}.sam"
    header.write_text("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrM\tLN:16569\n")
    pysam.samtools.reheader("-i", str(header), str(cram), catch_stdout=False)
    pysam.index(str(cram))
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
            assert path != USER_REF_PATH
            assert cache != USER_REF_CACHE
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


def _readers(cram: Path, reference=None) -> dict:
    return {
        "count_coverage": lambda: BAMAdapter(reference_path=reference).extract_profile(str(cram)),
        "read loop": lambda: BAMAdapter(reference_path=reference).extract_profile(
            str(cram), damage_filter=DamageFilter()
        ),
    }


READERS = ["count_coverage", "read loop"]


class TestMismatchedReference:
    @pytest.mark.parametrize("reader", READERS)
    def test_explicit_reference_that_differs(
        self, tmp_path: Path, user_lookup: None, reader: str
    ) -> None:
        """Was "Failed to count coverage for chrM: truncated file"."""
        cram = _cram(tmp_path, "rcrs", rcrs_sequence())
        wrong = _fasta(tmp_path / "wrong.fa", _other_sequence())
        with pytest.raises(ValueError) as err:
            _readers(cram, str(wrong))[reader]()
        message = str(err.value)
        assert str(cram) in message
        assert "does not match" in message
        assert "truncated" not in message

    def test_a_mismatch_says_to_realign(self, tmp_path: Path, user_lookup: None) -> None:
        """The command line decodes every CRAM with the bundled rCRS, and --reference is
        deprecated: the message must not send the user to another FASTA."""
        cram = _strip_m5(_cram(tmp_path, "other", _other_sequence()))
        with pytest.raises(ValueError) as err:
            BAMAdapter().extract_profile(str(cram))
        expected = "realign it to rCRS or to CircularMapper's elongated rCRS"
        assert expected in str(err.value)

    def test_a_mismatch_does_not_offer_reference(self, tmp_path: Path, user_lookup: None) -> None:
        cram = _strip_m5(_cram(tmp_path, "other", _other_sequence()))
        with pytest.raises(ValueError) as err:
            BAMAdapter().extract_profile(str(cram))
        assert "--reference" not in str(err.value)

    @pytest.mark.parametrize("reader", READERS + ["damage"])
    def test_header_without_m5_decoded_with_rcrs(
        self, tmp_path: Path, user_lookup: None, reader: str
    ) -> None:
        """The header check cannot see it; the decoding error is translated."""
        cram = _strip_m5(_cram(tmp_path, "other", _other_sequence()))
        run = {
            **_readers(cram),
            "damage": lambda: DamageFilter().estimate_damage(str(cram)),
        }
        with pytest.raises(ValueError) as err:
            run[reader]()
        message = str(err.value)
        assert str(cram) in message
        assert "does not match" in message
        assert "truncated" not in message
        assert _lookup() == (USER_REF_PATH, USER_REF_CACHE)

    def test_explicit_reference_that_matches_still_decodes(
        self, tmp_path: Path, user_lookup: None
    ) -> None:
        other = _other_sequence()
        cram = _cram(tmp_path, "other", other)
        ref = _fasta(tmp_path / "other-again.fa", other)
        assert hashlib.md5(other.encode()).hexdigest() != rcrs_md5()
        with open_alignments(str(cram), str(ref)) as handle:
            assert sum(1 for _ in handle.fetch("chrM")) > 0

    def test_differing_header_m5_is_refused_before_any_read(
        self, tmp_path: Path, user_lookup: None
    ) -> None:
        """The header check, not a decoding error, refuses it: the block never runs."""
        cram = _cram(tmp_path, "rcrs", rcrs_sequence())
        wrong = _fasta(tmp_path / "wrong.fa", _other_sequence())
        entered = []
        with pytest.raises(ValueError, match="its header M5 is") as err:
            with open_alignments(str(cram), str(wrong)):
                entered.append(True)
        assert not entered
        assert rcrs_md5() in str(err.value)

    def test_lowercase_reference_is_not_a_mismatch(self, tmp_path: Path, user_lookup: None) -> None:
        """A soft-masked (lower-case) FASTA has the same M5 as the header's."""
        cram = _cram(tmp_path, "rcrs", rcrs_sequence())
        lower = _fasta(tmp_path / "lower.fa", rcrs_sequence().lower())
        with open_alignments(str(cram), str(lower)) as handle:
            assert sum(1 for _ in handle.fetch("chrM")) > 0

    def test_embedded_reference_does_not_bypass_the_header_check(
        self, tmp_path: Path, user_lookup: None
    ) -> None:
        """A CRAM carrying its own reference decodes without one, but a --reference
        other than the one in its header is still refused: the header names the sequence
        the reads were aligned to, and the user's reference says it was another."""
        cram = _cram(tmp_path, "rcrs", rcrs_sequence(), embed=True)
        with open_alignments(str(cram)) as handle:
            assert sum(1 for _ in handle.fetch("chrM")) > 0
        wrong = _fasta(tmp_path / "wrong.fa", _other_sequence())
        with pytest.raises(ValueError, match="its header M5 is"):
            with open_alignments(str(cram), str(wrong)):
                pass


def _truncated(cram: Path) -> Path:
    """The first two thirds of ``cram``, with its index."""
    cut = cram.parent / f"{cram.stem}.cut.cram"
    data = cram.read_bytes()
    cut.write_bytes(data[: len(data) * 2 // 3])
    Path(f"{cut}.crai").write_bytes(Path(f"{cram}.crai").read_bytes())
    return cut


class TestDecodingErrors:
    def test_damaged_file_with_matching_m5_is_called_damaged(
        self, tmp_path: Path, user_lookup: None
    ) -> None:
        """The header M5 equals the decoding FASTA's, so the reference is right: the
        error must not say it does not match."""
        cram = _truncated(_cram(tmp_path, "rcrs", rcrs_sequence(), depth=20.0))
        with pytest.raises(ValueError) as err:
            BAMAdapter().extract_profile(str(cram))
        message = str(err.value)
        assert str(cram) in message
        assert "damaged or truncated" in message
        assert "does not match" not in message

    def test_callers_own_oserror_is_not_relabelled(self, tmp_path: Path, user_lookup: None) -> None:
        cram = _cram(tmp_path, "rcrs", rcrs_sequence())
        with pytest.raises(FileNotFoundError):
            with open_alignments(str(cram)):
                open(tmp_path / "missing" / "out.txt", "w")

    def test_callers_valueerror_from_oserror_is_not_relabelled(
        self, tmp_path: Path, user_lookup: None
    ) -> None:
        cram = _cram(tmp_path, "rcrs", rcrs_sequence())
        with pytest.raises(ValueError, match="bad output path"):
            with open_alignments(str(cram)):
                try:
                    open(tmp_path / "missing" / "out.txt")
                except OSError as e:
                    raise ValueError("bad output path") from e

    def test_pysam_error_opening_another_file_is_not_relabelled(
        self, tmp_path: Path, user_lookup: None
    ) -> None:
        """Opening a missing file with pysam inside the block fails in pysam's own code,
        but it is not a decoding error: it must not be called a damaged CRAM."""
        cram = _cram(tmp_path, "rcrs", rcrs_sequence())
        with pytest.raises(OSError, match="missing.fa"):
            with open_alignments(str(cram)):
                pysam.FastaFile(str(tmp_path / "missing.fa"))
        with pytest.raises(FileNotFoundError):
            with open_alignments(str(cram)):
                pysam.AlignmentFile(str(tmp_path / "missing.bam"))


def test_override_directory_is_removed_after_the_last_close(
    tmp_path: Path, user_lookup: None
) -> None:
    cram = _cram(tmp_path, "rcrs", rcrs_sequence())
    with open_alignments(str(cram)):
        directory = Path(_lookup()[0].replace("%s", ""))
        assert directory.is_dir()
    assert not directory.exists()
