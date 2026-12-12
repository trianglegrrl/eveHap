"""A BAM's sample id comes from its read groups' SM, not its file name (TASKS.md B11).

``bam.py`` named every sample after the file, so ``sample.chrM.bam`` with ``@RG SM:NA12878``
was ``sample``. The SM is used when the read groups name one sample; the file name is the
fallback when they name none or several.
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from evehap.adapters.bam import (
    POOLED_SAMPLES,
    SAMPLE_NAME_IS_FILE_NAME,
    BAMAdapter,
    _sample_id,
)
from evehap.cli import main
from evehap.core.roots import rcrs_sequence


def _bam(path: Path, read_groups: Sequence[dict]) -> str:
    """A small indexed rCRS BAM whose header has ``read_groups``."""
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chrM", "LN": 16569}],
        **({"RG": [dict(group) for group in read_groups]} if read_groups else {}),
    }
    ref = rcrs_sequence()
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k, start in enumerate(range(1000, 5000, 100)):
            read = pysam.AlignedSegment(out.header)
            read.query_name = f"r{k}"
            read.query_sequence = ref[start : start + 100]
            read.reference_id, read.reference_start = 0, start
            read.mapping_quality, read.cigartuples = 60, [(0, 100)]
            read.query_qualities = pysam.qualitystring_to_array("I" * 100)
            out.write(read)
    pysam.index(str(path))
    return str(path)


def test_the_read_group_sample_names_the_profile(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "run42.chrM.bam", [{"ID": "a", "SM": "NA12878"}])
    assert BAMAdapter().extract_profile(bam).sample_id == "NA12878"


def test_read_groups_of_one_sample_name_it(tmp_path: Path) -> None:
    groups = [{"ID": "lane1", "SM": "NA12878"}, {"ID": "lane2", "SM": "NA12878"}]
    bam = _bam(tmp_path / "run42.bam", groups)
    assert BAMAdapter().extract_profile(bam).sample_id == "NA12878"


def test_without_a_read_group_sample_the_file_name_is_used(tmp_path: Path) -> None:
    no_sm = _bam(tmp_path / "run42.chrM.bam", [{"ID": "a"}])
    no_rg = _bam(tmp_path / "run43.bam", [])
    assert BAMAdapter().extract_profile(no_sm).sample_id == "run42"
    assert BAMAdapter().extract_profile(no_rg).sample_id == "run43"


def test_read_groups_of_several_samples_fall_back_to_the_file_name(tmp_path: Path) -> None:
    groups = [{"ID": "a", "SM": "one"}, {"ID": "b", "SM": "two"}]
    bam = _bam(tmp_path / "pooled.bam", groups)
    assert BAMAdapter().extract_profile(bam).sample_id == "pooled"


# Review of B11: a placeholder SM (``SM``, ``sample``, ``unknown``, ``NA``) named every
# such BAM alike, and a pooled BAM was named after its file without a word.


@pytest.mark.parametrize("placeholder", ["SM", "sm", "Sample", "unknown", "NA", " "])
def test_a_placeholder_sample_name_falls_back_to_the_file_name(
    tmp_path: Path, placeholder: str
) -> None:
    bam = _bam(tmp_path / "run42.chrM.bam", [{"ID": "a", "SM": placeholder}])
    profile = BAMAdapter().extract_profile(bam)
    assert profile.sample_id == "run42"
    assert POOLED_SAMPLES not in profile.input_warnings


def test_a_pooled_bam_is_warned_about(tmp_path: Path) -> None:
    groups = [{"ID": "a", "SM": "one"}, {"ID": "b", "SM": "two"}]
    profile = BAMAdapter().extract_profile(_bam(tmp_path / "pooled.bam", groups))
    assert profile.sample_id == "pooled"
    assert POOLED_SAMPLES in profile.input_warnings


def test_one_sample_has_no_pooled_warning(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "run42.bam", [{"ID": "a", "SM": "NA12878"}])
    assert POOLED_SAMPLES not in BAMAdapter().extract_profile(bam).input_warnings


# A read group's SM can be a FASTQ file name (27 of 100 AADR BAMs: AL_JK_2067_S0_L005_R1_001.fastq
# for JK2067). eveHap reports the name the file gives, and warns that it looks like a file name.

FILE_NAMES = [
    "AL_JK_2067_S0_L005_R1_001.fastq",
    "run1.fq",
    "run1_R1.fastq.gz",
    "run1.FQ.GZ",
    "run1_R1.fastq.bz2",
    "run1.fq.bz2",
    "run1_R1.fastq.zst",
    "run1.fq.zst",
    "sample7.bam",
    "sample7.sam",
    "sample7.cram",
]


@pytest.mark.parametrize("name", FILE_NAMES)
def test_a_sample_name_that_is_a_file_name_is_warned_about(tmp_path: Path, name: str) -> None:
    bam = _bam(tmp_path / "run42.bam", [{"ID": "a", "SM": name}])
    assert SAMPLE_NAME_IS_FILE_NAME in BAMAdapter().extract_profile(bam).input_warnings


@pytest.mark.parametrize("name", FILE_NAMES)
def test_a_sample_name_that_is_a_file_name_is_kept(tmp_path: Path, name: str) -> None:
    bam = _bam(tmp_path / "run42.bam", [{"ID": "a", "SM": name}])
    assert BAMAdapter().extract_profile(bam).sample_id == name


@pytest.mark.parametrize("name", ["NA12878", "JK2067.SG", "I0001_fastq", "sample.bamboo", "x.gz"])
def test_a_sample_name_that_is_not_a_file_name_is_not_warned_about(
    tmp_path: Path, name: str
) -> None:
    bam = _bam(tmp_path / "run42.bam", [{"ID": "a", "SM": name}])
    assert SAMPLE_NAME_IS_FILE_NAME not in BAMAdapter().extract_profile(bam).input_warnings


def test_a_sample_named_after_the_bam_itself_is_not_warned_about(tmp_path: Path) -> None:
    """Without a read-group sample the file's own stem names it: that is not the SM."""
    bam = _bam(tmp_path / "run42.fastq.bam", [{"ID": "a"}])
    assert SAMPLE_NAME_IS_FILE_NAME not in BAMAdapter().extract_profile(bam).input_warnings


def test_the_row_carries_the_file_name_warning(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "run42.bam", [{"ID": "a", "SM": "run1_R1.fastq.gz"}])
    result = CliRunner().invoke(main, ["classify", bam, "-q", "--output-format", "json"])
    (row,) = json.loads(result.stdout)
    assert SAMPLE_NAME_IS_FILE_NAME in row["warnings"]


# Without a read-group sample, the file name less a contig suffix names the sample. The suffixes
# were stripped only as SAMPLE_SUFFIXES spells them, so X.CHRM.bam was X.CHRM while the Snakemake
# pipeline wrote it to X.haplogroup.tsv (TASKS.md L15). Expected ids are worked by hand.

#: Names whose ids were already stripped, or never were: unchanged by L15
UNCHANGED_IDS = [
    ("ERR1341839.chrM.bam", "ERR1341839"),
    ("ERR1341819.chrM.bam", "ERR1341819"),
    ("I8135.MT.bam", "I8135"),
    ("a.MT.bam", "a"),
    ("a.chrMT.cram", "a"),
    ("a.chrMT.bam", "a"),
    ("a.mito.bam", "a"),
    ("run43.bam", "run43"),
    ("a.chr.bam", "a.chr"),
    ("aMT.bam", "aMT"),
    ("achrM.bam", "achrM"),
    ("a.chrM.x.bam", "a.chrM.x"),
    ("a.MT.chrM.bam", "a.MT"),
    ("chrM.bam", "chrM"),
]

#: Names whose suffix is spelt in another case: stripped since L15, the rest kept as written
CASE_IDS = [
    ("X.CHRM.bam", "X"),
    ("X.CHRM.BAM", "X"),
    ("x.chrm.bam", "x"),
    ("a.mt.bam", "a"),
    ("a.Mt.cram", "a"),
    ("a.CHRMT.bam", "a"),
    ("a.ChrMt.bam", "a"),
    ("a.MITO.bam", "a"),
    ("AbC.Mito.cram", "AbC"),
]


#: Names that are a contig or input suffix alone: stripping it would leave no id, so the
#: stem is kept (``.chrM.bam`` was the empty id before L15's review; ``Path(".bam").stem`` is
#: ``.bam``, and the pipelines' ``.bam`` was the empty id)
SUFFIX_ONLY_IDS = [
    (".chrM.bam", ".chrM"),
    (".CHRM.bam", ".CHRM"),
    (".mito.bam", ".mito"),
    (".bam", ".bam"),
    (".BAM", ".BAM"),
]


@pytest.mark.parametrize(("name", "sample_id"), UNCHANGED_IDS)
def test_a_file_name_sample_id_is_unchanged(name: str, sample_id: str) -> None:
    assert _sample_id(Path(name)) == sample_id


@pytest.mark.parametrize(("name", "sample_id"), CASE_IDS)
def test_a_contig_suffix_is_stripped_in_any_case(name: str, sample_id: str) -> None:
    assert _sample_id(Path(name)) == sample_id


def test_an_upper_case_suffix_is_stripped_from_the_profile_s_sample_id(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "X.CHRM.bam", [])
    assert BAMAdapter().extract_profile(bam).sample_id == "X"


def test_the_read_group_sample_wins_over_an_upper_case_file_name(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "X.CHRM.bam", [{"ID": "a", "SM": "NA12878.CHRM"}])
    assert BAMAdapter().extract_profile(bam).sample_id == "NA12878.CHRM"


@pytest.mark.parametrize(("name", "sample_id"), SUFFIX_ONLY_IDS)
def test_a_name_that_is_only_a_contig_suffix_keeps_it(name: str, sample_id: str) -> None:
    assert _sample_id(Path(name)) == sample_id
