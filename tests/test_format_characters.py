"""A bidirectional or invisible format character is written out, not printed, wherever a
control character is: U+202E (RIGHT-TO-LEFT OVERRIDE) reached the terminal
raw from an input path, ``-o``, ``--tree``, ``--reference``, ``--outdir``,
``--resource``, a VCF, FASTA or HSD sample id and ``damage``, and could make a name read
backwards. The rule is by Unicode category: Cc, Cf, Cs, Zl and Zp are written out;
letters, marks and symbols in any script print as they are. A tree node's name holding
such a character is refused, in JSON and XML trees alike."""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.cli import main
from evehap.output.result import printable
from tests.truth.haplotype import haplotype
from tests.truth.writers import VcfRecord, variant_alleles, write_fasta, write_hsd, write_vcf

#: RIGHT-TO-LEFT OVERRIDE, and how eveHap prints it
RLO = "‮"
RLO_OUT = "\\u202e"
H1 = haplotype("rcrs", "H1")

#: Format and invisible characters the task names, and others by category
FORMAT_CHARACTERS = (
    *map(chr, range(0x200B, 0x2010)),
    *map(chr, range(0x202A, 0x202F)),
    *map(chr, range(0x2060, 0x2065)),
    *map(chr, range(0x2066, 0x206A)),
    "﻿",
    "­",  # SOFT HYPHEN (Cf)
    "؜",  # ARABIC LETTER MARK (Cf)
    " ",  # LINE SEPARATOR (Zl)
    " ",  # PARAGRAPH SEPARATOR (Zp)
    "\x1b",
    "\x9b",
    "\U000e0001",  # LANGUAGE TAG (Cf), outside the BMP
)

#: Names that print unchanged: accents, CJK, a combining mark, other scripts, a symbol
ORDINARY_NAMES = ("Zoë_漢字", "é", "Ñandú", "Ψ-ψ", "عربي", "עברית", "°±µ", "😀")


@pytest.mark.parametrize("char", FORMAT_CHARACTERS, ids=lambda c: f"U+{ord(c):04X}")
def test_a_format_or_control_character_is_written_out(char: str) -> None:
    written = printable(f"a{char}b")
    assert char not in written
    code = ord(char)
    escape = f"\\x{code:02x}" if code < 0x80 else f"\\u{code:04x}"
    if code > 0xFFFF:
        escape = f"\\U{code:08x}"
    assert written == f"a{escape}b"


@pytest.mark.parametrize("name", ORDINARY_NAMES)
def test_ordinary_non_ascii_text_prints_as_it_is(name: str) -> None:
    assert printable(name) == name


def _clean(result: Result) -> str:
    printed = result.output + result.stderr
    assert RLO not in printed, printed
    return printed


def _run(*args: str) -> Result:
    return CliRunner().invoke(main, list(args))


def _vcf(path: Path, sample: str = "S1") -> Path:
    records = [VcfRecord(pos, ref, alt, ("1",)) for pos, ref, alt in variant_alleles(H1)]
    return write_vcf(path, [sample], records)


def test_classify_writes_out_the_input_path(tmp_path: Path) -> None:
    bad = tmp_path / f"in{RLO}.vcf"
    bad.write_text("not a vcf\n")
    printed = _clean(_run("classify", str(bad)))
    assert f"Processing: {tmp_path}/in{RLO_OUT}.vcf" in printed


def test_classify_writes_out_the_output_path(tmp_path: Path) -> None:
    out = tmp_path / f"out{RLO}.tsv"
    result = _run("classify", str(_vcf(tmp_path / "a.vcf")), "-o", str(out))
    assert result.exit_code == 0, result.output
    assert f"out{RLO_OUT}.tsv" in _clean(result)


@pytest.mark.parametrize("option", ["--tree", "--reference"])
def test_classify_writes_out_a_tree_or_reference_path(tmp_path: Path, option: str) -> None:
    result = _run("classify", str(_vcf(tmp_path / "a.vcf")), option, f"no{RLO}")
    assert result.exit_code == 3
    assert f"no{RLO_OUT}" in _clean(result)


def test_download_writes_out_the_outdir_and_resource(tmp_path: Path) -> None:
    result = _run("download", "--outdir", str(tmp_path / f"d{RLO}"), "--resource", f"r{RLO}")
    assert result.exit_code == 1
    printed = _clean(result)
    assert f"r{RLO_OUT}" in printed
    assert f"d{RLO_OUT}" in printed


def _vcf_sample(path: Path) -> Path:
    return _vcf(path / "s.vcf", f"id{RLO}z")


def _fasta_sample(path: Path) -> Path:
    return write_fasta(path / "s.fasta", [(f"id{RLO}z", H1.sequence())])


def _hsd_sample(path: Path) -> Path:
    return write_hsd(path / "s.hsd", [(f"id{RLO}z", H1)])


@pytest.mark.parametrize(
    "make", [_vcf_sample, _fasta_sample, _hsd_sample], ids=["vcf", "fasta", "hsd"]
)
def test_info_writes_out_a_sample_id(tmp_path: Path, make) -> None:
    result = _run("info", str(make(tmp_path)))
    assert result.exit_code == 0, result.output
    assert f"id{RLO_OUT}z" in _clean(result)


def test_damage_writes_out_the_file_name(tmp_path: Path) -> None:
    bad = tmp_path / f"osc{RLO}.bam"
    bad.write_bytes(b"not a bam")
    result = _run("damage", str(bad))
    assert result.exit_code == 1
    assert f"osc{RLO_OUT}.bam" in _clean(result)


def _xml_tree(path: Path, name: str) -> Path:
    path.write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n<phylotree>\n'
        '<haplogroup name="L"><details><poly>73G</poly></details>\n'
        f'<haplogroup name="{name}"><details><poly>263G</poly></details></haplogroup>\n'
        "</haplogroup>\n</phylotree>\n",
        encoding="utf-8",
    )
    return path


def _json_tree(path: Path, name: str) -> Path:
    import json

    tree = {"name": "L", "HG": "73G", "children": [{"name": name, "HG": "263G"}]}
    path.write_text(json.dumps(tree), encoding="utf-8")
    return path


#: Node names a tree must not hold: escaped in the message as ``repr`` would
BAD_NAMES = {"rlo": f"H{RLO}1", "zwsp": "H​1", "bom": "H﻿1", "c1": "H\x9b1"}


@pytest.mark.parametrize("kind", ["json", "xml"])
@pytest.mark.parametrize("case", sorted(BAD_NAMES))
def test_a_tree_node_named_with_a_format_character_is_refused(
    tmp_path: Path, kind: str, case: str
) -> None:
    name = BAD_NAMES[case]
    write = _json_tree if kind == "json" else _xml_tree
    tree = write(tmp_path / f"tree.{kind}", name)
    hsd = write_hsd(tmp_path / "one.hsd", [("s1", H1)])
    result = _run("classify", str(hsd), "-q", "--tree", str(tree))
    assert result.exit_code == 3, result.output
    _clean(result)
    lines = result.stderr.strip().splitlines()
    assert len(lines) == 1, lines
    assert "a name must not hold a control or format character" in lines[0]
    assert ("node children[0]" if kind == "json" else "under 'L'") in lines[0]


@pytest.mark.parametrize("kind", ["json", "xml"])
def test_a_tree_node_with_an_ordinary_non_ascii_name_loads(tmp_path: Path, kind: str) -> None:
    write = _json_tree if kind == "json" else _xml_tree
    tree = write(tmp_path / f"tree.{kind}", "Zoë_漢字é")
    hsd = write_hsd(tmp_path / "one.hsd", [("s1", H1)])
    root = ["--root", "rcrs"] if kind == "xml" else []
    result = _run("classify", str(hsd), "-q", "--tree", str(tree), *root)
    assert result.exit_code == 0, result.output
