"""The Python example (docs/python-api.md, the README's until TASKS.md D7) runs and gives
the call ``evehap classify`` gives (TASKS.md D3)."""

from __future__ import annotations

import re
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main

ROOT = Path(__file__).parent.parent
FIXTURES = Path(__file__).parent / "fixtures"
PYTHON_BLOCK = re.compile(r"```python\n(.*?)```", re.S)


def _example() -> str:
    blocks = PYTHON_BLOCK.findall((ROOT / "docs" / "python-api.md").read_text())
    assert len(blocks) == 1, "docs/python-api.md has one Python example"
    example: str = blocks[0]
    return example


def _cli_call(bam: Path) -> tuple[str, str, str]:
    result = CliRunner().invoke(main, ["classify", str(bam), "-q"])
    assert result.exit_code == 0, result.output
    header, line = (text.split("\t") for text in result.output.splitlines()[:2])
    row = dict(zip(header, line, strict=True))
    return row["haplogroup"], row["score"], row["quality"]


@pytest.mark.parametrize("name", ["ERR1341839.chrM.bam", "ERR1341819.chrM.bam"])
def test_the_readme_python_example_matches_the_cli(
    name: str, capsys: pytest.CaptureFixture[str]
) -> None:
    bam = FIXTURES / name
    code = _example()
    assert '"sample.bam"' in code
    exec(compile(code.replace('"sample.bam"', repr(str(bam))), "python-api.md", "exec"), {})
    haplogroup, score, quality = _cli_call(bam)
    expected = f"Haplogroup: {haplogroup}\nScore: {score}\nQuality: {quality}\n"
    assert capsys.readouterr().out == expected
