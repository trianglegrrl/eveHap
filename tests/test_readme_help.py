"""docs/cli.md's copies of `classify`, `download` and `damage` --help are the program's own:
the usage line and the Options section, as click renders them 100 columns wide."""

from __future__ import annotations

import re

import click
import pytest

from evehap.cli import main
from tests.external_data import EVEHAP_ROOT

#: The width the copies are rendered at
WIDTH = 100
COPIED = ("classify", "download", "damage")


def _usage_and_options(name: str) -> str:
    """`evehap <name> [OPTIONS] ...` then the Options section, as --help prints them."""
    command = main.commands[name]
    parent = click.Context(main, info_name="evehap")
    context = click.Context(
        command,
        info_name=name,
        parent=parent,
        terminal_width=WIDTH,
        max_content_width=WIDTH,
    )
    text = command.get_help(context)
    usage = text.splitlines()[0].removeprefix("Usage: ")
    options = text[text.index("Options:") :].rstrip()
    return f"{usage}\n\n{options}"


def _readme_copy(name: str) -> str:
    cli = (EVEHAP_ROOT / "docs" / "cli.md").read_text(encoding="utf-8")
    section = cli.split(f"\n## {name}\n", 1)[1].split("\n## ", 1)[0]
    block = re.search(rf"```bash\n(evehap {name} \[OPTIONS\].*?)\n```", section, re.S)
    assert block, f"docs/cli.md's ## {name} has no copy of its --help"
    return block.group(1).rstrip()


@pytest.mark.parametrize("name", COPIED)
def test_the_readme_copies_the_help_as_the_program_prints_it(name: str) -> None:
    assert _readme_copy(name) == _usage_and_options(name)
