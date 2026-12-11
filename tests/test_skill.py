"""The agent skill (TASKS.md M1) documents the command line exactly, and its examples run.

The skill is ``evehap/skill/`` (``skills/evehap`` in the repository): ``SKILL.md``,
``python-api.md`` (tests/test_skill_api.py) and one file per command,
``commands/<command>.md``. These tests walk the Click tree, so a command or option added,
renamed or removed without its documentation fails here:

- every command has exactly one file and every file one command;
- every argument and option has a row in its file's options table, under each of its
  flag spellings, with its type and its default;
- every ``evehap`` line in a shell block names a real command and real flags;
- every shell block is marked ``# runs`` or ``# not run: <reason>``, and each ``# runs``
  block's commands exit 0, run in a directory holding the bundled data example-data.md names;
- SKILL.md states eveHap's version and the package data ships every skill file.

``evehap install-skill`` is tested at the end.
"""

from __future__ import annotations

import fnmatch
import re
import shlex
import shutil
import tomllib
from importlib import resources
from pathlib import Path

import click
import pytest
from click.testing import CliRunner, Result

import evehap
from evehap import skill_install
from evehap.adapters.bam import DEFAULT_MIN_DEPTH
from evehap.adapters.vcf_calls import MIN_MAJOR_ALLELE_FRACTION
from evehap.cli import main
from evehap.output.result import QC_WARNINGS, TSV_COLUMNS, HaplogroupResult
from tests.truth.haplotype import haplotype
from tests.truth.writers import haplotype_records, write_vcf

UNSET: object
try:
    from click._utils import UNSET
except ImportError:  # click before 8.3: a parameter without a default has None
    UNSET = None

ROOT = Path(__file__).resolve().parent.parent
SKILL = ROOT / "evehap" / "skill"
COMMANDS = SKILL / "commands"
FIXTURES = ROOT / "tests" / "fixtures"
REFERENCE = ROOT / "evehap" / "data" / "reference"

SECTIONS = (
    "## Synopsis",
    "## Arguments and options",
    "## Inputs and outputs",
    "## Examples",
    "## Reading the result",
    "## Caveats",
)

ALL: dict[str, click.Command] = dict(main.commands)


def doc(stem: str) -> str:
    return (COMMANDS / f"{stem}.md").read_text(encoding="utf-8")


def skill_md() -> str:
    return (SKILL / "SKILL.md").read_text(encoding="utf-8")


# ---------------------------------------------------------------- tables


def table_rows(text: str) -> list[list[str]]:
    """Cells of every markdown table row, header and separator rows dropped."""
    rows = []
    for line in text.splitlines():
        if not line.startswith("|"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if all(re.fullmatch(r":?-+:?", c) for c in cells) or cells[0] in ("Option", "Argument"):
            continue
        rows.append(cells)
    return rows


def spellings(param: click.Parameter) -> set[str]:
    if isinstance(param, click.Argument):
        return {param.human_readable_name}
    return {*param.opts, *param.secondary_opts}


def row_for(param: click.Parameter, rows: list[list[str]]) -> list[str] | None:
    names = spellings(param)
    for cells in rows:
        if names <= set(re.findall(r"`([^`]+)`", cells[0])):
            return cells
    return None


def type_word(param: click.Parameter) -> str | None:
    """What the type cell must say; None for text, which may say 'text' or 'path'."""
    kind = param.type
    if isinstance(param, click.Option) and param.is_flag:
        return "flag"
    if isinstance(kind, (click.types.IntParamType, click.IntRange)):
        return "integer"
    if isinstance(kind, (click.types.FloatParamType, click.FloatRange)):
        return "number"
    if isinstance(kind, click.Path):
        return "path"
    return None


def check_row(label: str, param: click.Parameter, cells: list[str]) -> list[str]:
    if len(cells) < 4:
        return [f"{label}: the row needs Option | Type | Default | Meaning"]
    errors = []
    kind, row = cells[1].lower(), " ".join(cells)
    if isinstance(param.type, click.Choice):
        missing = [c for c in param.type.choices if f"`{c}`" not in row]
        if missing:
            errors.append(f"{label}: choices {missing} not in its row")
        stale = [c for c in re.findall(r"`([^`]+)`", cells[1]) if c not in param.type.choices]
        if stale:
            errors.append(f"{label}: {stale} in its type cell are not choices")
    elif (word := type_word(param)) is not None and word not in kind:
        errors.append(f"{label}: type cell {cells[1]!r} should say {word!r}")
    elif type_word(param) is None and not ("text" in kind or "path" in kind):
        errors.append(f"{label}: type cell {cells[1]!r} should say 'text' or 'path'")
    if not cells[3]:
        errors.append(f"{label}: no meaning")
    return errors + check_default(label, param, cells[2])


#: Options Click leaves at None and the reader fills in: their rows give the reader's value
EFFECTIVE_DEFAULTS = {
    "min_depth": DEFAULT_MIN_DEPTH,
    "min_major_fraction": MIN_MAJOR_ALLELE_FRACTION,
}


def check_default(label: str, param: click.Parameter, cell: str) -> list[str]:
    if param.required:
        return [] if "required" in cell else [f"{label}: the default cell should say 'required'"]
    default = EFFECTIVE_DEFAULTS.get(param.name, param.default)
    flag = isinstance(param, click.Option) and param.is_flag
    if default is UNSET:
        default = False if flag else None
    if flag:
        want = "on" if default else "off"
        return [] if cell.strip("* ") == want else [f"{label}: the default should be '{want}'"]
    if default in (None, "", ()):
        return [] if cell else [f"{label}: empty default cell"]
    if isinstance(default, (int, float)):
        numbers = [float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", cell)]
        ok = any(abs(x - default) <= 1e-12 * max(1.0, abs(default)) for x in numbers)
        return [] if ok else [f"{label}: default cell {cell!r} should give {default!r}"]
    return (
        []
        if f"`{default}`" in cell
        else [f"{label}: default cell {cell!r} should give `{default}`"]
    )


# ---------------------------------------------------------------- shell blocks


def shell_blocks(text: str) -> list[tuple[int, str]]:
    """(line number, body) of every ```bash block."""
    out, lines, i = [], text.splitlines(), 0
    while i < len(lines):
        if re.match(r"^```(bash|sh|shell|console)\s*$", lines[i]):
            start, body = i + 1, []
            i += 1
            while i < len(lines) and not lines[i].startswith("```"):
                body.append(lines[i])
                i += 1
            out.append((start + 1, "\n".join(body)))
        i += 1
    return out


def command_lines(body: str) -> list[str]:
    """The ``evehap`` lines of a block, continuations joined, trailing comments dropped."""
    out = []
    for line in body.replace("\\\n", " ").splitlines():
        text = re.sub(r"^\$\s+", "", line.strip())
        if text.startswith("evehap ") or text == "evehap":
            out.append(re.split(r"\s(?:#|\||>|2>|&&|;)\s?", text)[0].strip())
    return out


def flags(command: click.Command) -> set[str]:
    return {o for p in command.params for o in (*p.opts, *p.secondary_opts)} | {"--help"}


def check_command_line(text: str) -> str | None:
    words = shlex.split(text)[1:]
    while words and words[0].startswith("-"):
        flag = words.pop(0)
        if flag not in flags(main):
            return f"unknown global option {flag}"
    if not words:
        return None
    if words[0] not in ALL:
        return f"no command {words[0]!r}"
    known = flags(ALL[words[0]])
    for word in words[1:]:
        if word.startswith("-") and word.split("=")[0] not in known:
            return f"no option {word}"
    return None


def skill_files() -> list[Path]:
    """SKILL.md, the other top-level files and the command files."""
    return [SKILL / "SKILL.md"] * (SKILL / "SKILL.md").is_file() + sorted(
        p for p in SKILL.rglob("*.md") if p.name != "SKILL.md"
    )


def runnable_blocks() -> list[tuple[str, int, str]]:
    """(file name, line, body) of every ``# runs`` block of the skill."""
    return [
        (path.name, line, body)
        for path in skill_files()
        for line, body in shell_blocks(path.read_text(encoding="utf-8"))
        if body.startswith("# runs")
    ]


def block_ids(blocks: list[tuple[str, int, str]]) -> list[str]:
    """``classify.md#2`` for a file's second ``# runs`` block: an id that stays put when
    lines above it change, so tests/durations.json keeps finding it."""
    ids: list[str] = []
    seen: dict[str, int] = {}
    for name, _, _ in blocks:
        seen[name] = seen.get(name, 0) + 1
        ids.append(f"{name}#{seen[name]}")
    return ids


# ---------------------------------------------------------------- the documentation


def test_every_command_has_exactly_one_file() -> None:
    files = {p.stem for p in COMMANDS.glob("*.md")}
    assert sorted(set(ALL) - files) == [], "commands without a doc file"
    assert sorted(files - set(ALL)) == [], "doc files without a command"


@pytest.mark.parametrize("stem", sorted(ALL))
def test_file_names_its_command(stem: str) -> None:
    assert doc(stem).splitlines()[0] == f"# evehap {stem}"


@pytest.mark.parametrize("stem", sorted(ALL))
def test_every_parameter_is_documented(stem: str) -> None:
    rows = table_rows(doc(stem))
    errors = []
    for param in ALL[stem].params:
        label = f"{stem}: {'/'.join(sorted(spellings(param)))}"
        cells = row_for(param, rows)
        errors += [f"{label}: no table row"] if cells is None else check_row(label, param, cells)
    assert errors == []


@pytest.mark.parametrize("stem", sorted(ALL))
def test_no_row_for_a_parameter_that_does_not_exist(stem: str) -> None:
    known = {s for p in ALL[stem].params for s in spellings(p)}
    table = doc(stem).split("## Arguments and options", 1)[-1].split("\n## ", 1)[0]
    stale = [t for cells in table_rows(table) for t in re.findall(r"`([^`]+)`", cells[0])]
    assert [t for t in stale if t not in known] == []


@pytest.mark.parametrize("stem", sorted(ALL))
def test_file_has_the_sections(stem: str) -> None:
    missing = [s for s in SECTIONS if f"\n{s}\n" not in doc(stem)]
    assert missing == []


def test_global_options_are_documented() -> None:
    rows = table_rows(skill_md())
    errors = []
    for param in main.params:
        label = f"SKILL.md: {'/'.join(sorted(spellings(param)))}"
        cells = row_for(param, rows)
        errors += [f"{label}: no table row"] if cells is None else check_row(label, param, cells)
    assert errors == []


def test_skill_md_has_frontmatter_with_name_and_trigger() -> None:
    front = re.match(r"^---\n(.*?)\n---\n", skill_md(), re.S)
    assert front, "SKILL.md needs YAML frontmatter"
    assert re.search(r"^name: evehap$", front.group(1), re.M)
    description = re.search(r"^description: (.+)$", front.group(1), re.M)
    assert description is not None
    assert description.group(1).startswith("Use when")
    assert len(front.group(1)) <= 1024


@pytest.mark.parametrize("stem", sorted(ALL))
def test_skill_md_links_each_command_file(stem: str) -> None:
    assert f"(commands/{stem}.md)" in skill_md()


def test_skill_states_the_evehap_version() -> None:
    stated = re.search(r"^This skill documents eveHap (\S+)\.$", skill_md(), re.M)
    assert stated, "SKILL.md must say 'This skill documents eveHap <version>.'"
    assert stated.group(1) == evehap.__version__


@pytest.mark.parametrize("path", skill_files(), ids=lambda p: p.name)
def test_shell_blocks_are_marked_and_use_real_flags(path: Path) -> None:
    errors = []
    for line, body in shell_blocks(path.read_text(encoding="utf-8")):
        first = body.splitlines()[0] if body else ""
        if not (first == "# runs" or first.startswith("# not run: ")):
            errors.append(f"{path.name}:{line}: first line must be '# runs' or '# not run: <why>'")
        for text in command_lines(body):
            problem = check_command_line(text)
            if problem:
                errors.append(f"{path.name}:{line}: {text}: {problem}")
    assert errors == []


@pytest.mark.parametrize("stem", sorted(ALL))
def test_every_command_has_an_example_that_runs(stem: str) -> None:
    assert any(body.startswith("# runs") for _, body in shell_blocks(doc(stem)))


def warning_rows() -> dict[str, str]:
    """Code -> meaning, from classify.md's warning table."""
    table = doc("classify").split("### Warning codes", 1)[1].split("\n## ", 1)[0]
    return dict(re.findall(r"^\| `(\w+)` \| (.*) \|$", table, re.M))


def test_the_warning_table_has_exactly_the_codes() -> None:
    assert sorted(warning_rows()) == sorted(QC_WARNINGS)


@pytest.mark.parametrize("code", sorted(QC_WARNINGS))
def test_a_warning_means_what_the_code_says(code: str) -> None:
    assert warning_rows().get(code, "").rstrip(".") == QC_WARNINGS[code].rstrip(".")


def paragraph(start: str) -> str:
    """The paragraph of classify.md that starts with ``start``."""
    text = doc("classify")
    return text[text.index(start) :].split("\n\n", 1)[0]


def names_in(text: str) -> list[str]:
    return [n for n in re.findall(r"`([^`]+)`", text) if re.fullmatch(r"[a-z_0-9]+", n)]


def test_the_tsv_columns_are_listed_in_order() -> None:
    assert names_in(paragraph("TSV columns, in order:")) == list(TSV_COLUMNS)


def test_the_json_fields_are_real() -> None:
    keys = set(HaplogroupResult().to_dict())
    named = set(names_in(paragraph("JSON has the same fields")))
    assert sorted(named - keys - set(TSV_COLUMNS)) == []  # "x for the TSV's y"
    assert sorted(keys - named - set(TSV_COLUMNS)) == []


# ---------------------------------------------------------------- the examples run


def example_data(directory: Path) -> None:
    """The files example-data.md names, in ``directory``."""
    for name in ("rCRS.fasta", "rCRS.fasta.fai"):
        shutil.copy(REFERENCE / name, directory / name)
    for name in ("ERR1341839.chrM.bam", "ERR1341839.chrM.bam.bai"):
        shutil.copy(FIXTURES / name, directory / name)
    shutil.copy(FIXTURES / "synthetic_samples.hsd", directory / "samples.hsd")
    shutil.copy(FIXTURES / "arrays" / "yoruba_23andme.txt", directory / "genome_23andme.txt")
    shutil.copy(FIXTURES / "mitoleaf" / "tree-fragment.json", directory / "mitoleaf_tree.json")
    write_vcf(directory / "samples.vcf.gz", ["HG00096"], haplotype_records(haplotype("rcrs", "H1")))


def test_runs_blocks_hold_only_evehap_commands() -> None:
    """A ``# runs`` block is run line by line in-process, so it holds nothing else."""
    others = [
        f"{name}:{line}: {text}"
        for name, line, body in runnable_blocks()
        for text in body.replace("\\\n", " ").splitlines()[1:]
        if text.strip() and not text.strip().startswith(("#", "evehap "))
    ]
    assert others == []


@pytest.mark.parametrize("name, line, body", runnable_blocks(), ids=block_ids(runnable_blocks()))
def test_example_runs(
    name: str, line: int, body: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    work = tmp_path / "work"
    work.mkdir()
    example_data(work)
    monkeypatch.chdir(work)
    monkeypatch.setenv("HOME", str(tmp_path))  # never the real ~/.claude
    for text in command_lines(body):
        result = CliRunner().invoke(main, shlex.split(text)[1:])
        assert result.exit_code == 0, f"{name}:{line}: {text}\n{result.output}"
    if name != "install-skill.md":
        assert not (tmp_path / ".claude").exists()


# ---------------------------------------------------------------- shipping


def test_skill_ships_in_the_package() -> None:
    shipped = resources.files("evehap") / "skill"
    assert (shipped / "SKILL.md").is_file()
    commands = sorted(p.name for p in (shipped / "commands").iterdir() if p.name.endswith(".md"))
    assert commands == sorted(f"{stem}.md" for stem in ALL)


def test_package_data_names_every_skill_file() -> None:
    """The wheel holds only what pyproject's package-data globs match."""
    pyproject = ROOT / "pyproject.toml"
    if not pyproject.is_file():
        pytest.skip("pyproject.toml is only present in a source tree")
    globs = tomllib.loads(pyproject.read_text())["tool"]["setuptools"]["package-data"]["evehap"]
    files = [p.relative_to(ROOT / "evehap").as_posix() for p in SKILL.rglob("*") if p.is_file()]
    unshipped = [f for f in files if not any(fnmatch.fnmatch(f, g) for g in globs)]
    assert unshipped == []


# ---------------------------------------------------------------- evehap install-skill


def install(home: Path, *args: str) -> Result:
    """Run ``evehap install-skill`` with ``home`` as the home directory."""
    env = {"HOME": str(home), "USERPROFILE": str(home)}  # Path.home() on Windows reads the second
    return CliRunner().invoke(main, ["install-skill", *args], env=env)


def tree(root: Path) -> dict[str, bytes]:
    return {
        p.relative_to(root).as_posix(): p.read_bytes()
        for p in sorted(root.rglob("*"))
        if p.is_file() and "__pycache__" not in p.parts
    }


def test_install_skill_copies_every_file(tmp_path: Path) -> None:
    dest = tmp_path / "skills" / "evehap"
    result = install(tmp_path, "--dest", str(dest))
    assert result.exit_code == 0, result.output
    assert tree(dest) == tree(SKILL)


def test_install_skill_says_the_version_and_where(tmp_path: Path) -> None:
    dest = tmp_path / "evehap"
    result = install(tmp_path, "--dest", str(dest))
    assert f"eveHap {evehap.__version__}" in result.stdout
    assert str(dest) in result.stdout


def test_install_skill_defaults_to_claude_skills_in_home(tmp_path: Path) -> None:
    result = install(tmp_path)
    assert result.exit_code == 0, result.output
    assert (tmp_path / ".claude" / "skills" / "evehap" / "SKILL.md").is_file()


def test_install_skill_expands_a_tilde(tmp_path: Path) -> None:
    result = install(tmp_path, "--dest", "~/elsewhere/evehap")
    assert result.exit_code == 0, result.output
    assert (tmp_path / "elsewhere" / "evehap" / "SKILL.md").is_file()


def test_install_skill_fills_an_empty_directory(tmp_path: Path) -> None:
    dest = tmp_path / "evehap"
    dest.mkdir()
    result = install(tmp_path, "--dest", str(dest))
    assert result.exit_code == 0, result.output
    assert tree(dest) == tree(SKILL)


def old_skill(dest: Path) -> None:
    dest.mkdir()
    (dest / "SKILL.md").write_text("---\nname: evehap\n---\nold\n", encoding="utf-8")
    (dest / "stale.md").write_text("stale", encoding="utf-8")


def test_install_skill_keeps_an_earlier_copy_without_force(tmp_path: Path) -> None:
    dest = tmp_path / "evehap"
    old_skill(dest)
    result = install(tmp_path, "--dest", str(dest))
    assert result.exit_code == 1
    assert "--force" in result.stderr
    assert (dest / "SKILL.md").read_text(encoding="utf-8").endswith("old\n")


def test_install_skill_replaces_an_earlier_copy_with_force(tmp_path: Path) -> None:
    dest = tmp_path / "evehap"
    old_skill(dest)
    result = install(tmp_path, "--dest", str(dest), "--force")
    assert result.exit_code == 0, result.output
    assert tree(dest) == tree(SKILL)


def test_install_skill_never_replaces_something_else(tmp_path: Path) -> None:
    dest = tmp_path / "notes"
    dest.mkdir()
    (dest / "mine.txt").write_text("keep", encoding="utf-8")
    result = install(tmp_path, "--dest", str(dest), "--force")
    assert result.exit_code == 1
    assert "not an eveHap skill" in result.stderr
    assert tree(dest) == {"mine.txt": b"keep"}


def test_install_skill_refuses_a_file(tmp_path: Path) -> None:
    dest = tmp_path / "evehap"
    dest.write_text("not a directory", encoding="utf-8")
    result = install(tmp_path, "--dest", str(dest), "--force")
    assert result.exit_code == 1
    assert "not a directory" in result.stderr
    assert dest.read_text(encoding="utf-8") == "not a directory"


def test_install_skill_error_is_one_line(tmp_path: Path) -> None:
    dest = tmp_path / "evehap"
    old_skill(dest)
    result = install(tmp_path, "--dest", str(dest))
    assert result.stderr.startswith("Error: ")
    assert result.stderr.count("\n") == 1


@pytest.mark.parametrize("dest", [".", ""])
def test_install_skill_replaces_the_current_directory_safely(
    dest: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """``--dest .`` names the directory by its parent: the copy is staged beside it, not
    inside it, so --force leaves a whole new skill there."""
    target = tmp_path / "evehap"
    old_skill(target)
    monkeypatch.chdir(target)
    result = install(tmp_path, "--dest", dest, "--force")
    assert result.exit_code == 0, result.output
    assert tree(target) == tree(SKILL)


def test_install_skill_refuses_a_symlink_and_leaves_its_target(tmp_path: Path) -> None:
    real = tmp_path / "real"
    old_skill(real)
    link = tmp_path / "evehap"
    link.symlink_to(real, target_is_directory=True)
    result = install(tmp_path, "--dest", str(link), "--force")
    assert result.exit_code == 1
    assert "symbolic link" in result.stderr
    assert sorted(tree(real)) == ["SKILL.md", "stale.md"]


def test_install_skill_keeps_the_old_copy_when_the_copy_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def fail(*_: object) -> int:
        raise OSError("disk full")

    monkeypatch.setattr(skill_install, "_copy_tree", fail)
    dest = tmp_path / "evehap"
    old_skill(dest)
    result = install(tmp_path, "--dest", str(dest), "--force")
    assert result.exit_code == 1
    assert sorted(tree(dest)) == ["SKILL.md", "stale.md"]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["evehap"]  # no staging left


def test_install_skill_restores_the_old_copy_when_the_swap_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The old copy is moved aside before the new one moves in; if that fails, the old
    copy is moved back."""
    real_rename = Path.rename

    def rename(self: Path, target: Path) -> Path:
        if Path(target).name == "evehap" and self.name == "skill":
            raise OSError("rename failed")
        return real_rename(self, target)

    monkeypatch.setattr(Path, "rename", rename)
    dest = tmp_path / "evehap"
    old_skill(dest)
    result = install(tmp_path, "--dest", str(dest), "--force")
    assert result.exit_code == 1
    assert sorted(tree(dest)) == ["SKILL.md", "stale.md"]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["evehap"]


def test_install_skill_refuses_a_dest_under_a_file_plainly(tmp_path: Path) -> None:
    blocker = tmp_path / "file"
    blocker.write_text("x", encoding="utf-8")
    result = install(tmp_path, "--dest", str(blocker / "evehap"))
    assert result.exit_code == 1
    assert "is not a directory" in result.stderr
    assert "Errno" not in result.stderr
    assert "'" not in result.stderr
    assert blocker.read_text(encoding="utf-8") == "x"


@pytest.mark.parametrize(
    "name, wrong", [("min_depth", "2 (BAM/CRAM only)"), ("min_major_fraction", "0.8")]
)
def test_an_option_whose_default_is_set_later_is_checked_against_it(name: str, wrong: str) -> None:
    """--min-depth and --min-major-fraction default to None in Click and are filled in
    by the reader; their rows must give the reader's default."""
    param = next(p for p in ALL["classify"].params if p.name == name)
    assert check_default(f"classify: {name}", param, wrong) != []


def test_every_version_in_the_skill_is_this_one() -> None:
    """Sample outputs (install-skill, version) name the version too; a release that does
    not update them fails here. "removed in X" is history and is left alone."""
    stale = [
        f"{path.name}: {m.group(0)}"
        for path in skill_files()
        for m in re.finditer(r"(?<!removed in )\b\d+\.\d+\.\d+\b", path.read_text("utf-8"))
        if m.group(0) != evehap.__version__
    ]
    assert stale == []


def test_install_skill_sample_output_is_what_it_prints(tmp_path: Path) -> None:
    printed = install(tmp_path, "--dest", str(tmp_path / "evehap")).stdout.split(" to ")[0]
    assert printed in doc("install-skill")


def test_version_sample_output_starts_as_it_prints() -> None:
    printed = CliRunner().invoke(main, ["version"]).output.splitlines()[0]
    assert f"\n{printed}\n" in doc("version")


def sentences(text: str) -> list[str]:
    prose = re.sub(r"```.*?```", "", text, flags=re.S)
    return re.split(r"(?<=[.:;])\s", " ".join(prose.split()))


@pytest.mark.parametrize("stem", sorted(ALL))
def test_a_flag_of_another_command_names_that_command(stem: str) -> None:
    """An option a command lacks may be mentioned only beside the command that has it
    (``classify --format``, or a sentence naming classify)."""
    own = flags(ALL[stem])
    wrong = []
    for sentence in sentences(doc(stem)):
        for flag in re.findall(r"`(--[\w-]+)", sentence):
            owners = [name for name, command in ALL.items() if flag in flags(command)]
            if flag not in own and not any(re.search(rf"\b{o}\b", sentence) for o in owners):
                wrong.append(f"{flag}: {sentence}")
    assert wrong == []
