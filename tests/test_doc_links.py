"""The links of README.md and docs/*.md resolve (TASKS.md D7).

PyPI renders the README, so its links are full GitHub URLs to files that exist. Links in
docs/ are relative. Every ``#anchor`` names a heading of its page, by GitHub's slug rules.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
README = ROOT / "README.md"
PAGES = [README, *sorted((ROOT / "docs").glob("*.md"))]
GITHUB = "https://github.com/trianglegrrl/eveHap/"
GITHUB_PATH = re.compile(r"(blob|tree)/main/([^#]*)(?:#(.*))?$")
LINK = re.compile(r"\]\(([^)\s]+)\)")


def _prose(text: str) -> list[str]:
    """The lines of ``text`` outside fenced code blocks."""
    lines, code = [], False
    for line in text.splitlines():
        if line.startswith("```"):
            code = not code
        elif not code:
            lines.append(line)
    return lines


def slug(heading: str) -> str:
    """GitHub's anchor for a heading: lower case, punctuation but - and _ dropped, spaces
    as -."""
    return re.sub(r"[^\w\- ]", "", heading.strip().lower()).replace(" ", "-")


def anchors(page: Path) -> set[str]:
    """The anchors of ``page``'s headings; a repeated heading gets -1, -2 and so on."""
    found: set[str] = set()
    seen: dict[str, int] = {}
    for line in _prose(page.read_text(encoding="utf-8")):
        match = re.match(r"^#{1,6} (.*)", line)
        if match:
            name = slug(match.group(1))
            count = seen.get(name, 0)
            seen[name] = count + 1
            found.add(name if count == 0 else f"{name}-{count}")
    return found


def links(page: Path) -> list[str]:
    return [url for line in _prose(page.read_text(encoding="utf-8")) for url in LINK.findall(line)]


def problem(page: Path, url: str) -> str | None:
    """Why ``url`` in ``page`` does not resolve, or None."""
    if url.startswith(GITHUB):
        match = GITHUB_PATH.match(url[len(GITHUB) :])
        if not match:
            return None  # releases, issues, a badge: not a file of the repository
        kind, path, anchor = match.groups()
        target = ROOT / path
        if target.exists() and (kind == "blob") != target.is_file():
            return f"{kind} names a {'file' if target.is_file() else 'directory'}"
    elif url.startswith(("http://", "https://", "mailto:")):
        return None
    elif page == README:
        return "relative link in the README, which PyPI cannot follow"
    else:
        path, _, anchor = url.partition("#")
        target = (page.parent / path) if path else page
    if not target.exists():
        return "no such file"
    if anchor and (target.is_dir() or anchor not in anchors(target)):
        return f"no heading #{anchor} in {target.name}"
    return None


@pytest.mark.parametrize("page", PAGES, ids=lambda p: str(p.relative_to(ROOT)))
def test_every_link_resolves(page: Path) -> None:
    broken = {url: why for url in links(page) if (why := problem(page, url))}
    assert broken == {}


def test_the_readme_has_github_links() -> None:
    assert any(url.startswith(GITHUB) for url in links(README))


@pytest.mark.parametrize(
    ("page", "url"),
    [
        (README, "docs/cli.md"),
        (README, GITHUB + "blob/main/docs/no-such-page.md"),
        (README, GITHUB + "blob/main/docs/method.md#no-such-heading"),
        (README, GITHUB + "blob/main/docs"),
        (ROOT / "docs" / "cli.md", "method.md#no-such-heading"),
        (ROOT / "docs" / "cli.md", "../no-such-file.md"),
    ],
)
def test_a_broken_link_is_caught(page: Path, url: str) -> None:
    assert problem(page, url) is not None


@pytest.mark.parametrize(
    ("heading", "anchor"),
    [
        ("VCF coverage: gVCF and callable regions", "vcf-coverage-gvcf-and-callable-regions"),
        ("`--callable-bed FILE`", "--callable-bed-file"),
        ("TSV (default)", "tsv-default"),
    ],
)
def test_the_slug_is_githubs(heading: str, anchor: str) -> None:
    assert slug(heading) == anchor
