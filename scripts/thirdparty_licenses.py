"""Write THIRDPARTY-LICENSES: the licence texts of what is compiled into ``evehap._core``
(TASKS.md R11).

The wheel's compiled module holds code that is not eveHap's: the crates it links and the
Rust standard library. Their licences (MIT or Apache-2.0, and a few others inside the
standard library) ask that the notices travel with the binary, so one file holds them, and
``pyproject.toml`` lists it under ``license-files``.

The crates are the ones ``cargo metadata`` says the extension module links, on any
platform: its normal dependencies and theirs, not build scripts' or tests', and not
procedural macros, which run in the compiler and are not in the binary. Each crate's own
licence files are copied whole from its source as cargo unpacked it. The standard
library's notices are the toolchain's own ``share/doc/rust/COPYRIGHT-library.html``, of the
compiler ``rust-toolchain.toml`` pins, written out as text.

Usage, from the repository root:
    python scripts/thirdparty_licenses.py            # write THIRDPARTY-LICENSES
    python scripts/thirdparty_licenses.py --check    # fail if it would change

``--check`` compares the standard library's part only where the compiler is the version
and host the file was written with; the crates' part is compared everywhere.
``tests/test_thirdparty_licenses.py`` runs it.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from dataclasses import dataclass
from html.parser import HTMLParser
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
OUTPUT = "THIRDPARTY-LICENSES"
#: A crate's own licence files, at the top of its source
LICENCE_FILE = re.compile(r"(LICEN[CS]E|COPYING|COPYRIGHT|NOTICE|UNLICENSE)([-._].*)?", re.I)
STD_NOTICES = "share/doc/rust/COPYRIGHT-library.html"
RULE = "=" * 78
STD_HEADING = "The Rust Standard Library"
#: Where the standard library's part starts; ``--check`` splits the file here
STD_MARK = f"{RULE}\n{STD_HEADING}\n{RULE}\n"
BLOCKS = frozenset({"p", "div", "h1", "h2", "h3", "ul", "li", "details", "summary", "pre", "br"})
HEADINGS = {"h1": "=", "h2": "=", "h3": "-"}


@dataclass(frozen=True)
class Crate:
    """A crate that is linked into the module, and its licence files' texts by name."""

    name: str
    version: str
    licence: str
    texts: tuple[tuple[str, str], ...]


@dataclass(frozen=True)
class Toolchain:
    """The compiler whose standard library is linked, and its notices as text."""

    version: str
    host: str
    notices: str


def linked_packages(metadata: dict[str, Any]) -> list[dict[str, Any]]:
    """The packages of ``cargo metadata`` that the workspace's crates link: normal
    dependencies, followed from the workspace's members, without procedural macros."""
    packages = {package["id"]: package for package in metadata["packages"]}
    nodes = {node["id"]: node for node in metadata["resolve"]["nodes"]}
    members = set(metadata["workspace_members"])
    seen: set[str] = set()
    queue = sorted(members)
    while queue:
        current = queue.pop()
        if current in seen:
            continue
        seen.add(current)
        for dependency in nodes[current]["deps"]:
            normal = any(kind["kind"] is None for kind in dependency["dep_kinds"])
            if normal and not is_proc_macro(packages[dependency["pkg"]]):
                queue.append(dependency["pkg"])
    return sorted((packages[i] for i in seen - members), key=lambda p: (p["name"], p["version"]))


def is_proc_macro(package: dict[str, Any]) -> bool:
    return any("proc-macro" in target["kind"] for target in package["targets"])


def read_crate(package: dict[str, Any]) -> Crate:
    """A linked package with the licence files its source holds."""
    source = Path(package["manifest_path"]).parent
    names = sorted(
        p.name for p in source.iterdir() if p.is_file() and LICENCE_FILE.fullmatch(p.name)
    )
    if not names:
        raise ValueError(f"{package['name']} {package['version']} has no licence file in {source}")
    texts = tuple((name, (source / name).read_text(encoding="utf-8")) for name in names)
    return Crate(package["name"], package["version"], package.get("license") or "not stated", texts)


class _Text(HTMLParser):
    """An HTML page as text: each block on lines of its own, ``<pre>`` kept as written,
    headings underlined, a link's address after its words, and what is inside a ``<div>``
    within another set in by two spaces (the notices nest a folder's exceptions that way)."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.blocks: list[str] = []
        self._words: list[str] = []
        self._pre = False
        self._skip = False
        self._href: str | None = None
        self._depth = 0

    def _end_block(self, underline: str = "") -> None:
        text = "".join(self._words)
        text = text.strip("\n") if self._pre else " ".join(text.split())
        self._words = []
        if not text:
            return
        text = f"{text}\n{underline * len(text)}" if underline else text
        indent = "  " * max(self._depth - 1, 0)
        self.blocks.append("\n".join(indent + line for line in text.splitlines()))

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag == "head":
            self._skip = True
        if tag in BLOCKS:
            self._end_block()
        if tag == "div":
            self._depth += 1
        if tag == "pre":
            self._pre = True
        if tag == "a":
            self._href = dict(attrs).get("href")

    def handle_endtag(self, tag: str) -> None:
        if tag == "head":
            self._skip = False
            self._words = []
        if tag == "a" and self._href and not self._href.startswith("#"):
            if self._href not in "".join(self._words):
                self._words.append(f" <{self._href}>")
        if tag == "a":
            self._href = None
        if tag in BLOCKS:
            self._end_block(HEADINGS.get(tag, ""))
        if tag == "div":
            self._depth -= 1
        if tag == "pre":
            self._pre = False

    def handle_data(self, data: str) -> None:
        if not self._skip:
            self._words.append(data)


def html_as_text(html: str) -> str:
    """The page's text, blocks a blank line apart, no line ending in a space."""
    parser = _Text()
    parser.feed(html)
    parser.close()
    parser._end_block()
    lines = "\n\n".join(parser.blocks).splitlines()
    return "\n".join(line.rstrip() for line in lines) + "\n"


def crates_part(crates: list[Crate]) -> str:
    """The file from its first line to where the standard library's part starts."""
    title = "Third-party licences for eveHap's compiled module, evehap._core"
    lines = [title, "=" * len(title), ""]
    lines += [
        "eveHap itself is under the MIT licence (LICENSE). Its compiled module also holds",
        "code from the Rust crates listed here and from the Rust standard library, each under",
        "the licence named beside it; where a crate offers a choice, both texts are given.",
        "The crates are those the module links on any platform. The list is checked against",
        "Cargo.lock by tests/test_thirdparty_licenses.py; scripts/thirdparty_licenses.py",
        "writes this file, and it is not edited by hand.",
        "",
    ]
    lines += [f"crate: {c.name} {c.version} ({c.licence})" for c in crates]
    for crate in crates:
        lines += ["", RULE, f"{crate.name} {crate.version}", RULE]
        lines += [f"License: {crate.licence}"]
        lines += [f"Source: https://crates.io/crates/{crate.name}/{crate.version}"]
        for name, text in crate.texts:
            lines += ["", f"--- {crate.name} {crate.version}: {name} ---", "", text.strip("\n")]
    return "\n".join(lines) + "\n\n"


def std_part(toolchain: Toolchain) -> str:
    """The standard library's part, from its heading to the end of the file."""
    lines = [
        f"toolchain: {toolchain.version}",
        f"host: {toolchain.host}",
        f"Source: the toolchain's own {STD_NOTICES}, written out as text.",
        "",
    ]
    return STD_MARK + "\n".join(lines) + "\n" + toolchain.notices


def _run(*command: str) -> str:
    done = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise ValueError(f"{' '.join(command)} failed: {done.stderr.strip()}")
    return done.stdout


def read_crates() -> list[Crate]:
    metadata = json.loads(_run("cargo", "metadata", "--locked", "--format-version", "1"))
    return [read_crate(package) for package in linked_packages(metadata)]


def read_toolchain() -> Toolchain:
    """The compiler rustup picks in the checkout, which is ``rust-toolchain.toml``'s."""
    verbose = _run("rustc", "-vV")
    host = re.search(r"^host: (\S+)$", verbose, re.M)
    if host is None:
        raise ValueError("rustc -vV names no host")
    notices = Path(_run("rustc", "--print", "sysroot").strip()) / STD_NOTICES
    if not notices.is_file():
        raise ValueError(f"the toolchain has no {STD_NOTICES}: {notices}")
    text = html_as_text(notices.read_text(encoding="utf-8"))
    return Toolchain(verbose.splitlines()[0], host.group(1), text)


def stated(text: str, field: str) -> str | None:
    """What the file's standard library part says after ``field:``."""
    match = re.search(rf"^{field}: (.+)$", text.partition(STD_MARK)[2], re.M)
    return match.group(1) if match else None


def check(path: Path) -> list[str]:
    """What is wrong with the file at ``path`` against what would be written now."""
    if not path.is_file():
        return [f"{path.name} does not exist"]
    text = path.read_text(encoding="utf-8")
    problems = []
    if text.partition(STD_MARK)[0] != crates_part(read_crates()):
        problems.append(f"{path.name}: the crates' part is not what the linked crates give")
    toolchain = read_toolchain()
    same = (stated(text, "toolchain"), stated(text, "host")) == (toolchain.version, toolchain.host)
    if not same:
        print(f"the standard library's part is of {stated(text, 'toolchain')}: not compared")
    elif STD_MARK + text.partition(STD_MARK)[2] != std_part(toolchain):
        problems.append(f"{path.name}: the standard library's part is not this toolchain's")
    return problems


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--output", type=Path, default=ROOT / OUTPUT)
    args = parser.parse_args(argv[1:])
    try:
        if args.check:
            problems = check(args.output)
            for problem in problems:
                print(problem, file=sys.stderr)
            return 1 if problems else 0
        text = crates_part(read_crates()) + std_part(read_toolchain())
        args.output.write_text(text, encoding="utf-8")
    except (OSError, ValueError, KeyError) as e:
        print(f"cannot write {args.output.name}: {e}", file=sys.stderr)
        return 1
    print(f"wrote {args.output} ({len(text.encode())} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
