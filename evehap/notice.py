"""Provenance of the bundled data, read from ``evehap/data/NOTICE`` (TASKS.md E1)."""

import re
from dataclasses import dataclass
from pathlib import Path

NOTICE_FILE = Path(__file__).parent / "data" / "NOTICE"
#: The keys of a record, in NOTICE's spelling; a record starts at "File" and ends at a blank line
SHORT_COMMIT = 7
FIELDS = ("File", "Source", "Commit", "SHA-256", "Licence", "Citation")
OPTIONAL_FIELDS = ("Note",)


@dataclass(frozen=True)
class DataSource:
    """One bundled file's record in NOTICE."""

    file: str
    source: str
    commit: str
    sha256: str
    licence: str
    citation: str

    @property
    def short_commit(self) -> str:
        """The commit as seven characters, or NOTICE's words when there is none."""
        if re.fullmatch(r"[0-9a-f]{40}", self.commit):
            return f"commit {self.commit[:SHORT_COMMIT]}"
        return self.commit

    @property
    def short_licence(self) -> str:
        """The licence name without NOTICE's parenthesised detail."""
        return self.licence.split(" (")[0]


def bundled_sources() -> list[DataSource]:
    """The records in NOTICE, in file order. Raises if the file is missing or a record is
    incomplete: a package without its notices must not run silently."""
    records: list[dict[str, str]] = []
    current: dict[str, str] | None = None
    for line in NOTICE_FILE.read_text(encoding="utf-8").splitlines():
        key, _, value = line.partition(": ")
        if not line.strip():
            current = None
        elif key == "File":
            if any(record["File"] == value.strip() for record in records):
                raise ValueError(f"{NOTICE_FILE}: {value.strip()!r} appears twice")
            current = {}
            records.append(current)
            current[key] = value.strip()
        elif current is not None:
            if key not in FIELDS + OPTIONAL_FIELDS:
                raise ValueError(f"{NOTICE_FILE}: unrecognised line in a record: {line!r}")
            current[key] = value.strip()
    sources = []
    for record in records:
        missing = [key for key in FIELDS if not record.get(key)]
        if missing:
            raise ValueError(f"{NOTICE_FILE}: record {record.get('File')!r} lacks {missing}")
        sources.append(
            DataSource(
                file=record["File"],
                source=record["Source"],
                commit=record["Commit"],
                sha256=record["SHA-256"],
                licence=record["Licence"],
                citation=record["Citation"],
            )
        )
    return sources
