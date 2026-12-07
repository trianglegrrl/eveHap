"""Provenance of the bundled data, read from ``evehap/data/NOTICE`` (TASKS.md E1)."""

from dataclasses import dataclass
from pathlib import Path

NOTICE_FILE = Path(__file__).parent / "data" / "NOTICE"
#: The keys of a record, in NOTICE's spelling; a record starts at "File" and ends at a blank line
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
