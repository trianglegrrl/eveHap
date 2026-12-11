"""The validation runner records the eveHap commit it ran, read from the git checkout
unless ``--source-commit`` gives it. Tests run outside a checkout too (an unpacked
``git archive``, as on the test VM, or an sdist), where that read fails; there the
tests' runs get a fixed placeholder commit instead. Tests of the lookup itself pass
their own repository and are left alone."""

import subprocess
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest

from tests.external_data import EVEHAP_ROOT
from validation import rescore, run_validation

IN_GIT_CHECKOUT = (
    subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=EVEHAP_ROOT, capture_output=True, check=False
    ).returncode
    == 0
)
#: The commit recorded for runs outside a git checkout
PLACEHOLDER_COMMIT = "0" * 40


@pytest.fixture
def commit_outside_git(monkeypatch: pytest.MonkeyPatch) -> Iterator[None]:
    """Outside a git checkout, give the runner PLACEHOLDER_COMMIT for this repository."""
    if not IN_GIT_CHECKOUT:
        lookup = run_validation.source_commit

        def placeholder(
            given: str | None, repository: Path = run_validation.REPOSITORY
        ) -> dict[str, Any]:
            if not given and repository == run_validation.REPOSITORY:
                given = PLACEHOLDER_COMMIT
            return lookup(given, repository)

        monkeypatch.setattr(run_validation, "source_commit", placeholder)
        monkeypatch.setattr(rescore, "source_commit", placeholder)
    yield
