"""Where downloaded trees are kept: the data directory (TASKS.md H11).

``evehap download`` writes there without ``--outdir``, and ``evehap classify`` looks there
for a tree named without its path. It is ``$EVEHAP_DATA_DIR``; else ``evehap`` under
``$XDG_DATA_HOME``; else ``%LOCALAPPDATA%\\evehap`` on Windows and ``~/.local/share/evehap``
elsewhere. A container may have no home directory: then there is none, and the caller
says to set the variable or give a path. Nothing here creates the directory.
"""

import os
import sys
from pathlib import Path

from evehap.errors import EveHapError

#: The environment variable that names the data directory
DATA_DIR_ENV = "EVEHAP_DATA_DIR"

#: The directory's name under the user's data home
APP_DIR = "evehap"

#: What to do when no data directory can be worked out
NO_DATA_DIR_FIX = f"set {DATA_DIR_ENV} to a directory"


class NoDataDirectory(EveHapError):
    """No data directory can be worked out: no variable names one and there is no home
    directory."""


def _absolute(value: str | None) -> Path | None:
    """``value`` as a path if it is an absolute one (the XDG specification ignores a
    relative ``XDG_DATA_HOME``), else None."""
    if not value:
        return None
    path = Path(value)
    return path if path.is_absolute() else None


def data_dir() -> Path:
    """The data directory, whether or not it exists.

    Raises:
        NoDataDirectory: If no variable names one and the home directory is unknown
    """
    named = os.environ.get(DATA_DIR_ENV)
    if named:
        return Path(named).expanduser()
    xdg = _absolute(os.environ.get("XDG_DATA_HOME"))
    if xdg is not None:
        return xdg / APP_DIR
    local = _absolute(os.environ.get("LOCALAPPDATA")) if sys.platform == "win32" else None
    if local is not None:
        return local / APP_DIR
    try:
        return Path.home() / ".local" / "share" / APP_DIR
    except (RuntimeError, KeyError) as e:  # no HOME and no entry for this user
        raise NoDataDirectory(
            f"there is no home directory to keep downloaded trees in; {NO_DATA_DIR_FIX}"
        ) from e
