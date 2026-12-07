"""``evehap --debug``: tracebacks for errors otherwise said in one line (TASKS.md B12).

Without it an error eveHap expects (a file it cannot read, a tree that is not one) is a
short message naming the file, and one it does not expect is one line saying it is a
bug. With it, the traceback of each such error goes to stderr as well, and an
unexpected error is raised as it is.
"""

import traceback
from typing import Any

import click

#: The ``evehap`` option that shows tracebacks
DEBUG_OPTION = "--debug"
#: Ends the message of an unexpected error
REPORT_HINT = f"a bug in eveHap; please report it with what evehap {DEBUG_OPTION} prints"


def debug_enabled() -> bool:
    """Whether the running command was given ``evehap --debug``; False outside one."""
    ctx = click.get_current_context(silent=True)
    return ctx is not None and bool(ctx.find_root().params.get("debug"))


def echo_traceback(error: BaseException) -> None:
    """Print ``error``'s traceback on stderr under ``--debug``; nothing otherwise."""
    if debug_enabled():
        lines = traceback.format_exception(type(error), error, error.__traceback__)
        click.echo("".join(lines).rstrip("\n"), err=True)


class DebugGroup(click.Group):
    """The ``evehap`` group: an exception no command handled is one line on stderr, exit
    1 (click's own error), unless ``--debug`` lets it through with its traceback."""

    def invoke(self, ctx: click.Context) -> Any:
        """Run the command; turn an unexpected exception into a ClickException."""
        try:
            return super().invoke(ctx)
        except (click.ClickException, click.exceptions.Exit, click.Abort):
            raise
        except Exception as e:  # boundary: anything a command did not handle is a bug
            if ctx.params.get("debug"):
                raise
            raise click.ClickException(
                f"unexpected error {type(e).__name__}: {e} ({REPORT_HINT})"
            ) from e
