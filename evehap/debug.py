"""``evehap --debug``: tracebacks for errors otherwise said in one line (TASKS.md B12).

Without it an error eveHap expects (a file it cannot read, a tree that is not one) is a
short message naming the file, and one it does not expect is one line saying it is a
bug. With it, the traceback of each such error goes to stderr as well, and an
unexpected error is raised as it is.
"""

import os
import sys
import traceback
from typing import Any

import click

from evehap.exit_codes import EXIT_BROKEN_PIPE, EXIT_INTERRUPTED

#: The ``evehap`` option that shows tracebacks
DEBUG_OPTION = "--debug"
#: Ends the message of an unexpected error
REPORT_HINT = f"a bug in eveHap; please report it with what evehap {DEBUG_OPTION} prints"


#: True in a worker process of a run given ``--debug`` (``force_debug``): a worker has no
#: click context to read the option from
_forced = False


def force_debug(on: bool) -> None:
    """Make ``debug_enabled`` true in this process whatever its click context; for a
    worker process, told its parent's ``--debug`` (``evehap.workers``)."""
    global _forced
    _forced = on


def debug_enabled() -> bool:
    """Whether the running command was given ``evehap --debug``; False outside one."""
    if _forced:
        return True
    ctx = click.get_current_context(silent=True)
    return ctx is not None and bool(ctx.find_root().params.get("debug"))


def echo_traceback(error: BaseException) -> None:
    """Print ``error``'s traceback on stderr under ``--debug``; nothing otherwise."""
    if debug_enabled():
        lines = traceback.format_exception(type(error), error, error.__traceback__)
        click.echo("".join(lines).rstrip("\n"), err=True)


class DebugGroup(click.Group):
    """The ``evehap`` group: an exception no command handled is one line on stderr, exit
    1 (click's own error), unless ``--debug`` lets it through with its traceback. Output
    piped into a reader that stopped (BrokenPipeError) ends quietly, EXIT_BROKEN_PIPE;
    Ctrl-C in a command that does not handle it itself (``classify`` and ``download`` write
    what they finished first) says so and exits EXIT_INTERRUPTED, not click's "Aborted!"
    and 1."""

    def invoke(self, ctx: click.Context) -> Any:
        """Run the command; turn an unexpected exception into a ClickException."""
        try:
            return super().invoke(ctx)
        except (click.ClickException, click.exceptions.Exit, click.Abort):
            raise
        except KeyboardInterrupt:  # a command without its own handling (info, damage)
            click.echo("\nInterrupted", err=True)
            sys.exit(EXIT_INTERRUPTED)
        except BrokenPipeError:  # the reader stopped (| head): not an error of ours
            _silence_stdout()
            sys.exit(EXIT_BROKEN_PIPE)
        except Exception as e:  # boundary: anything a command did not handle is a bug
            if ctx.params.get("debug"):
                raise
            raise click.ClickException(
                f"unexpected error {type(e).__name__}: {e} ({REPORT_HINT})"
            ) from e


def _silence_stdout() -> None:
    """Point stdout at the null device, so that Python's flush of it at exit does not
    raise BrokenPipeError again (the recipe of the Python documentation, "Note on
    SIGPIPE"). A stdout without a file descriptor (a test's) has nothing to flush there.
    """
    try:
        descriptor = sys.stdout.fileno()
    except (AttributeError, OSError, ValueError):  # io.UnsupportedOperation is both
        return
    null = os.open(os.devnull, os.O_WRONLY)
    os.dup2(null, descriptor)
    os.close(null)
