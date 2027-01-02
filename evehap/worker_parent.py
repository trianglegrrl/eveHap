"""A worker process ends when the process that started it is gone (TASKS.md R30).

A parent killed alone (SIGKILL, SIGTERM or SIGHUP sent to its process id, as a scheduler
or ``kill PID`` does) cannot stop its workers: SIGKILL is not caught, and handlers for the
others were turned down in R29 (they stop a run under ``nohup`` and change the process of
a caller of the Python API). The workers then waited for ever for a unit, on a queue
whose writing end each of them holds too, and the hand-over file stayed.

So each worker watches for itself, in one daemon thread started when the worker starts:

1. it waits on ``multiprocessing.parent_process().sentinel``, a pipe whose other end
   only the parent holds and the kernel closes when the parent ends, however it ends.
   The thread sleeps in the kernel until then: no timer, no polling, no lock;
2. it then waits until ``os.getppid()`` is no longer the parent's process id. A kernel
   closes a dying process's files before it gives its children to another parent, and a
   closed pipe alone is not proof (the parent's ``Process`` object was collected);
3. it removes the hand-over file if it is the run's own
   (``worker_handover.remove_as_a_worker``) and ends the process with ``os._exit``.

No signal is sent, caught or ignored, so the terminal, the session and the process group
play no part: it is the same under ``nohup`` and ``setsid``, with stdin closed, on macOS
and on Linux. No process id is asked after, so one used again cannot mislead: the
question is who this process's own parent is.

A worker writes no output and prints nothing, so ending it at once leaves nothing half
written. Not covered: the parent and all its workers killed at once (the file stays), a
parent that is stopped and not dead, a worker inside a call that never gives up the
interpreter. ``docs/design/workers.md``, "R30".
"""

from __future__ import annotations

import multiprocessing
import multiprocessing.connection
import os
import threading
import time
from collections.abc import Callable

from evehap.worker_handover import Filed, remove_as_a_worker

#: Seconds between two looks at who the parent is, once its pipe has closed
LOOK_EVERY_S = 0.05
#: How a worker whose parent is gone ends. No one reads it: its new parent is process 1
ORPHAN_EXIT = 1
THREAD_NAME = "evehap-parent-watch"


def _parent_gone(pid: int, sentinel: int, parent_now: Callable[[], int] = os.getppid) -> bool:
    """Wait until the parent ``pid`` is dead, then True: ``sentinel`` has closed and this
    process has another parent. False, at once, if ``sentinel`` cannot be waited on."""
    try:
        multiprocessing.connection.wait([sentinel])
    except (OSError, ValueError):
        return False
    while parent_now() == pid:
        time.sleep(LOOK_EVERY_S)
    return True


def _watch(pid: int, sentinel: int, handed: Filed | bytes) -> None:
    """The thread: when the parent is gone, remove what it handed over and end this
    process. If the watch cannot be kept the worker goes on unwatched, as before R30, and
    says nothing: what a run says must not depend on this."""
    if not _parent_gone(pid, sentinel):
        return
    remove_as_a_worker(handed)
    os._exit(ORPHAN_EXIT)


def end_with_the_parent(handed: Filed | bytes) -> bool:
    """Start the watch in a worker process; True if it was started. A process that
    ``multiprocessing`` did not start has no parent to watch: an in-process pool, a caller
    that sets a worker up itself."""
    parent = multiprocessing.parent_process()
    if parent is None or parent.pid is None:
        return False
    watch = threading.Thread(
        target=_watch, args=(parent.pid, parent.sentinel, handed), name=THREAD_NAME, daemon=True
    )
    watch.start()
    return True
