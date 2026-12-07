"""Exit codes of ``evehap classify`` (TASKS.md B6), documented in its help."""

#: Every input and every sample was classified; an ``NA`` call is a classified sample
EXIT_OK = 0
#: At least one input or sample could not be read or classified (its row has status error),
#: or an unexpected error (a bug; ``evehap --debug`` prints its traceback)
EXIT_INPUT_FAILED = 1
#: The command line is wrong: click's own usage error code
EXIT_USAGE = 2
#: The tree or the reference cannot be found or read
EXIT_REFERENCE_DATA = 3
#: Interrupted (128 + SIGINT, as shells report it)
EXIT_INTERRUPTED = 130
#: The output pipe was closed before everything was written (``| head``): 128 + SIGPIPE,
#: as shells report a process ended by it
EXIT_BROKEN_PIPE = 141
