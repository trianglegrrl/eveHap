"""The truth simulation (TASKS.md C4): samples built from the bundled trees, per tree and input
format, over a grid of degradations, classified through ``evehap classify`` and scored with
``tests.truth.outcome``.

- ``grid``: the 100 cells; ``samples``: the seeded node sample and perturbations;
  ``inputs``: one sample's file; ``run``: batches through the CLI; ``tally``: counts and the
  committed results (``results/table.txt``, ``results/calls.tsv.gz``).
- Fast tier: ``tests/test_truth/test_simulation_fast.py``, in the normal test run.
- Full tier: ``python -m tests.truth.simulation`` (writes the results) or ``pytest -m simulation``
  (checks against them).

It lives beside the other truth helpers, not in the package: it is test code that reads the trees
independently of eveHap and drives the CLI as a user would.
"""
