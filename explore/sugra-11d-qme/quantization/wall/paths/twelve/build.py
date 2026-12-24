"""Exterior multiplication and its rational reduction, through degree six."""

import runpy

import algebra as a

from prepare import paths


def reconstruct():
    prior = runpy.run_path(str(paths / "spin-ten" / "upper" / "replay.py"))
    prior["algebra_run"]("K", {})
    prior["algebra_run"]("Q", {})
    a.EXACT = False
    a.channels.cache_clear()
    a.rel = a.relations()
