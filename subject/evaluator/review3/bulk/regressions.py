"""Check the baseline failures and the corresponding production fixes."""

import argparse
import sys
from fractions import Fraction as F
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument(
    "--before", type=Path, help="repository at 15b8ec4, expect old failures"
)
args = parser.parse_args()
root = args.before or Path(__file__).resolve().parents[4]
sys.path[:0] = [str(root / "subject/evaluator"), str(root / "code")]

from evaluate import cost_estimate, evaluate
from htk.bulk_fourier_boundary import ExactFourierBoundary
from htk.g_period import GPeriod
from htk.graph import Graph
from htk.topological_polynomial import BulkPolynomialBudgetExceeded


def invalid(f, *a, **kw):
    try:
        f(*a, **kw)
    except (TypeError, ValueError):
        return True
    return False


def inputs():
    opts = {
        "edges": [(0, 1)] * 2,
        "H": 1,
        "T": 0,
        "lam": [[2]],
        "method": "g-series",
        "width": 1,
    }
    for api in evaluate, cost_estimate:
        result = []
        for update in (
            {"edges": [(F(1, 4), 1)] * 2},
            {"H": F(7, 4)},
            {"T": F(-1, 2)},
            {"width": 0},
            {"width": True},
            {"width": 0.1},
        ):
            result.append(int(invalid(api, **(opts | update))))
        print(
            api.__name__,
            "reject fractional vertex, H, T and zero, bool, float widths",
            result,
        )
        if args.before:
            assert result == [0, 0, 0, int(api is evaluate), 0, 0]
        else:
            assert result == [1] * 6
    r = evaluate(**opts)
    assert r.interval == (F(2), F(2))
    tests = [
        invalid(r.enclose, True),
        invalid(r.enclose, 0.1),
        invalid(r.series.error_bound, -1),
        invalid(r.series.error_bound, False),
    ]
    print(
        "reject two inexact widths and two invalid error levels", list(map(int, tests))
    )
    assert tests == [not args.before] * 4
    p = GPeriod.build(Graph(2, [(0, 1)] * 3), F(3, 2), (1, 1, 1))
    try:
        order = p.required_level("1")
    except TypeError:
        order = None
    print("rational string level", order)
    assert order == (None if args.before else p.required_level(F(1)))


def insertion():
    graph = Graph(3, [(0, 1), (1, 2), (2, 0)])
    for limit in (2, None):

        def interval(method, limit=limit):
            obj = ExactFourierBoundary(
                graph,
                [[1], [2]],
                [[3], [4]],
                H=1,
                T=1,
                cutoffs=(1, limit),
                word=[(0, 0)] * 50,
                method=method,
                polynomial_options={"max_terms": 8},
            )
            try:
                return obj.interval(0, upper_cutoff=2)
            except BulkPolynomialBudgetExceeded:
                return None

        reference = interval("circuit")
        assert reference is not None and interval("polynomial") is None
        result = interval("auto")
        print(
            "upper cutoff",
            limit,
            "insertion budget, auto equals circuit",
            result == reference,
        )
        assert result == (None if args.before else reference)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    inputs()
    insertion()
