"""Replay the mixed and chain-helper failures against original or revised code."""

import argparse
import sys
from fractions import Fraction as F
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("--before", type=Path, help="checkout of 15b8ec4, expect original failures")
args = parser.parse_args()
root = args.before or Path(__file__).resolve().parents[4]
sys.path[:0] = [str(root / "subject/evaluator"), str(root / "code")]

from evaluate import cost_estimate, evaluate
from htk.fibres import integrate_fibre
from htk.graph import Graph
from htk.series import SeriesReduction


def rejected(fn, *pos, **kw):
    try:
        fn(*pos, **kw)
    except (TypeError, ValueError):
        return True
    return False


def check(label, result):
    print(label, list(map(int, result)))
    assert result == [not args.before] * len(result)


def mixed():
    d = {"kind": "hol", "fixed": {1: (0, 0)}, "source": {0: 2}}
    good = {"edges": [(0, 1)], "H": 1, "T": 0, "lam": None, "mixed": {"directions": [d]}}
    for fn in (evaluate, cost_estimate):
        check(
            fn.__name__
            + " rejects fractional endpoint, fractional H, negative fractional T, bool H",
            [
                rejected(fn, **(good | update))
                for update in [
                    {"edges": [(0, F(3, 2))]},
                    {"H": F(3, 2)},
                    {"T": F(-1, 2)},
                    {"H": True},
                ]
            ],
        )
    result = evaluate(**good)
    check(
        "Result.enclose rejects bool and float widths",
        [rejected(result.enclose, x) for x in (True, 0.1)],
    )
    assert all(rejected(result.series.enclose, x) for x in (True, 0.1))
    for h in (1, 2, 3):
        vals = []
        for power in (0, 1, 2):
            word = {(0, 0): power}
            data = good | {
                "edges": [(1, 0)],
                "H": h,
                "mixed": {"directions": [d] * h},
                "word": word,
            }
            expected = (-1) ** h * (-2) ** power
            assert evaluate(**data).series.interval(0).lower == expected
            reduced = SeriesReduction(Graph(2, [(1, 0)]), [[2] * h])
            val = integrate_fibre(reduced, [1], word).value
            vals.append(int(val))
            assert val == ((-2) ** power if args.before else expected)
        print(f"reversed tree H={h} powers 0..2", vals)


def chain_inputs():
    graph = Graph(2, [(0, 1), (1, 0)])
    invalid = [{0: [1], 2: [7]}, {0: [1], 1: [-1, 12]}, {0: [0.1]}]
    check(
        "SeriesReduction rejects foreign vertex, long root, float source",
        [rejected(SeriesReduction, graph, lam) for lam in invalid],
    )
    check(
        "SeriesReduction rejects bool gauge", [rejected(SeriesReduction, graph, [[1]], gauge=False)]
    )
    reduced = SeriesReduction(graph, [[1]])
    check(
        "integrate_fibre rejects bool and float resistance",
        [rejected(integrate_fibre, reduced, [v]) for v in (True, 0.1)],
    )
    check(
        "integrate_fibre rejects bool edge, axis, power",
        [
            rejected(integrate_fibre, reduced, [1], word)
            for word in ({(True, 0): 1}, {(0, False): 1}, {(0, 0): True})
        ],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    mixed()
    chain_inputs()
