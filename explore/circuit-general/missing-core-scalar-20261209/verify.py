"""Replay the exact four-loop transport and its independent scalar controls."""

from argparse import ArgumentParser
from math import factorial, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import sys
import time

import sympy as sp

from four_loop import FourLoopCut

HERE = Path(__file__).resolve().parent


def expected_value(channels):
    return sp.expand(sum(sp.Rational(coefficient) * sp.sympify(label)
                         for label, coefficient in channels.items()))


def verify(executable, forcer, directory, full_reduction=False, graphical=False):
    archived = json.loads((HERE / "z5_reduction.json").read_text())
    engine = FourLoopCut(archived["edges"], archived["cut"], directory, executable, forcer)
    if engine.provenance != archived["toolchain"]:
        raise ArithmeticError("The archived reductions require the recorded FORM/FORCER toolchain.")
    basis = engine.discover_basis()
    if basis != archived["basis"]:
        raise ArithmeticError("The independently rebuilt ordinary basis or Gram insertion changed.")
    results = []
    for fixture in archived["periods"]:
        q, powers = fixture["q"], fixture["powers"]
        if full_reduction or q == 3:
            actual, depth = engine.period(powers, q)
            method = "fresh scalar reduction and dimension transport"
        else:
            actual, depth = engine.evaluate_row(fixture["master_row"], q - 2)
            actual = sp.expand(actual * sp.Rational(prod(factorial(a - 1) for a in powers), factorial(q - 1)))
            method = "archived scalar reduction and fresh dimension transport"
        if actual != expected_value(fixture["expected"]):
            raise ArithmeticError("A complete scalar period differs from the independent control.")
        results.append({"q": q, "powers": powers, "value": str(actual),
                        "complete_master_pole_order": depth, "method": method})
    if graphical:
        sys.path.insert(0, str(HERE.parent / "graphical"))
        from seq import period
        fixture = archived["periods"][1]
        channels, plan = period(list(map(tuple, archived["edges"])), fixture["powers"], fixture["q"])
        actual = sp.expand(sum(sp.Rational(coefficient) * prod(sp.Symbol(symbol) for symbol in label)
                              for label, coefficient in channels.items()))
        if actual != expected_value(fixture["expected"]):
            raise ArithmeticError("The independent graphical-function integration disagrees.")
        results[-1]["fresh_graphical_function_check"] = True
    return {"basis_masters": len(engine.masters), "toolchain": engine.provenance,
            "scalar_periods": results, "complete_original_kernels_added": 0}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--form", type=Path, required=True)
    parser.add_argument("--forcer", type=Path, required=True)
    parser.add_argument("--workdir", type=Path)
    parser.add_argument("--full-reduction", action="store_true",
                        help="repeat the level-seven IBP reduction instead of loading its archived vector")
    parser.add_argument("--graphical", action="store_true",
                        help="also repeat the independent sequential graphical-function calculation")
    args = parser.parse_args()
    started = time.monotonic()
    if args.workdir:
        result = verify(args.form, args.forcer, args.workdir, args.full_reduction, args.graphical)
    else:
        with TemporaryDirectory(prefix="htk-four-loop-replay-") as directory:
            result = verify(args.form, args.forcer, directory, args.full_reduction, args.graphical)
    result["seconds"] = time.monotonic() - started
    print(json.dumps(result, indent=2))
