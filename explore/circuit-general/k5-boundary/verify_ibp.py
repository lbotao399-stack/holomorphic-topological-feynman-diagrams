"""Reconstruct both obstructed K5 controls from regulated prism reductions."""

import argparse
from hashlib import sha256
import json
from math import factorial, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

import sympy as sp

from boundary import E5, HERE, PeriodCalculation, boundary_terms, closed_boundary, signed_order

sys.path.insert(0, str(HERE.parent / "period-dispatch"))
from k5_bridge import k5_period


def records(directory, executable):
    solver = PeriodCalculation(directory, executable)
    result = []
    for q, alpha in [(3, (1, 1) + (2,)*8), (5, (2, 2, 3, 4, 2, 3, 3, 4, 3, 4))]:
        expected = k5_period(E5, alpha, q)
        symbols = {"1": 1, "z3": sp.Symbol("z3"), "z5": sp.Symbol("z5")}
        reference = sum(sp.Rational(value)*symbols[label] for label, value in expected.items())
        normalization = sp.Rational(prod(factorial(q-a-1) for a in alpha), factorial(q-1))
        runs = []
        for pair in ((2, 3), (4, 2)):
            terms, steps = boundary_terms(alpha, q, pair)
            if terms != closed_boundary(alpha, q, pair):
                raise ArithmeticError("The explicit sum disagrees with iterated integration by parts.")
            ordinary, coordinates = solver.master_coordinates(terms, q)
            parts = solver.laurent_parts(ordinary, coordinates)
            powers = sorted({k for part in parts for k in part})
            sums = {k: sp.expand(sum(part.get(k, 0) for part in parts)) for k in powers}
            if any(sums[k] for k in powers if k < 0) or sp.expand(normalization*sums[0]-reference) != 0:
                raise ArithmeticError(f"Pole cancellation or independent table failed for {q}, {pair}.")
            if not any(part.get(-5, 0) for part in parts):
                raise ArithmeticError("The fifth-order pole cancellation was not exercised.")
            runs.append(dict(integrated_pair=pair, interior_states=steps, prism_leaves=len(terms),
                             coefficient_orders=[signed_order(c) if c else None for c in coordinates],
                             laurent_by_ordinary_integral=[
                                 {str(k): str(part[k]) for k in powers if part.get(k, 0)} for part in parts],
                             summed_laurent={str(k): str(v) for k, v in sums.items()}))
        table = HERE.parent / "k5" / "tables" / f"K5_q{q}.json"
        result.append(dict(q=q, alpha=alpha, scalar_prefactor=str(normalization),
                           scalar_value=str(reference), input_table_sha256=sha256(table.read_bytes()).hexdigest(),
                           runs=runs))
    return result


def check_closed_rows():
    tests = []
    for q in (3, 4):
        table = HERE.parent / "k5" / "tables" / f"K5_q{q}.json"
        tests.extend((q, tuple(row[0])) for row in json.loads(table.read_bytes())["values"])
    for q in (5, 8, 9, 16, 32, 64):
        tests.append((q, (1, 1, 2, 2) + (q-1,)*6))
    leaves = 0
    for q, alpha in tests:
        for pair in ((3, 4), (4, 2)):
            row = closed_boundary(alpha, q, pair)
            if row != boundary_terms(alpha, q, pair)[0]:
                raise ArithmeticError(f"Explicit and recursive meromorphic rows differ at {q}, {pair}.")
            for value in row.values():
                denominator = value.denom()
                if denominator.gcd(denominator.diff()).degree() != 0:
                    raise ArithmeticError("An IBP leaf has a multiple regulator pole.")
            leaves += len(row)
    print(f"{2*len(tests)} meromorphic identities, {leaves} square-free leaf denominators")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--form", required=True, type=Path)
    parser.add_argument("--forcer", required=True, type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    check_closed_rows()
    with TemporaryDirectory(prefix="k5-boundary-") as temporary:
        directory = Path(temporary)
        for name in ("forcer.h", "forcer"):
            (directory / name).symlink_to((args.forcer / name).resolve(strict=True))
        result = records(directory, args.form)
    contents = json.dumps(result, indent=2) + "\n"
    target = HERE / "ibp_controls.json"
    if args.write:
        target.write_text(contents)
    elif target.read_text() != contents:
        raise ArithmeticError("Published Laurent coefficients differ from the replay.")
    for row in result:
        print(f"q={row['q']}, I={row['scalar_value']}, both recurrences pass")


if __name__ == "__main__":
    main()
