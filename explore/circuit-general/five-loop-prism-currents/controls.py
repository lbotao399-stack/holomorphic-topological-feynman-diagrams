"""Original-current controls and rational enclosures for both zero-bare cases."""
from fractions import Fraction
from math import comb
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "five-loop-completion"))
from bulk3_periods import Bulk3Periods, encoded
from certify import ROWS


def zeta_interval(s, terms=64):
    # Euler transform for eta(s). Each forward difference of 1/k^s is
    # positive and <= 1 by its Laplace moment on (0,infinity).
    low = sum(sum(Fraction((-1)**j*comb(k, j), (j+1)**s) for j in range(k+1))
              / 2**(k+1) for k in range(terms))
    denominator = 1-Fraction(1, 2**(s-1))
    return low/denominator, (low+Fraction(1, 2**terms))/denominator


def period_interval(weights):
    lower = upper = Fraction(weights.get("1", 0))
    for key, coefficient in weights.items():
        if key == "1":
            continue
        if key not in ("z3", "z5"):
            raise ArithmeticError("Unexpected period channel.")
        a, b = zeta_interval(int(key[1:]))
        ends = [Fraction(coefficient)*x for x in (a, b)]
        lower, upper = lower+min(ends), upper+max(ends)
    return lower, upper


def main():
    files = sorted((HERE / "cases").glob("bulk3_*.json"))
    indexed = {d["index"]: d for path in files for d in [json.loads(path.read_text())]}
    if len(indexed) != len(files) or set(indexed) != {i for i, row in enumerate(ROWS) if row["core"] == "prism"}:
        raise ArithmeticError("Incomplete five-loop prism family.")
    for index, record in indexed.items():
        values = record["first_current_coefficients"]
        if len(values) != 16 or any(len(v) != 3 for v in values):
            raise ArithmeticError("Missing original edge or source component.")
        row = ROWS[index]
        if record["edges"] != row["edges"] or record["source_vertices"] != row["S0"]:
            raise ArithmeticError("The stored tensor uses a different orientation or source order.")
        if any(set(entry) - {"1", "z3", "z5"} for direction in values for entry in direction):
            raise ArithmeticError("An original current has an unverified period channel.")
        # Check every original vertex directly, independent of the RREF.
        for vertex in range(row["nv"]):
            for component in range(3):
                source = int(vertex == row["S0"][component])-int(vertex == row["S0"][3])
                for ch in ("1", "z3", "z5"):
                    divergence = sum((int(u == vertex)-int(v == vertex))
                                     * Fraction(values[e][component].get(ch, 0))
                                     for e, (u, v) in enumerate(row["edges"]))
                    if divergence != source*Fraction(record["bare"].get(ch, 0)):
                        raise ArithmeticError("Integrated current violates original source conservation.")
    print("32 complete tensors, 1,152 original Kirchhoff equations in each of three period channels.")
    for index, edge, component in ((14, 7, 0), (17, 7, 1), (19, 7, 1)):
        record = indexed[index]
        engine = Bulk3Periods(ROWS[index], tree=record["source_cycle_tree"], period_timeout=900)
        try:
            result = encoded(engine.integrate(edge, component))
        finally:
            engine.close()
        if result != record["first_current_coefficients"][edge][component]:
            raise ArithmeticError("Direct original-edge and pushed current integrals differ.")
        print(f"Graph {index}, original slot {(edge,component)}, direct tree-polynomial integration: {result}",
              flush=True)
    for index in (19, 31):
        record = indexed[index]
        if record["bare"]:
            raise ArithmeticError("The signed automorphism requires a vanishing bare kernel.")
        weights = record["first_current_coefficients"][7][1]
        lo, hi = period_interval(weights)
        if lo <= 0 <= hi:
            raise ArithmeticError("The exact interval has not established a nonzero current.")
        # Print outward-rounded decimal integers over an explicit denominator.
        scale = 10**22
        print(f"Graph {index}, slot (7,1): {lo*scale//1}/10^22 <= current <= {-((-hi*scale)//1)}/10^22.")


if __name__ == "__main__":
    main()
