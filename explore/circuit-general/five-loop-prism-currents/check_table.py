"""Check every level-eight prism orbit against the recovered level-nine table."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import lcm
from operator import itemgetter
from pathlib import Path


TABLES = Path(__file__).resolve().parent.parent / "assembly" / "tables"
EDGES = ((0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5), (0, 3), (1, 4), (2, 5))
BOUND = {8: (77322, "0d5fdfc9e73eb1b5a9b651dbe5ab8ec7ccf75df86172b7c0932e1a5099bf44aa"),
         9: (223549, "d577840026cf8d2d6dba1856ed5a96c3a769cfdc6c83ebb30c9c8a4c0cd2e96c")}


def is_tree(ids):
    groups = [{v} for v in range(6)]
    for i in ids:
        a, b = EDGES[i]
        left = next(part for part in groups if a in part)
        right = next(part for part in groups if b in part)
        if left == right:
            return False
        groups.remove(right)
        left.update(right)
    return len(groups) == 1


def packed(powers):
    if len(powers) != 9 or min(powers) < 0 or max(powers) > 15:
        raise ValueError("A power does not fit the exact four-bit packing.")
    return sum(value << (4*j) for j, value in enumerate(powers))


def load(q):
    raw = (TABLES / f"prism_q{q}.json").read_bytes()
    expected, digest = BOUND[q]
    if sha256(raw).hexdigest() != digest:
        raise ArithmeticError("Prism table hash mismatch.")
    table = json.loads(raw)
    if table["edges"] != list(map(list, EDGES)) or int(table["q"]) != q:
        raise ArithmeticError("Prism table header mismatch.")
    values = {}
    for powers, weights in table["values"]:
        powers = tuple(powers)
        if powers in values or not (sum(powers) == 4*q and 0 < min(powers) <= max(powers) < q):
            raise ArithmeticError("Duplicate or invalid orbit.")
        if set(weights) - {"1", "z3", "z5"}:
            raise ArithmeticError("Unexpected period channel.")
        values[powers] = tuple(Fraction(weights.get(ch, 0)) for ch in ("1", "z3", "z5"))
    if len(values) != expected:
        raise ArithmeticError("Wrong number of prism periods.")
    return values


def main():
    low, high = load(8), load(9)
    denominator = 1
    for table in (low, high):
        for triple in table.values():
            for v in triple:
                denominator = lcm(denominator, v.denominator)
    def integers(triple):
        return tuple(v.numerator*(denominator//v.denominator) for v in triple)

    autos = []
    for p in permutations(range(6)):
        image = [tuple(sorted((p[u], p[v]))) for u, v in EDGES]
        if set(image) == set(EDGES):
            autos.append(itemgetter(*(EDGES.index(e) for e in image)))
    shifts = [packed(tuple(int(j not in ids) for j in range(9)))
              for ids in combinations(range(9), 5) if is_tree(ids)]
    if len(autos) != 12 or len(shifts) != 75:
        raise ArithmeticError("Prism automorphisms or Kirchhoff monomials differ.")
    labelled = {}
    for powers, triple in high.items():
        value = integers(triple)
        orbit = {op(powers) for op in autos}
        if powers != min(orbit):
            raise ArithmeticError("Noncanonical prism orbit.")
        for label in orbit:
            labelled[packed(label)] = value
    for powers, triple in low.items():
        base = packed(powers)
        a = b = c = 0
        for shift in shifts:
            x, y, z = labelled[base+shift]
            a, b, c = a+x, b+y, c+z
        if (a, b, c) != integers(triple):
            raise ArithmeticError(f"Dimension shift failed at {powers}.")
    print(f"{len(high)} level-nine orbits, {len(labelled)} labelled values; both SHA-256 bindings passed.")
    print(f"{len(low)} dimension shifts, {len(low)*len(shifts)} terms; every exact residual is zero.")


if __name__ == "__main__":
    main()
