"""Check the regular K5 reduction, the sharp spans and the level-ten periods."""

import argparse
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import sympy as sp

from boundary import E5, FIELD, HERE, boundary_terms
from four_dimensions import calculation, evaluate
from guarded import channels, dim, k5_bridge, lower as lower_in_all_frames, scalar_from_completed


LABELS = ("1", "z3", "z5")


def period_row(alpha, q):
    return channels(k5_bridge.k5_period(E5, alpha, q))


def gamma_check():
    a, b = sp.symbols("a b")

    def coefficient(n):
        powers = ((-1)**n*((1+a+b)**n-a**n-b**n)
                  + (1+a)**n+(1+b)**n-(2+a+b)**n)
        return sp.expand((powers-powers.subs({a: 0, b: 0}))/n)

    if coefficient(2) != 0 or 2*coefficient(4) != 3*coefficient(3):
        raise ArithmeticError("The normalized gamma factors violate the even-zeta identity.")


def coordinate_controls(solver):
    q4 = json.loads((HERE.parent/"k5/tables/K5_q4.json").read_bytes())["values"]
    cases = [(3, (1, 1)+(2,)*8), (3, (2,)*7+(1, 1, 2)),
             (5, (2, 2, 3, 4, 2, 3, 3, 4, 3, 4)), (5, (3,)*10)]
    cases += [(4, tuple(row[0])) for row in q4]
    result = []
    for q, alpha in cases:
        value, coordinates, layers = evaluate(solver, alpha, q)
        previous, _ = boundary_terms(alpha, q)
        _, original_coordinates = solver.master_coordinates(previous, q)
        if original_coordinates != coordinates:
            raise ArithmeticError(f"Meromorphic disagreement before expansion at {q}, {alpha}.")
        row = period_row(alpha, q)
        expected = sum(c*z for c, z in zip(row, (1, *sp.symbols("z3 z5"))))
        if sp.expand(value-expected) != 0:
            raise ArithmeticError(f"Independent scalar integral differs at {q}, {alpha}.")
        vector = [str(FIELD.to_sympy(c)) for c in coordinates]
        result.append(dict(q=q, powers=alpha, channels=list(map(str, row)), layers=layers,
                           coordinates_sha256=sha256("\n".join(vector).encode()).hexdigest()))
    return result


def sharp_minors():
    result = {}
    for graph, q in (("prism", 3), ("K33", 4), ("K5", 4)):
        folder = HERE.parent/("k5" if graph == "K5" else "cores")
        rows = json.loads((folder/"tables"/f"{graph}_q{q}.json").read_bytes())["values"]
        matrix = sp.Matrix([[sp.Rational(row[-1].get(k, 0)) for k in LABELS] for row in rows])
        picks = list(matrix.T.rref()[1])
        minor = matrix[picks, :].det()
        if not minor:
            raise ArithmeticError(f"Singular base scalar span for {graph}.")
        result[graph] = dict(q=q, inputs=[rows[i][0] for i in picks],
                             channels=[list(map(str, matrix.row(i))) for i in picks],
                             determinant=str(minor))
    return result


def level_ten():
    @cache
    def scalar(alpha):
        result = [Fraction(0)]*3
        for shifted, coefficient in dim.lower_momentum(alpha, 10):
            for i, v in enumerate(period_row(shifted, 9)):
                result[i] += coefficient*v
        return tuple(result)

    cotrees = []
    for tree in combinations(range(10), 4):
        if nx.is_tree(nx.Graph(E5[e] for e in tree)):
            cotrees.append(tuple(int(i not in tree) for i in range(10)))
    if len(cotrees) != 125:
        raise ArithmeticError("Incomplete K5 spanning-tree list.")
    uniform = (6,)*10
    value = scalar(uniform)
    completed, multiplicities = lower_in_all_frames((4,)*15, 10, verify_frames=True)
    if value != scalar_from_completed((4,)*10, 10, completed) or multiplicities != {0: 130}:
        raise ArithmeticError("The 130-term completed determinant disagrees with scalar lowering.")
    parents = sorted({dim.canonical(tuple(6-j for j in cotree), 5) for cotree in cotrees})
    records, all_inputs = [], set()
    for parent in parents:
        total = [Fraction(0)]*3
        samples = []
        for cotree in cotrees:
            alpha = dim.canonical(tuple(a+b for a, b in zip(parent, cotree)), 5)
            samples.append(alpha)
            all_inputs.add(alpha)
            for i, v in enumerate(scalar(alpha)):
                total[i] += v
        if uniform not in samples or tuple(total) != period_row(parent, 9):
            raise ArithmeticError(f"Level-ten cotree identity fails at {parent}.")
        records.append(dict(parent=parent, labeled_terms=len(samples), uniform_terms=samples.count(uniform),
                            channels=list(map(str, total))))
    return dict(uniform=list(map(str, value)), upward_checks=records,
                values=[dict(powers=a, channels=list(map(str, scalar(a)))) for a in sorted(all_inputs)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--form", required=True, type=Path)
    parser.add_argument("--forcer", required=True, type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    gamma_check()
    with calculation(args.form, args.forcer) as solver:
        controls = coordinate_controls(solver)
    print(f"{len(controls)} complete rational master vectors agree before the Laurent expansion.",
          flush=True)
    minors = sharp_minors()
    ten = level_ten()
    report = dict(meromorphic_controls=controls, base_minors=minors, level_ten=ten)
    path = HERE/"four_dimensions_checks.json"
    payload = json.dumps(report, indent=2)+"\n"
    if args.write:
        path.write_text(payload)
    elif path.read_text() != payload:
        raise ArithmeticError("The four-dimensional replay differs from its certificate.")
    print("Scalar minors:", {g: m["determinant"] for g, m in minors.items()})
    print(f"{len(ten['values'])} level-ten scalar orbits, three 125-term checks.")
    print("Uniform level-ten coefficients:", ten["uniform"])


if __name__ == "__main__":
    main()
