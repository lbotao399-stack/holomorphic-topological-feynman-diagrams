"""Exact uniform three-loop Laurent algebra and optional FORM/FORCER replay.

The all-index reduction/depth theorem is the stated external input.  No
finite list of test integrals is used to infer that theorem.
"""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess
import sys

import sympy as sp


HERE = Path(__file__).resolve().parent
BOUNDARY = HERE.parent
REPO = HERE.parents[3]
ep = sp.Symbol("ep")
z3, z4, z5 = sp.symbols("z3 z4 z5")


def truncate(expression, last):
    return sp.series(expression, ep, 0, last + 1).removeO().expand()


def gamma_rational(integer, slope):
    """Gamma(integer+slope*ep)/Gamma(1+slope*ep), exactly."""
    if integer >= 1:
        return sp.S.One * sp.prod(k + slope * ep for k in range(1, integer))
    return sp.S.One / sp.prod(k + slope * ep for k in range(integer, 1))


def normalized_bubble(first_integer, first_slope, second_integer, second_slope,
                      last):
    """G(alpha,beta)/(ep*G(1,1)), retaining every coefficient through last."""
    a, b = first_slope, second_slope
    m, n = first_integer, second_integer
    # The first six factors are (5); the remaining factors divide by G_0.
    factors = (
        (m + n - 2, a + b + 1, 1),
        (2 - m, -1 - a, 1), (2 - n, -1 - b, 1),
        (m, a, -1), (n, b, -1), (4 - m - n, -2 - a - b, -1),
        (2, -2, 1), (0, 1, -1), (1, -1, -2),
    )
    rational = sp.cancel(sp.prod(gamma_rational(k, s) ** sign
                                 for k, s, sign in factors) / ep)
    assert sum(sign * s for _, s, sign in factors) == 0
    logarithm = {}
    for weight in range(2, 6):
        logarithm[weight] = sp.Rational((-1) ** weight, weight) * sum(
            sign * s ** weight for _, s, sign in factors)
    assert logarithm[2] == 0
    unit = 1 + logarithm[3] * z3 * ep ** 3
    unit += logarithm[4] * z4 * ep ** 4 + logarithm[5] * z5 * ep ** 5
    # The first product of two non-rational terms has order six.  The
    # caller only requests a jet for which those terms cannot contribute.
    numerator, denominator = sp.fraction(rational)
    valuation = (min(p[0] for p, _ in sp.Poly(numerator, ep).terms())
                 - min(p[0] for p, _ in sp.Poly(denominator, ep).terms()))
    assert last - valuation <= 5
    return truncate(rational * unit, last)


def polynomial_gamma_identity():
    a, b = sp.symbols("a b")
    coefficients = {}
    for n in range(2, 6):
        polynomial = ((-1) ** n * ((1 + a + b) ** n - a ** n - b ** n)
                      + (1 + a) ** n + (1 + b) ** n - (2 + a + b) ** n)
        coefficients[n] = sp.expand(
            (polynomial - polynomial.subs({a: 0, b: 0})) / n)
    assert coefficients[2] == 0
    assert 2 * coefficients[4] - 3 * coefficients[3] == 0
    return {str(n): str(sp.factor(value)) for n, value in coefficients.items()}


def master_jets():
    # Equations (14), with the exact depths of Figure 1 / (28).
    primitive = {
        "P1": normalized_bubble(0, 2, 1, 0, 5) / ep ** 2,
        "P2": normalized_bubble(0, 1, 1, 0, 5) / ep ** 2,
        "P3": normalized_bubble(0, 1, 0, 1, 6) / ep ** 2,
        "P4": ep ** -3,
    }
    # Each normalized bubble starts at order 0, 0, 1, respectively.
    # Its requested depths above are precisely three/four after ep^-2.
    depth = {"P1": 3, "P2": 3, "P3": 4, "P4": 2}
    primitive = {name: truncate(value, depth[name])
                 for name, value in primitive.items()}
    assert all(not value.has(sp.Float) for value in primitive.values())
    dimension = 4 - 2 * ep
    p1, p2, p3, p4 = (primitive[name] for name in ("P1", "P2", "P3", "P4"))

    # Equation (27).  All Laurent poles cancel before the finite value is read.
    n2 = (-16 * (2 * dimension - 7) * (dimension - 3) ** 2
          / (dimension - 4) ** 3 * p1
          + (3 * dimension - 8) * (3 * dimension - 10) * (dimension - 3)
          / (dimension - 4) ** 3 * p2
          + 10 * (3 * dimension - 8) * (3 * dimension - 10)
          * (2 * dimension - 5) * (2 * dimension - 7)
          / (dimension - 4) ** 4 * p3)
    n0 = truncate(n2, 0)
    assert n0 == 20 * z5

    # Equation (26), solved for L1.  The coefficient of L1 has order -2,
    # so only the constant N1=N0 enters the complete L1 jet through ep^2.
    coefficient = ((3 * dimension - 10) * (dimension - 3)
                   / (dimension - 4) ** 2)
    remainder = (8 * (2 * dimension - 7) * (dimension - 3) ** 2
                 / (dimension - 4) ** 3 * p1
                 - 2 * (3 * dimension - 8) * (3 * dimension - 10)
                 * (dimension - 3) / (dimension - 4) ** 3 * p2
                 + 4 * (3 * dimension - 8) * (2 * dimension - 5)
                 / (dimension - 4) ** 2 * p3)
    l1 = truncate((n0 - remainder) / coefficient, 2)

    # The other independent glue-and-cut relation, equation (25).
    l0 = (3 * (3 * dimension - 10) * (dimension - 3)
          / (dimension - 4) ** 2 * l1
          + 4 * (dimension - 3) ** 2 / (dimension - 4) ** 2 * p4
          + 32 * (2 * dimension - 7) * (dimension - 3) ** 2
          / (dimension - 4) ** 3 * p1
          - 12 * (3 * dimension - 8) * (3 * dimension - 10)
          * (dimension - 3) / (dimension - 4) ** 3 * p2
          + 4 * (9 * dimension ** 2 - 65 * dimension + 118)
          * (3 * dimension - 8) * (2 * dimension - 5)
          / (dimension - 4) ** 4 * p3)
    assert truncate(l0, 0) == n0
    assert truncate(coefficient * l1 + remainder, 0) == n0
    return {"N0": n0, "L1": l1, **primitive}


def laurent_module(jets):
    # Arbitrary coefficients at every order that can reach the finite part.
    # These depths are independent of the integer propagator powers.
    depths = {"N0": 0, "L1": 2, "P1": 3, "P2": 3, "P3": 4, "P4": 2}
    total = 0
    counts = {}
    for name, value in jets.items():
        first = min(term.as_powers_dict().get(ep, 0) for term in sp.Add.make_args(value))
        orders = range(-depths[name], int(-first) + 1)
        coefficients = [sp.Symbol(f"{name}_{'minus' if k < 0 else 'plus'}{abs(k)}")
                        for k in orders]
        counts[name] = len(coefficients)
        total += value * sum(c * ep ** k for c, k in zip(coefficients, orders))
    total = sp.expand(total)
    assert all(total.coeff(ep, k).free_symbols.isdisjoint({z3, z4, z5})
               for k in range(-5, -2))
    assert total.coeff(ep, -2).free_symbols.isdisjoint({z4, z5})
    assert total.coeff(ep, -1).coeff(z4) == sp.Rational(3, 2) * total.coeff(ep, -2).coeff(z3)
    assert total.coeff(ep, 0).coeff(z4) == sp.Rational(3, 2) * total.coeff(ep, -1).coeff(z3)
    assert all(total.coeff(ep, k).coeff(z5) == 0 for k in range(-5, 0))
    assert all(sp.Poly(total.coeff(ep, k), z3, z4, z5).total_degree() <= 1
               for k in range(-5, 1))
    return {
        "coefficient_pole_bounds": depths,
        "independent_rational_coefficients": counts,
        "zeta3_double_pole": str(total.coeff(ep, -2).coeff(z3)),
        "zeta3_simple_pole": str(total.coeff(ep, -1).coeff(z3)),
        "zeta4_simple_pole": str(total.coeff(ep, -1).coeff(z4)),
        "zeta4_finite": str(total.coeff(ep, 0).coeff(z4)),
        "zeta5_finite": str(total.coeff(ep, 0).coeff(z5)),
    }


def regular_first_deletion():
    a = sp.Symbol("a")
    b = sp.symbols("b0:3")
    c = sp.symbols("c0:3")
    distance = sp.Symbol("xi_xy")
    adjacent = sp.symbols("xi_x0:3")
    opposite = sp.symbols("xi_y0:3")
    divergence = 4 - 2 * ep - 2 * a - sum(
        bj * (distance + xj - yj) / xj for bj, xj, yj in zip(b, adjacent, opposite))
    recurrence = 4 - 2 * ep - 2 * a - sum(b) - sum(
        bj * distance / xj for bj, xj in zip(b, adjacent)) + sum(
        bj * yj / xj for bj, xj, yj in zip(b, adjacent, opposite))
    assert sp.expand(divergence - recurrence) == 0
    nonnegative = sp.symbols("a0 b00 b10 b20", nonnegative=True, integer=True)
    divisor = (4 - 2 * a - sum(b)).subs(dict(zip((a, *b), (x + 1 for x in nonnegative))))
    assert sp.expand(divisor + 1 + 2 * nonnegative[0] + sum(nonnegative[1:])) == 0
    rank = a + sum(c)
    changes = [sp.expand(rank.subs(a, a - 1) - rank)]
    changes += [sp.expand(rank.subs(cj, cj - 1) - rank) for cj in c]
    assert changes == [-1] * 4
    return {"divisor_at_ep_zero": str(sp.expand(divisor)),
            "rank_changes": list(map(int, changes)), "maximum_branch_length": "a+c0+c1+c2-3"}


def sharpness():
    source = json.loads((BOUNDARY / "four_dimensions_checks.json").read_text())
    witness = source["base_minors"]["K5"]
    matrix = sp.Matrix([[sp.Rational(c) for c in row] for row in witness["channels"]])
    assert matrix.det() == -sp.Rational(1, 3240)
    table = json.loads((BOUNDARY.parent / "k5/tables/K5_q4.json").read_text())["values"]
    rows = {tuple(powers): coefficients for powers, _, coefficients in table}
    for powers, channels in zip(witness["inputs"], witness["channels"]):
        assert [sp.Rational(rows[tuple(powers)].get(c, 0)) for c in ("1", "z3", "z5")] == list(map(sp.Rational, channels))
    return witness


def symbolic_checks():
    jets = master_jets()
    return {
        "gamma_polynomials": polynomial_gamma_identity(),
        "master_jets": {name: {str(k): str(value.coeff(ep, k))
                               for k in range(-3, 5) if value.coeff(ep, k) != 0}
                        for name, value in jets.items()},
        "laurent_module": laurent_module(jets),
        "regular_first_deletion": regular_first_deletion(),
        "sharpness": sharpness(),
    }


def run_external(form, forcer):
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=forcer, text=True).strip()
    assert revision == "68a30bfb2aec3672a2f674ca8666bfc970105e24"
    version = subprocess.check_output([str(form), "-v"], text=True).strip()
    command = [sys.executable, str(BOUNDARY / "verify_four_dimensions.py"),
               "--form", str(form), "--forcer", str(forcer)]
    historical = subprocess.check_output(command, cwd=REPO, text=True)
    powers = [1, 1, 2, 2, 5, 5, 5, 5, 5, 5]
    command = [sys.executable, str(BOUNDARY / "four_dimensions.py"), "6", *map(str, powers),
               "--form", str(form), "--forcer", str(forcer)]
    new = subprocess.check_output(command, cwd=REPO, text=True)
    value = sp.sympify(new.strip(), locals={"z3": z3, "z5": z5})
    table = json.loads((BOUNDARY.parent / "k5/tables/K5_q6.json").read_text())["values"]
    expected = next(row[2] for row in table if row[0] == powers)
    assert sp.expand(value - sum(sp.Rational(expected.get(label, 0)) * symbol
                                for label, symbol in zip(("1", "z3", "z5"), (1, z3, z5)))) == 0
    edges = list(combinations(range(5), 2))
    assert sum(powers) == 36 and all(0 < a < 6 for a in powers)
    for size, bound in ((3, 6), (4, 18)):
        assert all(sum(a for a, edge in zip(powers, edges) if set(edge) <= set(vertices)) > bound
                   for vertices in combinations(range(5), size))
    return {"form_version": version, "forcer_revision": revision,
            "historical_stdout": historical,
            "historical_certificate_sha256": sha256((BOUNDARY / "four_dimensions_checks.json").read_bytes()).hexdigest(),
            "level_six": {"powers": powers, "stdout": new,
                          "channels": {k: str(Fraction(expected.get(k, 0))) for k in ("1", "z3", "z5")}}}


def record(name, result, write):
    payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
    path = HERE / name
    if write:
        path.write_text(payload)
    else:
        assert path.read_text() == payload, f"Certificate differs: {path}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--form", type=Path)
    parser.add_argument("--forcer", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert bool(args.form) == bool(args.forcer), "Supply both --form and --forcer."
    record("symbolic_checks.json", symbolic_checks(), args.write)
    print("All six three-loop master jets derived; three glue-and-cut identities exact.")
    print("Arbitrary rational coefficients satisfy both Laurent zeta4/zeta3 identities.")
    print("Regular first deletion, integer termination bound and sharp K5 minor pass.")
    if args.form:
        record("external_checks.json", run_external(args.form.resolve(), args.forcer.resolve()), args.write)
        print("FORM/FORCER: all 34 meromorphic controls and the new level-six integral pass.")


if __name__ == "__main__":
    main()
