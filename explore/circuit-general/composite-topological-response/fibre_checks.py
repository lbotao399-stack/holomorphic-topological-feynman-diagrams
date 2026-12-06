"""Local resistance integrations, with separate double-contact and full current controls."""

from argparse import ArgumentParser
from fractions import Fraction
from math import prod
import json

import sympy as sp

from response import FourLoopResponse, HERE, rational, scalar
from partial_integral import PositiveFibre, specialize
from htk import brute
from flint import fmpq_mat


def polynomial_rows(expression, variable):
    return {
        tuple(map(int, p)): rational(c)
        for p, c in sp.Poly(expression, variable).terms()
    }


def moment_record(series, order):
    row = series.enclosure(order)
    # Store outward-rounded decimal fractions, retaining exact comparisons below.
    scale = 10**15
    low, high = row.lower * scale, row.upper * scale
    return [
        str(Fraction(low.numerator // low.denominator, scale)),
        str(Fraction(-((-high.numerator) // high.denominator), scale)),
    ], row


def elementary_controls():
    # Two affine-denominator beta integrals and the three-parallel-edge graph
    # with its third resistance fixed at one.
    examples = [
        ({(0, 0): 1}, {(0, 0): 1, (1, 0): 1, (0, 1): 1}, 3, Fraction(1, 2)),
        ({(1, 0): 1}, {(0, 0): 1, (1, 0): 1, (0, 1): 1}, 4, Fraction(1, 6)),
        ({(0, 0): 1}, {(1, 0): 1, (0, 1): 1, (1, 1): 1}, Fraction(3, 2), Fraction(0)),
    ]
    records = []
    for p, den, q, answer in examples:
        f = PositiveFibre(p, [(den, q)])
        # The last integral is 2 pi, by integrating x, then y=s^2.
        bounds, row = moment_record(f, 6)
        if answer:
            if not row.lower <= answer <= row.upper:
                raise ArithmeticError(
                    "A rational double-integral control falls outside its certified enclosure."
                )
        else:
            if not row.lower < Fraction(666, 106) < Fraction(710, 113) < row.upper:
                # 333/106 < pi < 355/113.
                raise ArithmeticError("The half-integer parallel-graph control failed.")
        records.append(
            {
                "power": str(q),
                "sectors": f.sectors,
                "order": 6,
                "enclosure": bounds,
                "exact": str(answer) if answer else "2*pi",
            }
        )
    try:
        PositiveFibre({(0,): 1}, [({(1,): 1}, 1)])
    except ValueError:
        pass
    else:
        raise ArithmeticError("The divergent local integral was accepted.")
    return records


def k33_fibre():
    response = FourLoopResponse("K33", (0, 1, 3))
    x, u = sp.symbols("x u", positive=True)
    sources = (1, 2, 0, 3, 0)

    def evaluated(value):
        times = [Fraction(1)] * 9
        times[1] = Fraction(value)
        U, orders = response.contact_orders(times, sources)
        g = fmpq_mat(9, 9)
        for i, t in enumerate(times):
            g[i, i] = scalar(1 / t)
        incidence = response.blocks.inside_edges
        forest = rational((incidence.transpose() * g * incidence).det()) * prod(times)
        actual = brute.density(response.graph, times, [[a] for a in sources], T=1)
        if actual.coeff != sum(orders) or actual.radicand != U:
            raise ArithmeticError(
                "The direct original graph does not give the full local density."
            )
        return U, forest, orders

    points = [evaluated(j) for j in range(1, 10)]
    U = sp.interpolate([(j, r[0]) for j, r in enumerate(points[:2], 1)], x)
    forest = sp.interpolate([(j, r[1]) for j, r in enumerate(points[:2], 1)], x)
    columns = []
    for k in range(3):
        column = sp.interpolate(
            [(j, r[2][k] * r[0] ** 7 * r[1] ** 2) for j, r in enumerate(points, 1)], x
        )
        columns.append(sp.Poly(column, x).as_expr())
    for test in (Fraction(2, 5), Fraction(9, 4), Fraction(11)):
        tree, f, orders = evaluated(test)
        if (
            U.subs(x, test) != tree
            or forest.subs(x, test) != f
            or any(
                p.subs(x, test) != v * tree**7 * f**2 for p, v in zip(columns, orders)
            )
        ):
            raise ArithmeticError("A fresh original-current contact sample differs.")
    intercept, slope = U.subs(x, 0), U.diff(x)
    argument = intercept * (1 / u**2 - 1) / slope
    records = []
    exact_values = []
    numerator_total = sum(columns)
    for name, column in zip(
        ("harmonic", "one_contact", "two_contacts", "complete"),
        columns + [numerator_total],
    ):
        coeff = sp.cancel(column / (U**7 * forest**2))
        rational_form = sp.factor(
            2 * intercept / slope / u**2 * coeff.subs(x, argument)
        )
        primitive = sp.integrals.rationaltools.ratint(rational_form, u, real=True)
        if sp.cancel(sp.diff(primitive, u) - rational_form) != 0:
            raise ArithmeticError(
                "The rationalized original-edge primitive is not exact."
            )
        exact = sp.simplify(
            (primitive.subs(u, 1) - sp.limit(primitive, u, 0, dir="+"))
            / sp.sqrt(intercept)
        )
        exact_values.append(exact)
        # Cancel all complete factors before forming the absolute series majorant.
        p = sp.Poly(column, x)
        factors = []
        for polynomial, power in ((U, Fraction(15, 2)), (forest, Fraction(2))):
            denom = sp.Poly(polynomial, x)
            while power >= 1:
                quotient, remainder = sp.div(p, denom)
                if not remainder.is_zero:
                    break
                p = quotient
                power -= 1
            if power:
                factors.append((polynomial_rows(polynomial, x), power))
        series = PositiveFibre(polynomial_rows(p.as_expr(), x), factors)
        bounds, row = moment_record(series, 64)
        if row.lower * row.upper <= 0:
            raise ArithmeticError(
                "The complete local tail fails to determine the sign."
            )
        records.append(
            {
                "part": name,
                "numerator": list(map(str, sp.Poly(column, x).all_coeffs())),
                "rationalized_integrand": str(rational_form),
                "sqrt_U0_times_primitive": str(primitive),
                "integral": str(exact),
                "order": 64,
                "rational_enclosure": bounds,
            }
        )
    if sp.simplify(sum(exact_values[:3]) - exact_values[3]) != 0:
        raise ArithmeticError(
            "The three exact local integrals do not add to the total."
        )
    # Independently integrate the full density and an original current from the
    # complete response polynomial, using a single affine-denominator beta integral.
    direct = response.density(sources)
    times = [1] * 9
    times[1] = None
    direct_results = []
    for m, poly in enumerate((direct.numerator, direct.numerator * direct.currents[0])):
        powers = specialize(poly, times)
        q = sp.Rational(direct.power + m)
        value = sp.simplify(
            sum(
                sp.Rational(c)
                * intercept ** (k + 1 - q)
                / slope ** (k + 1)
                * sp.factorial(k)
                * sp.gamma(q - k - 1)
                / sp.gamma(q)
                for (k,), c in powers.items()
            )
        )
        if not m and sp.simplify(value - exact_values[3]) != 0:
            raise ArithmeticError(
                "The direct local beta integral differs from the integrated contact sum."
            )
        bounds, row = moment_record(
            PositiveFibre(powers, [(polynomial_rows(U, x), Fraction(q))]), 48
        )
        if not (sp.Rational(row.lower) < value < sp.Rational(row.upper)):
            raise ArithmeticError(
                "The independent beta value is outside its local enclosure."
            )
        direct_results.append(
            {
                "word": [[0, 0]] if m else [],
                "integral": str(value),
                "order": 48,
                "rational_enclosure": bounds,
            }
        )
    return {
        "variable_edge": 1,
        "exterior_times": times,
        "source": list(sources),
        "kirchhoff": str(U),
        "dirichlet_forest": str(forest),
        "contact_integrals": records,
        "full_beta_integrals": direct_results,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = {"simple_integrals": elementary_controls(), "connected_K33": k33_fibre()}
    path = HERE / "fibres.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2) + "\n")
    elif json.loads(path.read_text()) != data:
        raise ArithmeticError(
            "An exact local integral or its certified enclosure changed."
        )
    for part in data["connected_K33"]["contact_integrals"]:
        print(part["part"], part["integral"], part["rational_enclosure"])
