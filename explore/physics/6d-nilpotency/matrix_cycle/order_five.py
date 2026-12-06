"""Exact cycle-channel compositions, with all three components of the last momentum free."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path

from colours import histories, trees
from path_integral import ONE, path_integral

HERE = Path(__file__).resolve().parent


@cache
def bare(tree, sources):
    return path_integral(tree, sources)


def graph_sum(n, momenta):
    pattern = "d" * (n + 1) + "s" * (n + 3)
    types = ("g1", "g2") + ("b",) * (n - 1)
    rows = {}
    for a in range(n + 1):
        for outer, inner in product(trees(a), trees(n - a)):
            terms, count = histories(inner, outer, pattern, types, momenta)
            value = Fraction(0)
            for key, coefficient in terms.items():
                insertion = bare(inner, key.inner_sources) if inner.order else ONE
                if outer.order:
                    scalar = (
                        bare(outer, key.outer_sources)
                        if not inner.order
                        else path_integral(
                            outer, key.outer_sources, key.spoke, insertion
                        )
                    )
                else:
                    scalar = insertion
                assert not scalar or not any(scalar.degrees())
                value += coefficient * Fraction(str(scalar))
            rows[outer.name + "|" + inner.name] = (
                count,
                outer.kappa * inner.kappa * value,
            )
    return rows


def momenta(n):
    return tuple(
        (j % 3 - 1, (3 * j + 2) % 7 - 3, (j * j + 1) % 11 - 5) for j in range(n + 3)
    )


def indices(n):
    return [
        (i, j, d - i - j)
        for d in range(n + 1)
        for i in range(d + 1)
        for j in range(d - i + 1)
    ]


def binomial(x, k):
    return prod(Fraction(x - i, i + 1) for i in range(k))


def newton(values, point):
    return sum(
        c * prod(binomial(x, k) for x, k in zip(point, degree))
        for degree, c in values.items()
    )


def certificate():
    controls = {}
    for n in range(1, 6):
        rows = graph_sum(n, momenta(n))
        assert sum(v for _, v in rows.values()) == 0
        survivors = {name: str(v) for name, (_, v) in rows.items() if v}
        assert len(survivors) == n + 1
        assert {name for name, (count, _) in rows.items() if count} == set(survivors)
        controls[str(n)] = {
            "momenta": momenta(n),
            "composition_count": len(rows),
            "weighted_nonzero": survivors,
            "histories": {name: c for name, (c, _) in rows.items()},
        }
    n = 5
    degrees = indices(n)
    base = momenta(n)[:-1]
    names = list(controls["5"]["weighted_nonzero"])
    coefficients = {name: {} for name in names}
    for k in degrees:
        rows = graph_sum(n, (*base, k))
        assert sum(v for _, v in rows.values()) == 0
        for name in names:
            c = rows[name][1] - newton(coefficients[name], k)
            if c:
                coefficients[name][k] = c
        assert sum(coefficients[name].get(k, 0) for name in names) == 0
    extra = tuple(map(Fraction, ("-5/3", "7/4", "11/5")))
    rows = graph_sum(n, (*base, extra))
    for name in names:
        assert newton(coefficients[name], extra) == rows[name][1]
    return {
        "lower_order_and_fifth_order_controls": controls,
        "variable_output": "last, all three coordinates in the stated basis",
        "fixed_outputs": base,
        "total_degree_bound": n,
        "interpolation_nodes": len(degrees),
        "newton_basis": "product of binomial(x_i, k_i)",
        "newton_coefficients": {
            s: [{"k": k, "c": str(c)} for k, c in data.items()]
            for s, data in coefficients.items()
        },
        "independent_point": list(map(str, extra)),
        "independent_point_values": {s: str(rows[s][1]) for s in names},
    }


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    value = json.dumps(certificate(), indent=2, sort_keys=True) + "\n"
    target = HERE / "order_five.json"
    if args.write:
        target.write_text(value)
    elif target.read_text() != value:
        raise ValueError("The order-five certificate differs from the exact replay.")
    print("148 compositions, 56 polynomial coefficients, six nonzero ordered products.")
    print("Certificate SHA-256", sha256(value.encode()).hexdigest())


if __name__ == "__main__":
    main()
