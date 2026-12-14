"""Six lengths on marked five-loop triangles. Exact root, pole, and weighted integral controls."""

from collections import Counter
from itertools import combinations
from pathlib import Path
import json
from flint import fmpq as Q, fmpq_mpoly_ctx
import sympy as sp

HERE = Path(__file__).resolve().parent


def cases():
    fold = json.loads((HERE / "fold.json").read_bytes())
    reps = json.loads((HERE / "fractions5.json").read_bytes())
    out = {}
    for k in (0, 3):
        c = fold["five"][str(k)]
        edges = reps["cores"][k]["edges"]
        e, i, j = c["control"]["triangle"]
        touched = {r for r, ends in enumerate(edges) if set(ends) & {e, i, j}}
        (lead,) = touched - set(c["integrate"])
        x = c["integrate"][3]
        assert set(edges[x]) == {i, j} and j in edges[lead] and len(touched) == 6
        counts = Counter()
        for idx, n in c["marked"].items():
            idx = int(idx)
            assert idx in [x, lead] or idx not in touched
            counts[
                "opposite" if idx == x else "outgoing" if idx == lead else "exterior"
            ] += n
        assert sum(counts.values()) == c["total"]
        out[k] = dict(
            lengths=c["integrate"] + [lead],
            counts=dict(sorted(counts.items())),
            rank=c["rank"],
        )
    assert sum(row["counts"].get("opposite", 0) for row in out.values()) == 10
    assert sum(row["counts"]["outgoing"] for row in out.values()) == 9
    assert sum(row["counts"]["exterior"] for row in out.values()) == 68
    return out


def identities():
    A, B, C, r, t = sp.symbols("A B C r t", positive=True)
    k = B + C
    h = A + B
    D = k * A + B * C
    x = h * r**2 / (1 - r**2)
    tests = Counter()

    def check(name, expr):
        assert sp.cancel(expr) == 0, (name, expr)
        tests[name] += 1

    check("chart", x / (x + h) - r**2)
    check("chart", r * x.diff(r) - 2 * h * r**2 / (1 - r**2) ** 2)
    check("chart", (C * x + D) * (1 - r**2) - D + A * B * r**2)
    for M in [A, B]:
        check("angle", M**2 * x / (D * (x + h)) - M**2 * r**2 / D)
        roots = [0, 1, D / (A * B), -D / M**2]
        for a, b in combinations(roots, 2):
            for f in sp.fraction(sp.cancel(a - b)):
                for P, _ in sp.factor_list(f)[1]:
                    assert any(
                        sp.expand(P - p) == 0 or sp.expand(P + p) == 0
                        for p in [A, B, C, h, A + C, k, D]
                    )
            tests["squared_separations"] += 1
    u = (t + B * C / t) / 2
    v = (t - B * C / t) / 2
    check("radical", u**2 - v**2 - B * C)
    check("radical", sp.diff(v**2 / k, t) - 2 * u * v / (k * t))
    for a, d in [
        (0, B * C),
        (-B, -(B**2)),
        (-C, -(C**2)),
        (-B * C / k, 0),
        (B, B * (B + 2 * C)),
    ]:
        check("radical", D.subs(A, a) - d)
        # Product of the four t values obtained from independent signs.
        check(
            "preimages",
            sp.prod(
                t + i * sp.sqrt(d) + j * sp.sqrt(k * a)
                for i in [-1, 1]
                for j in [-1, 1]
            )
            - 4 * k * t**2 * (v**2 / k - a),
        )
    p, q, dp, dq, z = sp.symbols("p q dp dq z")
    check("transport", sp.diff(1 / (z - p), p) * dp + sp.diff(dp / (z - p), z))
    check(
        "transport",
        (dp - dq) / ((z - p) * (z - q))
        - (dp - dq) / (p - q) * (1 / (z - p) - 1 / (z - q)),
    )
    return dict(tests)


def controls():
    ring = fmpq_mpoly_ctx.get(tuple("abcxyz"))
    a, b, c, x, y, z = ring.gens()
    A, B, C = 2 + y, 3 + z, 5
    h = A + B
    D = A * B + C * h
    U = (
        (x + h) * (a * b + b * c + c * a)
        + a * ((B + C) * x + D)
        + b * ((A + C) * x + D)
        + c * h * x
        + x * D
    )
    coeff = ring.constant(1)
    for j, e in enumerate((0, 2, 4, 5)):
        coeff = U * coeff.derivative(e) - Q(7 + 2 * j, 2) * coeff * U.derivative(e)
    coeff *= x * b * z
    exps = coeff.monoms()
    degrees = [int(v) for v in coeff.degrees()]
    assert max(degrees) <= 6 and max(sum(v[:3]) for v in exps) <= 11
    assert U.subs({0: 0, 2: 0, 4: 0}) == x * (31 + 7 * z) + b * (7 * x + 31 + 7 * z)

    # beta evaluations for both orders, including the z differential.
    def beta(s, t):
        return sp.simplify(sp.gamma(s) * sp.gamma(t) / sp.gamma(s + t))

    half = sp.Rational(1, 2)
    out = {}
    for a, b, label in ((half, 0, "opposite"), (0, half, "outgoing")):
        outer = 3 - a
        coef = (
            beta(2, 3 * half)
            * beta(half + a, 3 * half - a)
            * outer
            * beta(2 + b, outer - 1 - b)
        )
        # Independently use integration by parts on z, and reverse the x and b order.
        check = (
            beta(2 + a, 3 * half - a)
            * beta(half + a, 3 * half)
            * (1 + b)
            * beta(1 + b, outer - 1 - b)
        )
        assert sp.simplify(coef - check) == 0
        assert sp.simplify(coef - (sp.Rational(8, 45) if a else sp.pi**2 / 40)) == 0
        out[label] = str(coef)
    return dict(monomials=len(exps), degrees=degrees, scalars=out)


if __name__ == "__main__":
    print(
        json.dumps(
            dict(cores=cases(), identities=identities(), controls=controls()), indent=2
        )
    )
