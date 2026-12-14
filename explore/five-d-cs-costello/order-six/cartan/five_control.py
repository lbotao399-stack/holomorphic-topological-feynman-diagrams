"""Five-length control with two orders of integration."""

import json
from hashlib import sha256
from math import comb
from pathlib import Path
from flint import fmpq as F
import sympy as sp

from tripod import moments

here = Path(__file__).resolve().parent


def evaluate(a, b, c):
    # Split an unbounded radial integral into the two ratio regions, or
    # equivalently contract the three powers against the tripod rule.
    I = moments((a, b, c))
    result = [0] * 4
    for r in range(12):
        for s in range(12 - r):
            mult = comb(11, r) * comb(11 - r, s)
            for i, (u, v) in enumerate(
                zip(I[12 - r, 11 - s, r + s], I[11 - r, 11 - s, r + s])
            ):
                result[i] += mult * (u - a * v)
    assert result == [
        -F(2, 3) * (1 + a / b + a / c),
        -F(2, 3) / a,
        F(2, 3) * (2 / b + a / b**2),
        F(2, 3) * (2 / c + a / c**2),
    ]
    return result


def tests():
    t, s, B, C, A0, V = sp.symbols("t s B C A0 V", positive=True)
    H = 1 + (B + C) * t**2
    D0 = (B + C) * A0 + B * C
    h = A0 + B
    W = h + D0 * t**2
    A = A0 + W / H * (s**-2 - 1)
    x = t**2 * ((B + C) * A + B * C)
    F = sp.Function("F")(t, s)
    # Two boundary-integral identities and the mixed Jacobian.
    J = sp.Matrix([x, A]).jacobian([t, s]).det()
    identities = [
        sp.diff(A, s) + 2 * W / (H * s**3),
        sp.diff(A, t) + 2 * t * B**2 / H**2 * (s**-2 - 1),
        J - 2 * t * ((B + C) * A + B * C) * A.diff(s),
        (F * A.diff(s)).diff(t)
        - (F * A.diff(t)).diff(s)
        - (F.diff(t) * A.diff(s) - F.diff(s) * A.diff(t)),
    ]
    # Both elementary one-variable primitives.
    z = sp.symbols("z", positive=True)
    r = sp.symbols("r", positive=True)
    K = B + C
    g = sp.sqrt(K) / B * sp.atanh(B * r / sp.sqrt(K)) - r
    identities.append(g.diff(r) - B**2 * r**2 / (K - B**2 * r**2))
    p = sp.sqrt(h * K) / B * sp.atanh(B * s / sp.sqrt(h * K)) - s
    identities.append(p.diff(s) - B**2 * s**2 / (h * K - B**2 * s**2))
    # Circular segment after d=L*z^2/(1+z^2).
    L = sp.symbols("L", positive=True)
    d = L * z**2 / (1 + z**2)
    R = L * z / (1 + z**2)
    primitive = ((2 * d - L) * R + L**2 * sp.atan(z)) / 4
    identities.extend([R**2 - d * (L - d), primitive.diff(z) - R * d.diff(z)])
    for value in identities:
        assert sp.cancel(value) == 0
    unit = (4 * sp.pi / 3) * (sp.sqrt(2) * sp.atanh(sp.Rational(1, 2)) - 1 / sp.sqrt(2))
    assert (
        sp.simplify(unit.rewrite(sp.log) - 2 * sp.sqrt(2) * sp.pi * (sp.log(3) - 1) / 3)
        == 0
    )
    return len(identities)


def main():
    orig = json.loads((here / "five_lengths.json").read_text())["cores"]
    checks = 0
    dig = sha256()
    for data in orig.values():
        V, A0, B, C = map(F, data["first"][-4:])
        for x, y in [(1, 1), (3, 2)]:
            A = A0 + y
            d = x + A + B
            a, b, c = A * x / d, B * x / d, C + A * B / d
            result = evaluate(a, b, c)
            dig.update((",".join(map(str, result)) + "\n").encode())
            checks += 1
    return dict(
        tests=tests(),
        triples=checks,
        inner_sha256=dig.hexdigest(),
        unit="2*sqrt(2)*pi*(log(3)-1)/3",
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
