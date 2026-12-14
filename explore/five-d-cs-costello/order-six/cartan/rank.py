"""Cartan signs of the bare six-loop contact. Rational interval certificates."""

from pathlib import Path
import json
from sympy import Poly, Rational as R, symbols, expand, floor

HERE = Path(__file__).resolve().parent
N, t, u, v, w = symbols("N t U V W")


def atan(q, n):
    return sum(R((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(n))


LO = (16 * atan(5, 20) - 4 * atan(239, 21)) ** 2
HI = (16 * atan(5, 21) - 4 * atan(239, 20)) ** 2
assert 9 < LO < HI < 10


def margin(x):
    # Expand first, then apply the interval by the sign of each coefficient.
    p = Poly(x, t, domain="QQ")
    bound = sum(c * (HI if c < 0 else LO) ** j for (j,), c in p.terms())
    lower = int(floor(10**18 * bound))
    assert lower > 0, (x, lower)
    return lower


def shifted(x, start):
    p = Poly(x.subs(N, N + start), N)
    return [margin(p.nth(k)) for k in range(p.degree() + 1)]


def calculate():
    bare = json.loads((HERE / "resolve.json").read_text())["bare_six_loop"]

    def total(j, parity):
        return expand(
            sum(
                N**i * (R(row[j][0]) + t * R(row[j][1]))
                for i, row in enumerate(bare)
                if i % 2 == parity
            )
        )

    A = total(3, 0)
    B = total(3, 1)
    d, b, c = (total(j, 1) for j in range(3))
    x = 15 * d / 32 - b + B
    y = -15 * d / 32 + b + c + B
    z = d / 32
    h = d / 32 - c + B - 2 * z
    s = -(u - v) * (u - w)
    Q = x * u**2 - y * u * (v + w) + z * (v + w) ** 2 + h * v * w
    X = v**2 + v * w + w**2
    Y = u * (v + w)
    Z = u**2
    T = v * w
    assert (
        expand(Q - (X + 15 * Y + 15 * Z) * d / 32 + (Y + Z) * b + (Y + T) * c + B * s)
        == 0
    )
    g = expand(3 * B + 6 * A * (N - 1) / N)
    xx = (N - 2) * x + g
    yy = (N - 2) * y + g
    zz = (N - 2) * z
    hh = (N - 2) * h + g
    E = xx * u**2 - yy * u * (v + w) + zz * (v + w) ** 2 + hh * v * w
    assert expand(E - (N - 2) * Q + s * g) == 0
    result = dict(
        common_s=[
            margin(Poly(p, N).nth(j))
            for p in (A, B)
            for j in range(2 if p == A else 1, 7, 2)
        ],
        paired_shift_2=[shifted(p, 2) for p in (x, h, 4 * x * z - y**2)],
        identity_shift_5=[shifted(p, 5) for p in (xx, hh, 4 * xx * zz - yy**2)],
        small={},
    )
    for n in (3, 4):
        left = -E.subs({N: n, u: 4, v: 0, w: 9})
        right = E.subs({N: n, u: 225, v: 0, w: 256})
        result["small"][n] = [margin(left), margin(right)]
    return result


if __name__ == "__main__":
    print(json.dumps(calculate(), indent=2))
