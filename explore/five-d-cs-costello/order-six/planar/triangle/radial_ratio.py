"""Exact two-sided bounds for the marked area correction at order six."""

from flint import fmpq as Q
from pathlib import Path
from fractions import Fraction as F
from math import floor, ceil
import json

HERE = Path(__file__).resolve().parent


def read(s):
    return json.loads((HERE / (s + ".json")).read_bytes())


def bound(n, r):
    v = Q(8, 9)
    w = [(Q(j, r) ** 2, Q(j + 1, r) ** 2) for j in range(r)]
    L = U = (0, 0, 0)
    for i in range(n):
        lo = Q(i, n)
        hi = Q(i + 1, n)
        for j in range(n + 1):
            e = Q(j, n)
            E = Q(j + 1, n)
            d = min(1, (1 - lo) / (1 - E)) if E < 1 else 1
            f = g = 0
            for t, T in w:
                if t >= hi:
                    break
                H = ((1 + e) * T / (T + e)) ** 3
                q = T * (hi - t) * H
                p = 1 - hi * T
                D = (
                    min(1, d * (1 - t) / (1 + t) + (1 - t * t) * E / (t + E / 2))
                    if j < n
                    else 1
                )
                u = min(v, D * (2 - D))
                l = min(u, 4 * D * D * p / (p - q)) if p > q else u
                c = 2 * q / ((1 + t) ** 3 * r)
                f += c * l
                g += c * u
            norm = Q(314159, 100000) * (3 - hi) / 8
            L = max(L, (int(10**9 * f / norm), i, j))
            U = max(U, (int(10**9 * g / norm), i, j))
    assert (L[0] + 1) * 36 < 10**9 and (U[0] + 1) * 200 < 7 * 10**9
    return dict(parameters=n, radial=r, lower_loss=L, upper_excess=U)


def arc(p, n):
    return sum(F((-1) ** k, (2 * k + 1) * p ** (2 * k + 1)) for k in range(n))


def combine():
    # Work with affine functions of pi^2. Evaluating both endpoints
    # simultaneously keeps the common constant terms correlated.
    low = 16 * arc(5, 12) - 4 * arc(239, 5)
    high = 16 * arc(5, 13) - 4 * arc(239, 4)
    assert F(314159, 100000) < low < high
    a, b = map(F, read("low")["A4"])
    m = read("marked")
    d2, d4, d22 = (F(m[k]) for k in ("S2", "S4", "S22"))
    six = F(read("ternary")["six_over_six"])
    assert six == F(7022017087, 5806080000000)
    L, U = F(1, 12), F(207, 200)
    f = read("elementary_four")["bare_absolute_345_and_weighted_negative"]
    positive = 2 * f[0]["lower"] + f[2]["lower"]
    neg = f[1]
    left = (F(1, 9) - L) * positive - f[3]["upper"] + L * neg["lower"]
    right = (1 - U) * positive + (U - F(1, 9)) * neg["upper"]
    inside = read("inside_three")["rows"]
    for rec, mult in zip(inside, (1, 2), strict=True):
        g, h, c = [row["integer"] for row in rec["costs"]]
        left += mult * ((F(8, 49) - L) * g - (F(103, 195) - L) * h)
        right += mult * (-(U - F(4, 7)) * g + (U - F(8, 49)) * h)
    ans = []
    for pi in (low, high):
        A = a + b * pi * pi
        bare = 4 * A + d2 / 40
        t = F(4541, 217728000) + pi * pi * F(377, 594542592)
        s = F(3657837869143, 883562878598400000) + pi * pi * F(
            1196487283, 8161880702976000
        )
        W = L * (bare - 3 * t) + 3 * s + 3 * left / 10**12
        V = U * (bare - 3 * t) + 3 * s + 3 * right / 10**12
        offset = A * d4 / 6 + d22 / 9600 - A / 8 - F(1, 15360) - F(1, 46080)
        ans.append(
            [
                (W, V),
                (offset - V / 240, offset - W / 240),
                (offset - V / 240 - six, offset - W / 240 + six),
            ]
        )
    out = {}
    for name, intervals in zip(("insertion", "offset", "top"), zip(*ans), strict=True):
        out[name] = [
            floor(10**12 * min(x[0] for x in intervals)),
            ceil(10**12 * max(x[1] for x in intervals)),
        ]
    return dict(per_copy=[str(left), str(right)], units="1e-12", **out)


if __name__ == "__main__":
    print(json.dumps(dict(estimate=combine(), radial=bound(60, 120)), indent=2))
