"""Pencil exclusions from exact flow ratios on path simplices."""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from math import comb
from pathlib import Path
from tempfile import TemporaryFile
import json, subprocess, sys
import strand_four as fourth
from strand_four import sweep


def rising(n, k):
    if k == 0:
        return 1
    return comb(n + k - 1, k)


@lru_cache(None)
def distribution(shape):
    # Laurent polynomial in z=1+t, 0<t<1.
    a, b, c = shape
    ans = Counter()
    for i in range(b):
        for j in range(b - i):
            m = rising(a, i) * rising(c, j)
            for k in range(a + c + 1):
                r = m * (-1) ** (a + c - k) * comb(a + c, k)
                for l in range(j + 1):
                    ans[k + l - a - i] += r * (-1) ** l * comb(j, l) * 2 ** (j - l)
    return tuple((k, v) for k, v in ans.items() if v)


def half(shape):
    return sum(Q(2) ** k * v for k, v in distribution(shape))


def inv(shape):
    a, b, c = shape
    return b, a, c


def atom(shape):
    return int(shape[0] == shape[1] == 0)


@lru_cache(None)
def integral(p):
    return (Q(2) ** p - 1) / p


@lru_cache(None)
def compare(u, v):
    # Integral F_u dF_v over (0,1).
    coeffs = Counter()
    for k, x in distribution(u):
        for l, y in distribution(v):
            coeffs[k + l] += x * y * l
    return sum(integral(k) * v for k, v in coeffs.items() if k), coeffs[0]


def index(a, b, c):
    return 64 * a + 8 * b + c


def probabilities():
    cases = [
        (a, b, c)
        for a in range(8)
        for b in range(8 - a)
        for c in range(8 - a - b)
        if a + c and b + c
    ]
    counts = {v: half(v) for v in cases}
    lo = sum(Q(2, 3 ** (2 * k + 1) * (2 * k + 1)) for k in range(40))
    hi = lo + Q(9, 4 * 3**81 * 81)
    entries = {}
    for u in cases:
        assert counts[u] + counts[inv(u)] + atom(u) == 1
        for v in cases:
            p, q = compare(u, v)
            r, s = compare(inv(v), inv(u))
            a = p + r + counts[u] * (1 - counts[v]) + atom(u) * counts[inv(v)]
            z = q + s
            if (v, u) in entries:
                c, d = entries[v, u]
                assert z + d == 0 and a + c + atom(u) * atom(v) == 1
            entries[u, v] = a, z
            x = 10**6 * min(a + z * lo, a + z * hi)
            assert 0 <= x <= 10**6
            yield index(*u), index(*v), x // 1


def table():
    vals = list(probabilities())
    return str(len(vals)) + "\n" + "".join(f"{a} {b} {p}\n" for a, b, p in vals)


def generate(binary, p):
    tab = table()
    with TemporaryFile("w+t") as output:
        with subprocess.Popen(
            [binary], stdin=subprocess.PIPE, stdout=output, text=True
        ) as proc:
            proc.stdin.write(tab)
            for j, (i, w, _) in enumerate(p):
                proc.stdin.write(
                    "\n".join(sweep.gen(j, sweep.b.sc.GRAPHS[i], w)) + "\n"
                )
        assert proc.returncode == 0
        output.seek(0)
        return output.read()


def receipt(data, p, F):
    vals = [list(map(int, row.split())) for row in data.splitlines()]
    old = [row[3:] for row in vals]
    base = fourth.estimate(old, p, F)
    assert base == json.loads(Path(fourth.here / "strand_four.json").read_text())
    volumes = Counter()
    for (gain, active, saturated, j, lo, full, part, rej, rec), (_, _, x) in zip(
        vals, p, strict=True
    ):
        assert (
            0 <= saturated <= lo + part
            and 0 <= active <= lo + part
            and 0 <= gain <= active * 10**6
        )
        assert rej + gain <= 10**6 * (lo + part)
        u, scale = sweep.b.prim(x)
        volumes[u] += scale * Q((lo + part) * 10**6 - rej - gain, 720**2 * 10**6)
    bounds = {}
    leading = json.loads(
        (fourth.here.parent / "cartan" / "mesh_bounds.json").read_text()
    )["sixth20"]
    assert leading[0] < leading[1] < 0
    for h in (4, 5):
        d = str(2 * h - 6)
        shifts = list(map(Q, base["answers"][d]["shift"]))

        def shifted(row):
            return row[h] + sum(x * y for x, y in zip(shifts, row))

        cost = sum(abs(shifted(k)) * volume for k, volume in volumes.items())
        assert cost < Q(base["answers"][d]["radius"])
        low, high = sweep.b.bound([shifted(v) for v in zip(*F)], sweep.b.enclosure())
        move = [s * shifts[3] / 10**20 for s in leading]
        low -= cost + max(move)
        high += cost - min(move)
        bounds[d] = dict(
            radius=str(cost), limits_milli=[low * 1000 // 1, -((-high * 1000) // 1)]
        )

    def sign(n):
        return (
            bounds["2"]["limits_milli"][1] + bounds["4"]["limits_milli"][1] * n * n
        ) * 10**17 + leading[1] * n**4

    n = next(k for k in range(1, base["threshold"]) if sign(k) < 0)
    return dict(
        table_digest=sha256(table().encode()).hexdigest(),
        stream_digest=sha256(data.encode()).hexdigest(),
        active=sum(row[1] for row in vals),
        saturated=sum(row[2] for row in vals),
        gain_millionths=sum(row[0] for row in vals),
        bounds=bounds,
        threshold=n,
        scaled_upper=sign(n),
    )


if __name__ == "__main__":
    p, F = sweep.b.terms()
    print(json.dumps(receipt(generate(sys.argv[1], p), p, F), indent=2))
