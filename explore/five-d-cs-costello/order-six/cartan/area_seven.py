"""Rank-seven finite tests using exact currents of two-source directed networks."""

from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
from hashlib import sha256
from math import comb, factorial
from tempfile import TemporaryDirectory
import json, subprocess
import rank_seven as seventh

here = Path(__file__).resolve().parent
perms = list(permutations(range(4)))
words = list(permutations((1, 2, 3)))


def generate():
    lines = []
    for h, _, chains in seventh.census():
        e = [x for c in chains for p in zip(c, c[1:]) for x in p]
        lines.append(" ".join(map(str, [h] + e)))
    with TemporaryDirectory() as root:
        exe = Path(root) / "area"
        subprocess.run(
            ["g++", "-std=c++17", "-O3", str(here / "area_seven.cpp"), "-o", exe],
            check=True,
        )
        return subprocess.check_output([exe], input="\n".join(lines) + "\n", text=True)


def coefficients(h, stream, chi):
    if h == 6:
        a = list(map(int, next(stream).split()))
        assert len(a) == 24
        return a
    masks = {m for m, _ in chi[h]}
    signs = {}
    for s in sorted(masks):
        m, *a = map(int, next(stream).split())
        assert m == s and len(a) == 24
        signs[m] = a
    ans = [0] * 24
    for m, p in chi[h]:
        for j in range(0, 24, 4):
            v = seventh.multiply(p, list(map(abs, signs[m][j : j + 4])))
            for l in range(4):
                ans[j + l] = max(ans[j + l], v[l])
    return ans


def count(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def channels(h, line, t):
    values = list(map(int, line.split()))
    assert len(values) == 48 * (h + 1) and min(values) >= 0
    T = {}
    for i, v in enumerate(perms):
        j = 2 * i * (h + 1)
        T[v] = (values[j : j + h + 1], values[j + h + 1 : j + 2 * (h + 1)])
    q = t.numerator
    n = t.denominator
    w = [comb(h, j) * q**j * (n - q) ** (h - j) for j in range(h + 1)]
    rows = {v: (count(w, g), count(w, b)) for v, (g, b) in T.items()}
    masses = [0] * 6
    for o, a, b, s in perms:
        # x source o to a. Supply 0 to b and 1 to o, testing s -> b.
        good, bad = T[s, b, o, a]
        X = good[0] + bad[0]
        opposite = T[b, s, o, a][1][0]
        assert X == sum(e[0] for e in T[b, s, o, a])
        assert X == sum(e[h] for e in T[s, o, b, a])
        assert X == sum(e[h] for e in T[b, a, s, o])
        assert 0 <= opposite <= good[0] and X <= factorial(h)
        Y, B = rows[o, a, b, s]
        V, C = rows[a, o, b, s]
        common = min(Y + B, V + C)
        area = (
            bad[0] * min(common, Y)
            + opposite * min(common, V)
            + (good[0] - opposite) * common
        )
        word = (o, a, b, s)
        k = word.index(0)
        idx = words.index((word[k:] + word[:k])[1:])
        masses[idx] += area
    return [Q(w, n**h * factorial(h) ** 2) for w in masses]


def run(colors, volumes, t):
    receipt = json.loads((here / "rank_seven.json").read_text())
    assert sha256(colors.encode()).hexdigest() == receipt["digest"]
    k, top = seventh.coefficients()
    chi = {h: list(seventh.channels(h, k)) for h in (2, 4)}
    data = iter(colors.splitlines())
    rows = {h: [Q(0)] * 4 for h in (2, 4, 6)}
    raw = {h: [Q(0)] * 4 for h in (2, 4, 6)}
    for (h, aut, _), line in zip(seventh.census(), volumes.splitlines(), strict=True):
        coeff = coefficients(h, data, chi)
        v = channels(h, line, t)
        for i in range(4):
            raw[h][i] += Q(4, aut) * sum(coeff[i::4])
            rows[h][i] += count(coeff[i::4], v) / aut
    assert next(data, None) is None
    assert {str(h): list(map(str, w)) for h, w in raw.items()} == receipt["rows"]
    D = 1 - t**7 - (1 - t) ** 7
    trees = [Q(0)] * 4
    for i in range(1, 4):
        v = seventh.multiply(k[i], k[7 - i])
        for j in range(4):
            trees[j] += v[j] * ((1 - t) ** i + (1 - t) ** (7 - i))
    values = [
        trees[i] + sum(w[i] * (2 - t) ** (7 - h) for h, w in rows.items())
        for i in range(4)
    ]
    bounds = [-(-v // D) for v in values[:3]]

    def upper(n):
        return sum(b * n ** (2 * i) for i, b in enumerate(bounds)) + top * n**6

    l = 0
    r = 1
    while upper(r) >= 0:
        r *= 2
    while l + 1 < r:
        m = (l + r) // 2
        if upper(m) < 0:
            r = m
        else:
            l = m
    return dict(
        t=str(t),
        volume_digest=sha256(volumes.encode()).hexdigest(),
        sums={h: list(map(str, w)) for h, w in rows.items()},
        bounds=bounds,
        rank=r,
    )


if __name__ == "__main__":
    print(json.dumps(run(seventh.tensors(), generate(), Q(171, 250)), indent=2))
