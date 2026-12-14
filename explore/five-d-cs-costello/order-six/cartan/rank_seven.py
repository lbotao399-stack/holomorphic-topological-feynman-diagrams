"""Seventh cubic bounds by unit source moments and signed ribbon sums."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from tempfile import TemporaryDirectory
from pathlib import Path
from hashlib import sha256
from math import factorial, prod
from collections import Counter
import subprocess, json

here = Path(__file__).resolve().parent


def census():
    for chains in (
        [[0, 1], [0, 2, 3, 1], [0, 4, 5, 1]],
        [[0, 2, 1], [0, 3, 1], [0, 4, 5, 1]],
    ):
        yield 2, 4, chains
    for h, n, g in ((4, 6, 50), (6, 10, 4420)):
        data = json.loads((here.parent / "census" / f"graphs_{n}.json").read_text())
        assert len(data) == g
        for v in data:
            yield h, v["aut"], v["chains"]


def tensors():
    source = []
    for h, _, chains in census():
        line = [h] + [i for c in chains for e in zip(c, c[1:]) for i in e]
        assert len(line) == 6 * h + 3
        source.append(" ".join(map(str, line)))
    with TemporaryDirectory() as d:
        exe = Path(d) / "rank-seven"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(here / "rank_seven.cpp"), "-o", exe],
            check=True,
        )
        return subprocess.check_output([exe], input="\n".join(source) + "\n", text=True)


def multiply(a, b):
    return [sum(a[j] * b[i - j] for j in range(i + 1)) for i in range(4)]


def coefficients():
    import cartan

    out = []
    for poly in cartan.k:
        values = []
        for r in range(4):
            assert all(
                not (i % 2) and 0 <= i <= 6 and 0 <= j <= 1 for i, j in poly.to_dict()
            )

            def at(x):
                return sum(
                    Q(str(v)) * x ** int(j)
                    for (k, j), v in poly.to_dict().items()
                    if k == 2 * r
                )

            values.append(max(abs(at(9)), abs(at(10))))
        out.append(values)
    sweep = json.loads((here.parent / "paired-extra" / "sweep.json").read_text())[
        "answers"
    ]
    bounds = json.loads((here / "mesh_bounds.json").read_text())
    out.append(
        [Q(1, 720)]
        + [Q(max(map(abs, sweep[d]["limits_milli"])), 1000) for d in ("2", "4")]
        + [Q(max(map(abs, bounds["sixth20"])), 10**20)]
    )
    return out, Q(bounds["seventh20"][1], 10**20)


def channels(h, k):
    d = 7 - h
    n = 2 * h + 2
    for slots in combinations_with_replacement(range(n), d):
        exponents = Counter(slots)
        S = sum(1 << i for i, j in exponents.items() if j % 2)
        r = S.bit_count()
        scale = Q(
            prod(factorial(j) for j in exponents.values()), factorial(d) * 2 ** (r - 1)
        )
        v = [scale, 0, 0, 0]
        for j in exponents.values():
            v = multiply(v, k[j])
        yield S, v


def verify(text):
    k, top = coefficients()
    assert top < 0
    f = iter(text.splitlines())
    totals = {h: [Q(0)] * 4 for h in (2, 4, 6)}
    nonzero = {h: [0] * 4 for h in totals}
    chi = {h: list(channels(h, k)) for h in (2, 4)}
    reps = Counter()
    for h, aut, edges in census():
        reps[h] += 1
        if h == 6:
            high = list(map(int, next(f).split()))
            assert len(high) == 24
        else:
            words = {}
            for mask in range(1, 1 << (2 * h + 2)):
                if mask.bit_count() <= 7 - h and mask.bit_count() % 2:
                    m, *word = map(int, next(f).split())
                    assert m == mask and len(word) == 24
                    words[mask] = word
            high = [0] * 24
            for m, v in chi[h]:
                for j in range(0, 24, 4):
                    for l in range(4):
                        x = sum(
                            v[i] * abs(words[m][j + l - i])
                            for i in range(l + 1)
                            if v[i] and words[m][j + l - i]
                        )
                        high[j + l] = max(high[j + l], x)
        for j in range(4):
            total = sum(high[j::4])
            nonzero[h][j] += int(total > 0)
            totals[h][j] += Q(4, aut) * total
    assert next(f, None) is None

    def assemble(t):
        D = 1 - t**7 - (1 - t) ** 7
        trees = [Q(0)] * 4
        for i in range(1, 4):
            v = multiply(k[i], k[7 - i])
            for j in range(4):
                trees[j] += v[j] * ((1 - t) ** i + (1 - t) ** (7 - i))
        raw = trees[:]
        for h, row in totals.items():
            for j in range(4):
                raw[j] += row[j] * (2 - t) ** (7 - h)
        return trees, D, [-(-x // D) for x in raw]

    def rank(b):
        def upper(n):
            return sum(b[i] * n ** (2 * i) for i in range(3)) + top * n**6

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
        return r

    t = min((Q(i, 1000) for i in range(1, 1000)), key=lambda t: assemble(t)[-1][2])
    trees, D, b = assemble(t)
    return dict(
        digest=sha256(text.encode()).hexdigest(),
        counts=reps,
        nonzero=nonzero,
        rows={h: list(map(str, v)) for h, v in totals.items()},
        t=str(t),
        divisor=str(D),
        trees=list(map(str, trees)),
        bounds=b[:3],
        rank=rank(b),
    )


if __name__ == "__main__":
    print(json.dumps(verify(tensors()), indent=2))
