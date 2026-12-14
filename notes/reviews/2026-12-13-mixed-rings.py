"""Independent shuffle replay using index injections, with both-pole residue tests."""

from itertools import combinations, product
from collections import Counter
from pathlib import Path
from fractions import Fraction as F
from math import comb, factorial as fac
import json

from flint import fmpz_mat, fmpq_mat


# 4 denotes Z, 0..3 denote B_j.
def words(n):
    return [w for w in product(range(5), repeat=n) if w[0] != 0 and w[-1] != 4]


def canon(w):
    return min(w, tuple(4 if x == 4 else (-x) % 4 for x in w))


def groups(w):
    out = []
    start = 0
    prev = 0
    for i, x in enumerate(w):
        if x == 4:
            continue
        out.append((i + 1 - start, x - prev))
        start = i + 1
        prev = x
    return out


def multiply(a, b):
    out = Counter()
    for left in combinations(range(4), len(a)):
        x, y = iter(a), iter(b)
        out[tuple(next(x) if i in left else next(y) for i in range(4))] += 1
    A, B = groups(a), groups(b)
    for k in range(max(len(A), len(B)), len(A) + len(B) + 1):
        for left in combinations(range(k), len(A)):
            for right in combinations(range(k), len(B)):
                if len(set(left + right)) < k:
                    continue
                weights = [0] * k
                phase = [0] * k
                for i, (w, d) in [*zip(left, A), *zip(right, B)]:
                    weights[i] += w
                    phase[i] += d
                result = []
                for j, w in enumerate(weights):
                    result.extend([4] * (w - 1))
                    result.append(sum(phase[: j + 1]) % 4)
                out[tuple(result)] -= 1
    return out


def tensor(a, c=1):
    out = Counter()
    for z in product(*(list(enumerate(x)) for x in a)):
        k = c
        for _, v in z:
            k *= v
        if k:
            out[tuple(a for a, _ in z)] += k
    return out


def replay():
    W = sorted(set(map(canon, words(4))))

    def row(counter):
        v = [0] * len(W)
        for w, j in counter.items():
            if j:
                v[W.index(canon(w))] += j
        return v

    rel = [row(multiply(a, b)) for a in words(1) + [(0,)] for b in words(3)]
    rel.extend(row(multiply(a, b)) for a in words(2) for b in words(2) if a <= b)
    involution = [
        (0, 0, 1, 0, 1),
        (0, 0, 1, -1, 0),
        (0, 0, 1, 0, 0),
        (0, -1, 1, 0, 0),
        (1, 0, -1, 0, 0),
    ]
    for w in W:
        eq = tensor([involution[j] for j in w[::-1]])
        eq[w] -= 1
        rel.append(row(eq))
    x = (0, 1, 0, -1, 0)
    c = (1, 0, -1, 0, 0)
    l = (0, 1, 0, 1, 1)
    t = (1, -1, 1, -1, 0)
    e = (0, 0, 1, 0, 1)
    b = (0, 0, 1, 0, 0)
    target = Counter({(4, 4, 4, 0): -9, (2, 2, 2, 2): 12})
    target.update(tensor([e, e, e, b], -12))
    for letter, s in ((x, -4), (c, 4)):
        target.update(tensor([l, letter, t, letter], s))
        target.update(tensor([l, t, letter, letter], 2 * s))
    return [len(W), len(rel), fmpz_mat(rel).rank(), fmpz_mat(rel + [row(target)]).rank()]


def gam(p):
    if p % 2 == 0:
        return F(fac(p // 2 - 1))
    if p < 1:
        return 2 * gam(p + 2) / p
    if p == 1:
        return F(1)
    return (p - 2) * gam(p - 2) / 2


def extra(item):
    d = item.get("d", 5)
    power, tilt = item["b"], item["c"]
    f = power[-1]
    h = d - f

    def terms(s):
        c = Counter(
            (f - x + s * y) // 2 - 2 * i
            for x, y in zip(power[:-1], tilt[:-1])
            for i in range((d - x) // 2)
        )
        for r, n in c.items():
            if n != 2 or r % 2 == 0 or h + r <= 0:
                continue
            a = 4 * gam(h) * gam(r) / gam(h + r)
            for u, m in c.items():
                if u != r:
                    a *= F(2, r - u) ** m
            yield r, a

    def value(m):
        # Finite polynomial at z=1, evaluated instead by a continued beta moment.
        j = (m - 1) // 2
        a = 2 - d
        v = F(fac(j), 2)
        for i in range(j + 1):
            v /= a + i
        return v

    v = sum(
        -4 * x * y * (value(f - r - u - 1) + value(f - r - u + 1))
        for r, x in terms(1)
        for u, y in terms(-1)
    )
    v *= gam(d) / gam(h) ** 2
    for p in power:
        v *= gam(d - p) / gam(p)
    assert v == F(item["coefficients"][-1])
    return str(v)


def run():
    src = (
        Path(__file__).resolve().parents[2]
        / "explore/five-d-cs-costello/order-six/bipartite/mixed_both.json"
    )
    d = json.loads(src.read_text())
    A = fmpq_mat([e["coefficients"] for e in d["witnesses"]])
    assert str(A.det()) == d["determinant"]
    rank = replay()
    assert rank == [218, 674, 208, 208]
    return dict(
        matrix=rank,
        determinant=str(A.det()),
        extra=[extra(e) for e in d["witnesses"] + d["signed"]],
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
