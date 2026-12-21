"""Replay the scalar Hamiltonian actions, normal poles and residual ranks."""

import os
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from math import factorial as fact
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parent))
from functools import lru_cache

from mixed import br, channels, dims, mod, run_replay, tab

D = tab()
labels = sorted(D, key=lambda v: (-D[v][3], D[v][0], v))
G = [a for a in labels if a[0] != "B"]
HH = [a for a in labels if a[0] == "B"]
N = [("B", 2 - j, j) for j in range(3)]
for j, t in enumerate(N):
    D[t] = (0, 2 - 2 * j, 3 * j - 2, 0, j)
BASE = HH
HH = N + HH
labels = labels + N
M = 8
order = 4


def wt(x):
    return (D[x][0] + D[x][3]) // 2


def vertical(a):
    if a[0] != "T":
        return (0, 0, 0)
    p, q = a[1:]
    return p, p + q + 1, F(-fact(p) * fact(q), fact(p + q + 1))


def hamilton(a):
    if a[0] == "V":
        return a[1] + 2, 0, F(-1, a[1] + 2)
    if a[0] == "H":
        return a[1], a[2] + 1, F(1, a[2] + 1)
    return 0, 0, 0


def choices(b, cost, letters):
    if not b:
        yield ()
        return
    for h in letters:
        if wt(h) > cost:
            break
        for w in choices(b - 1, cost - wt(h), letters):
            yield (h, *w)


@lru_cache(None)
def action(a):
    terms = Counter()
    uterms = Counter()
    rterms = Counter()

    # Read the discrepancy at the graph s=0. At positive z exponent x
    # cancel it by integrating the coefficient of z^(x-1) in U_t.
    def descend(x, y, t, coef, deg, word):
        if not coef:
            return
        if x == 0:
            assert y + t - 2 == deg, (x, y, t, deg, a, word)
            if y + t >= 2 and y + t <= 14:
                terms[("B", y, t), tuple(sorted(word))] -= coef
            return
        if t == 0:
            uterms[x - 1, y, tuple(sorted(word))] -= coef
        if len(word) >= order + 1:
            return
        V(x - 1, y, t + 1, -coef / F(t + 1), deg, word)

    def V(x, y, t, coef, deg, word):
        for h in HH:
            if wt(h) + deg > M:
                break
            j, k = h[1:]
            if t * j - y * k:
                descend(
                    x,
                    y + j - 1,
                    t + k - 1,
                    coef * (t * j - y * k),
                    deg + wt(h),
                    word + (h,),
                )

    i, j, c = vertical(a)
    if c:
        V(i, j, 0, c, wt(a), ())
    p, q, c = hamilton(a)
    if c:
        for b in range(min(order + 1, q) + 1):
            for word in choices(b, M - wt(a), HH):
                deg = wt(a) + sum(map(wt, word))
                if deg > M:
                    continue
                y = q - b + sum(v[1] for v in word)
                u = sum(v[2] for v in word)
                m = p + q - b
                k = c * comb(q, b)
                if m:
                    descend(m - 1, y, u, m * k, deg, word)
                if q > b and u == 0:
                    rterms[m - 1, y - 1, tuple(sorted(word))] += (q - b) * k
    return terms, uterms, rterms


@lru_cache(None)
def brackets(a, b):
    res = Counter()
    if a[0] != "T" and b[0] != "T":
        v, t = br(a, b)
        if v and t in D:
            res[t, ()] = v
        return res
    deg = wt(a) + wt(b)

    # At t=0 subtract z^(x-y)R^y when x>=y, then repeat on the
    # lower z powers. The independent representative has x<y.
    def project(x, y, c, word):
        if not c:
            return
        if y > x:
            t = ("T", x, y - x - 1)
            if t in D:
                res[t, word] -= F(fact(y), fact(x) * fact(y - x - 1)) * c
            return
        for n in range(1, min(y, order - len(word)) + 1):
            for w in choices(
                n, M - deg - sum(map(wt, word)), [h for h in HH if h[2] == 0]
            ):
                project(
                    x - n,
                    y - n + sum(h[1] for h in w),
                    -comb(y, n) * c,
                    tuple(sorted((*word, *w))),
                )

    for i, j, sg in ((a, b, 1), (b, a, -1)):
        r, l, k = vertical(j)
        if not k:
            continue
        _, U, A = action(i)
        for (x, y, word), v in A.items():
            if not r or len(word) > order:
                continue
            project(x + r - 1, y + l, sg * r * k * v, word)
        for (x, y, word), v in U.items():
            if len(word) > order:
                continue
            project(x + r, y + l - 1, sg * l * k * v, word)
    return res


def operations(folder):
    global M, order, HH
    keep = {}
    lookup = {a: i for i, a in enumerate(labels)}

    def save(w, t, v):
        if not v:
            return
        if len(w) == 2 and not any(g in N for g in w):
            assert br(*w) == (v, t)
            return
        if t in N:
            # The two normal derivations are implemented explicitly.
            assert w[0] in (("V", 1, 0), ("T", 0, 1))
            return
        if normal != any(g in N for g in w):
            return
        e, x, z, _o, u = D[t]
        a, b, c, _, r = map(sum, zip(*(D[g] for g in w)))
        assert (e, x, z, u) == (a + 1, b, c, r)
        key = tuple(sorted(lookup[g] for g in w))
        assert key not in keep
        # The divided power pairing for positive commuting letters
        # gives a factorial, whereas normal pole shifts have coefficient one.
        factors = 1
        for letter, n in Counter(w).items():
            if letter not in N:
                factors *= fact(n)
        keep[key] = (lookup[t], mod(v * factors))

    for normal in (False, True):
        M, order, HH = (8, 4, N + BASE) if normal else (10, 5, BASE)
        action.cache_clear()
        brackets.cache_clear()
        for a in G:
            if wt(a) > M:
                continue
            for (t, w), v in action(a)[0].items():
                save((a, *w), t, -v)
        for a, b in combinations(G, 2):
            if wt(a) + wt(b) > M:
                continue
            for (t, w), v in brackets(a, b).items():
                save((a, b, *w), t, v)
    print("extra operations", len(keep))
    (folder / "ops").write_text(
        "".join(
            " ".join(map(str, (len(key), *key, *val))) + "\n"
            for key, val in keep.items()
        )
    )


def tests(retained):
    raw, parts, mult = channels()
    positive = defaultdict(dict)
    for key, (size, weights) in retained.items():
        g, v, lo, hi, K, m = key
        if K == 5 or any(h for h in weights):
            positive[key[:-1]][m] = size
        if weights[0] and K != 5:
            assert (g, K) in ((0, 2), (2, 2), (3, 1), (5, 1))
    D = dims()
    rows = []
    factors = []
    for key, cases in sorted(positive.items()):
        g, v, lo, hi, K = key
        fac = mult[(*key, next(iter(cases)))].copy()
        if K != 5:
            fac[0] = 0
        ms = set()
        for t in range(lo, hi + 1):
            for s, b, dr in product((0, 1), (0, 1), (-1, 0, 1)):
                e = 16 + g - dr + s + b
                k = K + dr - s - b
                if k < 0:
                    continue
                x = 10 - 2 * t - 2 * s + 2 * b
                z = 5 - v + 3 * t + 3 * s - 2 * b
                for m in range(13):
                    if D[e].get((k, m, x, z)):
                        ms.add(m)
        bottom, top = min(ms), max(ms)
        if K == 5:
            bottom, top = min(cases) - 1, max(cases)
        N = 0
        for m in range(bottom, top + 1):
            idx = (*key, m)
            if idx not in parts:
                continue
            for h, w in fac.items():
                if w:
                    assert w == mult[idx][h]
            N += sum(raw[k] for k in parts[idx])
        assert top - bottom <= 5 and (16 + g + K) // 2 - bottom + 1 <= 10
        limit = sum(cases.values())
        rows.append((0, *key, bottom, top, N, limit + 8, limit + 8))
        factors.append(fac)
    # Cases with all normal variables and no external coefficient.
    for g, K, bottom, top, r0, r1 in [
        (0, 2, 5, 8, 72, 72),
        (2, 2, 4, 8, 896, 512),
        (5, 1, 4, 8, 32, 544),
    ]:
        N = 0
        for key, ks in parts.items():
            g0, v, lo, hi, k, m = key
            w = mult[key][0]
            if not w or not ((g0, k) == (g, K) or (g == 2 and (g0, k) == (3, 1))):
                continue
            n = {0: 0, 2: -1, 3: -2, 5: -3}[g0] - v - 3
            assert (
                n >= 0
                and bottom <= m - n <= top
                and (16 + g + K) // 2 - bottom + 1 <= 8
            )
            N += w * sum(raw[z] for z in ks)
        rows.append((1, g, 0, 0, 0, K, bottom, top, N, r0, r1))
        factors.append({0: 1})
    return rows, factors


def nonlinear(folder, retained):
    operations(folder)
    rows, factors = tests(retained)
    (folder / "tests").write_text(
        "".join(" ".join(map(str, row)) + "\n" for row in rows)
    )
    worker = folder / "slice"
    code = Path(__file__).resolve().with_suffix(".cpp")
    run(
        [os.getenv("CXX", "c++"), "-O3", "-std=c++20", str(code), "-o", str(worker)],
        check=True,
    )
    result = run([str(worker)], cwd=folder, text=True, capture_output=True, check=False)
    if result.returncode:
        raise RuntimeError(result.stderr)
    lines = result.stdout.splitlines()
    assert len(lines) == len(rows)
    total = Counter()
    fixed = Counter()
    sectors = set()
    print("fixed-pole blocks", len(rows) - 3)
    print("normal groups, adjacent dimensions, rank bounds, remainder")
    for line, row, fac in zip(lines, rows, factors):
        q, g, _v, _lo, _hi, K, _bottom, _top, N, _r0, _r1 = row
        n0, n1, n2, a, b = map(int, line.split())
        assert N == n1 and 0 <= a + b <= N
        if q:
            print(g, n0, n1, n2, a, b, N - a - b)
        for h, w in fac.items():
            total[h] += w * (N - a - b)
            if h and w and N > a + b:
                sectors.add((h, (16 + g + K) // 2))
            if not q:
                fixed[h] += w * (N - a - b)
    print("fixed-pole remainders", *(fixed[h] for h in range(5)))
    print("by b+j", *(total[h] for h in range(5)))
    print("total upper bound", sum(total.values()))
    return sectors, total[0]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    with TemporaryDirectory() as directory:
        folder = Path(directory)
        nonlinear(folder, run_replay(folder))
