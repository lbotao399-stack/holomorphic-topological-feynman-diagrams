import os
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from math import factorial as fact
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

P = 1009


def jets():
    for p in range(2, 14):
        yield ("V", p, 0), 2 * p - 3, -2, p + 1, 1
    for p, q in product(range(14), range(7)):
        if p + 2 * q >= 2:
            yield ("H", p, q), 2 * p + 4 * q - 3, 2 * q, p - 1, 1
    for q, l in product(range(7), range(14)):
        if 2 * q + l >= 2:
            yield ("T", q, l), 4 * q + 2 * l - 3, 2 * (q + l), -l - 2, 1
    for l, m in product(range(15), repeat=2):
        if l + m >= 3:
            yield ("B", l, m), 2 * (l + m) - 4, 2 * l - 2, 2 * m - l, 0


def dims(emax=24):
    D = [Counter() for i in range(emax + 1)]
    D[0][0, 0, 0, 0] = 1
    for ax, e, x, z, odd in jets():
        for i in range(emax, e - 1, -1) if odd else range(e, emax + 1):
            for (k, m, a, b), v in D[i - e].items():
                D[i][k + odd, m + 1 - odd, a + x, b + z] += v
    return D


def double(u, p, c, d):
    w = Counter({0: 1})
    tr = 1
    for i in (u, p):
        if i == 2:
            tr *= -1
        elif i == 1:
            tr = 0
            t = Counter()
            for a, v in w.items():
                t[a - 1] += v
                t[a + 1] += v
            w = t
    for i in (c, d):
        tr *= int(i % 2 == 0)
        t = Counter()
        for a, v in w.items():
            for x in range(-i, i + 1, 2):
                t[a + x] += v
        w = t
    return w[0], tr


# Projection of z^i s^j y^k onto the T representatives.
def proj(i, j, k):
    if k < i:
        return F(0)
    return F(fact(k) * fact(j), fact(k - i) * fact(i + j))


def h_t(p, q, r, l):
    n = r + l
    if not q:
        return -(p * (n + 1) + l + 1) * proj(p - 1, r, l)
    x = 0
    if p:
        x -= F((n + 1) * p, q + 1) * sum(
            comb(q, j) * proj(p - 1 + j, r + q - j, l + j) for j in range(q + 1)
        )
    x -= (n + 2) * sum(
        comb(q - 1, j) * proj(p + j, r + q - 1 - j, l + 1 + j) for j in range(q)
    )
    return x


# These brackets are on tests. V1 and T01 are the two remaining shears.
def br(a, b):
    g, p, q = a
    h, r, l = b
    if g + h == "HH":
        return (q + l + 1) * (F(r, l + 1) - F(p, q + 1)), ("H", p + r - 1, q + l)
    if g + h == "HV":
        if q:
            return -q, ("H", p + r + 1, q - 1)
        return p + r + 1, ("V", p + r - 1, 0)
    if g + h == "HT":
        return h_t(p, q, r, l), ("T", r + p + q - 1, l + 1 - p)
    if g + h == "VT":
        return (l * proj(p, r, l - 1) if l else 0), ("T", r + p, l - p - 1)
    if g + h == "HB" and (p, q) == (0, 1):
        return (1 - r + 2 * l), ("B", r + 1, l)
    if g + h == "TB" and p == 0:
        return l, ("B", r + q, l - 1)
    if g + h in ["VH", "TH", "TV", "BH", "BT"]:
        x, z = br(b, a)
        return -x, z
    return 0, None


def charge(a):
    t, _p, q = a
    return q if t == "B" else -int(t == "T")


def mod(x):
    assert int(x.denominator) % P
    return int(x.numerator) * pow(int(x.denominator), -1, P) % P


def tab():
    D = {a: (e, x, z, odd, charge(a)) for a, e, x, z, odd in jets() if e <= 24}
    D["T", 0, 1] = -1, 2, -3, 1, -1
    D["V", 1, 0] = -1, -2, 2, 1, 0
    return D


# The other Jacobi identities vanish by skew symmetry or the abelian B ideal.
def check(D):
    E = {}
    total = 0
    for a, b in product(D, repeat=2):
        w, t = br(a, b)
        if not w or D[a][0] + D[b][0] + 1 > 24:
            continue
        if t not in D:
            print("missing", a, b, w, t)
            raise ValueError
        x, y, z, odd, m = D[a]
        u, v, f, o, n = D[b]
        assert D[t] == (x + u + 1, y + v, z + f, o and odd, m + n), (
            a,
            b,
            t,
            D[t],
            D[a],
            D[b],
        )
        E[a, b] = w, t
    print("ordered brackets", len(E))
    for a, b, c in combinations(D, 3):
        if not (
            D[a][3] + D[b][3] + D[c][3] >= 2 and D[a][0] + D[b][0] + D[c][0] + 2 <= 24
        ):
            continue
        total += 1
        cnt = Counter()
        for i, j, k in [(a, b, c), (b, c, a), (c, a, b)]:
            v, y = E.get((i, j), (0, None))
            x, z = E.get((y, k), (0, None))
            if v and x:
                cnt[z] += v * x
        if any(cnt.values()):
            print("bad", a, b, c, cnt)
            raise ValueError
    print("jacobi", total)


def write(D, folder):
    order = sorted(D, key=lambda v: (-D[v][3], D[v][0], v))
    res = {}
    for i, a in enumerate(order):
        for j, b in enumerate(order):
            q, z = br(a, b)
            if q and z in D:
                res[i, j] = (mod(q), order.index(z))
    data = (
        [str(len(order))]
        + [" ".join(map(str, (*D[a], *a))) for a in order]
        + [str(len(res))]
        + [" ".join(map(str, (*i, *v))) for i, v in res.items()]
    )
    print("terms", len(order), len(res))
    (folder / "jets.txt").write_text("\n".join(data) + "\n")


# u,p,i are the A,C,E counts. c,d count xy,xt doublet factors.
# n,j,k count xx,yt,zt factors and a,b count the y,t translation factors.
def coeff(lmax=4):
    channels = defaultdict(Counter)
    for u, p, i in product(range(3), range(3), range(2)):
        if (i == 0 and u + p > 2) or (i == 1 and u + p < 2):
            continue
        for c, d in product(range(lmax + 1), repeat=2):
            if c + d > lmax:
                continue
            dim, tr = double(u, p, c, d)
            if u == p == 1:
                w, h = double(0, 0, c, d)
                dim -= w
                tr += h
            if not dim:
                continue
            for n, j, k, a, b in product(
                range(lmax + 1), range(lmax + 1), range(lmax + 1), range(2), range(2)
            ):
                h = n + j + k + c + d + a + b
                if h > lmax:
                    continue
                g = u + p + i - 2 * h - a - b
                x = -u + p - c + d + 2 * k + 2 * a
                assert x % 2 == 0
                t = x // 2
                v = u - 2 * p - i + 2 * c - d + n - 2 * k - a + 2 * b + 3 * t
                sign = (-1) ** ((i + n + j + k + b + t) % 2)
                for sg in [1, -1]:
                    count = (dim + tr * sign * sg) // 2
                    if count:
                        channels[h, g, v, sg, 2 * k + a + b][t] += count
    for (h, g, v, sg, w), C in channels.items():
        for t, f in C.items():
            assert f == C[w - t]
            if 2 * t < w:
                continue
            m = f - C.get(t + 1, 0)
            assert m >= 0
            if m:
                yield (h, g, v, sg, w - t, t, m)


def channels():
    # t is half the X weight contributed by the coefficient string and poles.
    # v is Z+3t on that string. The reflection is sg*(-1)^t.
    possible = defaultdict(list)
    for e, items in enumerate(dims()):
        for (k, m, x, z), dim in items.items():
            for s, b in product(range(2), repeat=2):
                K = k + s + b
                g = e - 16 - s - b
                if g < -10 or g > 5:
                    continue
                t = 5 - x // 2 - s + b
                v = 5 + 3 * t + 3 * s - 2 * b - z
                sg = (-1) ** ((15 - v - (e + k) // 2) % 2)
                possible[g, v, sg].append((t, K, m, (e, k, m, x, z), dim))
    Vmin = min(v for g, v, sg in possible)
    groups = defaultdict(Counter)
    for h, g, v, sg, lo, hi, mult in coeff():
        for r in range(3, v - Vmin + 1):
            data = possible.get((g, v - r, sg * (-1) ** r))
            if not data:
                continue
            for d in range(r - 3, -1, -2):
                for k in range(min(2 * d, hi - lo) + 1):
                    groups[g, v - r, sg * (-1) ** r, lo - d + k, hi + d - k][h] += mult
    pieces = defaultdict(list)
    weights = {}
    targets = {}
    for (g, v, sg, lo, hi), count in groups.items():
        for t, K, m, key, dim in possible[g, v, sg]:
            if not lo <= t <= hi:
                continue
            e, k, _, x, z = key
            assert e + k <= 30 and k + m <= 14 and e <= 23 and e >= 1
            targets[key] = dim
            block = g, v, lo, hi, K, m
            pieces[block].append(key)
            weights[block] = count
    return targets, pieces, weights


# First eliminate positive-only blocks with zero upper bound. On every
# surviving string, recompute both ranks including S and V1 together.
def run_replay(folder):
    code = Path(__file__).resolve().with_suffix(".cpp")
    worker = folder / "worker"
    run(
        [os.getenv("CXX", "c++"), "-O3", "-std=c++20", str(code), "-o", str(worker)],
        check=True,
    )
    jets_table = tab()
    check(jets_table)
    write(jets_table, folder)
    targets, pieces, weight = channels()

    def compute(name, rows):
        (folder / "blocks").write_text(
            "".join(" ".join(map(str, v)) + "\n" for v in rows)
        )
        results = run(
            [str(worker), name], cwd=folder, text=True, capture_output=True, check=False
        )
        if results.returncode:
            raise RuntimeError(results.stderr)
        for line in results.stdout.splitlines():
            yield tuple(map(int, line.split()))

    positive = {}
    for e, k, m, x, z, r, n, a, b in compute("positive", sorted(targets)):
        assert r == x + z - (e + k) // 2
        key = e, k, m, x, z
        assert targets[key] == n and a + b <= n
        positive[key] = n - a - b
    assert positive.keys() == targets.keys()
    tests = {}
    raw = Counter()
    first = Counter()
    for key, terms in pieces.items():
        n = sum(targets[t] for t in terms)
        p = sum(positive[t] for t in terms)
        for h, w in weight[key].items():
            raw[h] += n * w
            first[h] += p * w
        if p:
            assert key[-1] + key[-2] <= 14
            tests[key] = (n, p)
    final = Counter()
    completed = set()
    retained = {}
    for row in compute(
        "joint", [(*key, *values) for key, values in sorted(tests.items())]
    ):
        key = row[:6]
        n, p, a, b, r = row[6:]
        assert (n, p) == tests[key] and 0 <= n - a - b == r <= p
        assert key not in completed
        completed.add(key)
        if r:
            retained[key] = (r, weight[key])
        for h, w in weight[key].items():
            final[h] += w * r
    assert completed == tests.keys()
    print("positive blocks", len(targets), "joint blocks checked", len(tests))
    print("b+j raw positive joint")
    for h in range(5):
        print(h, raw[h], first[h], final[h])
    print("upper bound", sum(final.values()))
    return retained


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    with TemporaryDirectory() as directory:
        run_replay(Path(directory))
