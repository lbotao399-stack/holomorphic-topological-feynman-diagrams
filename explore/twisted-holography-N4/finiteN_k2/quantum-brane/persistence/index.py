"""Injectivity of one-flavour quantum integration in all rank-two charges through level 24."""

from collections import Counter
from functools import cache
from itertools import permutations, product
import json
from math import factorial, gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[5] / "code" / "holography"))
from bg_words import n4_letters

LIMIT = 24
# At least seven other letters in the ideal.
ALG, _ = n4_letters(LIMIT - 2 * 7)
ZERO = (0,) * 5


def level(q):
    return 2 * sum(q[:3]) + 3 * sum(q[3:])


def canonical(q):
    m = min(q[3:])
    return tuple(x + m for x in q[:3]) + tuple(x - m for x in q[3:])


def dominant(q):
    return tuple(sorted(q[:3], reverse=True) + sorted(q[3:], reverse=True))


def weight_sign(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])


def partitions(n, bound=None):
    if not n:
        yield ()
        return
    for first in range(min(n, bound or n), 0, -1):
        for tail in partitions(n - first, first):
            yield (first,) + tail


@cache
def character(shape, cycles):
    """Rim-hook removal using the strictly decreasing beta numbers."""
    if not cycles:
        return int(not shape)
    m = len(shape)
    beta = [x + m - 1 - i for i, x in enumerate(shape)]
    ans = 0
    for i, u in enumerate(beta):
        z = u - cycles[0]
        if z < 0 or z in beta:
            continue
        other = beta[:i] + beta[i + 1 :]
        j = sum(x > z for x in other)
        other.insert(j, z)
        smaller = tuple(row for l, x in enumerate(other) if (row := x - m + 1 + l))
        ans += (-1) ** (j - i) * character(smaller, cycles[1:])
    return ans


def class_size(cycles):
    order = 1
    for length, count in Counter(cycles).items():
        order *= factorial(count) * length**count
    return factorial(sum(cycles)) // order


LETTERS = [(w, p, level(w)) for w, p in zip(ALG.w, ALG.par)]
assert LETTERS == sorted(LETTERS, key=lambda r: r[2])


@cache
def colour_slots(cycles, limit):
    """Signed tensor character on the actual alphabet, by weight."""
    if not cycles:
        return {ZERO: 1}
    s = cycles[0]
    ans = Counter()
    for b, v in colour_slots(cycles[1:], limit - 2 * s).items():
        for a, e, h in LETTERS:
            if h * s + level(b) > limit:
                break
            w = tuple(x + s * y for x, y in zip(b, a))
            ans[w] += v * (-1) ** (e * (s - 1))
    return ans


def degree_rows():
    """Two transpose eigenspaces on the ideal, using a common choice of overall sign."""
    rows = [Counter(), Counter()]
    for n in range(8, 13):
        shapes = [p for p in partitions(n) if len(p) >= 4 and p[3] >= 2]
        total = [Counter(), Counter()]
        for c in partitions(n):
            cc = tuple(
                sorted(
                    (j // h for j in c for h in (1 if j % 2 else 2,) for _ in range(h)), reverse=True
                )
            )
            plain = sum(character(p, c) ** 2 for p in shapes)
            flip = (-1) ** n * sum(character(p, cc) for p in shapes)
            for k in range(2):
                a = plain + (-1) ** k * flip
                assert a % 2 == 0
                for q, d in colour_slots(c, LIMIT).items():
                    total[k][q] += d * class_size(c) * (a // 2)
        for k in range(2):
            for q, d in total[k].items():
                assert d >= 0 and d % factorial(n) == 0
                if d:
                    rows[k][n, q] = d // factorial(n)
    return rows


def scalar_change(rows, inverse):
    """Add or remove the central matrix letters, retaining their transpose sign."""
    rows = [row.copy() for row in rows]
    for a, odd, h in LETTERS:
        old = [row.copy() for row in rows]
        for k in (0, 1):
            for (n, b), v in old[k].items():
                if not v:
                    continue
                for j in range(1, 1 + (LIMIT - level(b)) // h):
                    q = tuple(x + j * y for x, y in zip(b, a))
                    rows[(k + j) % 2][n + j, q] += v * ((-1) ** j if inverse else 1)
                    if bool(odd) != inverse:
                        break
    assert all(min(row.values()) >= 0 for row in rows)
    return [+row for row in rows]


def dimension(q):
    a, b, c, u, v = q
    return (a - b + 1) * (b - c + 1) * (a - c + 2) * (u - v + 1) // 2


def irreducibles(row):
    """Weyl alternant at each degree, before passing to SL(3) times SL(2)."""
    out = Counter()
    for (n, b), x in row.items():
        for p in permutations(range(3)):
            for t in permutations(range(2)):
                w = tuple(v + i - p[i] for i, v in enumerate(b[:3])) + tuple(
                    v + i - t[i] for i, v in enumerate(b[3:])
                )
                if w[0] >= w[1] >= w[2] >= 0 and w[3] >= w[4] >= 0:
                    out[n, w] += weight_sign(p) * weight_sign(t) * x
    assert min(out.values()) >= 0
    out = +out
    assert sum(row.values()) == sum(dimension(b) * x for (n, b), x in out.items())
    return out


def descendants(q):
    """Interlacing patterns, with repeated weights counted separately."""
    a, b, c, h, k = q
    assert k == 0
    for i in range(b, a + 1):
        for j in range(c, b + 1):
            for e in range(j, i + 1):
                for p in range(h + 1):
                    yield canonical((e, i + j - e, a + b + c - i - j, p, h - p))


def euler(row):
    chi, volume = Counter(), Counter()
    for (n, b), x in row.items():
        q = canonical(b)
        chi[q] += x * (-1) ** (n + sum(b[3:]) // 2 - 3)
        volume[q] += x
    return chi, volume


def bounds(rows):
    lower = Counter()
    for row in rows:
        chi, vol = euler(irreducibles(row))
        check, checkvol = Counter(), Counter()
        for q in chi:
            for w in descendants(q):
                lower[w] += abs(chi[q])
                check[w] += chi[q]
                checkvol[w] += vol[q]
        assert (check, checkvol) == euler(row)
    return lower


def add_central_classes(lower):
    a = lower.copy()
    for x, odd, h in LETTERS:
        for b, v in list(a.items()):
            if not v:
                continue
            for j in range(1, 1 + (LIMIT - level(b)) // h):
                q = canonical(tuple(r + j * d for r, d in zip(b, x)))
                a[q] += v
                if odd:
                    break
    return a


# The seven test elements in the first rectangle. A,B,C are scalars, d and g
# are first and second Taylor coefficients of the ghost on the first axis.
TAGS = "ABCdgxy"
IDS = (0, 1, 2, 4, 17, 11, 30)
assert [ALG.w[i] for i in IDS[:5]] == [
    (1, 0, 0, 0, 0),
    (0, 1, 0, 0, 0),
    (0, 0, 1, 0, 0),
    (0, 0, 0, 1, 0),
    (0, 0, 0, 2, 0),
]
assert [ALG.Q[i] for i in IDS[:5]] == [[], [], [], [], [(1, (4, 4))]]
SEEDS = [
    [("AdddAgAd", "70624315")],
    [("AdddAgBd", "70624315"), ("BdgAddAd", "02713465")],
    [
        ("BdddAgCd", "70624315"),
        ("dddCBAgd", "05317462"),
        ("CdgAddBd", "02713465"),
        ("gAdddCBd", "42517306"),
    ],
]


def young():
    """Columns (0123), (4567), rows (04), (15), (26), (37)."""
    for a in permutations(range(4)):
        for b in permutations(range(4)):
            v = a + tuple(j + 4 for j in b)
            for s in product((0, 4), repeat=4):
                yield weight_sign(v), tuple(v[j ^ s[j % 4]] for j in range(8))


@cache
def sort_traces(words):
    sign = 1
    result = []
    for w in words:
        u, v = ALG.canon_cyclic(w)
        if not u:
            return 0, None
        sign *= u
        if ALG.pword(v):
            for z in result:
                if z == v:
                    return 0, None
                if z > v and ALG.pword(z):
                    sign = -sign
        result.append(v)
    return sign, tuple(sorted(result))


def evaluate(labels, pi):
    seen = set()
    odd = []
    traces = []
    for i in range(len(pi)):
        if i in seen:
            continue
        j = i
        w = []
        while j not in seen:
            seen.add(j)
            if ALG.par[labels[j]]:
                odd.append(j)
            w.append(labels[j])
            j = pi[j]
        traces.append(tuple(w))
    h, word = sort_traces(tuple(traces))
    return h * weight_sign(odd), word


def example(labels, p, centered=False):
    w = tuple(IDS[TAGS.index(a)] for a in labels)
    assert sorted(p) == list("012345678"[: len(w)])
    v = Counter()
    for h, c in young():
        u, t = evaluate(w, tuple(int(p[i]) for i in c + tuple(range(8, len(w)))))
        if u:
            v[t] += u * h
    v = {w: x for w, x in v.items() if x and (not centered or min(map(len, w)) > 1)}
    f = Counter()
    for words, x in v.items():
        if not x:
            continue
        sign = 1
        for i, word in enumerate(words):
            for new, y in ALG.Qword(word).items():
                z, b = sort_traces(words[:i] + (new,) + words[i + 1 :])
                if z:
                    f[b] += x * sign * z * y
            if ALG.pword(word):
                sign = -sign
    return ALG.wword(w), v, {b: d for b, d in f.items() if d}


def determinant(M):
    if not M:
        return 1
    return sum(
        (-1) ** i * x * determinant([r[:i] + r[i + 1 :] for r in M[1:]]) for i, x in enumerate(M[0])
    )


def pivot_words(functions):
    r = len(functions)
    basis = []
    minor = []
    for word in sorted(set().union(*functions)):
        col = [f.get(word, 0) for f in functions]
        if determinant([v[: len(minor) + 1] for v in minor + [col]]):
            basis.append(" ".join("".join(TAGS[IDS.index(a)] for a in w) for w in word))
            minor.append(col)
            if len(minor) == r:
                break
    assert len(minor) == r and determinant(minor)
    return basis, minor


def checks(full, centered):
    receipt = []
    for seeds in SEEDS:
        tests = [example(*seed) for seed in seeds]
        q = tests[0][0]
        r = len(seeds)
        assert all(b == q for b, _, _ in tests)
        for row in (full, centered):
            assert {k: n for k, n in row.items() if canonical(k[1]) == q} == {(8, q): r, (9, q): r}
        functions = [f for _, _, f in tests]
        basis, minor = pivot_words(functions)
        receipt.append(
            dict(
                q=q,
                seeds=seeds,
                sizes=[[len(x), len(y)] for _, x, y in tests],
                traces=basis,
                minor=minor,
                determinant=determinant(minor),
            )
        )
    return receipt


def grade_bounds(rows):
    # The two adjacent chain groups bound incoming and outgoing ranks separately.
    out = Counter()
    for row in rows:
        mult = {}
        for (n, q), x in irreducibles(row).items():
            mult.setdefault(canonical(q), Counter())[n + sum(q[3:]) // 2 - 3] += x
        for q, m in mult.items():
            for j, x in m.items():
                a = x - m[j - 1] - m[j + 1]
                if a > 0:
                    for b in descendants(q):
                        out[j, b] += a
    return out


def threshold(S):
    low = grade_bounds(S)
    full = low.copy()
    for x, odd, h in LETTERS:
        for (r, b), v in list(full.items()):
            if not v:
                continue
            for j in range(1, 1 + (LIMIT - level(b)) // h):
                q = canonical(tuple(c + j * d for c, d in zip(b, x)))
                degree = r + j + (sum(b[3:]) % 2 + j * sum(x[3:])) // 2
                full[degree, q] += v
                if odd:
                    break
    t = (4, 4, 4, 0, 0)
    return [[j, low[j, t], full[j, t]] for j in range(5, 10)]


def two_classes(S):
    # First- and second-order scalar Taylor coefficients are x,y.
    seeds = [
        ("AAAAyAAAA", "754283016"),
        ("AAAAxAxAA", "768540123"),
        ("xAAAAAAAx", "523810764"),
        ("AAAAxAAAx", "618372504"),
        ("AxxAAAAAA", "346180752"),
        ("AAAyAAAAA", "235718064"),
    ]
    tests = [example(*seed, centered=True) for seed in seeds]
    q = (9, 0, 0, 2, 0)
    assert all(t == q for t, _, _ in tests)
    dims = [[row[n, q] for n in range(9, 12)] for row in S]
    assert dims == [[0, 20, 11], [6, 4, 6]]
    source, first = pivot_words([f for _, f, _ in tests])
    images = [f for _, _, f in tests]
    target, last = pivot_words(images[:4])
    cycles = []
    for j in (4, 5):
        # Solve the same four rows by Cramer's rule.
        extra = [
            images[j].get(tuple(tuple(IDS[TAGS.index(a)] for a in w) for w in word.split()), 0)
            for word in target
        ]
        coeff = [
            -determinant([r[:i] + [x] + r[i + 1 :] for r, x in zip(last, extra)]) for i in range(4)
        ] + [0, 0]
        coeff[j] = determinant(last)
        coeff = [x // gcd(*coeff) for x in coeff]
        assert all(
            sum(x * f.get(k, 0) for x, f in zip(coeff, images)) == 0 for k in set().union(*images)
        )
        cycles.append(coeff)
    return dict(
        seeds=seeds,
        dims=dims,
        source=source,
        source_minor=first,
        target=target,
        target_minor=last,
        cycles=cycles,
    )


def family_list():
    for a, b, c in product(range(13), repeat=3):
        for p in range(1 + (LIMIT - 2 * (a + b + c)) // 3):
            yield (a, b, c, p, 0)
            if p:
                yield (a, b, c, 0, p)


def clean(q):
    n = sum(q)
    p = sum(q[3:])
    return n < 8 or n == 8 and (p >= 5 or dominant(q) == (6, 0, 0, 2, 0)) or n == 9 and p == 6


def solve():
    U = degree_rows()
    S = scalar_change(U, True)
    assert scalar_change(S, False) == U
    su = S[0] + S[1]
    full = U[0] + U[1]
    tests = checks(full, su)
    schi, svol = euler(su)
    uchi, uvol = euler(full)
    sl = bounds(S)
    ul = add_central_classes(sl)
    assert all(ul[q] >= v for q, v in bounds(U).items())
    qs = list(family_list())
    assert sum(1 + min(q[:3]) for q in qs) == 2978
    assert len(qs) == len(set(qs)) == 1995
    assert set(uvol) == set(svol)
    rows = {}
    counts = Counter()
    for q in qs:
        assert 0 <= sl[q] <= svol[q] and 0 <= ul[q] <= uvol[q]
        assert bool(sl[q]) == bool(ul[q]) == (not clean(q))
        if clean(q) and uvol[q]:
            assert dominant(q) in {x["q"] for x in tests}
        record = [schi[q], sl[q], svol[q], uchi[q], ul[q], uvol[q]]
        key = dominant(q)
        assert rows.setdefault(key, record) == record
        counts[key] += 1
    levels = []
    for d in range(25):
        group = [q for q in qs if level(q) == d]
        levels.append(
            [
                d,
                len(group),
                sum(clean(q) for q in group),
                sum(bool(sl[q]) for q in group),
                sum(sl[q] for q in group),
                sum(ul[q] for q in group),
            ]
        )
    return dict(
        checks=tests,
        threshold=threshold(S),
        representatives=[two_classes(S)],
        levels=levels,
        charges=[[q, counts[q], *rows[q]] for q in sorted(rows, key=lambda q: (level(q), q))],
    )


if __name__ == "__main__":
    data = solve()
    print("{")
    for key, items in data.items():
        print("  " + json.dumps(key) + ": [")
        print(",\n".join("    " + json.dumps(v) for v in items))
        print("  ]" + ("," if key != "charges" else ""))
    print("}")
