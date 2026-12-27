"""Strict three-variable point tests through degree five, Python 3.11+."""

import io
import subprocess
import tempfile
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

assert __debug__
source = Path(__file__).resolve()
tools = run_path(str(source.with_name("normal.py")))
partitions = tools["partitions"]
prodL = tools["prodL"]
wedy = tools["wedy"]
tableaux = tools["tableaux"]


@cache
def coeff(ms):
    if not ms:
        return Counter({(0, 0, 0): 1})
    if len(set(ms)) == 1:
        return Counter(wedy(ms[0], len(ms)))
    if ms.count(ms[-1]) == 1:
        return sum(
            (
                Counter({b: t * n for b, t in prodL(a, ms[-1]).items()})
                for a, n in coeff(ms[:-1]).items()
            ),
            Counter(),
        )
    if ms.count(ms[0]) == 1:
        return sum(
            (
                Counter({b: t * n for b, t in prodL(a, ms[0]).items()})
                for a, n in coeff(ms[1:]).items()
            ),
            Counter(),
        )
    i = ms[-1] if ms.count(ms[-1]) == 2 else ms[0]
    assert ms.count(i) == 2
    a = coeff(ms[:-2] if i == ms[-1] else ms[2:])
    # Character of wedge square via two strict labels of the same order.
    M = Counter()
    for j in range(i + 1):
        for l in range(i - j + 1):
            for k in range(3):
                M[tuple(x - (t == k) for t, x in enumerate((j, l, i - j - l)))] += 1
    for j in range(i):
        for l in range(i - j):
            M[j, l, i - 1 - j - l] -= 1
    assert min(M.values()) >= 0
    W = Counter(
        tuple(x + y for x, y in zip(v, w)) for v, w in combinations(M.elements(), 2)
    )
    A = Counter()
    for v, b in a.items():
        for w, c in W.items():
            t = tuple(x + y + 2 - i for i, (x, y) in enumerate(zip(v, w)))
            if len(set(t)) < 3:
                continue
            sign = (-1) ** sum(t[i] < t[j] for i, j in combinations(range(3), 2))
            r, s, u = sorted(t, reverse=True)
            A[r - 2, s - 1, u] += sign * b * c
    assert not -A
    return +A


def cols(a, orders):
    n = len(orders)
    pos = tuple(x for x in a if x > 0)
    neg = tuple(-x for x in reversed(a) if x < 0)
    polarizations = defaultdict(list)
    # degree sorted tableau on n labels with negative trailing columns.
    for y in tableaux(neg, n, True):
        free = set().union(*y)
        for f in product(
            *[
                ([None] if i in free else [j for j in range(n) if j != i])
                for i in range(n)
            ]
        ):
            sizes = tuple(orders[i] - f.count(i) for i in range(n))
            if min(sizes) < 0:
                continue
            codes = [64 + sum(1 << i for i in c) for c in y]
            codes.extend(128 + 6 * i + j for i, j in enumerate(f) if j is not None)
            polarizations[sizes].append(codes)
    out = []
    for z in tableaux(pos, n):
        sizes = tuple(sum(i in c for c in z) for i in range(n))
        if sizes not in polarizations:
            continue
        head = [sum(1 << i for i in c) for c in z]
        out.extend(
            " ".join(map(str, [len(q) + len(head), *head, *q]))
            for q in polarizations[sizes]
        )
    return out


def Mprofiles(a, h, r, S, cut):
    if r:
        yield from tools["Mprofiles"](a, h, r, S, cut)
    else:
        for p in partitions(sum(a)):
            if len(p) == h:
                yield tuple(i + 1 for i in p[::-1])


@cache
def mprod(m, h):
    out = coeff(m[:h])
    for j in m[h:]:
        z = Counter()
        for k, v in out.items():
            z.update({a: v * c for a, c in prodL(k, j).items()})
        out = z
    return out


def msize(a, m, h):
    if h == len(m):
        return coeff(m).get(a, 0)
    return sum(v * prodL(k, m[-1]).get(a, 0) for k, v in mprod(m[:-1], h).items())


def mdata(a, h, r, S, cut):
    A = {m: d for m in Mprofiles(a, h, r, S, cut) if (d := msize(a, m, h))}
    B = list(Mprofiles(a, h + 1, r, S, cut))
    n = sum(A.values())
    z = io.StringIO()
    print(h + r, h, len(A), len(B), n, file=z)
    for m, d in A.items():
        c = cols(a, m)
        if len(c) < d:
            raise ValueError(a, m, d, len(c))
        print(*m, d, len(c), file=z)
        print(*c, sep="\n", file=z)
    for m in B:
        print(*m, n + 8, file=z)
    return z.getvalue(), n


def rank(program, a, h, r, S, cut):
    if h < 0 or h + r == 0:
        return 0, 0
    text, n = mdata(a, h, r, S, cut)
    if not n:
        return 0, 0
    program.stdin.write(text)
    program.stdin.flush()
    i, d, k = map(int, program.stdout.readline().split())
    assert i == h + r and d == n
    return d, k


# The preceding weight sets, checked by lower(). They permit the
# expensive five-input tests to be run independently by strict degree.
PREVIOUS = (
    (
        (-1, -1, -2),
        (-1, -1, -1),
        (0, -2, -2),
        (0, -1, -3),
        (0, -1, -2),
        (0, -1, -1),
        (0, 0, -4),
        (0, 0, -3),
        (0, 0, -2),
        (0, 0, -1),
        (1, -1, -2),
    ),
    (
        (2, -2, -2),
        (2, -1, -3),
        (2, -1, -2),
        (2, -1, -1),
        (2, 0, -4),
        (2, 0, -3),
        (2, 0, -2),
        (3, -2, -2),
        (3, -1, -3),
        (3, -1, -2),
    ),
    (
        (1, 1, -2),
        (1, 1, -1),
        (2, 0, -1),
        (2, 1, -3),
        (2, 1, -2),
        (2, 1, -1),
        (2, 2, -3),
        (2, 2, -2),
        (3, 0, -2),
        (3, 1, -4),
        (3, 1, -3),
        (3, 1, -2),
        (4, -2, -2),
        (4, -1, -3),
        (4, -1, -2),
        (4, 0, -3),
        (4, 1, -4),
        (5, -2, -2),
        (5, -1, -3),
        (5, -1, -2),
        (6, -2, -2),
    ),
    (
        (1, 1, 1),
        (2, 1, 0),
        (2, 1, 1),
        (2, 2, 0),
        (2, 2, 1),
        (3, 1, -1),
        (3, 1, 0),
        (3, 1, 1),
        (3, 2, -2),
        (3, 3, -4),
        (4, 0, -1),
        (4, 1, -2),
        (4, 2, -3),
        (4, 3, -4),
        (5, 0, -2),
        (5, 1, -3),
        (5, 1, -2),
        (6, 0, -3),
        (6, 1, -4),
        (7, -2, -2),
        (7, -1, -3),
        (8, -2, -2),
    ),
    (
        (3, 2, 0),
        (3, 3, -1),
        (4, 1, 0),
        (4, 2, -1),
        (4, 2, 0),
        (4, 3, -2),
        (4, 4, -2),
        (5, 1, -1),
        (5, 1, 0),
        (5, 2, -2),
        (5, 2, 0),
        (5, 3, -3),
        (6, 0, -1),
        (6, 1, -2),
        (6, 2, -3),
        (6, 2, -2),
        (6, 3, -4),
        (7, 0, -2),
        (7, 1, -3),
        (8, 0, -3),
        (10, -2, -2),
    ),
)

STRICT_FIVE = {(10, 0, -3), (10, 0, -2), (10, 2, -4), (11, 0, -3), (12, 0, -4)}
STRICT_FOUR = {(10, -2, -2)}
MARKED_FOUR = {(i, -2, -3) for i in (10, 11, 12)}


def candidates(base, cut, low, high):
    out = defaultdict(set)
    for k in base:
        for m in range(cut, high + 2 - k[2]):
            for a in prodL(k, m):
                if low <= a[0] <= high:
                    out[a].add(sum(k))
    return out


def check(program, a, h, r, S, cut=0):
    d, y = rank(program, a, h, r, S, cut)
    _, x = rank(program, a, h - 1, r, S, cut)
    assert x + y <= d, (a, h, r, d, x, y)
    return d, x, y, d - x - y


def row(name, h, r, L):
    D = [sum(z) for z in zip(*L)]
    print(name, h, r, len(L), *(D or [0] * 4), flush=True)


def refine(program, B, h, r, S, cut, top):
    # First use the quotient, then the entire complex on surviving small types.
    markers = candidates(B, cut, -5, top)
    assert all(max(A) <= S for A in markers.values())
    left = []
    L = []
    for a in sorted(markers):
        d = check(program, a, h, r, S, cut)
        if d[-1]:
            left.append(a)
        L.append(d)
    row("quotient", h, r, L)
    if cut:
        h, r = h + 1, 0
    direct = []
    L = []
    for a in left:
        d = check(program, a, h, r, sum(a) + 1)
        if d[-1]:
            direct.append(a)
        L.append(d)
    row("direct", h, r, L)
    return direct


def lower(program):
    H = [[(0, 0, 0)], [(2, 0, -1)]]
    for h in (2, 3, 4):
        H.append(refine(program, H[-1], h - 1, 1, 2 * (h - 1), 2, 18 - h))
    assert set(H[4]) == set(PREVIOUS[4])
    assert {a for A in H for a in A if a[0] >= 10} == STRICT_FOUR
    # Include one more order than the preceding maximum where necessary.
    for h, limits in enumerate([(1, 0, 0, 0), (2, 1, 1), (4, 4), (6,)]):
        current = H[h]
        for r, S in enumerate(limits, 1):
            current = refine(program, current, h, r, S, 0, 18 - h - r)
            assert all(a[0] < 10 for a in current)
        assert set(current) == set(PREVIOUS[h]), (h, current)


def strict_low(program):
    cases = candidates(PREVIOUS[4], 2, 10, 13)
    L = []
    found = set()
    for a in sorted(cases):
        if sum(a) > 8:
            continue
        d = check(program, a, 5, 0, sum(a))
        L.append(d)
        if d[-1]:
            found.add(a)
    assert found == STRICT_FIVE
    row("unmarked", 5, 0, L)


def terminal(program, h, first=None):
    low, high = (first, first) if first is not None else (10, 13)
    groups = candidates(PREVIOUS[h], 0, low, high)
    r = 5 - h
    L = []
    for a in sorted(groups, key=lambda x: (sum(x), x)):
        # Increase the quotient cutoff if it leaves a possible class.
        full = sum(a) + 1
        ceiling = sum(a) - 1 if h == 4 and sum(a) >= 9 else full
        S = min(max(groups[a]) + 1, ceiling)
        assert S >= max(groups[a])
        while True:
            d = check(program, a, h, r, S)
            if not d[-1] or S == ceiling:
                break
            S += 1
        assert d[-1] == int(h == 4 and a in MARKED_FOUR), (a, h, S, d)
        L.append(d)
    row("five" if first is None else f"first-{first}", h, r, L)


def exact(program):
    for h, r, C in ((4, 0, STRICT_FOUR), (5, 0, STRICT_FIVE), (4, 1, MARKED_FOUR)):
        for a in sorted(C):
            # The adjacent two arrows also bound both middle ranks from above.
            (_p, b), (q, x), (d, y), (e, z) = [
                rank(program, a, j, r, sum(a) + 1, 0) for j in range(h - 2, h + 2)
            ]
            assert b + x == q and y + z == e and d - x - y == 1
            print("copy", h, r, a, b, q, x, d, y, e, z, flush=True)


def main():
    parser = ArgumentParser()
    parser.add_argument("--prime", choices=(1009, 1013), type=int, default=1009)
    parser.add_argument(
        "--part",
        choices=("lower", "strict", "0", "1", "2", "3", "4", "exact", "all"),
        default="all",
    )
    parser.add_argument("--first", type=int, choices=range(10, 14))
    args = parser.parse_args()
    assert args.first is None or args.part.isdigit()
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "five"
        subprocess.run(
            [
                "c++",
                "-std=c++20",
                "-O3",
                "-DPRIME=" + str(args.prime),
                str(source.with_suffix(".cpp")),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with subprocess.Popen(
            [str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
        ) as program:
            if args.part in ("all", "lower"):
                lower(program)
            if args.part in ("all", "strict"):
                strict_low(program)
            for h in range(5):
                if args.part in ("all", str(h)):
                    terminal(program, h, args.first)
            if args.part in ("all", "exact"):
                exact(program)
            program.stdin.close()
            assert program.wait() == 0


if __name__ == "__main__":
    main()
