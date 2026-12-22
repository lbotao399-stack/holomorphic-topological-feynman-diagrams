"""Exact no-cycle checks at determinant order nine. See frame.md."""

from collections import defaultdict
from itertools import combinations, combinations_with_replacement as cwr, product
from pathlib import Path
import os
import subprocess
import tempfile
import sys


# A path charge is 1 on two even ends, -1 on two odd ends, 0 otherwise.
# Theta singletons are recorded together as one exterior power.


def paths(ell, e, N, extra=()):
    n = N - 3
    for num in range(0, e + 1):
        for ps in cwr([(k, a) for k in range(2, 6) for a in [-1, 0, 1]], num):
            d = ps.count((2, 1))
            if sum(k - 1 for k, a in ps) != e:
                continue
            if len(extra) + len(ps) + 1 < n:
                continue
            for b in range(6):
                m = 15 + sum(a for k, a in ps) - b - ell
                if m < 0:
                    continue
                L = tuple(
                    sorted(
                        tuple(k for k, a in ps if (k, a) != (2, 1))
                        + ((b,) if b else ())
                        + extra
                    )
                )
                slack = d + len(L) - n
                if slack < 0:
                    continue
                yield n, m, d, L, slack


def profiles():
    result = set()
    # The (2,) entry tests a free current after integration by parts.
    for q, N, marks in [(23, 9, ()), (22, 10, (3,)), (21, 9, (2,))] + [
        (21, 11, (3, 4) + (1,) * j) for j in range(3)
    ]:
        for ell in range(17, 20):
            row = set(paths(ell, q - ell, N, marks))
            if row:
                print("case", q, ell, N, marks, len(row))
            result.update(row)
    return sorted(result)


# Directions 0,1,2,3 are the four frame columns; 4 is normal to the frame.
# H is a sorted exterior monomial on (dual direction, traceless component).
# D is a sorted multiset of skew pairs; T lists exterior spectator words.

dirs = range(5)
A = range(4)
U = range(1, 4)

Delta = tuple(combinations(A, 2))
X = tuple(product(U, U))


def space(m, d, L, a):
    if m < 0 or d < 0 or a < 0:
        return
    for c in range(2):
        for b in range(2 - c):
            j = a - b - c
            if j not in (0, 1) or d < b or m < c:
                continue
            for H in combinations(X, m - c):
                for K in combinations([(4, u) for u in U], c):
                    for D in cwr([(i, 4) for i in A], d - b):
                        for V in combinations(Delta, b):
                            for no in range(len(L)) if j else [-1]:
                                for T in product(
                                    *[
                                        list(combinations(A, length))
                                        if i == no
                                        else [
                                            S + (4,)
                                            for S in combinations(A, length - 1)
                                        ]
                                        for i, length in enumerate(L)
                                    ]
                                ):
                                    yield H + K, tuple(sorted(D + V)), T


def shift(M, a, b, n):
    # n delta_ab - E_ab, excluding the dual replacements producing a zero label.
    H, D, T = M
    if a == b:
        t = n + sum(i == a for i, u in H) - sum(a in x for x in D + T)
        if t:
            yield M, t
        return
    if b != 0:
        for k, (i, u) in enumerate(H):
            if i == a and (b, u) not in H:
                F = tuple(sorted(H[:k] + H[k + 1 :] + ((b, u),)))
                yield (F, D, T), (-1) ** (k + F.index((b, u)))
    for side, B in enumerate((D, T)):
        for k, r in enumerate(B):
            if b in r and a not in r:
                e = tuple(sorted((a if t == b else t for t in r)))
                coef = -((-1) ** (r.index(b) + e.index(a)))
                if side == 0:
                    yield (H, tuple(sorted(D[:k] + D[k + 1 :] + (e,))), T), coef
                else:
                    yield (H, D, T[:k] + (e,) + T[k + 1 :]), coef


def wt(M):
    H, D, T = M
    w = [0] * 5
    for i, u in H:
        w[i] -= 1
        w[u] -= 1
    for r in D + T:
        for i in r:
            w[i] += 1
    return tuple(w[:4])


# Traceless colour basis E,H,F, with [E,F]=H and [H,E]=2E.

bracket = {(1, 3): (2, 1), (2, 1): (1, 2), (2, 3): (3, -2)}
bracket.update({(j, i): (u, -v) for (i, j), (u, v) in bracket.items()})
zero = {i: [] for i in U}
for (i, u), (r, c) in bracket.items():
    zero[r].append((i, u, c))


def hw(M):
    w = wt(M)
    return w[3] - w[1]


def substitute(H, j, u):
    # On the quotient, chi_0 is the sum of the brackets [U_i,chi_i].
    for i, k, c in zero[u] if j == 0 else [(j, u, 1)]:
        if (i, k) in H:
            continue
        F = tuple(sorted(H + ((i, k),)))
        yield F, c * (-1) ** F.index((i, k))


def step(M, a, b, n):
    yield from shift(M, a, b, n)
    if b:
        return
    H, D, T = M
    for k, (i, u) in enumerate(H):
        if i == a:
            for F, c in substitute(H[:k] + H[k + 1 :], 0, u):
                yield (F, D, T), c * (-1) ** k


def up(M, n):
    # Colour raising operation with the compensating frame change.
    H, D, T = M
    for (v, b), (a, c) in bracket.items():
        if v != 3:
            continue
        for N, z in step(M, a, b, n):
            yield (-1, N), c * z
        for k, (i, u) in enumerate(H):
            if u != a:
                continue
            for F, r in substitute(H[:k] + H[k + 1 :], i, b):
                yield (-1, (F, D, T)), c * r * (-1) ** k


def st(M, n):
    for j in A:
        for k, t in step(M, 4, j, n):
            yield (j, k), t


def diff(M, n):
    # Wedge chi_i, multiply by D_ij and differentiate a traceless column.
    for u in U:
        for j in dirs:
            for (H, D, T), z in step(M, u, j, n):
                for i in dirs:
                    if i == j:
                        continue
                    for F, c in substitute(H, i, u):
                        yield (
                            (5, (F, tuple(sorted(D + (tuple(sorted((i, j))),))), T)),
                            z * c * (-1) ** (i > j),
                        )


def tot(M, z, n, op):
    r = {}
    for k, t in op(M, n):
        r[k] = r.get(k, 0) + z * t
    return {k: t for k, t in r.items() if t}


def comp(M, n, op1, op2):
    r = defaultdict(int)
    for (_, k), t in tot(M, 1, n, op1).items():
        for key, w in op2(k, n):
            r[key] += t * w
    return {k: t for k, t in r.items() if t}


# Traceless component of the joining of a head singleton with Theta.
def test_op(M, n):
    H, D, ((j,),) = M
    for i in dirs:
        if i == j:
            continue
        for F, c in substitute(H, i, 1):
            yield (5, (F, D, (tuple(sorted((i, j))),))), c * (-1) ** (i > j)


def rows(src, n, op, extra=None):
    d = defaultdict(list)
    for i, M in enumerate(src):
        for k, t in tot(M, 1, n, op).items():
            d[k].append((i, t))
    if extra is not None:
        for i, M in enumerate(extra, start=len(src)):
            for k, t in tot(M, 1, n, diff).items():
                d[k].append((i, t))
    for row in d.values():
        yield str(len(row)) + " " + " ".join(f"{i} {t}" for i, t in row) + "\n"


def solve(exe, prime, n, src, operations, extra=None):
    if not src:
        return 0
    width = len(src) + (len(extra) if extra else 0)
    with tempfile.TemporaryFile(mode="w+") as fp:
        for op in operations:
            fp.writelines(rows(src, n, op))
        if extra:
            fp.writelines(rows(src, n, test_op, extra))
        fp.seek(0)
        return int(subprocess.check_output([exe, str(prime), str(width)], stdin=fp))


def run(exe, prime, v):
    n, m, d, L, slack = v
    assert slack in [0, 1] and m <= 4
    single = v == (6, 2, 6, (2,), 1)
    theta = v == (6, 3, 6, (1,), 1)
    # Ordinarily test the entire weight zero, ignoring all spectator colours.
    # In the two indicated cases the spectator is just a power of Theta.
    src = [k for k in space(m, d, L, slack) if hw(k) == 0]
    inc = [k for k in space(m - 1, d - 1, L, slack - 1) if hw(k) == 0]
    assert solve(exe, prime, n, inc, [diff]) == len(inc)
    needed = len(inc)
    ops = [st, diff]
    extra = None
    if single or theta:
        ops.insert(0, up)
        needed -= sum(hw(k) == 1 for k in space(m - 1, d - 1, L, slack - 1))
        for M in inc:
            assert not comp(M, n, diff, diff)
            assert not comp(M, n, diff, st)
            if theta:
                assert comp(M, n, diff, test_op) == {
                    key: -value for key, value in comp(M, n, test_op, diff).items()
                }
    if theta:
        separate = solve(exe, prime, n, src, ops)
        extra = [k for k in space(3, 5, (2,), 0) if hw(k) == 1]
        print("separate", len(src), separate, len(src) - separate, "mixed", len(extra))
        assert len(src) - separate == 24 and len(extra) == 2464
    width = len(src) + (len(extra) if extra else 0)
    rank = solve(exe, prime, n, src, ops, extra)
    print(
        v,
        "input",
        len(inc),
        "required",
        needed,
        "width",
        width,
        "rank",
        rank,
        flush=True,
    )
    assert rank + needed == width
    return width, rank, needed


def main():
    prime = int(sys.argv[1]) if len(sys.argv) > 1 else 1009
    assert prime in (997, 1009)
    print("prime", prime)
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "pivot"
        subprocess.run(
            [
                os.getenv("CXX", "c++"),
                "-std=c++17",
                "-O3",
                Path(__file__).with_suffix(".cpp"),
                "-o",
                exe,
            ],
            check=True,
        )
        results = [run(exe, prime, v) for v in profiles()]
        print("cases", len(results), "totals", *map(sum, zip(*results)))


if __name__ == "__main__":
    main()
