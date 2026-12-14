"""Spin eleven in the relative neutral sector, with the order-four transgression."""

import json
from collections import defaultdict
from functools import cache
from itertools import combinations, permutations
from math import lcm

from flint import fmpz_mat
from derivatives import q0, q2, append, lin, jet, accumulate, ONE, odd, perm, G, X, Y, t
from level_eight import quotient
from mixing import cycle
from pure_bound import basis
from special_fourth import spoke_terms


def jets(m):
    return tuple(sorted((("B", "p0", "p1", "s0", "s1", "c")[i], 0, d) for i, d in m))


@cache
def prime(m):
    """Straighten by a total derivative on the last jet of a chosen type."""
    f = min(set(v[0] for v in m), key=lambda i: (sum(u[0] == i for u in m), i))
    idx = max(i for i, v in enumerate(m) if v[0] == f)
    d = m[idx][2]
    if d <= int(f == "c") or (
        idx and m[idx - 1][0] == f and d <= m[idx - 1][2] + int(odd(m[idx]))
    ):
        return {m: ONE}
    src = m[:idx] + ((f, 0, d - 1),) + m[idx + 1 :]
    terms = jet(src)
    coef = terms[m]
    out = {}
    for u, c in terms.items():
        if u != m:
            accumulate(out, prime(u), -c / coef)
    return out


def inputs(J):
    sec = defaultdict(list)
    K = defaultdict(list)
    for a in range(J + 1):
        for r in range(2, J + 1):
            for m in basis(a, r, J):
                w = jets(m)
                if w not in prime(w):
                    continue
                sec[r, a].append(w)
                if r == a and all(f[0] in "sp" for f, i, d in w):
                    K[r].append(w)

    return sec, K


@cache
def fourth(w):
    """Order four on ordinary words, including arbitrarily marked cycles."""
    out = {}
    Bslots = [i for i, L in enumerate(w) if L[0] == "B"]
    for ij in combinations(Bslots, 4):
        # The cycle already includes the sum on the 24 assignments.
        powers = tuple(w[i][2] for i in ij)
        rest = tuple(L for i, L in enumerate(w) if i not in ij)
        coef = cycle(powers, [1])
        append(
            out,
            (G(4 + sum(powers)),) + rest,
            (1 + t**5) * int(coef.numerator) / int(coef.denominator),
        )
    # Fan in the orientation of special_fourth.py.
    for mid in permutations(Bslots, 3):
        free = [i for i in range(len(w)) if i not in mid]
        for a, b in permutations(free, 2):
            left = a in Bslots
            right = b in Bslots
            for h in (0, 1):
                if not left and w[a][0] != X(h)[0]:
                    continue
                if not right and w[b][0] != Y(h)[0]:
                    continue
                coeff = (ONE, t**5)[h]
                order = [
                    2,
                    int(left),
                    4,
                    3,
                    6,
                    5,
                    8,
                    7,
                    9 if right else 10 + b,
                    1 - int(left),
                ]
                if not right:
                    order.append(9)
                order.extend(10 + i for i, L in enumerate(w) if odd(L) and i != b)
                coeff *= perm(order)
                indices = (a,) + mid + (b,)
                rest = tuple(L for i, L in enumerate(w) if i not in indices)
                for (x, y), c in spoke_terms(tuple(w[i][2] for i in indices)).items():
                    first = Y(h, x) if left else G(x)
                    last = X(h, y) if right else G(y)
                    append(out, (first, last) + rest, c * coeff)
    return out


def rank(cols, b):
    keys = sorted(set().union(*cols))
    idx = {k: i for i, k in enumerate(keys)}
    M = fmpz_mat(len(cols), len(keys))
    for j, v in enumerate(cols):
        entries = {idx[k]: r(b) for k, r in v.items()}
        d = lcm(*(int(c.q) for c in entries.values()))
        for k, c in entries.items():
            M[j, k] = int(d * c)
    return M.rank()


def prepare():
    sec, K = inputs(11)
    tests = defaultdict(int)
    for (r, a), ms in sec.items():
        if r < 3:
            continue
        for m in ms:
            assert not lin(q0, q0(m))
            tests["D squared"] += 1
            if a in [3, 4, 5, 6] and r == 3:
                test = lin(q2, q0(m))
                accumulate(test, lin(q0, q2(m)))
                assert not test
                tests["order two"] += 1
            if a == 5 and r == 3:
                test = lin(q2, q2(m))
                accumulate(test, lin(q0, fourth(m)))
                accumulate(test, lin(fourth, q0(m)))
                assert not test
                tests["order four"] += 1
    for a in [3, 4, 5, 6]:
        for M in basis(a, 3, 10):
            m = jets(M)
            for op in [q0, q2] + ([fourth] if a == 5 else []):
                assert lin(op, jet(m)) == lin(jet, op(m))
                tests["translation"] += 1
    raw = defaultdict(int)
    for a in range(12):
        for r in range(12):
            raw[r] += sum(1 for m in basis(a, r, 11))
    chi = sum((-1) ** r * n for r, n in raw.items())
    assert chi == -86
    return (
        sec,
        K,
        dict(tests=tests, raw_dimensions=[v for v in raw.values() if v], chi=chi),
    )


def run(sec, K, b):
    modes = {}
    stats = {}
    for (r, a), ms in sec.items():
        if r < 3:
            continue
        modes[r, a] = [lin(prime, q0(m)) for m in ms]
        stats[r, a] = rank(modes[r, a], b)
    classical = {}
    for (r, a), ms in sec.items():
        if r < 4:
            continue
        n = len(ms) - stats[r, a] - stats[r - 1, a]
        assert n >= 0
        if n:
            classical[r, a] = n
    assert classical == {(4, 1): 2, (4, 2): 1, (4, 4): 2}
    matter = {
        r: rank([lin(prime, quotient(m)) for m in ms], b)
        for r, ms in K.items()
        if r >= 3
    }
    for r, ms in K.items():
        if r >= 4:
            assert len(ms) - matter[r] - matter[r - 1] == 2 * int(r == 4)
    two = {
        a: [v | lin(prime, q2(m)) for v, m in zip(modes[3, a], sec[3, a])]
        for a in [3, 4, 5, 6]
    }
    top = [v | lin(prime, fourth(m)) for v, m in zip(two[5], sec[3, 5])]
    odd = rank(top + two[3] + modes[3, 1], b)
    assert odd == sum(stats[3, a] for a in (1, 3, 5)) + 2
    arrows = {a: rank(two[a] + modes[3, a - 2], b) for a in two}
    assert all(arrows[a] == stats[3, a] + stats[3, a - 2] + int(a != 5) for a in arrows)
    return dict(
        b=b,
        D={f"{r},{a}": [len(modes[r, a]), stats[r, a]] for r, a in sorted(stats)},
        nonzero_level={r: [len(K[r]), v] for r, v in sorted(matter.items())},
        rank_two=arrows,
        rank_four=odd,
    )


if __name__ == "__main__":
    sec, K, receipt = prepare()
    receipt["ratios"] = [run(sec, K, b) for b in (3, 2, -2, -3)]
    print(json.dumps(receipt, indent=2))
