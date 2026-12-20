"""Independent component checks. Expand QF by -d i_X F, include the mark as a constant test."""

import subprocess
import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path


def rows(s):
    while s:
        c = int(s[0])
        j = 1 + c // 2
        size = j + 2 + c % 2
        yield tuple(map(int, s[1 : j + 1])), tuple(map(int, s[j + 1 : size]))
        s = s[size:]


def word(s):
    m = s[0] == "B"
    h = ord(s[1]) - 65
    w = []
    s = s[2:]
    while s:
        i = int(s[0])
        size = 3 + i // 2 + i % 2
        w.append((i, tuple(ord(z) - 65 for z in s[1:size])))
        s = s[size:]
    return m, h, w


def sign(x):
    return (-1) ** sum(i > j for i, j in combinations(x, 2))


def fac(x):
    return prod(factorial(i) for i in Counter(x).values())


def combine(x, y):
    # Ordinary monomial coefficients throughout. In the mixed bracket
    # differentiate the entire product X i F by Cartan's formula.
    (dx, u), (dy, v) = x, y
    if len(u) == len(v) == 2:
        if len(set(u + v)) == 4:
            a = 10 - sum(u + v)
            yield dx + dy, (a,), sign((a,) + u + v)
        return
    if len(u) == len(v) == 1:
        for j, p in enumerate(dy):
            if p == u[0]:
                yield dx + dy[:j] + dy[j + 1 :], v, -1
        for j, p in enumerate(dx):
            if p == v[0]:
                yield dy + dx[:j] + dx[j + 1 :], u, 1
        return
    if len(u) > 1:
        u, v = v, u
    d = dx + dy
    if u[0] in v:
        k = v.index(u[0])
        for j, p in enumerate(d):
            if p != v[1 - k]:
                yield d[:j] + d[j + 1 :], (p, v[1 - k]), (-1) ** (k + 1)


def entry(r, s):
    return sum(component(X, s) for X in product(*(expand(d, v) for d, v in rows(r))))


def expand(d, v):
    if len(v) == 1:
        return ((d, v),)
    p, q = v
    powers = d + (p,)
    terms = []
    for i in sorted(set(powers) - {q}):
        j = powers.index(i)
        terms.append((powers[:j] + powers[j + 1 :], (i, q)))
    return terms


def component(X, s):
    marked, h, w = word(s)
    full = (1 << len(X)) - 1
    odd = sum(1 << l for l, (_, v) in enumerate(X) if len(v) == 1)

    def insert(C, ids, d, v, f):
        cost = 2 * len(d) - int(len(v) == 1) - 1
        if cost < 1:
            return
        for z in set(permutations(d)):
            if len(v) == 1:
                C[cost][ids, v + z] += f * fac(z)
            else:
                C[cost][ids, z + v] += f * fac(z)
                C[cost][ids, z + v[::-1]] -= f * fac(z)

    source = defaultdict(Counter)
    for i, (d, v) in enumerate(X):
        insert(source, 1 << i, d, v, 1)

    def panel(mark):
        image = defaultdict(Counter)
        if marked:
            for i, x in enumerate(X):
                for d, v, f in combine(x, ((), mark)):
                    insert(image, 1 << i, d, v, f)
        else:
            for j, i in combinations(range(len(X)), 2):
                for d, v, f in combine(X[j], X[i]):
                    insert(image, 1 << i | 1 << j, d, v, f)
        slots = []
        for cost, labels in w:
            loop = []
            for active, F in enumerate([source, image]):
                for (mask, digits), value in F[cost].items():
                    if not value:
                        continue
                    A = defaultdict(tuple)
                    for idx, col in zip(labels, digits, strict=True):
                        A[idx] += (col,)
                    ok = all(
                        len(set(v)) == (len(v) if k < h else 1) for k, v in A.items()
                    )
                    if ok:
                        if any(
                            k >= h and k < h + len(mark) and mark[k - h] != v[0]
                            for k, v in A.items()
                        ):
                            continue
                        loop.append((active, mask, list(A.items()), value))
            slots.append(loop)

        @cache
        def walk(i, used, active, a):
            if i == len(w):
                return int(active and used == full)
            count = 0
            for change, mask, labels, z in slots[i]:
                if change and active or used & mask:
                    continue
                state = list(a)
                for k, val in labels:
                    if k >= h:
                        if a[k] and a[k][0] != val[0]:
                            break
                        state[k] = val
                    else:
                        if any(b in a[k] for b in val):
                            break
                        joined = a[k] + val
                        if len(joined) == 5:
                            z *= sign(joined)
                            state[k] = ()
                        else:
                            state[k] = joined
                else:
                    inv = change * (odd & used).bit_count()
                    mask2 = mask & odd
                    while mask2:
                        low = mask2 & -mask2
                        inv += (used & odd & -low).bit_count()
                        mask2 -= low
                    count += (
                        z
                        * (-1) ** inv
                        * walk(i + 1, used | mask, active + change, tuple(state))
                    )
            return count

        v = walk(0, 0, 0, ((),) * 12)
        walk.cache_clear()
        return v

    val = (
        sum(panel((i, j)) + panel((j, i)) for i, j in combinations(range(5), 2))
        if marked
        else panel(())
    )
    norm = prod(fac(d) for d, v in X)
    assert val % norm == 0
    return val // norm


def checks(filename, exe):
    lines = Path(filename).read_text().splitlines()
    m, n, d = map(int, lines[0].split())
    inputs = defaultdict(list)
    cols = defaultdict(list)
    for x in lines[1 : n + 1]:
        key = sorted(2 * len(p) + len(q) - 3 for p, q in rows(x))
        inputs[tuple(key)].append(x)
    for row in lines[n + 1 :]:
        _p, s = row.split()
        marked, _h, w = word(s)
        cols[marked, tuple(sorted(i for i, _ in w))].append(s)
    pairs = []
    for (marked, profile), group in sorted(cols.items()):
        for key, tests in sorted(inputs.items()):
            if marked:
                if not any(
                    sorted(key[:j] + key[j + 1 :] + (k - 1,)) == list(profile)
                    for j, k in enumerate(key)
                ):
                    continue
            elif not any(
                sorted(
                    tuple(v for l, v in enumerate(key) if l != i and l != j)
                    + (key[i] + key[j],)
                )
                == list(profile)
                for i, j in combinations(range(m), 2)
            ):
                continue
            for l in [0, 1, 2]:
                pairs.append(
                    (
                        tests[len(tests) * (1 + 2 * l) // 6],
                        group[len(group) * (5 - 2 * l) // 6],
                    )
                )
    for key, group in inputs.items():
        for x in group:
            if any(len(expand(d, v)) > 1 for d, v in rows(x)):
                for (_, profile), words in cols.items():
                    if not any(
                        sorted(key[:j] + key[j + 1 :] + (k - 1,)) == list(profile)
                        for j, k in enumerate(key)
                    ) and not any(
                        sorted(
                            tuple(v for l, v in enumerate(key) if l != i and l != j)
                            + (key[i] + key[j],)
                        )
                        == list(profile)
                        for i, j in combinations(range(m), 2)
                    ):
                        continue
                    pairs.extend((x, w) for w in words[:4])
    data = "".join(f"{r} {s}\n" for r, s in pairs)
    actual = list(
        map(
            int,
            subprocess.check_output([exe, "--entries"], input=data.encode()).split(),
        )
    )
    tally = Counter()
    for (r, s), v in zip(pairs, actual, strict=True):
        check = entry(r, s)
        assert v == check, (v, check, r, s)
        tally[s[0], bool(v)] += 1
    print(m, n, d, len(pairs), sorted(tally.items()))


if __name__ == "__main__":
    for path in sys.argv[2:]:
        checks(path, sys.argv[1])
