"""Relative planar Hamiltonian chains via weight-zero coinvariants."""

from collections import Counter, defaultdict
from itertools import combinations, product

from check_ham import boundary


def dimensions(r):
    table = Counter({(0, 0, 0): 1})
    for h in range(1, r + 5):
        if h == 2:
            continue
        for a in range(h + 1):
            table.update(
                {
                    (n + 1, w + h - 2, t + 2 * a - h): v
                    for (n, w, t), v in table.items()
                    if w + h - 2 <= r
                }
            )
    return {
        n: (table[n, r, 0], table[n, r, -2], table[n, r, 0] - table[n, r, -2])
        for n in range(1, r + 5)
        if table[n, r, 0]
    }


def profiles(r):
    def gen(d, r, p):
        if not r:
            yield p
        for i in range(d, r + 1):
            k = i + 2
            if p.count(k) < k + 1:
                yield from gen(i, r - i, p + (k,))

    for j in range(3):
        yield from gen(1, r + j, (1,) * j)


def words(profile):
    groups = [
        list(combinations([(a, k - a) for a in range(k + 1)], n))
        for k, n in Counter(profile).items()
    ]
    bins = {0: [], -2: []}
    for z in product(*groups):
        w = sum(z, ())
        k = sum(a - b for a, b in w)
        if k in bins:
            bins[k].append(w)
    return bins


def add(column, pivots, p):
    while column:
        k = max(column)
        if k not in pivots:
            d = pow(column[k], -1, p)
            pivots[k] = {i: d * a % p for i, a in column.items()}
            return True
        d = column[k]
        for i, a in pivots[k].items():
            v = (column.get(i, 0) - d * a) % p
            if v:
                column[i] = v
            else:
                column.pop(i, None)
    return False


def kill_raising(profile, p):
    W = words(profile)
    ids = {w: i for i, w in enumerate(W[0])}
    pivots = {}
    for w in W[-2]:
        col = {}
        for i, (a, b) in enumerate(w):
            if b:
                u = (a + 1, b - 1)
                if u in w:
                    continue
                v = w[:i] + (u,) + w[i + 1 :]
                col[ids[v]] = b
        if not add(col, pivots, p):
            raise ArithmeticError("raising did not have full rank")
    free = [i for i in range(len(ids)) if i not in pivots]
    reduced = {}
    for i in range(len(ids)):
        if i not in pivots:
            reduced[i] = {i: 1}
        else:
            c = Counter()
            for j, z in pivots[i].items():
                if i != j:
                    for k, a in reduced[j].items():
                        c[k] -= z * a
            reduced[i] = {k: a % p for k, a in c.items() if a % p}
    return (
        [W[0][i] for i in free],
        {
            w: {W[0][k]: a for k, a in reduced[i].items()}
            for w, i in ids.items()
            if reduced[i]
        },
        len(W[0]),
        len(W[-2]),
    )


def chain(r, p, minimum=1):
    profile_by_length = defaultdict(list)
    for profile in profiles(r):
        profile_by_length[len(profile)].append(profile)
    dims = {n: t for n, t in dimensions(r).items() if n >= minimum}
    last = {}
    ids = {}
    ranks = {}
    previous = []
    for n in sorted(dims):
        count = neg = 0
        projection = {}
        images = []
        free = []
        pivots = {}
        for profile in profile_by_length[n]:
            basis, local, c, k = kill_raising(profile, p)
            projection.update(local)
            free.extend(basis)
            count += c
            neg += k
            for x in basis:
                image = Counter()
                for y, c0 in boundary(x).items():
                    if any(a + b == 2 for a, b in y):
                        continue
                    for v, a in last.get(y, {}).items():
                        image[ids[v]] += c0 * a
                projected = {k: c % p for k, c in image.items() if c % p}
                double = Counter()
                for k, c in projected.items():
                    for j, a in previous[k].items():
                        double[j] += c * a
                assert all(c % p == 0 for c in double.values())
                images.append(projected)
                add(projected.copy(), pivots, p)
        assert (count, neg, len(free)) == dims[n]
        ranks[n] = len(pivots)
        print(
            "weight",
            r,
            "degree",
            n,
            "chain dimensions",
            dims[n],
            "outgoing rank",
            ranks[n] if n > minimum or minimum == 1 else "-",
            flush=True,
        )
        ids = {x: i for i, x in enumerate(free)}
        previous = images
        last = projection
    hom = {
        n: t[-1] - ranks[n] - ranks.get(n + 1, 0)
        for n, t in dims.items()
        if n > minimum or minimum == 1
    }
    print("homology", hom)
    if r in (6, 10, 16):
        assert not any(hom.values())
    if r == 14:
        assert sum((-1) ** n * t[-1] for n, t in dims.items()) == -1
        assert [(n, t) for n, t in hom.items() if t] == [(9, 1)]


if __name__ == "__main__":
    for p in (251, 1009):
        print("prime", p)
        for k in (6, 10, 14):
            chain(k, p)
