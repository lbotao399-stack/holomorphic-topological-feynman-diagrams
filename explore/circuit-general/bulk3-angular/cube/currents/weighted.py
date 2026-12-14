"""A strict level-eight scalar expansion of the mixed dipole entry."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from operator import itemgetter
from pathlib import Path
import gzip, json, sys

from both import P, K, make, valid, ORBIT
from pivot import TRIPLES
from cube_first import compress

finite = [j for j, (a, b) in enumerate(P) if b != 6]
actions = [itemgetter(*(op[i] for i in finite)) for op in ORBIT]


def key(t):
    return bytes(min(f(t) for f in actions))


def integer(t):
    return key(tuple(v + 3 if k in finite else 0 for k, v in enumerate(t)))


def unpack(s):
    t = [0] * 21
    for j, x in zip(finite, s):
        t[j] = x - 3
    return finish(t, 1)


def finish(t, r):
    for h in range(6):
        t[K[h][6]] = 16 * r - sum(t[k] for k in K[h][:6] if k >= 0)
    assert sum(t) == 56 * r
    return tuple(t)


def half(t):
    u = finish(t, 2)
    assert max(u) < 16 and all(u[x] + u[y] + u[z] < 32 for x, y, z in TRIPLES)


def dot(a, b, c, d):
    return [
        (K[i][j], s)
        for i, j, s in [(a, d, 1), (b, c, 1), (a, c, -1), (b, d, -1)]
        if i != j
    ]


def raw(source):
    out = Counter()
    count = Counter()
    for a, (b, _, c, z, d) in source.items():
        assert z == 5 * b and d == b
        t = make(a)
        p = [v + 3 for v in t]
        for j, n in [(2, c), (3, b * a[10])]:
            if not n:
                continue
            q = [2 * x for x in t]
            q[K[5][j]] += 1
            q[K[5][3]] -= 1
            half(q)
            count["two_factor_bounds"] += 1
            for i in (0, 1, 3):
                m = q[:]
                m[K[4][5]] -= 1
                m[K[4][i]] += 1
                half(m)
                count["four_factor_bounds"] += 1
                w = n * t[K[4][i]]
                p[K[4][i]] += 1
                p[K[5][j]] += 1
                for x, r in dot(4, 5, 5, 3):
                    for y, s in dot(4, i, 5, j):
                        p[x] -= 1
                        p[y] -= 1
                        out[key(p)] += w * r * s
                        count["shifts"] += 1
                        p[x] += 1
                        p[y] += 1
                p[K[4][i]] -= 1
                p[K[5][j]] -= 1
    count["classes"] = len(out)
    return out, count


R = [0, 1, 2, 4, 5]
outer = itemgetter(*(K[x][y] for x, y in combinations(R, 2)))
inner = itemgetter(*(K[x][3] for x in R))


def split(t):
    a = [h for h in (1, 3) if t[K[h][6]] == 8]
    assert len(a) == 1
    if a[0] == 1:
        t = tuple(t[k] for k in ORBIT[1])
    u = tuple(t[k] for k in ORBIT[2])
    return min((outer(t), inner(t)), (outer(u), inner(u)))


def difference(out, left, h, k):
    p = [0] * 21
    for (i, j), v in zip(combinations(R, 2), out):
        p[K[i][j]] = v
    for i, v in zip(R, left):
        p[K[i][3]] = v
    p[K[3][h]] += 1
    assert sum(p) == 41 and max(inner(p)) <= 7
    for i in (h, k):
        u = [2 * x for x in p]
        u[K[3][i]] -= 1
        u[K[h][k]] -= 1
        half(u)
    ret = Counter()
    for j in R:
        if not (a := p[K[3][j]]):
            continue
        for i, r, s in ((k, h, 1), (h, k, -1)):
            if r == j:
                continue
            v = p[:]
            v[K[3][j]] += 1
            v[K[3][i]] -= 1
            v[K[r][j]] -= 1
            ret[finish(v, 1)] += a * s
    assert all(valid(t) for t, w in ret.items() if w)
    return ret


def correct(buckets, strict, count):
    count["critical_fibres"] = len(buckets)
    for out, v in sorted(buckets.items()):
        assert not sum(v.values())
        unseen = set(v)
        while unseen:
            start = min(unseen)
            unseen.remove(start)
            path = [start]
            prev = {}
            for x in path:
                for i, h in enumerate(R):
                    for j, k in enumerate(R):
                        if h == k:
                            continue
                        y = list(x)
                        y[i] += 1
                        y[j] -= 1
                        y = tuple(y)
                        if y not in unseen:
                            continue
                        prev[y] = (x, h, k)
                        path.append(y)
                        unseen.remove(y)
            count["components"] += 1
            for y in reversed(path[1:]):
                x, h, k = prev[y]
                if v[y]:
                    w = v[y]
                    for t, n in difference(out, x, h, k).items():
                        if n:
                            strict[integer(t)] -= w * n
                    count["differences"] += 1
                    v[x] += w
            assert v[start] == 0


def scalar(source):
    strict, count = raw(source)
    buckets = defaultdict(Counter)
    for k, n in list(strict.items()):
        if not n:
            del strict[k]
            continue
        t = unpack(k)
        if valid(t):
            strict[k] = 7 * n
            count["strict"] += 1
        else:
            assert max(t) == 8 and all(t[i] + t[j] + t[h] < 16 for i, j, h in TRIPLES)
            out, v = split(t)
            buckets[out][v] += n
            count["critical"] += 1
            del strict[k]
    correct(buckets, strict, count)
    return strict, count


def run(source, stream):
    strict, count = scalar(source)
    h = sha256()
    for k, n in sorted(strict.items()):
        if not n:
            continue
        t = unpack(k)
        assert valid(t)
        line = (json.dumps([t, n], separators=(",", ":")) + "\n").encode()
        h.update(line)
        if stream is not None:
            stream.write(line)
        count["terminal"] += 1
        count["positive" if n > 0 else "negative"] += 1
        count["with_13_numerator"] += int(t[K[1][3]] < 0)
        count["with_positive_46_or_56"] += int(max(t[K[4][6]], t[K[5][6]]) > 0)
    return dict(
        source=len(source),
        counts=dict(sorted(count.items())),
        denominator=28 * 5040,
        sha256=h.hexdigest(),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    src = compress()
    if args.archive:
        with gzip.open(args.archive, "wb", compresslevel=2) as f:
            r = run(src, f)
    else:
        r = run(src, None)
    print(json.dumps(r, indent=1))
