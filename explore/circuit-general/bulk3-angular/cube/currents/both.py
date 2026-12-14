"""Recombine both cube currents by the crossed divergences at level eight."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import gzip, json, sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pivot import K, P, INDEX, Q, HERE, make, valid, choose, step


from time import time
from resource import getrusage

T = time()


def log(*s):
    print(round(time() - T, 2), getrusage(0).ru_maxrss, *s, file=sys.stderr, flush=True)


def moveA(t, j, k):
    p = list(t)
    p[K[j][k]] -= 1
    p[K[j][6]] += 1
    p[K[k][6]] += 1
    return tuple(p)


def extra(a):
    p = [0] * 21
    for j, v in zip(INDEX + [K[0][5], K[2][4]], a):
        p[j] = v
    for i in range(6):
        p[K[6][i]] = 16 - sum(p[k] for k in K[i][:6] if k >= 0)
    assert sum(p) == 56
    return tuple(p)


def convert(t, i, j, k):
    p = list(t)
    p[K[4][i]] += 1
    p[K[4][6]] -= 1
    p[K[i][6]] -= 1
    return moveA(p, j, k)


ORBIT = [
    [K[a[i]][a[j]] for i, j in P]
    for a in [
        [0, 1, 2, 3, 4, 5, 6],
        [0, 3, 2, 1, 4, 5, 6],
        [2, 1, 0, 3, 5, 4, 6],
        [2, 3, 0, 1, 5, 4, 6],
    ]
]


def canon(t):
    return min(tuple(t[i] for i in p) for p in ORBIT)


def firsts():
    hashes = [sha256(), sha256()]
    with gzip.open("slot.gz") as src:
        for line in src:
            tag, a, z = json.loads(line)
            assert tag in ("F", "D", "T")
            hashes[int(tag != "F")].update(line)
            if tag == "F":
                yield 0, extra(a), z
            elif tag == "D":
                t = make(a)
                # Opposite-edge Gaussian polarization. The term lowering d_ii vanishes.
                for i in (0, 1, 3):
                    for j, k, w in [(2, i, 1), (0, 4, 1), (2, 4, -1), (0, i, -1)]:
                        if j != k:
                            yield 1, convert(t, i, j, k), z * w * t[K[4][i]]
    doc = json.loads((HERE.parent / "cube_first.json").read_bytes())
    assert [v.hexdigest() for v in hashes] == [
        doc[k]["sha256"] for k in ("slot34", "exterior")
    ]


def source():
    G = {}
    for s, t, z in firsts():
        assert valid(t)
        G.setdefault(canon(t), [0, 0])[s] += z
    assert len(G) == 165527
    for t, (x, y) in sorted(G.items()):
        if x or y:
            yield t, x, y


def pick(t):
    for h in sorted([4, 5], key=lambda h: -t[K[h][6]]):
        B = 2 if h == 4 else 0
        if t[K[h][B]] != 0:
            continue
        if choose(t, h) is not None:
            return h


def key(t, h):
    return bytes([h] + [i + 8 for i in t])


def decode(k):
    return tuple(i - 8 for i in k)


def add(cell, k, x, y):
    if x or y:
        if k in cell:
            cell[k][0] += x
            cell[k][1] += y
        else:
            cell[k] = [x, y]


def reduce():
    cells = [{} for i in range(8)]
    for t, x, y in source():
        h = pick(t)
        assert h in (4, 5) and -7 <= t[K[h][6]] <= 0
        add(cells[-t[K[h][6]]], key(t, h), Q(x), Q(y))
    inputs = list(map(len, cells))
    assert sum(inputs) == 162916
    terms = {}
    n = 0
    for r in reversed(range(8)):
        while cells[r]:
            k, (x, y) = cells[r].popitem()
            if not x and not y:
                continue
            h = k[0]
            t = decode(k[1:])
            i = choose(t, h)
            if i == -1:
                B = 2 if h == 4 else 0

                def sorted_power(a, b):
                    O = (h, 9 - h, 6, B, 2 - B, a, b)
                    return bytes(t[K[O[p]][O[q]]] + 8 for p, q in P)

                u = min(sorted_power(1, 3), sorted_power(3, 1))
                add(terms, u, x, y)
            else:
                for p, m, d in step(t, h, i):
                    w = Q(m, d)
                    add(cells[r - 1], key(p, h), x * w, y * w)
                n += 1
            if (len(cells[r]) + 1) % 50000 == 0:
                log("progress", r, n, len(terms), len(cells[r]))
        log("step", r, n, len(terms), list(map(len, cells)))
    choose.cache_clear()
    assert n == 328574
    receipts = {}
    for j, label in enumerate("FD"):
        digest = sha256()
        counts = Counter()
        Path(label).mkdir(exist_ok=True)
        with gzip.open(label + "/pivot.tmp", "wt", compresslevel=2) as f:
            for k, v in sorted(terms.items()):
                if not v[j]:
                    continue
                t = decode(k)
                assert (
                    valid(t)
                    and t[1] <= 0
                    and t[2] == 0
                    and t[K[1][4]] in (-1, 0)
                    and t[K[1][2]] <= 0
                )
                a, b = [sum(t[q] > 0 for q in K[z] if q >= 0) for z in (0, 2)]
                assert 3 <= a <= 4 and 3 <= b <= 4
                counts[a, b, t[K[1][4]]] += 1
                line = ",".join(map(str, t)) + " " + str(v[j] / 112) + "\n"
                digest.update(line.encode())
                f.write(line)
        Path(label + "/pivot.tmp").replace(label + "/pivot.gz")
        receipts[label] = dict(
            terminal=sorted([*k, v] for k, v in counts.items()),
            sha256=digest.hexdigest(),
        )
    return dict(initial=inputs, pivots=n, receipts=receipts)


if __name__ == "__main__":
    print(json.dumps(reduce(), indent=1))
