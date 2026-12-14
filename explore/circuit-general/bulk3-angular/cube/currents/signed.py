"""Include the signed direct powers and the vacant or negative bridges."""

from collections import Counter, defaultdict
from hashlib import sha256
from math import factorial
from pathlib import Path
import gzip, json, sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from stars import (
    K,
    Q,
    terms,
    raise4,
    triangle,
    product_terms,
    tri,
    report,
    star,
    factors,
    ep,
    sy,
)


def prepare():
    streams = {
        h: gzip.open(f"path{h}.raw.gz", "wt", compresslevel=2) for h in range(-1, 8)
    }
    counts = Counter()
    for t, c in terms():
        if not all(sum(t[k] > 0 for k in K[q] if k >= 0) == 4 for q in [0, 2]):
            continue
        p = tuple(t[K[2][j]] for j in (3, 4, 5, 6))
        r = -t[K[1][2]]
        g = t[K[1][3]]
        w = t[0]
        L = tuple(t[K[0][j]] for j in (4, 5, 6))
        z = tuple(t[K[1][j]] for j in (4, 5, 6))
        B = tuple(t[K[3][j]] for j in (4, 5, 6))
        for inc, shift, m in raise4(p, r):
            h = g - inc[0]
            l = tuple(j - k for j, k in zip(z, inc[1:]))
            a, R = shift[0], shift[1:]
            assert sum(L) + w == 16 and sum(l) + w + h == 16 and sum(B) + a + h == 16
            ord1 = [d + max(0, k + w - 8) for d, k in zip(l, L)]
            ord2 = [d + max(0, k + a - 8 - r) for d, k in zip(B, R)]
            margin = min(
                [8 - d for d in ord1 + ord2]
                + [16 - h - d - k for d, k in zip(ord1, ord2)]
            )
            assert margin > 0
            assert -1 <= h <= 7 and 0 <= r <= 7
            if h > 0:
                i, j, k = sorted(
                    range(3), key=lambda j: (ord2[j], L[j], l[j], R[j], B[j])
                )
                data = (L[i], L[j], w, l[i], l[j], R[i], R[j], a, B[i], B[j], r)
            else:
                data = L + (w,) + l + R + (a,) + B + (r,)
            counts[h, margin] += 1
            streams[h].write(",".join(map(str, data)) + " " + str(c * m) + "\n")
    for f in streams.values():
        f.close()
    return sorted([*k, v] for k, v in counts.items())


def negative():
    for h in (-1, 0):
        with gzip.open(f"path{h}.raw.gz", "rt") as src:
            for line in src:
                key, coeff = line.split()
                t = tuple(map(int, key.split(",")))
                L, w, l, R, a, B, r = (
                    t[:3],
                    t[3],
                    t[4:7],
                    t[7:10],
                    t[10],
                    t[11:14],
                    t[14],
                )
                assert (
                    sum(l) + w + h == 16
                    and sum(L) + w == 16
                    and sum(R) + a == 16 + 2 * r
                    and sum(B) + a + h == 16
                )
                assert sum(i > 0 for i in l) == 2
                for v, y in triangle(dict(enumerate(l + (w, h)))):
                    H = tuple(L[i] + v[i, 3] for i in range(3)) + (v[3, 4],)
                    for z, d in triangle(dict(enumerate(H))):
                        powers = tuple(B[i] + v[i, 4] + z[i, 3] for i in range(2))
                        yield (), (8 + r,) + R + (a,), powers, Q(coeff) * Q(
                            y.numerator * d.numerator, y.denominator * d.denominator
                        )


def products():
    for L, R, (x, y), v in product_terms():
        if min(R) <= 0:
            assert R[0] == 8
            for a, b, w in tri(R[1:]):
                yield (), L, (x + a, y + b), w * v
        else:
            yield L, R, (x, y), v
    yield from negative()


def plane():
    tabs = defaultdict(Counter)
    counts = Counter()
    for L, R, (x, y), c in products():
        tabs[L][R, x, y] += c
        counts[len(L), R[0] if R else 0] += 1
    report("collected", len(tabs), sum(len(b) for b in tabs.values()), counts)
    total = star.ctx.constant(0)
    terms = 0
    for i, (k, row) in enumerate(sorted(tabs.items())):
        p, u, v, d = factors(k)
        inner = star.ctx.constant(0)
        for (R, x, y), c in row.items():
            if not c:
                continue
            b, g, j, e = factors(R)
            U = u + g + x
            V = v + j + y
            W = d + e
            assert U <= 7 and V <= 7 and W <= 19, (k, R, U, V, W)
            inner += c * b * ep.A ** (7 - U) * ep.B ** (7 - V) * ep.D ** (19 - W)
            terms += 1
        if inner:
            total += p * inner
        if i % 100 == 0:
            report("progress", i, terms, len(total))
    poly = total.compose(sy.A, sy.E, sy.U, sy.V, sy.T)
    rows = list(sy.m.rows(sy.restore(poly) * Q(-1, factorial(14)), (7, 7, 26)))
    with gzip.open("products.tmp", "wt", compresslevel=2) as f:
        json.dump(
            [
                dict(
                    tags=len(tabs),
                    terms=terms,
                    classes=sorted([*j, x] for j, x in counts.items()),
                ),
                rows,
            ],
            f,
            separators=(",", ":"),
        )
    Path("products.tmp").replace("products.plane.gz")
    report("solved", len(rows), sha256(json.dumps(rows).encode()).hexdigest())


if __name__ == "__main__":
    if not Path("bridges.json").exists():
        counts = prepare()
        Path("bridges.json").write_text(json.dumps(counts, indent=1) + "\n")
        report("bridges", sum(a[-1] for a in counts))
    if not Path("products.plane.gz").exists():
        plane()
