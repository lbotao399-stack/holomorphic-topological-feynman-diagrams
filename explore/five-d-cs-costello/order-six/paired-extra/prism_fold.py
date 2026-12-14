"""Recover signed bounds after both exact star eliminations on core 59."""

from collections import Counter
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
from fractions import Fraction
import json
from prism_bound import here, tables
from prism import Q, pi_bounds, ratio, splits
from prism_lower import face, angular, prism


def pick(a):
    n = a[0] + a[1] + a[14] - 15
    assert 1 <= n <= 3 and a[6] + a[7] + a[12] == 19 - n
    for (j, k, l), v in splits(n):
        for (p, r, h), u in splits(4 - n):
            z = {
                (1, 2): 2 * a[2] + 15 - 2 * a[14] + 2 * j,
                (1, 3): 2 * a[4] + 15 - 2 * a[0] + 2 * k,
                (2, 3): 2 * a[11] + 15 - 2 * a[1] + 2 * l,
                (2, 4): 2 * a[8] + 15 - 2 * a[12] + 2 * p,
                (2, 5): 2 * a[9] + 15 - 2 * a[6] + 2 * r,
                (4, 5): 2 * a[13] + 15 - 2 * a[7] + 2 * h,
                (1, 4): 2 * a[5],
                (3, 4): 2 * a[3],
                (3, 5): 2 * a[10],
            }

            W = Q(v * u)
            for e, i in zip(list(z)[:6], (2, 4, 11, 8, 9, 13)):
                W *= ratio([2 * a[i], z[e] - 2 * a[i]], [z[e]], 0)
            yield tuple(z.values()), Fraction(str(W))


def folded(T):
    out = {}
    for a, wt in sorted(T.items()):
        for z, f in pick(a):
            entry = out.setdefault(z, Counter())
            for k, value in wt.items():
                entry[k] += f * value
    return {z: w for z, w in out.items() if any(w.values())}


edges = [(1, 2), (1, 3), (2, 3), (2, 4), (2, 5), (4, 5), (1, 4), (3, 4), (3, 5)]


def good(row):
    z = dict(zip(edges, row, strict=True))
    D = {e: b for e, b in z.items() if 2 not in e}
    for i in [1, 3, 4, 5]:
        D[0, i] = 30 - sum(b for e, b in z.items() if i in e)
    if max(D.values()) >= 15 or list(D.values()).count(0) > 1:
        return None
    if min(D.values()) < 0:
        return None
    if D[1, 3] + D[1, 4] + D[3, 4] > 15 or D[0, 1] == 0:
        q = [0, 5, 2, 4, 3, 1]
        D = {tuple(sorted((q[i], q[j]))): b for (i, j), b in D.items()}
        if D[1, 3] + D[1, 4] + D[3, 4] > 15 or D[0, 1] == 0:
            return None
    return D, Fraction(str(ratio(list(row), [b for b in D.values() if b], 4)))


def certify(T, cap, table):
    old = json.loads((here / "prism_lower.json").read_text())
    remaining = {tuple(k) for k in old["remaining"]}
    assert remaining == set(T) - {tuple(row["powers"]) for row in old["terms"]}
    F = folded({a: T[a] for a in remaining})
    bad = {}
    exact = [[Fraction(x) for x in r] for r in old["total_value"]]
    counts = Counter()
    stats = []
    for row, wt in F.items():
        result = good(row)
        if not result:
            bad[row] = wt
            continue
        D, W = result
        for n, rim, hub, q in prism(D):
            meta, v = angular(rim, hub)
            stats.append(meta)
            counts[len(rim)] += 1
            for i, j in enumerate((2, 4, 6)):
                for k in range(2):
                    exact[i][k] += wt[j] * W * Fraction(str(q)) * v[k]
    combined = {}
    for row, wt in bad.items():
        combined.setdefault(canonical(row), Counter()).update(wt)
    bad = {z: w for z, w in combined.items() if any(w.values())}
    lines = [" ".join(str(k - 1) for e in edges for k in e), str(len(bad))]
    lines += [" ".join(map(str, row)) for row in bad]
    caps = subprocess.check_output(
        [cap, table], input="\n".join(lines) + "\n", text=True
    ).splitlines()
    l, u = pi_bounds()
    low, hi = Counter(), Counter()
    direct, upper_direct = Counter(), Counter()
    for wt, row in zip(bad.values(), caps, strict=True):
        m, k = map(int, row.split())
        bound = Fraction(m) * Fraction(2) ** k / l**3
        for s in range(201):
            contribution = (wt[2] + s * wt[4] + s * s * wt[6]) * bound
            direct[s] += min(0, contribution)
            upper_direct[s] += max(0, contribution)
        for j, p in wt.items():
            low[j] += min(p * bound, 0)
            hi[j] += max(p * bound, 0)
    out = []
    for (a, b), j in zip(exact, (2, 4, 6), strict=True):
        lower = a + min(b * l * l, b * u * u) + low[j]
        upper = a + max(b * l * l, b * u * u) + hi[j]
        out.append([lower * 10**40 // 1, -(-upper * 10**40 // 1)])
    lower_direct = {
        s: (
            val
            + sum(
                (a + min(b * l * l, b * u * u)) * s**i for i, (a, b) in enumerate(exact)
            )
        )
        * 10**40
        // 1
        for s, val in direct.items()
    }
    upper = {
        s: -(
            -(
                val
                + sum(
                    (a + max(b * l * l, b * u * u)) * s**i
                    for i, (a, b) in enumerate(exact)
                )
            )
            * 10**40
            // 1
        )
        for s, val in upper_direct.items()
    }
    plus = [s for s in direct if lower_direct[s] > 0]
    left = max(s for s in direct if s < min(plus) and upper[s] < 0)
    right = min(s for s in direct if s > max(plus) and upper[s] < 0)
    tests = [
        [s, lower_direct[s], upper[s]] for s in (left, min(plus), max(plus), right)
    ]
    assert out[0][1] < 0 and out[1][0] > 0 and out[2][1] < 0
    return dict(
        tests=tests,
        folded=len(F),
        bounded=len(bad),
        wheels=dict(counts),
        margin=min(m for m, p, o in stats),
        gap=max(p for m, p, o in stats),
        order=max(o for m, p, o in stats),
        exact=[list(map(str, r)) for r in exact],
        bounds=out,
    )


def canonical(row):
    def orbit():
        for i, j in ((1, 5), (5, 1)):
            for p in permutations((2, 3, 4)):
                perm = (0, i, *p, j)
                yield tuple(
                    row[edges.index(tuple(sorted((perm[a], perm[b]))))]
                    for a, b in edges
                )

    return min(orbit())


def run():
    with TemporaryDirectory() as tmp:
        f = Path(tmp)
        tables(f / "table")
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-DMESH_AFFINITY",
                "-DMESH_GEOMETRIC",
                str(here / "prism_fold.cpp"),
                "-o",
                str(f / "cap"),
            ],
            check=True,
        )
        return certify(face()[1], f / "cap", f / "table")


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
