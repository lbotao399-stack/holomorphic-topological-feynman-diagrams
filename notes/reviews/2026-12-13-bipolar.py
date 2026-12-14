"""Independent current boxes by integer dilates and exact support certificates."""

from fractions import Fraction as F
from pathlib import Path
import json, subprocess, tempfile
from collections import defaultdict, Counter
from hashlib import sha256
import sys
from math import lcm, gcd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1] / "explore/five-d-cs-costello/order-six"


def load(path):
    return json.loads((ROOT / path).read_bytes())


def markings(g, w, r):
    edges = []
    slots = []
    active = 10
    for chain in g["chains"]:
        u = chain[0]
        for mark in chain[1:-1]:
            if w[mark - 10] // 2 == r:
                edges.append((u, active))
                u = active
                active += 1
            else:
                slots.append(len(edges))
        edges.append((u, chain[-1]))
    assert len(edges) == 17 and active == 12 and len(slots) == 2
    return tuple(edges), slots


def measure(pending, cert):
    graphs = load("census/graphs_10.json")
    jobs = defaultdict(list)
    for k, (i, w, _) in enumerate(pending):
        for r in (0, 1):
            edges, other = markings(graphs[i], w, r)
            jobs[edges].append((k, r, other))
    s = []
    for edges, cases in jobs.items():
        s.extend(
            [str(len(cases))]
            + [f"{a} {b}" for a, b in edges]
            + [f"{a} {b}" for _, _, (a, b) in cases]
        )
    with tempfile.TemporaryDirectory() as d:
        exe = Path(d) / "vol"
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(exe),
            ],
            check=True,
        )
        data = subprocess.check_output([str(exe)], input="\n".join(s), text=True)
    N = 0
    box = [[None, None] for _ in pending]
    for cases, line in zip(jobs.values(), data.splitlines(), strict=True):
        count, vol, *bins = map(int, line.split())
        N += count
        assert len(bins) == 3 * len(cases)
        for j, (k, r, _) in enumerate(cases):
            box[k][r] = bins[3 * j : 3 * j + 3]
            assert sum(box[k][r]) == vol
    digest = sha256()
    counts = Counter()
    volumes = []
    for (i, w, _), (a, b) in zip(pending, box, strict=True):
        digest.update((json.dumps([i, w, a, b], separators=(",", ":")) + "\n").encode())
        raw = sum(a) * sum(b)
        drop = a[1] * b[2] + a[2] * b[1]
        counts["product"] += raw
        counts["excluded"] += drop
        counts["improved"] += int(drop > 0)
        volumes.append(F(raw - drop, 720**2))
    assert counts == cert["counts"] and digest.hexdigest() == cert["digest"]
    return volumes, dict(
        systems=len(jobs),
        orientations=N,
        dilates=7 * N,
        counts=counts,
        digest=digest.hexdigest(),
    )


def estimates():
    def arc(q, n):
        return sum(F((-1) ** k, (2 * k + 1) * q ** (2 * k + 1)) for k in range(n))

    pi = [16 * arc(5, 16) - 4 * arc(239, 17), 16 * arc(5, 17) - 4 * arc(239, 16)]
    beta = lambda d, n: sum(F((-1) ** k, (2 * k + 1) ** d) for k in range(n))
    # Euler's convergent series for log(2).
    l = sum(F(1, i * 2**i) for i in range(1, 101))
    z = sum(F(1, i**3) for i in range(1, 257))
    return [
        (F(1), F(1)),
        [x * x for x in pi],
        [x**4 for x in pi],
        [
            z - 2 * pi[1] ** 2 * (l + F(1, 2**100)) / 21,
            z + F(1, 2 * 256**2) - 2 * pi[0] ** 2 * l / 21,
        ],
        [4 * beta(4, n) + beta(2, n) * p * p / 6 for n, p in zip((256, 257), pi)],
    ]


def weights(pending, volumes, cert):
    sys.path.insert(0, str(ROOT / "paired-extra"))
    import shift

    _, out, _ = shift.merge()
    rank = [0, 3, 5, 6, 2, 4]
    W = []
    for (i, w, line), v in zip(pending, volumes):
        r = out[i, shift.mode(w)]
        assert {k: F(z) for k, z in line} == {
            j: x for j, x in r.items() if j % 2 == 0 and x
        }
        W.append(([F(r.get(k, 0)) for k in rank], v))
    W.append(([0, 0, 0, 1, 0, 0], (F(1, 696) + F(1, 829)) / 2))
    residual = json.loads((HERE / "2026-12-13-cartan-shift.json").read_bytes())[
        "residual"
    ]
    A = [[-F(residual[j][k]) for k in (0, 1, 2, 3, 5)] for j in (0, 7, 15, 19, 3, 11)]
    A[3][0] += (F(1, 696) - F(1, 829)) / 2
    assert [list(map(str, r)) for r in A] == cert["constant_rows"]
    return W, A


def dual(W, A, h, ans):
    import sympy as sp

    p = list(map(F, ans["shift"]))
    radius = F(0)
    Q = [F(0)] * 4
    active = Counter()
    for w, v in W:
        diff = w[h] + sum(a * b for a, b in zip(w, p))
        radius += v * abs(diff)
        if diff:
            for i in range(4):
                Q[i] += w[i] * v * (1 if diff > 0 else -1)
        elif any(w[:4]) and v:
            den = lcm(*(F(x).denominator for x in w[:4]))
            q = [int(den * x) for x in w[:4]]
            g = gcd(*q)
            if next(x for x in q if x) < 0:
                g = -g
            active[tuple(x // g for x in q)] += v * F(abs(g), den)
    assert radius == F(ans["radius"])
    assert [[list(t), str(active[t])] for t in sorted(active)] == ans["active"]
    T = sp.Matrix(sorted(active)).T
    piv = ans["piv"]
    B = T[:, piv]
    var = [i for i in range(T.cols) if i not in piv]
    rhs = sp.Matrix(Q) + T[:, var] * sp.Matrix(list(map(F, ans["dual_free"])))
    assert -B * sp.Matrix(list(map(F, ans["dual_basic"]))) == rhs
    basis = estimates()

    def bounds(co):
        return [
            sum(F(s) * v[b if s >= 0 else 1 - b] for s, v in zip(co, basis))
            for b in (0, 1)
        ]

    fix = -B.inv() * sp.Matrix(A[:4])
    slack = []
    for sign in (-1, 1):
        for k, j in enumerate(piv):
            move = sign * F(ans["dual_basic"][k])
            low, hi = bounds(list(fix.row(k)))
            slack.append(
                active[sorted(active)[j]] - max(abs(move + low), abs(move + hi))
            )
    for k, j in enumerate(var):
        slack.append(active[sorted(active)[j]] - abs(F(ans["dual_free"][k])))
    assert min(slack) > F(1, 1000)
    center = [x + sum(y * z for y, z in zip(p, co)) for x, co in zip(A[h], zip(*A))]
    assert center == list(map(F, ans["center"]))
    l, u = bounds(center)
    limits = [(l - radius) * 1000 // 1, -((-(u + radius)) * 1000 // 1)]
    assert limits == ans["limits_milli"]
    return dict(
        radius=str(radius), limits=limits, slack_floor_micro=min(slack) * 10**6 // 1
    )


def main():
    pending = [
        json.loads(s) for s in (ROOT / "paired/pending.jsonl").read_text().splitlines()
    ]
    cert = load("paired-extra/bipolar.json")
    volumes, out = measure(pending, cert)
    W, A = weights(pending, volumes, cert)
    out["dual"] = [dual(W, A, h, cert["answers"][str(2 * h - 6)]) for h in (4, 5)]
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
