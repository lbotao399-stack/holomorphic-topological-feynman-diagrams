"""Independent grounded original-graph polynomial tests for the two star poles."""

from pathlib import Path
from itertools import product
from collections import Counter
from hashlib import sha256
import subprocess, json, runpy, tempfile
from flint import nmod_mat

R = Path(__file__).resolve().parent
CIR = R.parents[1] / "explore/circuit-general"
cycles = runpy.run_path(str(R / "2026-12-13-universal-frame.py"))["cycles"]
rows = json.loads((CIR / "fiveloop/enum_d3.json").read_bytes())["bulk3"]
report = json.loads((CIR / "bulk3-angular/wagner/obstruction.json").read_bytes())
p = report["prime"]


def paths(E):
    out = []
    for i, (a, b) in enumerate(E):
        if a >= 8:
            continue
        edges = [i]
        while b >= 8:
            (k,) = [j for j, e in enumerate(E) if j != edges[-1] and b in e]
            edges.append(k)
            b = sum(E[k]) - b
        if a < b:
            out.append((a, b, edges))
    assert sorted(i for _, _, e in out for i in e) == list(range(16))
    return out


def rule(P):
    r = 347268904
    nodes = [
        (u * pow(2, -1, p) % p, w * pow(18, -1, p) % p)
        for u, w in ((1 + r, 5), (1, 8), (1 - r, 5))
    ]
    assert all(
        sum(pow(x, k, p) * w for x, w in nodes) % p == pow(k + 1, -1, p)
        for k in range(6)
    )
    out = []
    for grid in product(nodes, repeat=4):
        it = iter(grid)
        v = [0] * 16
        w = 1
        for _, _, chain in P:
            s = 1
            for e in reversed(chain[1:]):
                u, q = next(it)
                v[e] = s * u % p
                w = w * q * s % p
                s = (s - v[e]) % p
            v[chain[0]] = s
        out.append((w, *v))
    return out


def data():
    rowsout = []
    tests = []

    def emit(*args):
        rowsout.append(" ".join(map(str, args)))

    emit(len(report["cases"]))
    for row in report["cases"]:
        i = row["index"]
        E = rows[i]["edges"]
        P = paths(E)
        C = cycles(E)[1]
        shares = rule(P)
        emit(2 * (8 - len(row["centers"])), len(shares))
        for k, (a, b) in enumerate(E):
            emit(a, b, next(j for j, (_, _, e) in enumerate(P) if k in e))
        for r in C.tolist():
            emit(*r)
        for t in shares:
            emit(*t)
        for u, (n, d, m, x, c) in enumerate(row["stars"]):
            if not n:
                continue
            arms = [j for j, (a, b, _) in enumerate(P) if u in (a, b)]
            assert n == sum(len(P[j][2]) - 1 for j in arms)
            T = [j * j + 7 for j in range(12)]
            A = [0] * 12
            for j, h, q in zip(arms, (3, -4, -12), (0, 1, 3)):
                A[j] = h
                T[j] = q
            emit(*A, *T)
            tests.append((i, u, 0, d, m, x))
            j, t, constant, r, y = c
            T[j] = t
            for arm, q in zip(arms, (1, 3, 7)):
                A[arm] = q
                T[arm] = 0
            assert j not in arms and t and constant
            CC = [[int(C[h, path[0]]) for _, _, path in P] for h in range(5)]

            def U(a, b, increment=0):
                lengths = T.copy()
                lengths[arms[0]] = a
                lengths[arms[1]] = b
                lengths[j] = (lengths[j] + increment) % p
                return int(
                    nmod_mat(
                        [
                            [
                                sum(d * f * t for d, f, t in zip(row, col, lengths)) % p
                                for row in CC
                            ]
                            for col in CC
                        ],
                        p,
                    ).det()
                )

            def mixed(increment):
                return (
                    U(1, 1, increment)
                    - U(1, 0, increment)
                    - U(0, 1, increment)
                    + U(0, 0, increment)
                ) % p

            assert U(0, 0) == constant and not mixed(0) and mixed(1)
            emit(*T, *A)
            tests.append((i, u, 1, r + 5 - n, r, y))
    return "\n".join(rowsout) + "\n", tests


if __name__ == "__main__":
    source, tests = data()
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "check"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(exe),
            ],
            check=True,
        )
        result = subprocess.run(
            [exe], input=source, text=True, capture_output=True, check=True
        ).stdout
    V = nmod_mat([[pow(z, k, p) for k in range(25)] for z in range(5, 30)], p).inv()
    orders = [Counter(), Counter()]
    pref = {}
    num = []
    for line, (i, u, typ, d, m, x) in zip(result.splitlines(), tests, strict=True):
        coeff = (V * nmod_mat([[int(a)] for a in line.split()], p)).tolist()
        vals = [j for j, (v,) in enumerate(coeff) if v]
        assert d == (max(vals) if typ else min(vals)), (i, u, typ, d, vals)
        w = int(coeff[d][0])
        b = w * pow(x, -1, p) % p
        assert pref.setdefault(i, b) == b
        orders[typ][m] += 1
        num.append([i, u, typ, d, m, w])
    print(
        json.dumps(
            dict(
                prime=p,
                profiles=orders,
                settings=len(num) * 25 * 81,
                scales=Counter(pref.values()),
                digest=sha256(json.dumps(num).encode()).hexdigest(),
            ),
            sort_keys=True,
            indent=1,
        )
    )
