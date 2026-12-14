"""Classify all real panels by complementary ranks and real defects."""

import ctypes as ct
from collections import Counter
from itertools import combinations
import json, sys, subprocess, tempfile
from pathlib import Path

m = __import__("2026-12-13-raw-seven")
fields = __import__("2026-12-13-raw-fields")
K = m.read(m.root / "kernels.json")


def active(g):
    return any(map(m.Q, g["channels"].values()))


def level(g):
    return 0 if g["classification"][0] != "R" else int(g["classification"][1])


def arr(a):
    return (ct.c_int * len(a))(*a)


def dims(g, T):
    e = sum(g["original_edges"], [])
    s = sum(g["full_balanced_sources"], [])
    assert max(map(abs, s)) <= 1000
    a = arr([sum(1 << e for e in S) for S in T])
    w = arr([0] * len(T))
    lib.get_dimensions(arr(e), arr(s), a, len(T), w)
    return [int(q) + 10 * (len(z) - 7) for q, z in zip(w, T)]


def records(archive):
    forms = {}
    for rec in m.read(m.root.parent / "five-loop-twistor-sp" / "kernels.json"):
        forms[rec["index"]] = [[[q] for q in row] for row in rec["currents"]]
    for path in (m.root.parent / "five-loop-twistor-polynomial").glob("current_*.json"):
        r = m.read(path)
        forms[r["index"]] = [[[q] for q in row] for row in r["original_first_currents"]]
    for name in (
        ("first",)
        if archive
        else (
            "first",
            "wheels",
            "prior",
            "wheel_r14",
            "wheel_r24",
            "wheel_r25",
            "wheel_r35",
        )
    ):
        for r in m.read(m.root / "first" / (name + ".json")):
            forms[r["index"]] = r["all_currents"]
    if archive:
        for path in archive.glob("*/wheel.json"):
            r = m.read(path)
            forms[r["index"]] = r["all_currents"]
    ans = {}
    for g in K:
        if not active(g):
            continue
        i = g["index"]
        d = level(g)
        if i not in forms:
            print("missing", i, file=sys.stderr)
            continue
        j = []
        f = []
        k = [m.Q(g["channels"][str(l)]) for l in (0, 3, 5, 7)[: d + 1]]
        assert k[d]
        for row in forms[i]:
            assert len(row) == 3
            v = [list(map(m.Q, y)) for y in row]
            assert all(not any(y[d + 1 :]) for y in v)
            f.append(m.integer([x for y in v for x in y[: d + 1]]))
            if d:
                j.append(
                    m.integer([y[a] * k[d] - y[d] * k[a] for y in v for a in range(d)])
                )
        assert len(f) == 16
        for x in range(12):
            v = [
                (h, 1 if x == a else -1)
                for (a, b), h in zip(g["original_edges"], forms[i])
                if x in (a, b)
            ]
            for jj, w in enumerate(g["full_balanced_sources"][x]):
                for y in range(d + 1):
                    assert sum(s * m.Q(h[jj][y]) for h, s in v) == w * k[y], i
        ans[i] = j, f
    return ans


def span(N, d, T):
    args = arr([x % 2147483647 for row in N for x in row])
    masks = arr([sum(1 << j for j in S) for S in T])
    r = arr([0] * len(T))
    assert len(args) == 16 * d * 3
    lib.span(d, args, masks, len(T), r)
    return r


def drops(g, T, witnesses):
    i = g["index"]
    groups = [s for s, x in zip(T, dims(g, T)) if x // 10 == 4]
    if not groups:
        return []
    if i not in rows:
        print("need", i, file=sys.stderr)
        return []
    J, F = rows[i]
    X, _ = m.kernels(g)
    fam = {}
    for S in groups:
        key = tuple(m.primitive(m.Z([X[j] for j in S]).rref()[0].entries()))
        key = min(key, tuple(-x for x in key))
        fam.setdefault(key, []).append(S)
    bad = []
    for Ss in fam.values():
        v = m.proof(J, Ss[0], 3)
        if not v[2]:
            continue
        assert m.Z([J[e] for e in set.union(*(set(U) for U in Ss))]).rank() == 4
        witnesses.append([i, len(Ss), *v])
        bad.extend(Ss)
    return bad


def screening():
    witnesses = []
    T = list(combinations(range(16), 7))
    for g in K[::-1]:
        if not active(g):
            continue
        d = level(g)
        T = [
            s
            for s, x in zip(T, dims(g, T))
            if x // 10 >= [0, 3, 4, 4][d] and x // 10 + x % 10 >= min(4, d + 3)
        ]
    global before
    before = T
    assert len(T) == 7169

    for g in K:
        if active(g) and level(g) == 3:
            bad = set(drops(g, T, witnesses))
            T = [s for s in T if s not in bad]

    return T, witnesses


def common_basis(A, S, d):
    basis = []
    for j in S:
        if m.Z([A[k] for k in basis + [j]]).rank() > len(basis):
            basis.append(j)
    assert len(basis) == d + 1
    w = m.test([A[j] for j in basis], d, (17, 31))
    assert w is not None, (S, d)
    return [basis, *w]


def proof5(F, d, S, tag):
    if span(F, d, [S])[0] == (d + 2) * (d + 1) // 2:
        return
    assert d in (3, 4)
    v = common_basis(F, S, d)
    f = m.eliminant([F[j] for j in v[0]], d, v[1])
    assert v[1] == [17, 31]
    deg = fields.record(f, (*tag, tuple(v[0])))
    assert deg in ([6], [4, 6], [10])
    return [deg, *v]


def extra(J, F, S, g, h):
    v = common_basis(J, S, 3)
    assert not v[2]
    if h == 2:
        par = list(range(12))
        for j, (a, b) in enumerate(g["original_edges"]):
            if j not in S:
                l, r = par[a], par[b]
                par = [r if y == l else y for y in par]
        K = m.Z(
            [
                [
                    sum(x[j] for a, x in zip(par, g["full_balanced_sources"]) if a == k)
                    for j in range(3)
                ]
                for k in sorted(set(par))
            ]
        )
        A, r = K.nullspace()
        assert r == 1
        x = [p[0] for p in A.tolist()]
        B = m.Z(
            [
                [sum(x[k] * F[e][j + 4 * k] for k in range(3)) for j in range(4)]
                for e in S
            ]
        )
        assert B.rank() == 4
    return v


PANELS = [(0, 1, 6, 8, 9), (2, 3, 6, 7, 9, 10), (2, 6, 7, 8, 9, 10)]


def topology():
    A = list(combinations(range(16), 5))
    B = list(combinations(range(16), 6))
    C = list(combinations(range(16), 7))
    for g in K[::-1]:
        if not active(g):
            continue
        d = level(g)
        if d == 3:
            A = [S for S, x in zip(A, dims(g, A)) if x // 10 == 5]
        B = [
            S
            for S, x in zip(B, dims(g, B))
            if (d == 0 or x // 10 >= d + 2) and x // 10 + x % 10 >= min(d + 3, 5)
        ]
        C = [
            S
            for S, x in zip(C, dims(g, C))
            if (d == 0 or x // 10 >= d + 2) and x // 10 + x % 10 >= d + 3
        ]
    assert not A and B == PANELS[1:] and len(C) == 228, (len(A), len(B), len(C), B[:4])
    return C


def quotient_rank(g, J, supports, cols, cache, tests):
    ranks = list(span(J, level(g), supports))
    d = level(g)
    full = (d + 1) * (d + 2) // 2
    for S, rk in zip(supports, ranks):
        if rk == full:
            continue
        if d == 1:
            assert m.Z([J[j] for j in S]).rank() < 3
            tests.append([g["index"], S, "linear", 0, 0])
            continue
        assert d == 3, (g["index"], S, d, rk)
        red, _, n = m.Z([J[j] for j in S]).rref()
        assert n == 4
        key = tuple(m.primitive(red.entries()))
        key = min(key, tuple(-x for x in key))
        if key not in cache:
            w = proof5(J, d, S, (g["index"], "J", "D"))
            assert w[0] == [6]
            cache[key] = w
        assert m.Z([J[j] for j in list(S) + cache[key][1]]).rank() == 4
        tests.append([g["index"], S, "sextic", cache[key][3], cache[key][4]])
    cols.append([g["index"], m.digest(ranks)])


def with_bare(T):
    L = {}
    for n in (4, 5, 6, 7):
        c = list(combinations(range(16), n))
        for g in K[::-1]:
            if not active(g) or not level(g):
                continue
            c = [S for S, x in zip(c, dims(g, c)) if x // 10 >= [0, 3, 4, 4][level(g)]]
        assert len(c) == [0, 65, 1700, 7169][n - 4]
        L[n] = c
    assert L[7] == before
    # The earlier six-label test excludes all but these five already from quotient defects.
    six = L[6]
    Q = []
    for g in K:
        if active(g) and level(g) == 3 and g["index"] <= 506:
            defects = set(drops(g, six, Q))
            six = [S for S in six if S not in defects]
    assert len(six) == 5
    data = []
    tests = []
    for g in K:
        i = g["index"]
        if not level(g) or i not in rows:
            continue
        J, _ = rows[i]
        quotient_rank(g, J, L[5] + six + T, data, {}, tests)
    counts = Counter((len(t), kind, n) for i, t, kind, n, s in tests)
    print("with bare", counts, file=sys.stderr)
    out = {}
    for size, pool in [(5, L[5]), (6, six), (7, T)]:
        complex_ok = sorted(set(pool) - {t for i, t, kind, n, s in tests})
        real_ok = sorted(
            set(pool) - {t for i, t, kind, n, s in tests if kind == "linear" or n}
        )
        deg5 = sorted(set(pool) - {t for i, t, kind, n, s in tests if kind == "linear"})
        out[size] = dict(real=real_ok, algebraic=complex_ok)
        if size == 5:
            out[size]["panels"] = deg5
        print(size, len(deg5), len(real_ok), len(complex_ok), file=sys.stderr)
    out["exceptional"] = [z for z in tests if len(z[1]) > 5 or z[2] == "linear"]
    out["counts"] = [[list(k), v] for k, v in sorted(counts.items())]
    out["digest"] = m.digest([data, tests, Q])
    return out


def final(T):
    V = []
    tests = []
    proofs = []
    last = []
    counts = Counter()
    for g in K:
        i = g["index"]
        d = level(g)
        if i not in rows:
            continue
        J, F = rows[i]
        for r, S in enumerate(PANELS):
            w = proof5(F, d + 1, S, (i, "F", "ABC"[r]))
            if w:
                if r:
                    assert w[0] == [10]
                V.append([i, r, *w])
        full = (d + 2) * (d + 3) // 2
        rr = list(span(F, d + 1, T))
        ff = list(dims(g, T))
        left = []
        for s, x, n in zip(T, ff, rr):
            c, h = divmod(x, 10)
            if n == full:
                left.append(s)
                continue
            counts[d, x, n] += 1
            if c + h == d + 2:
                v = common_basis(F, s, d + 1)
                if not v[2]:
                    left.append(s)
                    q = m.eliminant([F[j] for j in v[0]], d + 1, v[1])
                    last.append((s, v, q, (i, "F", "E", tuple(v[0]))))
                proofs.append([i, s, "full", *v])
            else:
                assert d == 3 and c == 4 and h >= 2
                v = extra(J, F, s, g, h)
                q = m.eliminant([J[j] for j in v[0]], 3, v[1])
                last.append((s, v, q, (i, "J", "E", tuple(v[0]))))
                left.append(s)
                proofs.append([i, s, "quotient", *v])
        T = left
        tests.append([i, len(rr), len(T), m.digest(rr)])
    degrees = []
    for s, v, q, key in last:
        if s in T:
            degrees.append([s, key[0], fields.record(q, key)])
    print(counts, Counter((z[1], tuple(z[2]), z[5]) for z in V), file=sys.stderr)
    algebra = set(T) - {tuple(z[1]) for z in proofs}
    return dict(
        real=T,
        complex=sorted(algebra),
        proofs=proofs,
        tests=m.digest(tests),
        arithmetic=V,
        seven_fields=degrees,
    )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        obj = Path(tmp) / "enumerate.so"
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-fPIC",
                "-shared",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(obj),
            ],
            check=True,
        )
        lib = ct.CDLL(str(obj))
        rows = records(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
        assert len(rows) == 533
        al = topology()
        T, Q = screening()
        out = final(T)
        out["with_bare"] = with_bare(T)
        out["joint"] = fields.combined(rows)
        out.update(available=len(rows), before_full=len(T), screen=Q)
        assert out["complex"] == al
        print(json.dumps(out, indent=1))
