"""Marked four-loop heat integral for hard marks on three different edges.

Run the default checks before the large integration. --case 10a picks the
first derivative group of class 10, --case 10x its extra square variation.
Use --full for all polynomial products and both period coordinates.
"""

import argparse
import os
import subprocess
import sys
from array import array
from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise, product
from math import prod
from pathlib import Path
from random import Random
from struct import pack
from tempfile import TemporaryDirectory

import networkx as nx

here = Path(__file__).resolve().parent
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--full", action="store_true")
    mode.add_argument("--quick", action="store_true")
    mode.add_argument("--case")
    mode.add_argument("--sums", type=Path)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--sme", action="store_true", help="Apple M4 with 512-bit SME")
    args = parser.parse_args()
    if not __debug__ or args.threads < 1:
        raise ValueError("assertions and positive thread count required")
    sys.argv[:] = [sys.argv[0]]
sys.path.insert(0, str(here))
import soft_distinct as h

classes = tuple(h.marks) + (33,)
if __name__ == "__main__":
    h.marks[33] = (0, 1, 2)


def plan(i):
    if i == 33:
        return [((0, 6, 7), {}, True)]
    return h.plan(i)


def letters(i):
    return "a" if i == 33 else "abc"[: len(plan(i))] + "x"


def write(f, p):
    """Three fraction powers and eight independent length powers, all checked."""
    assert sys.byteorder == "little" and array("q").itemsize == 8
    count = sum(map(len, p.values()))
    f.write(pack("<Q", count))
    for (x, y, z), q in sorted(p.items()):
        assert all(0 <= b <= 15 for b in (x, y, z)) and max(q.degrees()) <= 15
        a = array("q")
        pref = (x << 32) + (y << 36) + (z << 40)
        for (i, j, k, l, m, n, o, r), v in q.terms():
            a.append(
                pref
                + int(i)
                + (int(j) << 4)
                + (int(k) << 8)
                + (int(l) << 12)
                + (int(m) << 16)
                + (int(n) << 20)
                + (int(o) << 24)
                + (int(r) << 28)
            )
            a.append(int(v))
        a.tofile(f)


def prepare(i, data, group, path):
    """Return a product of three integer polynomials to the moment calculation."""
    _, Z, C, Fv = data
    z = [h.blocks(i, p) for p in Z]
    groups = plan(i)
    if i == 33:
        assert not any(Fv)

    def multiply(js):
        w = {(0, 0, 0): h.sm.constant(1)}
        for j in sorted(js, key=lambda j: len(Z[j])):
            w = h.mul(w, z[j])
        return w

    if group < len(groups):
        selected, w, do = groups[group]
        left, right = h.build(i, z, Fv, C if do else None, selected, w)
        extra = {}
        for j in range(9):
            h.accumulate(extra, h.mul(z[j], z[j]))
    else:
        assert i != 33 and group == len(groups)
        order = sorted(range(9), key=lambda j: len(Z[j]))
        # Keep one area on the side with the derivative.
        pivot = order[0]
        left = multiply(order[1:7])
        extra = multiply(order[7:])
        rhs = {}
        for _, w, _ in groups:
            for v, wt in w.items():
                current = h.blocks(i, Fv[v])
                for k in current:
                    current[k] *= 2 * wt
                h.accumulate(rhs, h.mul(current, z[v]))
        right = h.mul(rhs, z[pivot])
        del rhs
    with path.open("wb") as f:
        for poly in [left, extra, right]:
            write(f, poly)


def oracle(i, T):
    """Integrate the three position variables without orthogonal polynomials."""
    K = h.ordering(i)
    times = [h.ring.constant(int(t)) for t in T]
    X = h.ring.gens()[9:]
    bare = [p.subs(dict(enumerate(T))) for p in h.get(i)]
    _, Z, C, Fv = h.obtain(i, times, X, bare)
    allz = prod(Z)
    S = sum(v * v for v in Z)

    def avg(p):
        return sum(
            F(int(c)) * prod(F(T[x] ** int(k), 1 + int(k)) for x, k in zip(K, raw[9:]))
            for raw, c in p.terms()
        )

    ans = []
    extra = 0
    for _, w, do in plan(i):
        x = allz * C if do else 0
        for v, k in w.items():
            x += k * Fv[v] * prod(Z[:v] + Z[v + 1 :])
            extra += k * Fv[v] * Z[v]
        ans.append(avg(x * S))
    if i != 33:
        ans.append(avg(2 * extra * allz))
    return ans


def points(i, g, output, count, den):
    K = h.ordering(i)
    pts = [h.sample(i, j) for j in range(2)]
    coords = [str(T[k]) for T in pts for k in K[:-1]]
    n, *values = map(
        int, subprocess.check_output([h.binary, "points", output, *coords]).split()
    )
    assert n == count and len(values) == 2
    for T, v in zip(pts, values, strict=True):
        assert F(v, den) == oracle(i, T)[g]


def marked_at(i, T, X):
    """Keep all nine differentiated vertices before orbit reduction."""
    rows = [F(int(p(*map(int, T + X)))) for p in h.get(i)]
    flag, Z, C, Fv = h.obtain(i, T, X, rows)
    S = sum(z * z for z in Z)
    allz = prod(Z)
    if i == 33:
        assert not any(Fv)
    return [
        -flag * y * prod(Z[:j] + Z[j + 1 :]) * (S + 2 * Z[j] ** 2)
        for j, y in enumerate(Fv)
    ] + [-flag * allz * C * S]


def check_sites(i):
    m = h.marks[i]
    T0 = [F(j) for j in (2, 5, 7, 11, 13, 17, 19, 23, 29)]
    X0 = list(map(F, (3, 7, 8)))
    for e in m:
        T0[e] += 8
    v = marked_at(i, T0, X0)
    for perm, moved, rev in h.maps(i):
        T = [F()] * 9
        X = [F()] * 3
        for j, k in enumerate(moved):
            T[k] = T0[j]
            if j in m:
                x = X0[m.index(j)]
                X[m.index(k)] = T0[j] - x if rev[j] else x
        w = marked_at(i, T, X)
        assert [w[perm[j]] for j in range(9)] + [w[-1]] == v
    edges = []
    t = []
    for j, (p, q) in enumerate(h.setup(i)[0]):
        if j in m:
            k = m.index(j)
            edges.extend(((p, 6 + k), (6 + k, q)))
            t.extend((int(T0[j] - X0[k]), int(X0[k])))
        else:
            edges.append((p, q))
            t.append(int(T0[j]))
    assert h.reduced(edges, t)[1] == sum(v)
    lengths = [2 * l for l in t]
    assert sum(h.at_split(edges, lengths, j, 2)[1] for j in range(12)) == 2**58 * sum(v)
    assert sum(len(s) for s in h.reps(i)[0]) == 9
    plan(i)


def controls(i, old, original):
    if i == 33:
        graph, edges, slots = old[i]
        assert slots == [(45, 9)] and h.aut(graph) == h.reps(i)[1] == 12
        sites = 0
        for j, (p, q) in enumerate(edges):
            split = nx.MultiGraph(edges[:j] + edges[j + 1 :] + [(p, 9), (9, q)])
            matches = {
                (k, iso[9])
                for k, g in enumerate(original)
                for iso in nx.isomorphism.MultiGraphMatcher(
                    split, g
                ).isomorphisms_iter()
            }
            if matches:
                assert matches == set(slots)
                sites += 1
        assert sites == 6 and F(sites, h.aut(graph)) == F(1, h.graphs[45]["aut"])
        n = len(slots)
    else:
        n = h.slots(i, old, original)
    assert h.direct_controls(i) == 36
    h.quadratic(i)
    count = h.strict(i, h.get(i))
    check_sites(i)
    flag = h.setup(i)[6]
    assert flag == (1 if i < 28 else -1)
    print(
        "checks",
        i,
        "slots",
        n,
        "automorphisms",
        h.reps(i)[1],
        "flag",
        flag,
        "bare supports",
        count,
        flush=True,
    )
    return n


def tiny(binary, root):
    """Check full signed output, late activation and zero residues."""
    rng = Random(250)

    def data(h, n, beta, scale):
        keys = list(product(range(3), range(2), range(2), range(2), range(2)))
        rng.shuffle(keys)
        return [
            (h + key + b, scale * rng.choice((-7, -5, -3, -1, 1, 4, 6, 11)))
            for k, key in enumerate(keys[:n])
            for i, b in enumerate(beta)
            if i <= k % len(beta)
        ]

    def exact(a, b, c):
        src = root / "tiny.in"
        dst = root / "tiny.out"
        with open(src, "wb") as f:
            for row in (a, b, c):
                f.write(pack("<Q", len(row)))
                f.writelines(
                    pack("<Qq", sum(n << (4 * i) for i, n in enumerate(key)), v)
                    for key, v in row
                )
        count, den = map(int, subprocess.check_output([binary, src, "2", dst]).split())
        ref = defaultdict(int)
        for (p, s), (q, t), (r, u) in product(a, b, c):
            v = [x + y + z for x, y, z in zip(p, q, r, strict=True)]
            d = prod(h + 1 for h in v[8:])
            assert den % d == 0
            ref[tuple(v[:8])] += s * t * u * (den // d)
        ref = {k: v for k, v in ref.items() if v}
        result = dst.read_bytes()
        assert len(result) == count * 24
        actual = {
            tuple(result[i : i + 8]): int.from_bytes(
                result[i + 8 : i + 24], "little", signed=True
            )
            for i in range(0, len(result), 24)
        }
        assert len(actual) == count and actual == ref
        print(
            "direct moment comparison",
            len(a) * len(b) * len(c),
            "terms",
            count,
            "nonzero",
            den,
            "denominator",
            flush=True,
        )
        return actual

    a = data(
        (2, 2, 2),
        24,
        [(0, 0, 0), (0, 0, 1), (1, 1, 1), (0, 1, 1), (2, 1, 2), (2, 2, 2)],
        65521,
    )
    a += data((1, 0, 0), 1, [(0, 0, 0)], 65521)
    b = data((1, 0, 1), 3, [(0, 0, 0), (1, 0, 0), (1, 0, 1)], 1)
    c = data(
        (2, 1, 1),
        36,
        [(2, 1, 1), (1, 1, 1), (0, 0, 0), (1, 1, 0), (1, 0, 0)],
        65497 * 702,
    )
    c += data((0, 0, 1), 2, [(0, 0, 1), (0, 0, 0)], 65497)
    assert all(v % (65521 * 65497) == 0 for v in exact(a, b, c).values())

    def high(n, j):
        return (n, n, n, j, 0, 0, 0, 0, n, n, n)

    big = exact(
        [(high(6, 0), 1000000), (high(6, 1), -1000000)],
        [(high(2, 0), 2000)],
        [(high(7, 0), 1000000000), (high(7, 1), 1500000000)],
    )
    assert min(big.values()) < -(1 << 105) and max(big.values()) > 1 << 105


def compile_workers(td):
    binary = td / "convolution"
    h.binary = td / "original"
    cmd = [os.environ.get("CXX", "c++"), "-std=c++20", "-O3", "-pthread"]
    original = cmd + ["-ftrapv", str(here / "soft_distinct.cpp")]
    if sys.platform == "darwin":
        original += ["-I/opt/homebrew/include", "-L/opt/homebrew/lib"]
    subprocess.run(original + ["-lgmpxx", "-lgmp", "-o", h.binary], check=True)
    if args.sme:
        cmd += ["-DUSE_SME", "-mcpu=apple-m4"]
    subprocess.run(cmd + [str(here / "marked_convolve.cpp"), "-o", binary], check=True)
    return binary


def sums(records, selected):
    values = []
    for i in selected:
        terms = [records.pop(str(i) + l) for l in letters(i)]
        scale = F(-h.setup(i)[6], 4 * h.reps(i)[1])
        total = tuple(scale * sum(channel) for channel in zip(*terms, strict=True))
        h.result("class " + str(i), total)
        values.append(total)
    assert not records
    if tuple(selected) == classes:
        h.result("ten classes", tuple(map(sum, zip(*values, strict=True))))


def recorded(path):
    terms = {}
    for line in path.read_text().splitlines():
        if not line.startswith("part "):
            continue
        row = line.split()
        assert len(row) == 12 and row[2:10:2] == [
            "monomials",
            "denominator",
            "point",
            "2",
        ]
        assert row[7:10] == ["checks", "2", "raw"]
        tag = row[1]
        assert tag not in terms and int(row[3]) > 0 and int(row[5]) > 0
        terms[tag] = tuple(F(x) / int(row[5]) for x in row[-2:])
    sums(terms, classes)


def run(td):
    binary = compile_workers(td)
    tiny(binary, td)
    if args.quick:
        return
    selected = [i for i in classes if not args.case or args.case.startswith(str(i))]
    if args.case and not any(
        args.case == str(i) or args.case in [str(i) + l for l in letters(i)]
        for i in selected
    ):
        parser.error("unknown class or group")
    original = [
        nx.MultiGraph([e for c in row["chains"] for e in pairwise(c)])
        for row in h.graphs
    ]
    old = h.census()
    slots = sum(controls(i, old, original) for i in selected)
    if not args.case:
        assert slots == 92
    print(
        "sites",
        12 * len(selected),
        "hard assignments",
        72 * len(selected),
        "slots",
        slots,
        flush=True,
    )
    if not (args.case or args.full):
        return
    inp = td / "terms"
    out = td / "powers"
    records = {}
    for i in selected:
        V = h.ring.gens()
        data = h.obtain(i, V[:9], V[9:], h.get(i))
        for j, l in enumerate(letters(i)):
            tag = str(i) + l
            if args.case not in (None, str(i), tag):
                continue
            prepare(i, data, j, inp)
            count, den = map(
                int,
                subprocess.check_output([binary, inp, str(args.threads), out]).split(),
            )
            assert count > 0 and out.stat().st_size == count * 24
            inp.unlink()
            points(i, j, out, count, den)
            K = h.ordering(i)
            offsets = tuple(1 + int(k in h.marks[i]) for k in range(9))
            with h.Collector(i >= 28, batch_limit=14500000, total=70) as coll:
                assert coll.add_file(out, K[:-1], offsets, K[-1]) == count
                pair = coll.integral()
            out.unlink()
            print(
                "part",
                tag,
                "monomials",
                count,
                "denominator",
                den,
                "point checks",
                2,
                "raw",
                *pair,
                flush=True,
            )
            records[tag] = tuple(F(str(x)) / den for x in pair)
        del data
    if args.case is None or args.case.isdigit():
        sums(records, selected)


if __name__ == "__main__":
    if args.sums:
        recorded(args.sums)
    else:
        with TemporaryDirectory() as tmp:
            run(Path(tmp))
