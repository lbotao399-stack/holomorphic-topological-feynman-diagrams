"""Marked four-loop soft integrals in the nine distinct-edge classes.

One nonsoft vertex area is cubed and the nine choices are summed. The
numerator gains the factor sum_u Z_u^2 and, on the differentiated vertex v,
the additional 2 Z_v^2. The pole moves from 31/2 to 35/2.

--case TAG runs one part (e.g. 32a), --controls runs the pointwise marked
controls only, --unmarked repeats the original receipt for a part through the
same chunked streaming path.
"""

import argparse
import os
import subprocess
import sys
import threading
from collections import defaultdict
from fractions import Fraction as F
from math import factorial, gcd, lcm, prod
from pathlib import Path
from struct import pack
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
action = parser.add_mutually_exclusive_group(required=True)
action.add_argument("--case", metavar="TAG")
action.add_argument("--controls", action="store_true")
parser.add_argument("--unmarked", action="store_true")
parser.add_argument("--threads", type=int, default=3)
parser.add_argument("--chunk", type=int, default=30_000_000)
parser.add_argument("--root", type=Path, default=here.parents[4])
parser.add_argument("--binary", type=Path)
args = parser.parse_args()
if not __debug__:
    raise RuntimeError("replay requires assertions")
sys.argv[:] = [sys.argv[0], str(args.root)]
sys.path.insert(0, str(here))

import soft_distinct as sd  # noqa: E402
from angular import Collector  # noqa: E402
from soft_sites import reduced  # noqa: E402
import soft_pairchart as pc  # noqa: E402

PRIME = (1 << 61) - 1
start = monotonic()


def impl(i):
    return pc if i in pc.PAIRS else sd


def log(*a):
    print(f"[{monotonic() - start:9.1f}]", *a, file=sys.stderr, flush=True)


def square(P):
    return sd.mul(P, P)


def mark_blocks(Zb):
    mark = {}
    for z in Zb:
        sd.accumulate(mark, square(z))
    return mark


# Six further classes with three hard marks on distinct core edges, treated
# earlier by soft_prism.py and soft_common.py. The same chart applies.
EXTRA = (20, 22, 23, 24, 27, 33)


def extend():
    old = sd.census()
    from itertools import combinations

    for i in EXTRA:
        core = sd.graphs[32 if i < 28 else 42]["chains"]
        E = [(p[0], p[-1]) for p in core]
        found = None
        for m in combinations(range(9), 3):
            H = [
                q
                for j, (x, y) in enumerate(E)
                for q in sd.pairwise([x, 6 + m.index(j), y] if j in m else [x, y])
            ]
            if sd.nx.is_isomorphic(sd.nx.MultiGraph(H), old[i][0]):
                found = m
                break
        assert found is not None
        sd.marks[i] = found
        ro, _ = sd.reps(i)
        reps = [r[0] for r in ro]
        rows = []
        for k in range(0, len(reps), 3):
            sel = reps[k : k + 3]
            pad = [v for v in range(9) if v not in sel]
            group = tuple(sorted(sel + pad[: 3 - len(sel)]))
            rows.append((group, sel))
        sd.groups[i] = rows


extend()


def extra_slots(i, old, original):
    """Slots of an added class; insertions outside the census are counted."""
    m = sd.marks[i]
    core = sd.graphs[32 if i < 28 else 42]["chains"]
    E = [(p[0], p[-1]) for p in core]
    H = [
        q
        for j, (x, y) in enumerate(E)
        for q in sd.pairwise([x, 6 + m.index(j), y] if j in m else [x, y])
    ]
    G = sd.nx.MultiGraph(H)
    assert sd.nx.is_isomorphic(G, old[i][0])
    assert sd.aut(G) == sd.reps(i)[1]
    positions = set()
    outside = 0
    weight = F()
    for j, (x, y) in enumerate(H):
        K = sd.nx.MultiGraph(H[:j] + H[j + 1 :] + [(x, 9), (9, y)])
        hit = False
        for k, g in enumerate(original):
            for phi in sd.nx.isomorphism.MultiGraphMatcher(K, g).isomorphisms_iter():
                positions.add((k, phi[9]))
                hit = True
        outside += not hit
    assert sorted(positions) == sorted(old[i][2])
    weight = sum(F(1, sd.graphs[k]["aut"]) for k, v in positions)
    return len(positions), outside, weight, F(12, sd.aut(G))


# ---------------------------------------------------------------- controls


def marked_physical(i, rows, T, X):
    r = [F(int(p(*map(int, T + X)))) for p in rows]
    flag, Z, col, Fv = sd.obtain(i, T, X, r)
    mark = sum(z * z for z in Z)
    out = [
        -flag * y * (mark + 2 * Z[k] ** 2) * prod(Z[:k] + Z[k + 1 :])
        for k, y in enumerate(Fv)
    ]
    return out + [-flag * col * mark * prod(Z)]


def marked_compare(i):
    """Marked analogue of soft_distinct.compare: symmetry and the site sum."""
    m = sd.marks[i]
    rows = sd.get(i)
    T0 = [F(j) for j in [2, 5, 7, 11, 13, 17, 19, 23, 29]]
    X0 = [F(3), F(7), F(8)]
    for h in m:
        T0[h] += 8
    x0 = marked_physical(i, rows, T0, X0)
    assert all(x0) if i not in EXTRA else any(x0)
    n = 0
    for perm, moved, rev in sd.maps(i):
        T = [F()] * 9
        X = [F()] * 3
        for j, k in enumerate(moved):
            T[k] = T0[j]
            if j in m:
                u = X0[m.index(j)]
                X[m.index(k)] = T0[j] - u if rev[j] else u
        x = marked_physical(i, rows, T, X)
        assert [x[perm[j]] for j in range(9)] + [x[9]] == x0
        n += 1
    t = []
    for k, h in enumerate(T0):
        if k in m:
            t.extend([int(h - X0[m.index(k)]), int(X0[m.index(k)])])
        else:
            t.append(int(h))
    edges = sd.graphs[32 if i < 28 else 42]["chains"]
    J = [
        a
        for j, c in enumerate(edges)
        for a in sd.pairwise([c[0], 6 + m.index(j), c[-1]] if j in m else [c[0], c[-1]])
    ]
    unmarked, marked = reduced(J, t)[:2]
    assert sd.reference(i, t) == unmarked
    assert marked == sum(x0) and marked
    return n


def marked_oracle(i, T, variants):
    """Integrate the three positions of each variant at fixed lengths."""
    M = impl(i)
    K = M.ordering(i)
    times = [sd.ring.constant(int(t)) for t in T]
    X = sd.ring.gens()[9:]
    bare = [p.subs(dict(enumerate(T))) for p in M.get(i)]
    flag, Z, C, Fv = M.obtain(i, times, X, bare)
    mark = sum(z * z for z in Z) if not args.unmarked else sd.ring.constant(1)
    values = []
    for kind, j, w in variants:
        if kind == "C":
            ans = C * mark * prod(Z)
        else:
            extra = 2 * Z[j] ** 2 if not args.unmarked else 0
            ans = w * Fv[j] * (mark + extra) * prod(Z[:j] + Z[j + 1 :])
        out = F()
        for raw, c in ans.terms():
            if M is pc:
                out += int(c) * pc.oracle_integral(i, T, raw)
            else:
                out += int(c) * prod(F(T[x] ** int(k), int(k) + 1) for k, x in zip(raw[9:], K))
        values.append(out)
    return values, flag


# ------------------------------------------------------- Legendre transform


def legendre_rows(nmax, hmax):
    L = []
    for h in range(hmax + 1):
        row = [sd.metric(j, h) for j in range(nmax + 1)]
        d = lcm(*(v.denominator for v in row))
        L.append((d, [int(v * d) for v in row]))
    return L


def transform(P, nmax, hmax):
    """Shifted Legendre moments along the three fractions, h <= hmax."""
    for axis in range(3):
        L = legendre_rows(nmax[axis], hmax[axis])
        groups = defaultdict(dict)
        for k, v in P.items():
            groups[k[:axis] + k[axis + 1 :]][k[axis]] = v
        P.clear()
        while groups:
            key, row = groups.popitem()
            for h in range(min(max(row), hmax[axis]) + 1):
                z = sd.sm.constant(0)
                for d, v in row.items():
                    c = L[h][1][d]
                    if c:
                        z.iadd(v * c)
                if z:
                    P[key[:axis] + (h,) + key[axis:]] = z
            del row
    return P


def denominators(nmax, hmax):
    return [[d for d, _ in legendre_rows(n, h)] for n, h in zip(nmax, hmax)]


# --------------------------------------------------------------- streaming

SHIFTS = np.array([5 * j for j in range(8)], dtype=np.uint64)


def encode(p):
    """Records (key, value) with five bits per power; absolute sum and peak."""
    e = np.array(p.monoms(), dtype=np.uint64)
    assert e.ndim == 2 and e.shape[1] == 8 and int(e.max()) < 32
    keys = (e << SHIFTS).sum(axis=1, dtype=np.uint64)
    cs = p.coeffs()
    peak = max(abs(int(c)) for c in cs)
    assert peak < 2**62
    vals = np.array([int(c) for c in cs], dtype=np.int64)
    rec = np.empty((len(cs), 2), dtype=np.uint64)
    rec[:, 0] = keys
    rec[:, 1] = vals.view(np.uint64)
    # The native reader requires records grouped by the three leading powers,
    # which FLINT's lexicographic order already guarantees.
    rows = keys & np.uint64(32767)
    change = np.flatnonzero(np.diff(rows.astype(np.int64))) + 1
    assert len(np.unique(rows)) == len(change) + 1
    return rec.tobytes(), len(cs), int(np.abs(vals).sum()), peak


def run_native(segments, points, den, pair=False, partial=False):
    flags = ("p" if pair else "") + ("s" if partial else "")
    cmd = [str(args.binary), f"{args.threads}{flags}", str(den)]
    cmd += [str(c) for t in points for c in t]
    proc = subprocess.Popen(
        cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    )
    err = []

    def writer():
        try:
            for s in segments:
                proc.stdin.write(s)
        finally:
            proc.stdin.close()

    def reader():
        err.append(proc.stderr.read())

    tw = threading.Thread(target=writer)
    te = threading.Thread(target=reader)
    tw.start()
    te.start()
    return proc, tw, te, err


def stream_blocks(proc):
    def blocks(n, w):
        size = (n + w) * 65536
        while buf := proc.stdout.read(size):
            yield buf

    return blocks


# -------------------------------------------------------------- one part


def split_rows(P):
    """Split a block polynomial by its two leading powers."""
    out = defaultdict(dict)
    for beta, p in P.items():
        if p.is_zero():
            continue
        ms = p.monoms()
        cs = p.coeffs()
        by = defaultdict(dict)
        for e, c in zip(ms, cs):
            by[e[0], e[1]][e] = c
        for r, d in by.items():
            out[r][beta] = sd.sm.from_dict(d)
    return out


def row_product(A, B, n):
    """Sum over a+b=n of the block products of two row-split polynomials."""
    acc = {}
    for a, Pa in A.items():
        b = (n[0] - a[0], n[1] - a[1])
        if b in B:
            sd.accumulate(acc, sd.mul(Pa, B[b]))
    return {k: v for k, v in acc.items() if not v.is_zero()}


def part(i, tag, group, weights, do, Z, C, Fv):
    t0 = monotonic()
    marked = not args.unmarked
    M = impl(i)
    flag = M.setup(i)[6]
    left = M.build(i, Z, Fv, None, group, {})[0]
    smallfirst = sorted(group, key=lambda j: len(Z[j]))
    variants = []
    rights = []
    if all(Fv[j] == 0 for j in weights) and (not do or C == 0):
        print("part", tag, "vanishes identically", flush=True)
        return (F(0), F(0))
    for j in smallfirst:
        if not weights.get(j) or Fv[j] == 0:
            continue
        cur = M.blocks(i, Fv[j])
        for x in cur:
            cur[x] *= weights[j]
        for y in smallfirst:
            if y != j:
                cur = sd.mul(cur, Z[y])
        variants.append(("v", j, weights[j]))
        rights.append(cur)
    if do and not C == 0:
        cur = M.blocks(i, C)
        for y in smallfirst:
            cur = sd.mul(cur, Z[y])
        variants.append(("C", None, 1))
        rights.append(cur)
    one = {(0, 0, 0): sd.sm.constant(1)}
    mark = mark_blocks(Z) if marked else one
    factors = []
    for kind, j, _ in variants:
        if kind == "v" and marked:
            G = {k: v + 0 for k, v in mark.items()}
            for k, v in square(Z[j]).items():
                G[k] = G[k] + 2 * v if k in G else 2 * v
            factors.append(G)
        else:
            factors.append(mark)
    # Fixed transform ranges for every chunk of a variant.
    pdeg = [max(k[a] for k in left) + max(k[a] for f in factors for k in f) for a in range(3)]
    qdeg = [[max(k[a] for k in R) for a in range(3)] for R in rights]
    hmax = [[min(pdeg[a], q[a]) for a in range(3)] for q in qdeg]
    weights_v = []
    for v, R in enumerate(rights):
        transform(R, qdeg[v], hmax[v])
        Dp = denominators(pdeg, hmax[v])
        Dq = denominators(qdeg[v], hmax[v])
        D = [
            [F(2 * h + 1, a * b) for h, (a, b) in enumerate(zip(Dp[x], Dq[x]))]
            for x in range(3)
        ]
        weights_v.append({k: prod(D[x][k[x]] for x in range(3)) for k in R})
    den = lcm(*(w.denominator for wv in weights_v for w in wv.values()))
    assert 0 < den < 2**127
    qbytes = []
    for v, R in enumerate(rights):
        enc = {}
        for k, p in R.items():
            enc[k] = encode(p)
        qbytes.append(enc)
        R.clear()
    del rights
    log(tag, "variants", len(variants), "right encoded", sum(e[1] for q in qbytes for e in q.values()))
    A = split_rows(left)
    del left
    Bs = [split_rows(f) for f in factors]
    rows_out = sorted({(a[0] + b[0], a[1] + b[1]) for a in A for Bf in Bs for b in Bf})
    K = M.ordering(i)
    points = [M.sample(i, j) for j in range(2)]
    coords = [[T[k] for k in K[:-1]] for T in points]
    offsets = tuple(1 + M.marks[i].count(k) for k in range(9))
    residues = [0, 0]
    records = 0
    work = 0
    chunks = 0

    def subrows(row):
        """Split one row of every variant by the third leading power."""
        out = defaultdict(lambda: [dict() for _ in variants])
        for v, Pv in enumerate(row):
            for beta, p in Pv.items():
                by = defaultdict(dict)
                for e, c in zip(p.monoms(), p.coeffs()):
                    by[e[2]][e] = c
                for r, d in by.items():
                    out[r][v][beta] = sd.sm.from_dict(d)
        return [out[r] for r in sorted(out)]

    LIMIT = 2 ** int(os.environ.get("SOFT_MARKED_BITS", 127))
    halved = [False]

    def segment(p, w, q, out):
        """Encode one product, halving the left polynomial while too large."""
        pb, pn, pa, pp = encode(p)
        qb, qn, qa, qp = q
        b = min(pa * qp, qa * pp) * w
        if b >= LIMIT:
            assert len(p) > 1, "single product exceeds the 128-bit bound"
            halved[0] = True
            terms = list(zip(p.monoms(), p.coeffs()))
            h = len(terms) // 2
            for half in (terms[:h], terms[h:]):
                segment(sd.sm.from_dict(dict(half)), w, q, out)
            return
        out.append((b, int(w).to_bytes(16, "little") + pack("<qq", pn, qn), pb, qb))

    def native(segs, collector, partial=False):
        nonlocal residues, records, work, chunks
        bound = sum(s[0] for s in segs)
        assert bound < LIMIT
        data = [pack("<q", len(segs))]
        for _, hdr, pb, qb in segs:
            data.extend((hdr, pb, qb))
        proc, tw, te, err = run_native(data, coords, den, M is pc, partial)
        got = collector._collect(stream_blocks(proc), K[:-1], offsets, K[-1], 1, 16)
        tw.join()
        te.join()
        assert proc.wait() == 0, err[0].decode()
        n, todo, *res = map(int, err[0].split())
        assert n == got
        records += n
        work += todo
        chunks += 1
        residues = [(a + b) % PRIME for a, b in zip(residues, res)]
        log(tag, "chunk", chunks, "pairs", len(segs), "records", n, "products", todo,
            "bound bits", bound.bit_length())

    def process(rows, collector, depth=0):
        merged = [dict() for _ in variants]
        for row in rows:
            for v, Pv in enumerate(row):
                for k, p in Pv.items():
                    if k in merged[v]:
                        merged[v][k] = merged[v][k] + p
                    else:
                        merged[v][k] = p + 0
        segs = []
        halved[0] = False
        for v, Pv in enumerate(merged):
            transform(Pv, pdeg, hmax[v])
            for k, p in Pv.items():
                if k not in qbytes[v]:
                    continue
                w = weights_v[v][k] * den
                assert w.denominator == 1 and 0 < w.numerator < LIMIT
                segment(p, int(w), qbytes[v][k], segs)
        del merged
        bound = sum(s[0] for s in segs)
        if bound >= LIMIT:
            log(tag, "split", depth, "rows", len(rows), "bound bits", bound.bit_length())
            if len(rows) > 1:
                del segs
                h = len(rows) // 2
                process(rows[:h], collector, depth + 1)
                process(rows[h:], collector, depth + 1)
                return
            parts = subrows(rows[0])
            if len(parts) > 1:
                del segs
                for r in parts:
                    process([r], collector, depth + 1)
                return
            # One row with one third power: pack the products into batches.
            batch, total = [], 0
            for s in sorted(segs, key=lambda s: -s[0]):
                if batch and total + s[0] >= LIMIT:
                    native(batch, collector, True)
                    batch, total = [], 0
                batch.append(s)
                total += s[0]
            if batch:
                native(batch, collector, True)
            return
        if segs:
            native(segs, collector, halved[0])

    pending = []
    size = 0
    with Collector(i >= 28, batch_limit=4_000_000, total=62 if args.unmarked else 70) as collector:
        for done, n in enumerate(rows_out, 1):
            row = [row_product(A, Bf, n) for Bf in Bs]
            pending.append(row)
            size += sum(len(p) for Pv in row for p in Pv.values())
            if size >= args.chunk:
                process(pending, collector)
                log(tag, "rows", done, "of", len(rows_out))
                pending = []
                size = 0
        if pending:
            process(pending, collector)
        pending = []
        pair = collector.integral()
    refs = [marked_oracle(i, T, variants) for T in points]
    for (vals, fl), res in zip(refs, residues):
        assert fl == flag
        total = sum(vals) * den
        assert total.denominator == 1
        assert int(total) % PRIME == res, (tag, int(total) % PRIME, res)
    divisor = M.reps(i)[1]
    print(
        "part",
        tag,
        "monomials",
        records,
        "denominator",
        den,
        "point checks",
        2,
        "raw",
        *pair,
        flush=True,
    )
    log(tag, "done", round(monotonic() - t0, 1), "s", "products", work)
    return tuple(-flag * F(str(v)) / (4 * divisor * den) for v in pair)


def main():
    if args.controls:
        original = [
            sd.nx.MultiGraph([e for c in row["chains"] for e in sd.pairwise(c)])
            for row in sd.graphs
        ]
        old = sd.census()
        for i in sd.marks:
            if i in EXTRA:
                print("slots", i, *extra_slots(i, old, original), flush=True)
                assert sd.direct_controls(i) == 36
                sd.quadratic(i)
                sd.strict(i, sd.get(i))
                print("chart", i, "marks", sd.marks[i], "groups", sd.groups[i],
                      "flag", sd.setup(i)[6], "automorphisms", sd.reps(i)[1], flush=True)
            n = marked_compare(i)
            print("marked control", i, "automorphisms", n, flush=True)
        for i in pc.PAIRS:
            n = pc.direct_controls(i)
            u, w = pc.compare(i)
            print("pair control", i, "marks", pc.marks[i], "flag", pc.setup(i)[6],
                  "automorphisms", pc.reps(i)[1], "direct", n, "site sums", u, w, flush=True)
        return
    names = {f"{i}{j}": (i, j) for i in sd.marks for j in "abc"[: len(sd.groups[i])]}
    names.update({f"{i}{j}": (i, j) for i in pc.PAIRS for j in "abc"[: len(pc.groups[i])]})
    if args.case not in names:
        parser.error("unknown part")
    i, letter = names[args.case]
    M = impl(i)
    V = sd.ring.gens()
    _, Z, C, Fv = M.obtain(i, V[:9], V[9:], M.get(i))
    Z = [M.blocks(i, p) for p in Z]
    plan = dict(zip("abc", M.plan(i)))
    group, weights, do = plan[letter]
    log(args.case, "group", group, "weights", weights, "column", do)
    values = part(i, args.case, group, weights, do, Z, C, Fv)
    print("value", args.case, *values, flush=True)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        sd.binary = tmp / "soft_distinct"
        cmd = [os.environ.get("CXX", "c++"), "-O3", "-std=c++20", "-pthread", "-ftrapv"]
        inc = ["-I/opt/homebrew/include", "-L/opt/homebrew/lib"] if sys.platform == "darwin" else []
        subprocess.run([*cmd, str(here / "soft_distinct.cpp"), *inc, "-lgmpxx", "-lgmp", "-o", sd.binary], check=True)
        pc.binary = tmp / "soft_pair_jets"
        subprocess.run([*cmd, str(here / "soft_pair_jets.cpp"), "-o", pc.binary], check=True)
        if args.binary is None:
            args.binary = tmp / "soft_marked"
            subprocess.run([*cmd, str(here / "soft_marked.cpp"), "-o", args.binary], check=True)
        main()
