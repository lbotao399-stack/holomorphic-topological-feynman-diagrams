"""Five first-current integrals on graph 173 in reciprocal paired coordinates."""

from pathlib import Path
from math import factorial, prod
from itertools import groupby, combinations
import json, gzip
import path_few as f
import path_bare as p
from z5_end import ROWS, ChainCurrentPeriods, CurrentRelations, report
from z5_blocked import current
from z5_one_unit import trim
from transport import power_sum
from argparse import ArgumentParser
from math import gcd, lcm
from hashlib import sha256
from collections import defaultdict, Counter
from functools import lru_cache
from fractions import Fraction
import matrix_product as mp
from flint import fmpz_mat
from z5_first import digest, encoded, packed, certify, flat
from z5_split import reduced
from integrate_z5 import integrate


def select(index):
    (ref,) = [
        r
        for r in json.loads(
            (Path(p.__file__).with_name("path_bare.json")).read_bytes()
        )["rows"]
        if r["index"] == index
    ]
    route = ref["route"].copy()
    assert route["core"] == p.UNIT and len(route["centers"]) == 1
    route["edges"] = tuple(map(tuple, route["edges"]))
    p.TARGETS.setdefault(p.UNIT, (p.UNIT, True, p.SKEL[p.UNIT]))
    return ref, route


def setup(index=173):
    ref, route = select(index)
    original = f.select
    try:
        f.select = select
        obj = f.IntegerEngine(ROWS[index], tree=tuple(ref["tree"]))
        assert len(obj._bare) == ref["original"]["terms"]
    finally:
        f.select = original
    center = route["centers"][0]
    J = sorted(range(len(obj._core)), key=lambda i: center in obj._core[i])
    obj._core = tuple(obj._core[i] for i in J)
    obj._chains = tuple(obj._chains[i] for i in J)
    report("minor", len(obj._bare), obj._core)
    chain = ChainCurrentPeriods(obj)
    chain.prepare()
    del obj._bare
    trim()
    report("ready", len(chain.base), [list(map(len, r)) for r in chain.moments])
    return ref, route, obj, chain


def raw(h):
    for i in range(len(h)):
        yield tuple(int(t) + 1 for t in h.monomial(i)), h.coefficient(i)


def terms(obj, route, h, q):
    """Expand a trivalent star once for each fixed exterior monomial."""
    E = tuple(tuple(sorted(e)) for e in obj._core)
    v = route["centers"][0]
    a, b, c = [sum(edge) - v for edge in E[-3:]]
    edges = E[:-3] + tuple(tuple(sorted(k)) for k in combinations((a, b, c), 2))
    assert tuple(sorted(edges)) == route["edges"]
    order = [0] * 12
    for edge, k in zip(route["edges"], route["target_slot"]):
        order[k] = edges.index(edge)
    last = None
    for prefix, group in groupby(raw(h), key=lambda row: row[0][:-3]):
        assert not last or last > prefix
        last = prefix
        table = {}
        for k, x in group:
            a, b, c = k[-3:]
            assert a + b + c == sum(k) - sum(prefix) == (5 * q - sum(prefix))
            table[a + b, a + c, b + c] = x
        u = power_sum(table, q - a - b - c)
        for p, w in sorted(u.items()):
            z = prefix + p
            yield tuple(q - z[j] for j in order), w


def verify_bare(obj, chain, route, ref):
    P = sorted(terms(obj, route, chain.base, 8))
    D = lcm(*(int(x.q) for a, x in P))
    rec = dict(
        target=p.UNIT,
        core_edges=p.SKEL[p.UNIT],
        q=8,
        terms=[[a, int(v * D)] for a, v in P],
        denominator=D,
    )
    assert len(P) == ref["scalar_terms"] and p.digest(rec) == ref["scalar_sha256"]
    report("verified bare", len(P), D)


def generate(root, slots):
    ref, route, obj, chain = setup()
    verify_bare(obj, chain, route, ref)
    obj.max_terms = 6800000
    assert all(len(r.edges) in (1, 2) for r in obj._chains)
    assert len([r for r in obj._chains if len(r.edges) == 2]) == 4
    trim()
    for j in CurrentRelations(ROWS[173]).free:
        if j not in slots:
            continue
        out = root / f"{j}.scalar.jsonl.gz"
        tmp = out.with_suffix(".tmp")
        meta = root / f"{j}.meta.json"
        if out.is_file() and meta.is_file():
            continue
        h = current(chain, *divmod(j, 3))
        report("slot", j, len(h))
        D = 840**4
        n = 0
        M = 0
        content = D
        code = sha256()
        with gzip.open(tmp, "wb", compresslevel=3) as fp:
            for a, v in terms(obj, route, h, 9):
                c, r = divmod(int(v.p) * D, int(v.q))
                assert 0 < min(a) <= max(a) < 9 and sum(a) == 54 and not r and c
                n += 1
                M = max(M, abs(c))
                content = gcd(content, c)
                s = json.dumps([a, c], separators=(",", ":")).encode() + b"\n"
                code.update(s)
                fp.write(s)
                if n % 500000 == 0:
                    report("at", j, n)
        d = dict(
            slot=j,
            q=9,
            series_terms=len(h),
            scalar_terms=n,
            denominator=D,
            content=content,
            max_abs=M,
            scalar_sha256=code.hexdigest(),
        )
        tmp.replace(out)
        p.save(meta, d)
        report("finished", j, n, out.stat().st_size)
        del h
        trim()


def index(root, j, rec):
    """Check all face inequalities in parallel and assemble ordered path blocks."""
    file = root / f"{j}.scalar.jsonl.gz"
    assert rec["q"] == 9 and rec["slot"] == j
    code = sha256()
    E = p.SKEL[p.UNIT]
    ids, ref = p.paired.layout(p.SKEL["V7_2"])
    assert not ref
    ids = ids + (11,)
    cuts = list(p.multiply.cuts(E))
    assert ids == (5, 4, 6, 0, 1, 8, 7, 9, 2, 3, 10, 11)
    assert all(1 <= r <= 12 for L, r in cuts)
    high = sum(128 << (8 * k) for k in range(len(cuts)))
    offset = high + sum((9 * r - 1) << (8 * k) for k, (_, r) in enumerate(cuts))
    w = [sum(1 << (8 * k) for k, (L, r) in enumerate(cuts) if i in L) for i in ids]
    basis = {}

    @lru_cache(None)
    def block(i, x):
        h = p.paired.shape(9, x)
        label = basis.setdefault(h, len(basis))
        coeff = prod(factorial(8 - u if k < 3 else u - 1) for k, u in enumerate(x))
        weight = sum(a * b for a, b in zip(x, w[i : i + 5]))
        return label, coeff, weight

    M = defaultdict(Counter)
    left = set()
    right = set()
    C = [factorial(i - 1) for i in range(1, 10)]
    n = 0
    with gzip.open(file, "rb") as fp:
        for s in fp:
            code.update(s)
            a, c = json.loads(s)
            assert len(a) == 12 and 0 < min(a) <= max(a) < 9 and sum(a) == 54 and c
            z = tuple(9 - a[t] for t in ids)
            x, f, g = block(0, z[:5])
            y, h, k = block(5, z[5:10])
            assert (offset - g - k - z[10] * w[10] - z[11] * w[11]) & high == high
            left.add(x)
            right.add(y)
            assert x < 65536 and y < 65536
            M[z[10]][(x << 16) | y] += c * f * h * C[z[10] - 1] * C[z[11] - 1]
            n += 1
            if n % 500000 == 0:
                report("read", j, n, len(left), len(right), sum(map(len, M.values())))
    assert n == rec["scalar_terms"] and code.hexdigest() == rec["scalar_sha256"]
    r = list(basis)
    block.cache_clear()
    return M, r, left, right, len(cuts)


def contract(M, r, left, right):
    """Use rational coordinates in the independent signed path bases."""
    X, P, L, d = mp.basis([r[i] for i in left])
    Y, S, R, e = mp.basis([r[i] for i in right])
    report("dimensions", len(X), len(Y), len(P), len(S))
    ix = {h: i for i, h in enumerate(X)}
    iy = {h: i for i, h in enumerate(Y)}
    R = R.transpose()
    result = {}
    for z in sorted(M):
        W = fmpz_mat(len(X), len(Y))
        for k, v in M.pop(z).items():
            if v:
                W[ix[r[k >> 16]], iy[r[k & 65535]]] = v
        A = L * (W * R) if len(S) * len(X) < len(P) * len(Y) else (L * W) * R
        for i, x in enumerate(P):
            for j, y in enumerate(S):
                if c := A[i, j]:
                    result[x, y, z] = int(c)
        del W, A
        report("blocks", z, len(result))
    return d * e, result, dict(input=[len(X), len(Y)], rank=[len(P), len(S)])


def angular(root, j):
    meta = json.loads((root / f"{j}.meta.json").read_bytes())
    path = root / f"{j}.plane.json"
    if path.exists():
        plane = json.loads(path.read_bytes())
        meta = json.loads((root / f"{j}.contraction.json").read_bytes())
        assert digest(sorted(plane)) == meta["plane_sha256"]
    else:
        M, r, left, right, cuts = index(root, j, meta)
        meta.update(cuts=cuts, grouped=sum(map(len, M.values())))
        report("read", j, "complete", len(left), len(right), meta["grouped"])
        high = max(M)
        trim()
        d, weights, info = contract(M, r, left, right)
        x, y, _ = next(iter(weights))
        weights.setdefault((x, y, high), 0)
        meta.update(contracted=len(weights), basis=info)
        trim()
        plane = list(
            p.paired.rows(
                *p.paired.sum_products(9, False, weights, int(d) * meta["denominator"])
            )
        )
        meta.update(plane_rows=len(plane), plane_sha256=digest(sorted(plane)))
        p.save(root / f"{j}.contraction.json", meta)
        p.save(path, plane)
        del weights
        trim()
    report("plane", j, len(plane))
    meta["channels"] = integrate(reduced(plane), receipt=meta)
    assert not meta["diagonal_terms"]
    report("result", j, meta["channels"])
    p.save(root / f"{j}.done.json", meta)


def collect(root):
    ref, route = select(173)
    rel = CurrentRelations(ROWS[173])
    assert list(rel.free) == [40, 41, 45, 46, 47]

    def read(j, k):
        return json.loads((root / f"{j}.{k}.json").read_bytes())

    entries = []
    for j in rel.free:
        v = read(j, "done")
        assert v["q"] == 9 and v["slot"] == j and v["diagonal_terms"] == 0
        for key in ("meta", "contraction"):
            assert all(v[k] == t for k, t in read(j, key).items())
        n = 0
        h = sha256()
        with gzip.open(root / f"{j}.scalar.jsonl.gz", "rb") as fp:
            while chunk := fp.read(1 << 20):
                h.update(chunk)
                n += chunk.count(b"\n")
        assert n == v["scalar_terms"] and h.hexdigest() == v["scalar_sha256"]
        plane = read(j, "plane")
        assert (
            len(plane) == v["plane_rows"] and digest(sorted(plane)) == v["plane_sha256"]
        )
        entries.append(v)

    def decode(t):
        return {k: Fraction(v) for k, v in t.items()}

    K = decode(ref["channels"])
    free = {v["slot"]: decode(v["channels"]) for v in entries}
    currents = rel.reconstruct(K, free)
    rel.check(K, currents)
    return dict(
        index=173,
        route=route,
        tree=ref["tree"],
        original=ref["original"],
        bare=encoded(K),
        integrals=entries,
        rank=rel.rank,
        equations=len(rel.rows),
        automorphisms=len(rel.automorphisms),
        currents=packed(currents),
        checks=certify(flat(currents)),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument(
        "--worker",
        default="check",
        choices=("scalar", "40", "41", "45", "46", "47", "check"),
    )
    args = parser.parse_args()
    args.archive.mkdir(exist_ok=True, parents=True)
    if args.worker == "scalar":
        generate(args.archive, set(CurrentRelations(ROWS[173]).free))
    elif args.worker == "check":
        print(json.dumps(collect(args.archive), indent=1))
    else:
        angular(args.archive, int(args.worker))
