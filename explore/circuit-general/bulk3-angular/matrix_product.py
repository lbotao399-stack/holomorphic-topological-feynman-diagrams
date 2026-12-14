"""Contract two paths through signed partial-fraction squares."""

from pathlib import Path
from argparse import ArgumentParser
import gzip, json
from itertools import combinations_with_replacement, product
from math import lcm, comb
from flint import fmpq as Q, fmpz_mat, fmpq_mat
from path_bare import paired
from spectral import pf, spec
from flint import nmod_mat


def basis(keys):
    # First compute signed squares in the vector space of Mellin poles.
    keys = sorted(keys, key=lambda h: (len(pf(h)), len(h), h))
    poles = sorted(set().union(*(pf(h).keys() for h in keys)))
    scale = lcm(*(int(v.q) for h in keys for v in pf(h).values()))
    coords = list(combinations_with_replacement(range(len(poles)), 2))
    A = fmpz_mat(len(coords), len(keys))
    for j, h in enumerate(keys):
        v = [int(pf(h).get(k, 0) * scale) for k in poles]
        s = (-1) ** len(h)
        for i, (u, w) in enumerate(coords):
            A[i, j] = s * v[u] * v[w]
    R, d, r = A.rref()
    pivot = [next(j for j in range(len(keys)) if R[i, j]) for i in range(r)]
    assert all(R[i, j] == d for i, j in enumerate(pivot))
    B = fmpz_mat([[A[i, j] for j in pivot] for i in range(A.nrows())])
    T = fmpq_mat([[Q(R[i, j], d) for j in range(len(keys))] for i in range(r)])
    T, d = T.numer_denom()
    assert B * T == A * d
    return keys, [keys[j] for j in pivot], T, d


def ordered(rec):
    edges = tuple(map(tuple, rec["core_edges"]))
    ids, ref = paired.layout(edges)
    q = rec["q"]
    sides = [set(), set()]
    for alpha, _ in rec["terms"]:
        a = tuple(q - alpha[j] for j in ids)
        for i in (0, 1):
            sides[i].add(paired.shape(q, a[5 * i : 5 * i + 5]))
    reflected, terms = paired.aggregate(rec)
    assert ref == reflected
    if ref:
        return ref, terms
    result = {}
    for (x, y, p), v in terms.items():
        if x not in sides[0] or y not in sides[1]:
            x, y = y, x
        assert x in sides[0] and y in sides[1] and (x, y, p) not in result
        result[x, y, p] = v
    return ref, result


def compress(q, ref, terms):
    tx, ty = ({x[k] for x in terms} for k in [0, 1])
    X, P, L, d = basis(tx)
    Y, S, R, e = basis(ty)
    flip = not ref and len(P) > len(S)
    if flip:
        X, Y = Y, X
        P, S = S, P
        L, R = R, L
    assert len(P) <= dimension(q, 3) and len(S) <= dimension(q, 3)
    R = R.transpose()
    id1 = {x: i for i, x in enumerate(X)}
    id2 = {y: i for i, y in enumerate(Y)}
    powers = sorted({z for x, y, z in terms})
    result = {}
    for z in powers:
        W = fmpz_mat(len(X), len(Y))
        for (x, y, t), v in terms.items():
            if z == t:
                if flip:
                    x, y = y, x
                W[id1[x], id2[y]] = v
        M = (L * W) * R if len(P) * len(Y) <= len(S) * len(X) else L * (W * R)
        for i, x in enumerate(P):
            for j, y in enumerate(S):
                if c := M[i, j]:
                    result[x, y, z] = int(c)
    return d * e, result, dict(input=[len(X), len(Y)], rank=[len(P), len(S)], flip=flip)


def contract(q, ref, terms, den, detail=None):
    assert q >= 3
    if not terms:
        return paired.C.constant(0), (0, 0, 0)
    d, w, info = compress(q, ref, terms)
    if detail is not None:
        detail.update(info, weights=[len(terms), len(w)])
    if not w:
        return paired.C.constant(0), (0, 0, 0)
    # Preserve the common distance denominator if the entire top block cancels.
    a, b, _ = next(iter(w))
    w.setdefault((a, b, max(h for x, y, h in terms)), 0)
    return paired.sum_products(q, ref, w, int(den) * d)


def from_record(record, detail=None):
    q = record["q"]
    ref, w = ordered(record)
    return list(paired.rows(*contract(q, ref, w, record["denominator"], detail)))


def prepare(folder, k):
    from z5_first import digest, save, report

    path = folder / f"{k}.plane.json"
    if path.exists():
        return
    rec = json.loads((folder / f"{k}.scalar.json").read_bytes())
    meta = json.loads((folder / f"{k}.meta.json").read_bytes())
    assert rec["q"] == 9 and digest(rec) == meta["scalar_sha256"]
    ref, w = ordered(rec)
    report(k, "ordered", len(w))
    plane = list(paired.rows(*contract(9, ref, w, rec["denominator"])))
    (folder / f"{k}.plane.sha256").write_text(digest(plane))
    save(path, plane)


def dimension(q, links):
    assert q >= 3 and links >= 1
    n = q - 2
    upper = (links - 1) * n
    size = comb(upper + 2, 2)
    return size + n * (size - comb(upper - links + 2, 2))


def rank(q, p=1009):
    keys = set()
    for powers in product(range(1, q), repeat=5):
        h, s = spec(q, *powers)
        if h[-1] - h[0] < q - 1:
            keys.add(tuple(t - s for t in h))
    poles = sorted(set().union(*(pf(k).keys() for k in keys)))
    pairs = list(combinations_with_replacement(range(len(poles)), 2))
    M = nmod_mat(len(keys), len(pairs), p)
    for i, h in enumerate(sorted(keys)):
        a = pf(h)
        y = [int(a[k].p) * pow(int(a[k].q), -1, p) % p if k in a else 0 for k in poles]
        sign = (-1) ** len(h)
        for j, (u, v) in enumerate(pairs):
            if y[u] and y[v]:
                M[i, j] = sign * y[u] * y[v] % p
    r = M.rank()
    assert r == dimension(q, 3)
    return dict(q=q, keys=len(keys), poles=len(poles), rank=r, prime=p)


def check(q, target):
    from z5_first import digest

    table = json.loads(
        (paired.BASE / "fiveloop" / "tables" / f"{target}_q{q}.json").read_bytes()
    )
    rec = dict(
        q=q,
        core_edges=table["edges"],
        denominator=77,
        terms=[(a, (j + 1) ** 2) for j, (a, _) in enumerate(table["values"])],
    )
    entry = dict(q=q, target=target, count=len(rec["terms"]))
    rows = from_record(rec, entry)
    assert rows == paired.from_record(rec)
    return dict(entry, rows=len(rows), sha256=digest(rows))


def archive(folder):
    from z5_first import HERE, digest

    def read(name):
        f = folder / f"17.{name}.json"
        return json.loads(
            f.read_bytes()
            if f.is_file()
            else gzip.decompress(f.with_suffix(".json.gz").read_bytes())
        )

    rec = read("scalar")
    (row,) = (
        r
        for r in json.loads((HERE / "current_185.json").read_bytes())["integrals"]
        if r["slot"] == 17
    )
    assert digest(rec) == row["scalar_sha256"]
    entry = dict(index=185, slot=17)
    rows = from_record(rec, entry)
    assert rows == read("plane") and digest(sorted(rows)) == row["plane_sha256"]
    return dict(entry, rows=len(rows), sha256=row["plane_sha256"])


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    args = p.parse_args()
    if args.archive:
        result = archive(args.archive)
    else:
        result = dict(
            ranks=[rank(q) for q in range(3, 11)],
            tables=[check(q, t) for t in ("V7_0", "V7_2") for q in (3, 4)],
        )
    print(json.dumps(result, indent=1))
