"""Contract two spectral paths in the two squared distances and the signed difference."""

from argparse import ArgumentParser
from pathlib import Path
import gzip, json

from path_bare import paired as r
from spectral import spectral, L, swap
from flint import fmpq as Q, fmpq_mpoly_ctx
from functools import lru_cache
from collections import defaultdict
from math import factorial

C = fmpq_mpoly_ctx.get(("a", "e", "w", "U", "V", "F", "G", "K", "g", "k"))
A, E, W, U, V, F, G, K, g, k = C.gens()


@lru_cache(None)
def power(n, odd):
    """Return z**n + b**n, or (z**n - b**n)/(z-b) in the odd case."""
    if n == 0:
        return C.constant(0 if odd else 2)
    if n == 1:
        return C.constant(1) if odd else 1 + A - E
    return (1 + A - E) * power(n - 1, odd) - A * power(n - 2, odd)


def convert(P, odd):
    assert swap(P) == (-1 if odd else 1) * P
    D = defaultdict(dict)
    for (i, j, t), v in P.terms():
        if i >= j:
            D[int(i - j)][int(j), 0, int(odd), int(t), 0, 0, 0, 0, 0, 0] = (
                v if i != j else v / 2
            )
    return sum(
        (C.from_dict(row) * power(n, odd) for n, row in D.items()), C.constant(0)
    )


def restore(p):
    return p.compose(r.A, r.E, r.Z - r.B, r.U, r.V, r.F, r.G, r.K, r.g, r.k)


@lru_cache(2000)
def numerator(q, h, ref):
    """Keep the E factor unexpanded until the complete contraction."""
    a, v, u, t, b, z = spectral(q, h, 0)
    assert not z
    b /= 6
    t = (t + 3 * L * b) / 2
    u = (u - L**2 * b / 2 + L * t) / 2
    v = -(v + L * u)
    n = convert(a, True) + (
        convert(v, True) * V
        + convert(u, False) * F
        + convert(t, True) * G
        + convert(b, False) * K
    ) * E ** (q - 1)
    if ref:
        return -n.compose(E, A, -W, V, U, -F, g, k, G, K)
    return n


def total(q, ref, terms, den):
    """Use the same denominator and path-weight convention as paired.sum_products."""
    if not terms:
        return r.C.constant(0), (0, 0, 0)
    mx = max(d for _, _, d in terms)
    dist = A if ref else E
    groups = defaultdict(lambda: defaultdict(list))
    table = {}
    for (x, y, d), c in terms.items():
        groups[x][d].append((y, c))
        if y not in table:
            table[y] = numerator(q, y, ref)
    out = C.constant(0)
    for x, blocks in groups.items():
        a = numerator(q, x, False)
        b = sum(
            dist ** (mx - d) * sum(c * table[y] for y, c in row)
            for d, row in blocks.items()
        )
        out += a * b
    out *= Q((-1) ** (q - 1), int(den) * factorial(2 * q - 2))
    a, b = (2 * q - 3 + mx, 2 * q - 3) if ref else (2 * q - 4, 2 * q - 2 + mx)
    return restore(out), (a, b, 2 * q - 4)


def tests():
    from matrix_product import compress, ordered
    from z5_first import digest

    rows = []
    for t in ("V7_0", "V7_2"):
        for q in (3, 4):
            d = json.loads(
                (r.BASE / "fiveloop" / "tables" / f"{t}_q{q}.json").read_bytes()
            )
            rec = dict(
                q=q,
                core_edges=d["edges"],
                denominator=91,
                terms=[
                    (a, (-1) ** j * (j + 7) ** 3)
                    for j, (a, b) in enumerate(d["values"])
                ],
            )
            ref, w = ordered(rec)
            den, e, stats = compress(q, ref, w)
            block = total(q, ref, e, den * 91)
            assert block == r.sum_products(q, ref, e, den * 91)
            assert all(
                restore(numerator(q, x, False)) == r.numerator(q, x, False)
                for x in {c[0] for c in e}
            )
            assert all(
                restore(numerator(q, y, ref)) == r.numerator(q, y, ref)
                for y in {c[1] for c in e}
            )
            plane = list(r.rows(*block))
            rows.append(
                dict(
                    target=t,
                    q=q,
                    input=len(w),
                    contracted=len(e),
                    rows=len(plane),
                    digest=digest(plane),
                    **dict(basis=stats),
                )
            )
    return rows


def large(folder, i, j):
    from matrix_product import compress, ordered
    from z5_first import digest

    root = folder / f"htf{i}"
    path = root / f"{j}.scalar.json"
    rec = json.loads(
        path.read_bytes()
        if path.exists()
        else gzip.decompress(path.with_suffix(".json.gz").read_bytes())
    )
    doc = json.loads(Path(__file__).with_name(f"current_{i}.json").read_bytes())
    meta = next(e for e in doc["integrals"] if e["slot"] == j)
    assert digest(rec) == meta["scalar_sha256"]
    ref, w = ordered(rec)
    den, e, stats = compress(9, ref, w)
    a, b, _ = next(iter(e))
    e.setdefault((a, b, max(k[2] for k in w)), 0)
    wlen = len(w)
    del w
    block = total(9, ref, e, int(den) * rec["denominator"])
    plane = list(r.rows(*block))
    assert digest(sorted(plane)) == meta["plane_sha256"]
    return dict(
        index=i,
        slot=j,
        input=wlen,
        contracted=len(e),
        basis=stats,
        terms=len(block[0]),
        rows=len(plane),
        digest=meta["plane_sha256"],
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    if args.archive:
        rows = [large(args.archive, i, j) for i, j in [(182, 17), (171, 22)]]
    else:
        rows = tests()
    print(json.dumps(rows, indent=1))
