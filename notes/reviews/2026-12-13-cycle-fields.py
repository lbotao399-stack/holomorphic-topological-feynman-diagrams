"""Cycle-flat witnesses from connected deletions and the opposite determinant pencil."""

from importlib import import_module
from collections import Counter
from itertools import combinations
from math import gcd, lcm, prod
from functools import reduce
from pathlib import Path
from hashlib import sha256
import json, argparse
from flint import fmpz, fmpq as Q, fmpz_mat as Z, fmpz_poly as Poly

wheel = import_module("2026-12-13-wheel-rank")
lev = import_module("2026-12-13-level-one")
nine = import_module("2026-12-13-nine-fields")
digest = nine.digest
base = wheel.base / "first"


def representatives(E):
    # A spanning tree of the complement remains iff a deletion set
    # is contained in some size-five deletion. A bit is present in
    # the closure iff selected or absent from all these extensions.
    masks = []
    for S in combinations(range(16), 5):
        comp = list(range(12))
        for j, (a, b) in enumerate(E):
            if j in S:
                continue
            u, v = comp[a], comp[b]
            if u == v:
                break
            comp = [v if x == u else x for x in comp]
        else:
            assert len(set(comp)) == 1
            masks.append(sum(1 << j for j in S))
    assert masks

    def flatten(k):
        U = {}
        for S in combinations(range(16), k):
            c = sum(1 << j for j in S)
            support = 0
            for T in masks:
                if c & T == c:
                    support |= T
            if support:
                U.setdefault(c ^ support ^ 65535, S)
        return U

    return flatten


def rows(d, r, E):
    B = list(map(Q, d["bare"]))
    pivot = max(j for j in range(r + 1) if B[j])
    M = []
    for e in d["all_currents"]:
        outer = []
        for v in e:
            z = list(map(Q, v))
            assert not any(z[r + 1 :])
            outer.append(
                [z[j] * B[pivot] - z[pivot] * B[j] for j in range(r + 1) if j != pivot]
            )
        M.append(list(zip(*outer)))
    scale = lcm(*(int(u.q) for a in M for b in a for u in b))
    arr = [[[int(u * scale) for u in b] for b in a] for a in M]
    inc = Z([[int(a == j) - int(b == j) for a, b in E] for j in range(12)])
    J = Z([sum(z, []) for z in arr])
    assert inc * J == Z(12, 3 * r) and J.rank() == min(3 * r, 5)
    return arr


def charge(M):
    V, n = Z(M).nullspace()
    assert n == 1
    w = [int(V[i, 0]) for i in range(3)]
    f = gcd(*w) * (1 if next(z for z in w if z) > 0 else -1)
    return [z // f for z in w]


def two(B):
    p = lev.cubic([lev.four(sum(v, [])) for v in B])
    assert p
    f = Poly(list(p))
    assert f.discriminant()
    if len(f.factor()[1]) == 1:
        return f, None
    a, b = sorted([p for p, _ in f.factor()[1]], key=lambda v: v.degree())
    assert a.degree() == 1 and b.degree() == 2
    W = charge([[int(a[1] * x - a[0] * y) for x, y in zip(*z)] for z in B])
    return b, W


def three(B):
    # Solve first for the missing channel functional in P^2,
    # eliminating the prepared direction.
    D = wheel.pencil([list(zip(*z)) for z in B])(range(4))
    state = wheel.defects(2, D)
    assert state["degrees"] == [6]
    p = Poly(list(map(int, state["polynomial"])))
    return p, nine.real(state["polynomial"])


def graph(d):
    i = d["index"]
    K = wheel.K[i]
    E = K["original_edges"]
    r = int(K["classification"][1])
    M = rows(d, r, E)
    minor = wheel.pencil(M)
    flat = representatives(E)
    fail = []
    upper = flat(r + 2)
    for c, S in upper.items():
        if Z(minor(S)).det():
            continue
        assert r == 1
        fail.append([S, c, charge([M[j][0] for j in S])])
    if fail:
        assert all(Z([M[j][0] for j in S]).rank() == 3 for S in flat(4).values())
    flds = []
    fields = []
    counts = Counter()
    if r > 1:
        for c, S in flat(r + 1).items():
            T = [M[j] for j in S]
            if r == 2:
                f, w = two(T)
                if w:
                    fail.append([S, c, w])
                real = 3 if f.discriminant() > 0 else 1
            else:
                f, real = three(T)
                w = None
            counts[(f.degree(), real)] += 1
            fields.append(f.discriminant())
            flds.append([c, S, [hex(int(t)) for t in f]])
    # On each exceptional R2 graph one *common* missing
    # functional reduces the first two rows to a single line.
    if fail and r == 2:
        t = {
            289: (1724238374693125, 1432250723567808),
            305: (18621335804345597, 15492645538053984),
        }
        n, d = t[i]

        def row(j):
            return [d * x + n * y for x, y in zip(*M[j])]

        assert Z([row(0), row(1)]).rank() == 1
        for S, bits, w in fail:
            assert w == charge([row(j) for j in S])
    return (
        dict(
            index=i,
            level=r,
            top=len(upper),
            failures=fail,
            lower=[[*k, v] for k, v in sorted(counts.items())],
            forms=digest([list(upper.items()), flds]),
        ),
        fields,
    )


def read(archive=None, part="all"):
    pieces = ["first", "wheels", "wheel_r14"]
    if part == "all":
        pieces.append("prior")
    if not archive and part != "r1":
        pieces += ["wheel_r24"]
        if part == "all":
            pieces += ["wheel_r25", "wheel_r35"]
    jobs = {
        r["index"]: r
        for piece in pieces
        for r in json.loads((base / f"{piece}.json").read_bytes())
    }
    if archive:
        for p in Path(archive).glob("*/wheel.json"):
            rec = json.loads(p.read_bytes())
            jobs[rec["index"]] = rec
    if part != "all":
        level, core = {"r1": ("R1", None), "r24": ("R2", "W4")}[part]
        jobs = {
            i: d
            for i, d in jobs.items()
            if wheel.K[i]["classification"] == level
            and (core is None or wheel.K[i]["core"] == core)
        }
    if not archive:
        assert len(jobs) == dict(r1=196, r24=114, all=424)[part]
    return [jobs[i] for i in sorted(jobs)]


def outside(D, extra):
    residues = sha256()
    carried = []

    def sub(i, j):
        if j == i + 1:
            return (abs(fmpz(D[i])), i)
        k = (i + j) // 2
        a, b = sub(i, k), sub(k, j)
        return a[0] * b[0], a, b

    def visit(t, r):
        if len(t) == 3:
            _, x, y = t
            visit(x, (r * y[0]) % x[0])
            visit(y, (r * x[0]) % y[0])
            return
        n, i = t
        h = n.gcd(r)
        while h > 1:
            n //= h
            h = n.gcd(h)
        residues.update(hex(int(n)).encode() + b"\n")
        if n.is_square():
            carried.append(i)

    visit(sub(0, len(D)), prod(map(fmpz, extra)))
    return dict(digest=residues.hexdigest(), carried=carried)


def earlier(data):
    # Preserve the digest order of individual R1 cubic representatives.
    seen = set()
    discs = []
    for d in data:
        if wheel.K[d["index"]]["classification"] == "R1":
            valid = lev.graph(d, seen)
            discs.extend(Poly(list(v)).discriminant() for v in sorted(valid))
    assert len(seen) == len(discs) == 64995
    mixed = import_module("2026-12-13-z5-mixed")
    D = []
    mixed.previous(D)
    mixed.ninety_six(D)
    for i in (73, 75):
        mixed.single(i, D)
    assert len(D) == 142
    return discs, D


def incident(r):
    i = r["index"]
    F = r["failures"]
    E = wheel.K[i]["original_edges"]
    closure = representatives(E)
    mask = reduce(int.__and__, (v for _, v, _ in F))
    assert closure(2)[mask] == (0, 1)
    assert {v for _, v, _ in F} == {v for v in closure(3) if v & mask == mask}
    charges = [w for _, _, w in F]
    assert len({tuple(w) for w in charges}) == len(F)
    line = charge(charges)
    totals = Counter()
    # Enumerate all subsets spanning each exceptional flat.
    for _, bits, _ in F:
        allowed = [a for a in range(16) if bits >> a & 1]
        for k in range(3, len(allowed) + 1):
            for T in combinations(allowed, k):
                component = list(range(12))
                for e, (a, b) in enumerate(E):
                    if e not in T:
                        component = [
                            component[a] if v == component[b] else v for v in component
                        ]
                if k + 1 - len(set(component)) == 3:
                    totals[k] += 1
    return dict(
        index=i,
        common=[a for a in range(16) if mask >> a & 1],
        line=line,
        counts=[totals[k] for k in range(3, 17)],
    )


def collect(items, full=None):
    records = []
    D = []
    count = Counter()
    for row, d in items:
        records.append(row)
        D.extend(d)
        for n, r, k in row["lower"]:
            count[n, r] += k
    out = dict(
        graphs=len(records),
        top=sum(u["top"] for u in records),
        failures=sum(len(u["failures"]) for u in records),
        degrees=[[*k, v] for k, v in sorted(count.items())],
        rows=records,
    )
    out["incidence"] = [incident(v) for v in records if v["failures"]]
    pts = [tuple(w) for r in records for S, z, w in r["failures"]]
    assert len(pts) == len(set(pts))
    if full:
        prior, extra = full
        proof = outside(prior + D, extra)
        assert not proof["carried"]
        out.update(
            discriminants=len(prior) + len(D) + len(extra), private=proof["digest"]
        )
    elif D:
        proof = outside(D, [])
        assert not proof["carried"]
        out.update(discriminants=len(D), private=proof["digest"])
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("part", choices=("r1", "r24", "all"))
    p.add_argument("--archive", type=Path)
    args = p.parse_args()
    data = read(args.archive, args.part)
    items = [graph(d) for d in data]
    full = earlier(data) if args.part == "all" else None
    print(json.dumps(collect(items, full), indent=1))
