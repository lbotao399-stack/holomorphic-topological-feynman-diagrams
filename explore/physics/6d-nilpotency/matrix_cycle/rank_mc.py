"""Rank of the matrix-cycle functional set: compositions x functionals, and the kappa_5 system."""
import json, sys
from itertools import product
from fractions import Fraction
from colours import trees

files = sys.argv[1:]
recs = [json.loads(l) for f in files for l in open(f)]
p = recs[0]["P"]
assert all(r["P"] == p for r in recs)
assert all(r["residual"] == 0 for r in recs)
names = [o.name + "|" + i.name for a in range(6) for o, i in product(trees(a), trees(5 - a))]
assert len(names) == 148
kap = {"Q0": Fraction(1)}
for m in range(1, 6):
    for t in trees(m):
        kap[t.name] = t.kappa


def mod(x):
    return x.numerator % p * pow(x.denominator % p, p - 2, p) % p


def rank(M):
    M = [r[:] for r in M]
    rk = 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(M)) if M[i][c] % p), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = pow(M[rk][c], p - 2, p)
        M[rk] = [x * inv % p for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c] % p:
                f = M[i][c]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk, M


rows = [[r["nonzero"].get(s, 0) for s in names] for r in recs]
support = [s for j, s in enumerate(names) if any(row[j] for row in rows)]
cols = [names.index(s) for s in support]
rk, _ = rank([[row[j] for j in cols] for row in rows])
print("functionals", len(rows), "prime", p, "all residuals 0")
print("compositions with a nonzero value:", len(support), "of 148; rank", rk, "(maximal possible", len(support) - 1, ")")
g5 = sorted({x for s in support for x in s.split("|") if x.startswith("G5")}, key=lambda s: int(s.split(".")[1]))
print("five-loop graphs reached:", len(g5), "of 49:", " ".join(g5))
by = {}
for s in support:
    o, i = s.split("|")
    la = 0 if o == "Q0" else int(o[1])
    by.setdefault(la, []).append(s)
print("support by outer loop order:", {k: len(v) for k, v in sorted(by.items())})
# kappa_5 system: unknown kappa_x for the 49 five-loop graphs, lower orders fixed
g5all = [t.name for t in trees(5)]
A, rhs = [], []
for r in recs:
    nz = r["nonzero"]
    row = []
    for x in g5all:
        e = 0
        for s in ("Q0|" + x, x + "|Q0"):
            if s in nz:
                e = (e + nz[s] * pow(mod(kap[x]), p - 2, p)) % p
        row.append(e)
    A.append(row)
    rhs.append((-sum(v for s, v in nz.items() if "Q0" not in s.split("|"))) % p)
rka, red = rank([a + [b] for a, b in zip(A, rhs)])
rk5, _ = rank(A)
print("kappa_5 system: equations", len(A), "rank", rk5, "augmented rank", rka, "(unknowns 49)")
det = [i for i in range(49) if any(A[k][i] for k in range(len(A)))]
print("kappa_5 unknowns with nonzero column:", len(det))
if rk5 == rka:
    # check that kappa = wick/Aut solves it
    ok = all(sum(A[k][i] * mod(kap[g5all[i]]) for i in range(49)) % p == rhs[k] for k in range(len(A)))
    print("wick/Aut solves the kappa_5 system:", ok)
    # which unknowns are uniquely determined: pivot columns whose reduced row has no other free column
    rkk, R = rank(A)
    piv = []
    for row in R[:rkk]:
        nzc = [i for i in range(49) if row[i] % p]
        piv.append(nzc)
    fixed = [g5all[c[0]] for c in piv if len(c) == 1]
    print("uniquely fixed kappa_5:", len(fixed))
