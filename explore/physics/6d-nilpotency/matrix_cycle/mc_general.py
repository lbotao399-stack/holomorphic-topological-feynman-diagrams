"""Matrix-cycle (Q^2)_{hbar^n} for an arbitrary cyclic input/output pattern, modulo a prime.

Colour: colours.histories (ordered commutator expansion on 2n+4 distinct cycle units of sl_N).
Kernels: kern.GraphKernel numeric (all rooted graphs, branched included).
Inner kernel of a two-graph composition: polynomial in its consumed source, of total degree <= inner order,
interpolated on the C(d+3,3) simplex nodes (product-binomial basis), checked at two extra nodes,
then evaluated at the outer spoke current inside the outer integral.
"""
import os, sys, time, json
from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import kern
kern.BITS = 4
kern.MASK = 15
if os.environ.get("PRIME"):
    kern.set_prime(int(os.environ["PRIME"]))
from kern import all_graphs, modq, xp_const, xp_mul, xp_add, xp_scale
from colours import histories, trees


def P():
    return kern.P


GK = {}


def gk(tree):
    if tree.order not in GK:
        GK[tree.order] = {g.name: g for g in all_graphs(tree.order)}
    g = GK[tree.order][tree.name]
    assert tuple(g.edges) == tuple(tree.edges) and g.kappa == tree.kappa
    assert tuple(g.spokes) == tuple(tree.spokes) and tuple(g.outputs) == tuple(tree.outputs)
    return g


def lamarr(g, sources):
    """sources: list over L of tuples over g.outputs of 3-vectors -> {v: (3, L)} residues."""
    p = P()
    L = len(sources)
    out = {}
    for i, v in enumerate(g.outputs):
        out[v] = __import__("numpy").array([[modq(Fraction(s[i][a])) for s in sources] for a in range(3)],
                                           dtype="int64")
    return out


def nodes(d):
    return [(i, j, e - i - j) for e in range(d + 1) for i in range(e + 1) for j in range(e - i + 1)]


def binom_mod(x, k):
    p = P()
    r = 1
    for i in range(k):
        r = r * ((x - i) % p) % p * pow(i + 1, p - 2, p) % p
    return r


CHUNK = int(os.environ.get("MC_CHUNK", "48"))


def newton_coefficients(ns, vals):
    p = P()
    coef = {}
    for pt, val in zip(ns, vals):
        s = 0
        for k, c in coef.items():
            s = (s + c * binom_mod(pt[0], k[0]) % p * binom_mod(pt[1], k[1]) % p * binom_mod(pt[2], k[2])) % p
        c = (val - s) % p
        if c:
            coef[pt] = c
    return coef


def newton_value(coef, pt):
    p = P()
    return sum(c * binom_mod(pt[0], k[0]) % p * binom_mod(pt[1], k[1]) % p * binom_mod(pt[2], k[2])
               for k, c in coef.items()) % p


CHECKS = [(7, -3, 5), (-4, 6, 2)]


def inner_polys(g, mus):
    """Newton coefficients of I_g with its unspecified source free, for a list of source tuples."""
    ns = nodes(g.n)
    pts = ns + CHECKS
    out = []
    for c0 in range(0, len(mus), max(1, CHUNK // len(pts) + 1)):
        part = mus[c0:c0 + max(1, CHUNK // len(pts) + 1)]
        srcs = []
        for mu in part:
            idx = next(k for k, s in enumerate(mu) if s is None)
            srcs += [tuple(pt if k == idx else mu[k] for k in range(len(mu))) for pt in pts]
        vals = [int(x) for x in g.kernel_numeric(lamarr(g, srcs), len(srcs))]
        for r, mu in enumerate(part):
            vv = vals[r * len(pts):(r + 1) * len(pts)]
            coef = newton_coefficients(ns, vv[:len(ns)])
            for pt, val in zip(CHECKS, vv[len(ns):]):
                assert newton_value(coef, pt) == val % P(), ("degree bound fails", g.name)
            out.append(coef)
    return out


def xp_binom(x, k, L):
    p = P()
    r = xp_const(1, L)
    for i in range(k):
        r = xp_mul(r, xp_add(x, xp_const((-i) % p, L)))
        r = xp_scale(r, pow(i + 1, p - 2, p))
    return r


def composition_value(outer, inner, terms):
    import numpy as np
    p = P()
    keys = list(terms)
    coeffs = [modq(Fraction(terms[k])) for k in keys]
    total = 0
    for c0 in range(0, len(keys), CHUNK):
        ks, cs = keys[c0:c0 + CHUNK], coeffs[c0:c0 + CHUNK]
        L = len(ks)
        if outer.order == 0:
            g = gk(inner)
            vals = g.kernel_numeric(lamarr(g, [k.inner_sources for k in ks]), L)
        elif inner.order == 0:
            g = gk(outer)
            vals = g.kernel_numeric(lamarr(g, [k.outer_sources for k in ks]), L)
        else:
            gi, go = gk(inner), gk(outer)
            polys = inner_polys(gi, [k.inner_sources for k in ks])
            lam2 = lamarr(go, [k.outer_sources for k in ks])
            mom = go.moment_xp(lam2, L)
            # current of the marked spoke of each key, as one XP with L columns
            comps = []
            for a in range(3):
                parts = []
                for j in set(k.spoke for k in ks):
                    mask = np.array([int(k.spoke == j) for k in ks], dtype=np.int64)
                    parts.append(xp_scale(mom[j][a], mask))
                comps.append(xp_add(*parts))
            exps = sorted(set(e for poly in polys for e in poly))
            ins = None
            bc = {}
            for e in exps:
                col = np.array([poly.get(e, 0) for poly in polys], dtype=np.int64)
                term = xp_const(col, L)
                for a in range(3):
                    if e[a]:
                        if (a, e[a]) not in bc:
                            bc[(a, e[a])] = xp_binom(comps[a], e[a], L)
                        term = xp_mul(term, bc[(a, e[a])])
                ins = term if ins is None else xp_add(ins, term)
            if ins is None:
                continue
            vals = go.kernel_numeric(lam2, L, extra=[ins])
        for c, v in zip(cs, vals):
            total = (total + c * int(v)) % p
    return total


def graph_sum(n, pattern, types, momenta, verbose=False):
    p = P()
    rows = {}
    for a in range(n + 1):
        for outer, inner in product(trees(a), trees(n - a)):
            t0 = time.time()
            terms, count = histories(inner, outer, pattern, types, momenta)
            val = composition_value(outer, inner, terms) if terms else 0
            w = modq(outer.kappa * inner.kappa)
            rows[outer.name + "|" + inner.name] = (count, len(terms), val * w % p)
            if verbose and terms:
                print("   ", outer.name + "|" + inner.name, "histories", count, "keys", len(terms),
                      "weighted", val * w % p, "%.1fs" % (time.time() - t0), flush=True)
    return rows


def main():
    ap = ArgumentParser()
    ap.add_argument("n", type=int)
    ap.add_argument("pattern")
    ap.add_argument("types")
    ap.add_argument("momenta", help="json list of n+3 integer 3-vectors, or 'seed:S' for random in [-9,9]")
    ap.add_argument("--out", default="")
    ap.add_argument("-v", action="store_true")
    a = ap.parse_args()
    n = a.n
    types = tuple(a.types.split(","))
    if a.momenta.startswith("seed:"):
        import random
        rng = random.Random(int(a.momenta[5:]))
        mom = tuple(tuple(rng.randint(-9, 9) for _ in range(3)) for _ in range(n + 3))
    else:
        mom = tuple(tuple(x) for x in json.loads(a.momenta))
    t0 = time.time()
    rows = graph_sum(n, a.pattern, types, mom, verbose=a.v)
    p = P()
    tot = sum(v for _, _, v in rows.values()) % p
    nz = {k: v for k, (_, _, v) in rows.items() if v}
    print("n", n, "pattern", a.pattern, "types", ",".join(types), "P", p)
    print("momenta", mom)
    print("compositions", len(rows), "with histories", sum(1 for c, _, _ in rows.values() if c),
          "nonzero", len(nz), "residual", tot, "time %.0fs" % (time.time() - t0), flush=True)
    if a.out:
        with open(a.out, "a") as fh:
            fh.write(json.dumps(dict(n=n, pattern=a.pattern, types=types, momenta=mom, P=p, residual=tot,
                                     nonzero={k: v for k, v in nz.items()},
                                     graphs_with_histories=sorted({s for k, (c, _, _) in rows.items() if c
                                                                   for s in k.split("|")}))) + "\n")


if __name__ == "__main__":
    main()
