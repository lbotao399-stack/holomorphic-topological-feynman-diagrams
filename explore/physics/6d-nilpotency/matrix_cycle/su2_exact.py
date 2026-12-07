"""All 44 compositions of (Q^2)_{hbar^4} on su(2) functionals with jets, exact over Q.

Enumeration and signs: comp.apply_op (as comp.evaluate).  Colour: comp.colour_values (su(2), Kronecker metric).
Kernels: alternating-path integration (path_integral) extended by current insertions on several spokes;
a non-path graph with a nonzero colour raises.
O = b(T1) b(T3) d1 b(T3) d2 b(T3) d3 c(T3).  Outputs: seven ghosts, functional 0 colour T3 momentum u0,
functionals 1..6 colours T1,T3,T3,T3,T3,T3 and momenta order_five.momenta(3).
variant soft: u0 = 0 (the su2_soft.py functional); variant moving: u0 = (-1,3,-1); variant moving2: u0 = (2,-1,3)
and functional colours T1,T3,T3,T3,T3,T3 with the T1 placed on functional 2.
Usage: python su2_exact.py VARIANT [--only a|b,...]
"""
import json, sys, time
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from math import prod
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import comp
from comp import Op, apply_op, colour_values, su2
from kern import all_graphs
from colours import trees
from order_five import momenta
import path_integral as PI
from path_integral import ONE, CTX, GEN, X, P as PV, W, U, V, Y, substitute, monomial, in_current, integrate_box, \
    determinant, path_order

DRY = False
CLASSIFY = None
SAMPLE = []
frac = lambda poly: Fraction(str(poly))


def path_integral_jets(tree, sources, spoke=-1, insertion=ONE, jets=None):
    """path_integral with Prod_{a in jets[k]} (current of spoke k)_a inserted at each spoke k (tree spoke order)."""
    jets = jets or {}
    order, spoke_order, sign = path_order(tree)
    lam = [PV if sources[i] is None else tuple(CTX.constant(PI.fmpq(Fraction(c).numerator, Fraction(c).denominator))
                                               for c in sources[i]) for i in order]
    assert sum(s is None for s in sources) <= 1
    mark = spoke_order[spoke] if spoke >= 0 else -1
    jpos = {spoke_order[k]: comps for k, comps in jets.items()}
    n = tree.order

    def entry(j, current):
        e = substitute(insertion, 3, current) if mark == j else ONE
        for a in jpos.get(j, ()):
            e = e * current[a]
        return e

    @cache
    def moment(j, powers):
        if j == n:
            return monomial(tuple(-a - c for a, c in zip(X, lam[-1])), powers)
        b = lam[j + 1]
        advanced = tuple(U * a + V * c for a, c in zip(X, b))
        incoming = tuple(W * y + h - a - c for y, h, a, c in zip(Y, advanced, X, b))
        local = -((1 - W) ** 2) * determinant(X, b, Y) * monomial(incoming, powers)
        poly = CTX.constant(0)
        for degree, coefficient in in_current(local * entry(j + 1, tuple(-(1 - W) * y for y in Y))):
            poly += coefficient * transferred(j, degree)
        return integrate_box(poly)

    @cache
    def transferred(j, degree):
        advanced = tuple(U * a + V * c for a, c in zip(X, lam[j + 1]))
        return substitute(moment(j + 1, degree), 0, advanced)

    result = CTX.constant(0)
    for e, c in in_current(entry(0, tuple(-y for y in Y))):
        result += moment(0, e) * c
    result = sign * substitute(result, 0, lam[0])
    assert all(not any(k[:3] + k[6:]) for k, c in result.terms())
    return result


CT = {t.name: t for m in range(1, 5) for t in trees(m)}


def expand(factors):
    """factors: list of linear forms [(coef, spoke or None), ...] where spoke None means constant 1.
    Returns list of (coef, {spoke: [components]}) after multilinear expansion; each factor has a component."""
    out = [(Fraction(1), {})]
    for comps, a in factors:
        new = []
        for c, j in out:
            for cc, s in comps:
                d = {k: list(v) for k, v in j.items()}
                if s is not None:
                    d.setdefault(s, []).append(a)
                new.append((c * cc, d))
        out = new
    return [(c, {k: tuple(v) for k, v in d.items()}) for c, d in out if c]


def kernel(op1, op2, smap, jetloc, mom):
    """Exact kernel of hat op2 hat op1 at slot momenta mom (list of 3-vectors of Fractions)."""
    g1, g2 = op1.g, op2.g
    if g1 is None:                                       # hatQ_Gamma hatQ_0
        t2 = CT[g2.name]
        lam2 = [mom[s] for s in range(len(g2.outputs))]
        rest = iter(range(len(g2.outputs), len(g2.outputs) + 2))
        qslot = {k: next(rest) for k in (1, 2) if k not in smap}
        factors, const = [], Fraction(1)
        for tag, loc, a in jetloc:
            if loc[0] == 'o':
                factors.append(([(Fraction(1), loc[1])], a))
            elif loc[0] == 'i':
                lin = []
                for k in (1, 2):
                    if k in smap:
                        lin.append((Fraction(1), smap.index(k)))
                    else:
                        lin.append((Fraction(mom[qslot[k]][a]), None))
                factors.append((lin, a))
            else:
                const *= mom[loc[1]][a]
        tot = Fraction(0)
        for c, jets in expand(factors):
            tot += c * frac(path_integral_jets(t2, lam2, jets=jets))
        return const * tot
    if g2 is None:                                       # hatQ_0 hatQ_Gamma
        t1 = CT[g1.name]
        consumed = smap[0]
        rest = iter(range(2, 2 + len(g1.outputs)))
        lam1 = [tuple(x + y for x, y in zip(mom[0], mom[1])) if v == consumed else mom[next(rest)]
                for v in g1.outputs]
        jets, const = {}, Fraction(1)
        for tag, loc, a in jetloc:
            if loc[0] == 'i':
                jets.setdefault(loc[1], []).append(a)
            elif loc[0] == 'o':
                const *= mom[0][a] + mom[1][a]
            else:
                const *= mom[loc[1]][a]
        return const * frac(path_integral_jets(t1, lam1, jets={k: tuple(v) for k, v in jets.items()}))
    t1, t2 = CT[g1.name], CT[g2.name]
    consumed = [(j, v) for j, v in enumerate(smap) if v is not None]
    if len(consumed) != 1:
        raise NotImplementedError('outer operator consumes %d inner outputs' % len(consumed))
    j, v = consumed[0]
    lam2 = [mom[s] for s in range(len(g2.outputs))]
    rest = iter(range(len(g2.outputs), len(g2.outputs) + len(g1.outputs)))
    lam1 = [None if w == v else mom[next(rest)] for w in g1.outputs]
    ji, jo, const = {}, {}, Fraction(1)
    for tag, loc, a in jetloc:
        if loc[0] == 'i':
            ji.setdefault(loc[1], []).append(a)
        elif loc[0] == 'o':
            jo.setdefault(loc[1], []).append(a)
        else:
            const *= mom[loc[1]][a]
    ins = path_integral_jets(t1, lam1, jets={k: tuple(x) for k, x in ji.items()})
    val = path_integral_jets(t2, lam2, spoke=j, insertion=ins, jets={k: tuple(x) for k, x in jo.items()})
    return const * frac(val)


def is_path(name):
    try:
        path_order(CT[name])
        return True
    except ValueError:
        return False


def evaluate(op1, op2, O, O_cols, jets, func, f, mvec):
    Otags = [t for t, _ in O]
    N = func.N
    perms = np.array(list(permutations(range(N))), dtype=np.int64)
    psign = np.array([(-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1:]) for p in perms])
    total = Fraction(0)
    nhist = nker = 0
    kcache = {}
    for bind1 in permutations(Otags, op1.nin):
        terms1 = Counter()
        for c, m in apply_op(op1, O, bind1):
            terms1[m] += c
        terms1 = [(c, m) for m, c in terms1.items() if c]
        if not terms1:
            continue
        tags1 = [t for t, _ in terms1[0][1]]
        out1 = op1.outtags()
        for bind2 in permutations(tags1, op2.nin):
            terms2 = Counter()
            for c1, m1 in terms1:
                for c, m in apply_op(op2, m1, bind2):
                    terms2[m] += c1 * c
            slots = op2.outtags() + [t for t in out1 if t not in bind2] + \
                [t for t in Otags if t not in bind1 and t not in bind2]
            spos = {t: i for i, t in enumerate(slots)}
            C = Fraction(0)
            for m, c in terms2.items():
                if not c or any(ty != 'c' for _, ty in m):
                    continue
                order = [spos[t] for t, _ in m]
                inv = sum(1 for a in range(len(order)) for b in range(a + 1, len(order)) if order[a] > order[b])
                C += -c if inv & 1 else c
            if not C:
                continue
            nhist += 1
            G = colour_values((op1, op2), (bind1, bind2), O_cols, slots, [np.arange(N)] * N, func, f)[0]
            vals = G[tuple(perms.T)] * psign
            nz = np.nonzero(vals)[0]
            if len(nz) == 0:
                continue
            for g in (op1.g, op2.g):
                if g is not None and not is_path(g.name):
                    raise AssertionError('nonzero colour on the non-path graph ' + g.name)
            jetloc = []
            for t in Otags:
                for a in jets.get(t, ()):
                    if t in bind1:
                        jetloc.append((t, ('i', bind1.index(t)), a))
                    elif t in bind2:
                        jetloc.append((t, ('o', bind2.index(t)), a))
                    else:
                        jetloc.append((t, ('s', slots.index(t)), a))
            smap = tuple(b[1] if b[0] == op1.prefix else None for b in bind2)
            for r in nz:
                mom = [mvec[i] for i in perms[r]]
                if CLASSIFY is not None:
                    s0 = list(perms[r]).index(0)
                    n2 = len(op2.outtags())
                    n1 = len([t for t in op1.outtags() if t not in bind2])
                    if s0 < n2:
                        cat = 'outer Q0 output' if op2.g is None else 'outer graph output'
                    elif s0 < n2 + n1:
                        cat = 'inner Q0 output' if op1.g is None else 'inner graph output'
                    else:
                        tag = slots[s0]
                        cat = 'spectator ' + str(tag) + ' jets ' + str(jets.get(tag, ()))
                    CLASSIFY[cat] += 1
                    SAMPLE.append((op1, op2, smap, tuple(jetloc), mom))
                    continue
                key = (smap, tuple(jetloc), tuple(map(tuple, mom)))
                if key not in kcache:
                    kcache[key] = 0 if DRY else kernel(op1, op2, smap, jetloc, mom)
                    nker += 1
                total += C * int(vals[r]) * kcache[key]
    return total, nhist, nker


def main():
    ap = ArgumentParser()
    ap.add_argument('variant', choices=['soft', 'moving', 'moving2'])
    ap.add_argument('--only', default='')
    ap.add_argument('--out', default='')
    ap.add_argument('--dry', action='store_true')
    ap.add_argument('--classify', type=int, default=-1, help='classify the constant-ghost slot; compute K random kernels')
    a = ap.parse_args()
    global DRY, CLASSIFY
    DRY = a.dry
    if a.classify >= 0:
        CLASSIFY = Counter()
    dim, f = su2()
    e = np.eye(3, dtype=np.int64)
    O = tuple((('O', k), t) for k, t in enumerate(['b', 'b', 'b', 'b', 'c']))
    O_cols = {('O', 0): e[0], ('O', 1): e[2], ('O', 2): e[2], ('O', 3): e[2], ('O', 4): e[2]}
    jets = {('O', 2): (0,), ('O', 3): (1,), ('O', 4): (2,)}
    modes = [tuple(map(Fraction, m)) for m in momenta(3)]
    if a.variant == 'soft':
        u0, cols = (0, 0, 0), [e[2], e[0], e[2], e[2], e[2], e[2], e[2]]
    elif a.variant == 'moving':
        u0, cols = (-1, 3, -1), [e[2], e[0], e[2], e[2], e[2], e[2], e[2]]
    else:
        u0, cols = (2, -1, 3), [e[2], e[2], e[0], e[2], e[2], e[2], e[2]]
    mvec = [tuple(map(Fraction, u0))] + modes
    func = SimpleNamespace(F=1, N=7, Af=np.array([cols], dtype=np.float64))
    G = {m: all_graphs(m) for m in range(1, 5)}
    print('su(2) order 4 exact, variant', a.variant, 'momenta', [tuple(map(str, m)) for m in mvec], flush=True)
    E = {}
    t0 = time.time()
    for k in range(5):
        for ga in ([None] if k == 0 else G[k]):
            for gb in ([None] if k == 4 else G[4 - k]):
                ka = 'Q0' if ga is None else ga.name
                kb = 'Q0' if gb is None else gb.name
                if a.only and '%s|%s' % (ka, kb) not in a.only.split(','):
                    continue
                t1 = time.time()
                val, nh, nk = evaluate(Op(gb, 'i'), Op(ga, 'o'), O, O_cols, jets, func, f, mvec)
                kap = (ga.kappa if ga else 1) * (gb.kappa if gb else 1)
                E[(ka, kb)] = kap * val
                print('  %s|%s: weighted %s (histories %d, kernels %d, %.0fs)' % (ka, kb, kap * val, nh, nk,
                                                                                time.time() - t1), flush=True)
    if CLASSIFY is not None:
        import random
        print('constant-ghost slot categories over all nonzero-colour terms:', dict(CLASSIFY))
        rng = random.Random(4)
        pick = rng.sample(SAMPLE, min(a.classify, len(SAMPLE)))
        vals = []
        for op1, op2, smap, jl, mom in pick:
            vals.append(kernel(op1, op2, smap, list(jl), mom))
            print('   sampled kernel', op2.kind, op1.kind, smap, [x[1] for x in jl], '->', vals[-1], flush=True)
        print('sampled exact kernels:', len(vals), 'nonzero:', sum(1 for v in vals if v))
        return
    by = Counter()
    for (ka, kb), v in E.items():
        by[0 if ka == 'Q0' else int(ka[1])] += v
    print('weighted sums by outer loop order:', {k: str(by[k]) for k in range(5)})
    print('nonzero compositions:', sum(1 for v in E.values() if v), 'of', len(E))
    print('residual:', sum(E.values()))
    print('total time %.0fs' % (time.time() - t0))
    if a.out:
        json.dump(dict(variant=a.variant, momenta=[list(map(str, m)) for m in mvec],
                       compositions={'%s|%s' % k: str(v) for k, v in E.items()},
                       by_outer_order={k: str(by[k]) for k in range(5)}, residual=str(sum(E.values()))),
                  open(a.out, 'w'), indent=1)


if __name__ == '__main__':
    main()
