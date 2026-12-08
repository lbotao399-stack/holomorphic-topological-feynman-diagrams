"""Independent check of the inherited cyclic-probe numerators P_{g,k}(R) (reconstruct_cyclic/graphXX.json).

At a rational core point R (9 chain sums) compute, from exact pointwise densities only,
  LHS_k(R) = |Aut g|^{-1} sum_{s in S_4} w_k(s) * prod_c R_c^{L_c-1} * int_{fractions} coef_s(t(R,x)) dx
with coef_s = D(t) U^{1/2} the cycle-Pfaffian density at sources P_s on vertices 6,7,8,(9)
(raw_four_ext.direct, identical to vcore.density_slice and htk.brute.density on 3250 facet checks),
w_k(s) = sign(s) * rank-N^k colour weight of order_four.oriented_sum, t_e = R_c x_e on chain c.
The fraction dependence is polynomial: fitted exactly (total degree <= 4 in the 4 free fractions,
70 rational nodes, 6 extra nodes verified), then integrated exactly on the simplices.
RHS_k(R) = prod_c R_c^{h_c} P_{g,k}(R) / (denominator * U(R)^5).
Claim: LHS_k = RHS_k (ratio 1) for every graph, rank power and point.
"""
import argparse
import json
import random
import sys
import time
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
from math import factorial, prod
from pathlib import Path

from flint import fmpq_mat, fmpq

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / 'deepen/o3/higher_orders'))
sys.path.insert(0, str(REPO / 'explore/ht-families/verify'))
import vcore
from raw_four_ext import direct
from order_four import ribbon, word, P

GRAPHS = json.loads((REPO / 'deepen/o3/higher_orders/four-loop-graphs.json').read_text())
CYC = REPO / 'deepen/o3/higher_orders/four_loop_reduction/reconstruct_cyclic'


def weights(edges):
    col = ribbon.colour_weight(10, edges, list(range(6, 10)))
    w = {}
    for s in permutations(range(4)):
        for t, br in col.items():
            if ribbon.canon_tau([tuple(s[j] for j in x) for x in t]) == word:
                for k, c in br.items():
                    w.setdefault(s, {}).setdefault(k, F(0))
                    w[s][k] += ribbon.perm_sign(s) * c
    return w


def monomials(nvar, deg):
    out = []
    for d in range(deg + 1):
        for combo in combinations_with_replacement(range(nvar), d):
            e = [0] * nvar
            for i in combo:
                e[i] += 1
            out.append(tuple(e))
    return out


def check_graph(g, rng, npoints, deg=4):
    chains = GRAPHS[g]['chains']
    aut = GRAPHS[g]['aut']
    edges = [e for c in chains for e in zip(c, c[1:])]
    net = vcore.Net(10, edges)
    lens = [len(c) - 1 for c in chains]
    w = weights(edges)
    entries = {e['N_power']: e for e in json.loads((CYC / ('graph%02d.json' % g)).read_text())}
    h = [L - 1 for L in lens]
    assert all(e['h'] == h for e in entries.values())
    assert all(e['edges'] == [[c[0], c[-1]] for c in chains] for e in entries.values())
    if not w:   # zero commutator colour tensor on the cyclic probe: both sides vanish
        assert not any(e['terms'] for e in entries.values())
        rec = {'graph': g, 'colour weight': 'identically zero', 'inherited numerator': 'empty'}
        print(json.dumps(rec), flush=True)
        return [rec]
    free = [(c, j) for c, L in enumerate(lens) for j in range(L - 1)]   # free fraction variables
    nvar = len(free)
    mons = monomials(nvar, deg)
    out = []
    for _ in range(npoints):
        R = [F(rng.randint(1, 12), rng.randint(1, 5)) for _ in range(9)]

        def times(xv):
            t = []
            for c, L in enumerate(lens):
                xs = [xv[free.index((c, j))] for j in range(L - 1)]
                xs.append(1 - sum(xs))
                t += [R[c] * x for x in xs]
            return t

        nodes = []
        while len(nodes) < len(mons) + 6:
            xv = []
            for c, L in enumerate(lens):
                # random interior rational point of the (L-1)-simplex
                cuts = sorted(F(rng.randint(1, 997), 1000) for _ in range(L - 1))
                parts = [b - a for a, b in zip([F(0)] + cuts, cuts + [F(1)])]
                if any(p <= 0 for p in parts):
                    break
                xv += parts[:-1]
            else:
                nodes.append(tuple(xv))
        vals = {k: [] for k in (0, 2, 4)}
        Uref = None
        for xv in nodes:
            t = times(xv)
            dens = {}
            for s in w:
                src = [[0, 0]] * 6 + [list(P[s[j]]) for j in range(3)]
                coef, U = direct(net, [fmpq(x.numerator, x.denominator) for x in t], src, 0)
                Uref = U if Uref is None else Uref
                assert U == Uref        # U depends on the chain sums only
                dens[s] = coef
            for k in vals:
                vals[k].append(sum(w[s].get(k, 0) * dens[s] for s in w))
        A = fmpq_mat([[fmpq(prod(F(x) ** a for x, a in zip(xv, m)).numerator,
                             prod(F(x) ** a for x, a in zip(xv, m)).denominator) for m in mons]
                      for xv in nodes[:len(mons)]])
        rec = {'graph': g, 'R': [str(r) for r in R]}
        for k in (0, 2, 4):
            e = entries.get(k, {'terms': [], 'denominator': 1})
            b = fmpq_mat([[fmpq(v.numerator, v.denominator)] for v in vals[k][:len(mons)]])
            sol = A.solve(b)
            coeffs = [F(int(sol[i, 0].p), int(sol[i, 0].q)) for i in range(len(mons))]
            for xv, v in zip(nodes[len(mons):], vals[k][len(mons):]):
                assert sum(c * prod(x ** a for x, a in zip(xv, m)) for c, m in zip(coeffs, mons)) == v, \
                    ('fraction polynomial degree exceeded', g, k)
            integral = F(0)
            for c, m in zip(coeffs, mons):
                if not c:
                    continue
                term = c
                for ch, L in enumerate(lens):
                    a = [m[free.index((ch, j))] for j in range(L - 1)]
                    term *= F(prod(factorial(x) for x in a), factorial(sum(a) + L - 1))
                integral += term
            lhs = integral * prod(R[c] ** (L - 1) for c, L in enumerate(lens)) / aut
            P_R = sum(c * prod(r ** p for r, p in zip(R, power)) for power, c in e['terms'])
            rhs = prod(r ** hh for r, hh in zip(R, h)) * P_R / (e['denominator'] * Uref ** 5)
            rec['N^%d' % k] = str(lhs / rhs) if rhs else ('0=0' if lhs == 0 else 'rhs=0,lhs=%s' % lhs)
        print(json.dumps(rec), flush=True)
        out.append(rec)
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--graphs', default='3,11,39')
    ap.add_argument('--points', type=int, default=1)
    ap.add_argument('--json', default=None)
    a = ap.parse_args()
    rng = random.Random(7)
    if '-' in a.graphs:
        lo, hi = map(int, a.graphs.split('-'))
        idx = range(lo, hi + 1)
    else:
        idx = [int(x) for x in a.graphs.split(',')]
    res = []
    t0 = time.time()
    for g in idx:
        res += check_graph(g, rng, a.points)
        print('elapsed %.1fs' % (time.time() - t0), flush=True)
    if a.json:
        Path(a.json).write_text(json.dumps(res, indent=1))
