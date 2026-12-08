"""Colour factor of the single-trace spectator fan by direct Wick contraction,
independent of fan_trace_handles.py.

G(D,E,F) = E[ tr(X^m F) tr(ad_Y^m(D) E) ],  Y = X^dagger,  E[X_ab Y_cd] = d_ad d_bc,
          = sum_k (-1)^(m-k) C(m,k) sum_{tau in S_m} contraction of
            tr(X_1 ... X_m F) with tr(Y_1 O_1 ... Y_m O_m),  X_a -- Y_tau(a),
            O_k = D, O_m = E (1<=k<=m-1);  O_m = DE (k=m);  O_m = ED (k=0).
Index nodes i_0..i_m of the X-word; X_a--Y_b gives i_(a-1)=j'_b, i_a=j_b, so the
edge O_tau(a) runs i_(a-1) -> i_(tau^-1(tau(a)+1)) and F runs i_m -> i_0.

Checks:
 (a) [tr DEF] G = P_n(N) of fan_enum / closed_form, [tr DFE] G = (-1)^(n+1) [tr DEF] G;
 (b) per sigma: grouping tau by sigma'' = tau c tau^-1 (Y-gap labels, shifted to 0..m-1)
     reproduces w(sigma) N^(kappa(sigma c)-1) of Definition 1 term by term.
usage: python3 physical_wick.py nmax
"""
import sys
from itertools import permutations
from math import comb
from collections import defaultdict


def cycles_of(succ, nodes):
    seen, out = set(), []
    for s in nodes:
        if s in seen:
            continue
        c, x = [], s
        while x not in seen:
            seen.add(x)
            c.append(x)
            x = succ[x]
        out.append(c)
    return out


def contract(m, tau, k):
    """Return (single-trace word or None, number of empty loops) for one Wick term."""
    tinv = {tau[a]: a for a in range(1, m + 1)}
    O = {b: '' for b in range(1, m + 1)}
    if 1 <= k <= m - 1:
        O[k] = 'D'; O[m] = 'E'
    elif k == m:
        O[m] = 'DE'
    else:
        O[m] = 'ED'
    succ, lab = {}, {}
    for a in range(1, m + 1):
        b = tau[a]
        nb = b % m + 1
        succ[a - 1] = tinv[nb]
        lab[a - 1] = O[b]
    succ[m] = 0
    lab[m] = 'F'
    cyc = cycles_of(succ, range(m + 1))
    words = [''.join(lab[x] for x in c) for c in cyc]
    empty = sum(1 for w in words if w == '')
    full = [w for w in words if w]
    return full, empty


def canon(w):
    return min(w[i:] + w[:i] for i in range(len(w)))


def model_weight(sig0, m):
    """Definition 1: sigma on gaps 0..m-1, pi = sigma o c, weight w, exponent kappa-1."""
    pi = [sig0[(i + 1) % m] for i in range(m)]
    kappa = len(cycles_of({i: pi[i] for i in range(m)}, range(m)))
    p = m - 1
    w, g, d = 1, pi[p], 1
    while g != p:
        w += 1 + d * (-1) ** (m - 1 - g) * comb(m, m - 1 - g)
        g = pi[g]
        d += 1
    return w, kappa - 1


def run(n):
    m = n + 1
    DEF, DFE = defaultdict(int), defaultdict(int)
    per_sigma = defaultdict(lambda: defaultdict(int))
    multi_ok = True
    for t in permutations(range(1, m + 1)):
        tau = dict(zip(range(1, m + 1), t))
        tinv = {tau[a]: a for a in tau}
        # sigma'' = tau c_X tau^-1 on Y-labels, shifted to 0..m-1
        sig = [0] * m
        for g in range(1, m + 1):
            sig[g - 1] = tau[tinv[g] % m + 1] - 1
        sig = tuple(sig)
        for k in range(0, m + 1):
            s = (-1) ** (m - k) * comb(m, k)
            full, empty = contract(m, tau, k)
            if len(full) == 1:
                c = canon(full[0])
                if c == 'DEF':
                    DEF[empty] += s
                    per_sigma[sig][empty] += s
                elif c == 'DFE':
                    DFE[empty] += s
            else:
                # multi-trace: some factor must be a single-letter trace
                multi_ok &= any(len(w) == 1 for w in full)
    sign = (-1) ** (n + 1)
    assert all(DFE[e] == sign * DEF[e] for e in set(DEF) | set(DFE))
    assert multi_ok
    # per-sigma comparison with Definition 1
    for sig, poly in per_sigma.items():
        w, e = model_weight(sig, m)
        assert {x: c for x, c in poly.items() if c} == ({e: w} if w else {}), (sig, poly, w, e)
    # also sigmas with zero contribution
    nsig = len(per_sigma)
    return {e: c for e, c in sorted(DEF.items(), reverse=True) if c}, nsig


if __name__ == '__main__':
    nmax = int(sys.argv[1])
    for n in range(0, nmax + 1):
        poly, nsig = run(n)
        B = [poly.get(n - 2 * h, 0) for h in range(n // 2 + 1)]
        print('n=%d [trDEF]G B: %s   (trDFE = (-1)^(n+1) trDEF; multitrace has tr of one letter; '
              'per-sigma = Definition 1 on %d sigmas)' % (n, ' '.join(map(str, B)), nsig), flush=True)
