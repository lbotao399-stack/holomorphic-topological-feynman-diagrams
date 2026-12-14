"""Series-parallel periods I_q(G;alpha) by Beta reduction versus independent DE quadrature.

Exact side: series (e1,e2 at a degree-2 vertex) -> B(a1,a2), exponent a1+a2;
parallel (same end points) -> B(q-a1,q-a2), exponent a1+a2-q; bigon -> Gamma(a1)Gamma(a2)/Gamma(q).
Values as Fraction * sqrt(pi)^j.  k(G) from the recursion of the text.
Numerical side: subject/verification/vperiod.dexp (product DE rule in log t), no htk.
Run from the repo root: PYTHONPATH=subject/verification python3 subject/foundations/checks/sp_periods.py
"""
import itertools
import math
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp

import vperiod as VP


def gamma(x):
    """Gamma at x in (1/2)Z_{>0}: (Fraction, power of sqrt(pi))."""
    x = Fr(x)
    if x <= 0:
        raise ValueError("Gamma argument %s <= 0" % x)
    if x.denominator == 1:
        return Fr(math.factorial(int(x) - 1)), 0
    m = int(x - Fr(1, 2))
    return Fr(math.factorial(2 * m), 4 ** m * math.factorial(m)), 1


def mul(a, b):
    return a[0] * b[0], a[1] + b[1]


def div(a, b):
    return a[0] / b[0], a[1] - b[1]


def beta(a, b):
    return div(mul(gamma(a), gamma(b)), gamma(Fr(a) + Fr(b)))


def sp_value(edges, alpha, q):
    """edges: list of (u,v); alpha: exponents; returns (Fraction, sqrtpi power) or None if not SP."""
    E = [(min(u, v), max(u, v), Fr(a)) for (u, v), a in zip(edges, alpha)]
    q = Fr(q)
    val = (Fr(1), 0)
    while True:
        if len(E) == 2 and (E[0][0], E[0][1]) == (E[1][0], E[1][1]):
            a1, a2 = E[0][2], E[1][2]
            assert a1 + a2 == q, (a1, a2, q)
            return mul(val, div(mul(gamma(a1), gamma(a2)), gamma(q)))
        done = False
        for i, j in itertools.combinations(range(len(E)), 2):
            if (E[i][0], E[i][1]) == (E[j][0], E[j][1]):
                a1, a2 = E[i][2], E[j][2]
                val = mul(val, beta(q - a1, q - a2))
                new = (E[i][0], E[i][1], a1 + a2 - q)
                E = [e for k, e in enumerate(E) if k not in (i, j)] + [new]
                done = True
                break
        if done:
            continue
        deg = {}
        for u, v, _ in E:
            deg[u] = deg.get(u, 0) + 1
            deg[v] = deg.get(v, 0) + 1
        mids = [w for w, d in deg.items() if d == 2]
        if not mids:
            return None
        w = mids[0]
        inc = [k for k, e in enumerate(E) if w in e[:2]]
        i, j = inc
        a1, a2 = E[i][2], E[j][2]
        x = E[i][0] if E[i][1] == w else E[i][1]
        y = E[j][0] if E[j][1] == w else E[j][1]
        val = mul(val, beta(a1, a2))
        new = (min(x, y), max(x, y), a1 + a2)
        E = [e for k, e in enumerate(E) if k not in (i, j)] + [new]


def spanning_tree_complements(edges, nv):
    out = []
    N = len(edges)
    h = N - nv + 1
    for S in itertools.combinations(range(N), h):
        T = [e for e in range(N) if e not in S]
        parent = list(range(nv))

        def f(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        ok = True
        for e in T:
            a, b = f(edges[e][0]), f(edges[e][1])
            if a == b:
                ok = False
                break
            parent[a] = b
        if ok:
            out.append(S)
    return out


GRAPHS = {
    "theta": (2, [(0, 1)] * 3),
    "K4-e": (4, [(0, 1), (0, 2), (2, 1), (0, 3), (3, 1)]),
    "banana4": (2, [(0, 1)] * 4),
    "C3||C3": (3, [(0, 1), (0, 1), (1, 2), (1, 2), (0, 2), (0, 2)]),
}

CASES = [
    ("theta", (1, 1, 1), Fr(3, 2)),
    ("theta", (2, 2, 1), Fr(5, 2)),
    ("theta", (2, 2, 2), Fr(3)),
    ("K4-e", (1, 1, 1, 1, 1), Fr(5, 2)),
    ("K4-e", (2, 1, 1, 1, 2), Fr(7, 2)),
    ("K4-e", (2, 1, 1, 1, 1), Fr(3)),
    ("banana4", (3, 3, 3, 3), Fr(4)),
    ("C3||C3", (1, 1, 1, 1, 1, 1), Fr(3, 2)),
    ("C3||C3", (2, 2, 2, 1, 2, 1), Fr(5, 2)),
    ("C3||C3", (2, 2, 2, 2, 2, 2), Fr(3)),
]


def main():
    t0 = time.time()
    worst = 0.0
    for name, alpha, q in CASES:
        nv, edges = GRAPHS[name]
        N = len(edges)
        h = N - nv + 1
        assert sum(alpha) == q * h, (name, alpha, q)
        assert VP.convergence_margin(edges, nv, list(alpha), q) > 0, (name, alpha, q)
        if q.denominator > 2:
            continue
        r, j = sp_value(edges, alpha, q)
        exact = mp.mpf(r.numerator) / r.denominator * mp.pi ** (mp.mpf(j) / 2)
        comps = spanning_tree_complements(edges, nv)
        grids = {3: [(0.12, 4.0)], 4: [(0.12, 4.0), (0.08, 4.4)], 5: [(0.18, 4.0), (0.12, 4.4)],
                 6: [(0.3, 3.4), (0.2, 3.8)]}[N]
        rels = []
        for hstep, vmax in grids:
            num = VP.dexp(N, list(alpha), [(comps, float(q))], h=hstep, vmax=vmax)
            rels.append(float(abs(num - exact) / abs(exact)))
        worst = max(worst, rels[-1])
        print("%-8s q=%-4s alpha=%-20s exact=%s*pi^(%s)=%.12g  DE(finest)=%.12g  rel per grid %s"
              % (name, q, str(alpha), r, Fr(j, 2), float(exact), float(num), ["%.1e" % x for x in rels]))
    print("worst rel %.1e; %.1fs" % (worst, time.time() - t0))


if __name__ == "__main__":
    sys.exit(main())
