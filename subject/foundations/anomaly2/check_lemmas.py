"""Checks of Lemma R (rank), Lemma W (weight), Corollary H3 and the kernel table; exact rationals.

R1  K_G(g lam) = det(g)^n K_G(lam): thetas (n=2) and polygons C_{H+1} (n=1), H = 2..5, via evaluate()
R2  span(lam) != C^H  =>  K_G(lam) = 0: thetas H = 2..5, via evaluate()
W   half-edge weight typings wt in {0,1}: vertex sum 1, edge sum 1; count on thetas with one leg per
    bivalent vertex (expected 0, n = 2), on polygons C_{H+1} (control, n = 1)
H1  H = 1: G_{1,0}(2) = {Theta_111}; K = lam_w^2/2 with a leg at w (quartic vertex), evaluate()
H3  anomaly sources at H = 3: K_133 = -Delta^2/432, K_223 = 0 (closed form and evaluate());
    Alt_4 C_Theta = 0 for gl_2, gl_3, gl_4, sl_2 (cyclic), so_4; control: one-loop C_4 gives
    sum_tau sgn(tau) K C != 0 (symmetrized ad-trace)
T   anomaly sources: which K_Theta vanish identically, H = 2..9 (3 random integer source sets each)
"""
import sys
import os
import time
import random
import itertools
from fractions import Fraction as F
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'code'))
sys.path.insert(0, os.path.join(REPO, 'subject', 'evaluator'))
sys.path.insert(0, HERE)
from theta_lib import theta_graph, thetas, closed_form, lam_list, det, bracket, perm_sign  # noqa: E402
from evaluate import evaluate  # noqa: E402

rng = random.Random(14122026)
counts = {}


def tally(key, ok):
    a, b = counts.get(key, (0, 0))
    counts[key] = (a + bool(ok), b + 1)
    return ok


def ev(edges, H, lam):
    r = evaluate(edges, H, 0, lam)
    assert r.kind == 'exact'
    return r.value.get('1', F(0))


def polygon(H):
    nv = H + 1
    return [(i, (i + 1) % nv) for i in range(nv)]


def rand_mat(H):
    while True:
        g = [[F(rng.randint(-3, 3)) for _ in range(H)] for _ in range(H)]
        d = det(g)
        if d != 0:
            return g, d


def act(g, v):
    return [sum(g[i][j] * v[j] for j in range(len(v))) for i in range(len(v))]


def check_R():
    for H in range(2, 6):
        graphs = [(theta_graph(l)[0], 2 * H, 2, str(l)) for l in thetas(H)] + [(polygon(H), H + 1, 1, 'C%d' % (H + 1))]
        for edges, nv, n, name in graphs:
            lam = [[F(rng.randint(-6, 6), rng.randint(1, 3)) for _ in range(H)] for _ in range(nv - 1)]
            g, d = rand_mat(H)
            tally('R1 covariance det(g)^n', ev(edges, H, [act(g, v) for v in lam]) == d ** n * ev(edges, H, lam))
            if n == 2:
                normal = [F(rng.randint(1, 5)) for _ in range(H)]
                deg = []
                for v in lam:            # project to the hyperplane normal . v = 0
                    s = sum(a * b for a, b in zip(normal, v)) / sum(a * a for a in normal)
                    deg.append([a - s * b for a, b in zip(v, normal)])
                tally('R2 rank-deficient sources give 0', ev(edges, H, deg) == 0)


def weight_typings(edges, nv, legs):
    """Number of wt: half-edges -> {0,1} with internal edge sums 1 and vertex sums 1 (leg weight forced)."""
    cnt = 0
    for heads in itertools.product((0, 1), repeat=len(edges)):   # which end of edge e carries weight 1
        inner = [0] * nv
        for e, hd in enumerate(heads):
            inner[edges[e][hd]] += 1
        ok = all((inner[v] in (0, 1)) if v in legs else (inner[v] == 1) for v in range(nv))
        cnt += ok
    return cnt


def check_W():
    out = []
    for H in range(1, 6):
        for l in thetas(H):
            edges, lab = theta_graph(l)
            legs = [lab[k] for k in lab if k not in ('w', 'u')]
            c = weight_typings(edges, len(lab), legs)
            tally('W weight typings on thetas = 0', c == 0)
            out.append((l, c))
        c1 = weight_typings(polygon(H), H + 1, list(range(H + 1)))
        tally('W control: polygon typings > 0', c1 > 0)
        out.append(('C%d' % (H + 1), c1))
    print('W typing counts:', out)


def check_H1():
    for _ in range(3):
        lw = F(rng.randint(-9, 9), rng.randint(1, 4))
        edges, lab = theta_graph((1, 1, 1))
        tally('H1 K_Theta111 = lam_w^2/2', ev(edges, 1, [[lw]]) == lw ** 2 / 2 == closed_form((1, 1, 1), {'w': [lw]}, 1))


def lie_gl(N):
    basis = [(i, j) for i in range(N) for j in range(N)]
    d = len(basis)
    E = np.zeros((d, N, N), dtype=object)
    for k, (i, j) in enumerate(basis):
        E[k, i, j] = 1
    f = np.einsum('aij,bjk,cki->abc', E, E, E) - np.einsum('aij,cjk,bki->abc', E, E, E)
    kinv = np.einsum('aij,bji->ab', E, E)          # trace form on matrix units is a permutation, self-inverse
    return f.astype(object), kinv.astype(object)


def lie_so4():
    N = 4
    basis = [(i, j) for i in range(N) for j in range(i + 1, N)]
    d = len(basis)
    E = np.zeros((d, N, N), dtype=object)
    for k, (i, j) in enumerate(basis):
        E[k, i, j], E[k, j, i] = 1, -1
    f = np.einsum('aij,bjk,cki->abc', E, E, E) - np.einsum('aij,cjk,bki->abc', E, E, E)
    gram = np.einsum('aij,bji->ab', E, E)            # = -2 Id
    kinv = np.array([[F(-1, 2) if a == b else F(0) for b in range(d)] for a in range(d)], dtype=object)
    assert all(gram[a, a] == -2 for a in range(d))
    return f, kinv


def lie_sl2():
    f = np.zeros((3, 3, 3), dtype=object)
    for p in itertools.permutations(range(3)):
        f[p] = perm_sign(list(p))
    return f, np.eye(3, dtype=int).astype(object)


def theta_colour(l, xs, f, kinv):
    """C_Theta: f at w and u on (path1, path2, path3) ends, f(in, x, out) at bivalent vertices, kinv on edges."""
    it = iter(xs)
    mats = []
    for lk in l:
        M = kinv.copy()
        for _ in range(lk - 1):
            x = next(it)
            M = M.dot(np.einsum('ibo,b->io', f, x)).dot(kinv)
        mats.append(M)
    return np.einsum('abc,ad,be,cf,def->', f, mats[0], mats[1], mats[2], f)


def polygon_colour(xs, f, kinv):
    M = np.eye(f.shape[0], dtype=int).astype(object)
    for x in xs:
        M = M.dot(np.einsum('ibo,b->io', f, x)).dot(kinv)
    return np.trace(M)


def check_H3():
    H = 3
    for _ in range(3):
        ps = [[F(rng.randint(-9, 9)) for _ in range(3)] for _ in range(3)]
        ps.append([-sum(p[i] for p in ps) for i in range(3)])
        D = bracket(ps[:3])
        for l, expect in (((1, 3, 3), -D ** 2 / 432), ((2, 2, 3), F(0))):
            edges, lab = theta_graph(l)
            slots = sorted(k for k in lab if k not in ('w', 'u'))
            lam = {slots[i]: ps[i] for i in range(4)}
            lam['w'] = [F(0)] * 3
            tally('H3 K_133 = -Delta^2/432, K_223 = 0 (closed form, evaluate)',
                  closed_form(l, lam, H) == expect == ev(edges, H, lam_list(l, lam, H)))
    algebras = [('gl2',) + lie_gl(2), ('gl3',) + lie_gl(3), ('gl4',) + lie_gl(4), ('sl2',) + lie_sl2(), ('so4',) + lie_so4()]
    for name, f, kinv in algebras:
        d = f.shape[0]
        for _ in range(2):
            xs = [np.array([rng.randint(-3, 3) for _ in range(d)], dtype=object) for _ in range(4)]
            alt = {}
            for l in thetas(3):
                alt[l] = sum(perm_sign(list(t)) * theta_colour(l, [xs[i] for i in t], f, kinv)
                             for t in itertools.permutations(range(4)))
            tally('H3 Alt_4 C_Theta = 0 (gl2, gl3, gl4, sl2, so4)', all(v == 0 for v in alt.values()))
            sym = sum(theta_colour((1, 3, 3), [xs[i] for i in t], f, kinv) for t in itertools.permutations(range(4)))
            # control: one loop, K_C4 antisymmetric, odd legs -> symmetrized ad-trace
            ps = [[F(rng.randint(-9, 9)) for _ in range(3)] for _ in range(3)]
            ps.append([-sum(p[i] for p in ps) for i in range(3)])
            tot = F(0)
            for t in itertools.permutations(range(4)):
                K = ev(polygon(3), 3, [ps[t[i]] for i in range(3)])
                tot += perm_sign(list(t)) * K * F(polygon_colour([xs[t[i]] for i in range(4)], f, kinv))
            tally('H3 control: one-loop sum_tau sgn K_C4 C_poly != 0', tot != 0)
            print('  H3', name, 'Alt C_Theta:', {k: int(v) if v == int(v) else v for k, v in alt.items()},
                  ' Sym C_133:', sym, ' one-loop control:', tot)


def check_table():
    rows = []
    for H in range(2, 10):
        row = []
        for l in thetas(H):
            edges, lab = theta_graph(l)
            inner = [k for k in lab if k not in ('w', 'u')]
            nz = 0
            for _ in range(3):
                lam = {k: [F(rng.randint(-20, 20)) for _ in range(H)] for k in inner}
                lam[inner[-1]] = [-sum(lam[k][i] for k in inner[:-1]) for i in range(H)]
                lam['w'] = [F(0)] * H
                nz += closed_form(l, lam, H) != 0
            row.append('%s:%s' % (''.join(map(str, l)) if H < 10 else l, 'nz' if nz else '0'))
            if H >= 4:
                tally('T H>=4: every anomaly kernel nonzero', nz > 0)
            if H == 2 or l == (2, 2, 3):
                tally('T H=2 and Theta_223 at H=3: anomaly kernel 0', nz == 0)
        rows.append('H=%d  %s' % (H, '  '.join(row)))
    print('\n'.join(rows))


def main():
    t0 = time.time()
    check_R()
    print('R done (%.1f s)' % (time.time() - t0))
    check_W()
    check_H1()
    check_H3()
    print('H3 done (%.1f s)' % (time.time() - t0))
    check_table()
    allok = True
    for key in sorted(counts):
        a, b = counts[key]
        print('%-62s %d/%d' % (key, a, b))
        allok &= a == b
    print('RESULT check_lemmas: %s  (%.1f s)' % ('PASS' if allok else 'FAIL', time.time() - t0))


if __name__ == '__main__':
    main()
