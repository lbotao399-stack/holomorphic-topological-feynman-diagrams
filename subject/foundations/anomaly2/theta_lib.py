"""Two-loop graphs at (H,0): standard theta labelling and the closed-form kernel (ANOMALY2.md, Theorem B).

Standard labelling of Theta(l1,l2,l3), m_k = l_k - 1 inner vertices on path k:
  vertices: v_{1,1..m1}, v_{2,1..m2}, v_{3,1..m3}, w, u   (u = root = last label)
  edges   : path 1, path 2, path 3; on path k: w -> v_{k,1} -> ... -> v_{k,m_k} -> u   (e(0) nearer w)
Closed form (exact rationals):
  K = (-1)^{H(H+1)/2 + l1 l2} * n1! n2! n3! / ((H+1)! m1! m2! m3!) * B(Lbar),   n_k = H - l_k,
  B(L) = sum_{T subset [m3], |T| = n1} sgn(T,T^c) det[L, V1, w_T] det[L, V2, w_{T^c}],
  Lbar = lam_w + sum_{k,j} (l_k - j)/l_k * lam_{k,j}.
"""
from fractions import Fraction as F
from itertools import combinations
from math import factorial


def theta_graph(l):
    """Standard labelled theta: (edges, labels) with labels[(k,j)] = vertex index, 'w', 'u'."""
    l1, l2, l3 = l
    lab, idx = {}, 0
    for k, lk in enumerate(l, start=1):
        for j in range(1, lk):
            lab[(k, j)] = idx
            idx += 1
    lab['w'] = idx
    lab['u'] = idx + 1
    edges = []
    for k, lk in enumerate(l, start=1):
        path = ['w'] + [(k, j) for j in range(1, lk)] + ['u']
        for a, b in zip(path[:-1], path[1:]):
            edges.append((lab[a], lab[b]))
    return edges, lab


def det(M):
    """Exact determinant (Fractions), Gaussian elimination."""
    A = [list(map(F, r)) for r in M]
    n = len(A)
    s = F(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None:
            return F(0)
        if p != c:
            A[c], A[p] = A[p], A[c]
            s = -s
        s *= A[c][c]
        for r in range(c + 1, n):
            f = A[r][c] / A[c][c]
            if f:
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return s


def bracket(vectors):
    """det of the H x H matrix whose columns are the given H-vectors."""
    H = len(vectors)
    return det([[vectors[c][r] for c in range(H)] for r in range(H)])


def perm_sign(seq):
    return -1 if sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j]) % 2 else 1


def split_pairing(A1, A2, W, H):
    """<A1, A2>_W = sum_{T, |T| = H - |A1|} sgn(T,T^c) [A1, w_T][A2, w_{T^c}] (lists of H-vectors)."""
    r = len(W)
    t = H - len(A1)
    if t < 0 or r - t != H - len(A2) or t > r:
        return F(0)
    tot = F(0)
    for T in combinations(range(r), t):
        Tc = [j for j in range(r) if j not in T]
        sg = perm_sign(list(T) + Tc)
        tot += sg * bracket(A1 + [W[j] for j in T]) * bracket(A2 + [W[j] for j in Tc])
    return tot


def full_sources(l, lam, H):
    """lam: dict label -> H-vector for every non-root label ((k,j) and 'w'); returns with root."""
    out = {key: [F(x) for x in v] for key, v in lam.items()}
    out['u'] = [-sum(out[key][i] for key in out) for i in range(H)]
    return out


def lambda_bar(l, lam, H):
    Lb = [F(x) for x in lam['w']]
    for k, lk in enumerate(l, start=1):
        for j in range(1, lk):
            Lb = [a + F(lk - j, lk) * F(b) for a, b in zip(Lb, lam[(k, j)])]
    return Lb


def closed_form(l, lam, H):
    """Theorem B: K_Theta(lam; 0) for the standard labelling; lam: dict over non-root labels."""
    l1, l2, l3 = l
    assert sum(l) == 2 * H + 1 and max(l) <= H
    m = [lk - 1 for lk in l]
    n = [H - lk for lk in l]
    C = F(factorial(n[0]) * factorial(n[1]) * factorial(n[2]),
          factorial(H + 1) * factorial(m[0]) * factorial(m[1]) * factorial(m[2]))
    sign = -1 if (H * (H + 1) // 2 + l1 * l2) % 2 else 1
    Lb = lambda_bar(l, lam, H)
    V = [[lam[(k, j)] for j in range(1, l[k - 1])] for k in (1, 2, 3)]
    B = split_pairing([Lb] + V[0], [Lb] + V[1], V[2], H)
    return sign * C * B


def thetas(H):
    """G_{H,0}(2) by Theorem A: (l1<=l2<=l3<=H, sum 2H+1)."""
    out = []
    for l3 in range(1, H + 1):
        for l2 in range(1, l3 + 1):
            l1 = 2 * H + 1 - l2 - l3
            if 1 <= l1 <= l2:
                out.append((l1, l2, l3))
    return sorted(out)


def aut_order(l):
    """|Aut Theta(l)| = 2 * prod (multiplicity of each length)! (edge permutations of parallel edges included)."""
    from collections import Counter
    r = 2
    for c in Counter(l).values():
        r *= factorial(c)
    return r


def lam_list(l, lam, H):
    """evaluate() format: rows for labels 0..nv-2 (root u excluded)."""
    edges, lab = theta_graph(l)
    inv = {v: key for key, v in lab.items()}
    return [list(map(F, lam[inv[v]])) for v in range(len(lab) - 1)]


def gamma_half(k):
    """Gamma(k + 1/2) / sqrt(pi), k >= 0 integer."""
    return F(factorial(2 * k), 4 ** k * factorial(k))


def closed_form_t1(l, lam, H):
    """T = 1 (D = H+1), kappa = 0: K_Theta(lam; 0) = pi * (returned rational); standard labelling.

    K = (-1)^{C(H,2)+l1 l2+1} (1/2) prod_k Gamma(H+3/2-l_k) / (Gamma(H+3/2) prod_k (l_k-1)!) Sp(V1; V2 | V3).
    """
    l1, l2, l3 = l
    D = H + 1
    assert sum(l) == 2 * D + 1 and max(l) <= D
    sign = -1 if (H * (H - 1) // 2 + l1 * l2 + 1) % 2 else 1
    g = F(1)
    for lk in l:
        g *= gamma_half(H + 1 - lk) / factorial(lk - 1)
    g /= gamma_half(H + 1)
    V = [[lam[(k, j)] for j in range(1, l[k - 1])] for k in (1, 2, 3)]
    return sign * F(1, 2) * g * split_pairing(V[0], V[1], V[2], H)
