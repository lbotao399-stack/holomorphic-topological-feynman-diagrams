#!/usr/bin/env python3
"""Signed twisted anomaly from the twisted-physical field dictionary, H = 1..5.  See SIGN.md.

Extends ../norm_anomaly.py (run silently first; its N_F and its 37 checks are reused, the file is not changed).

A. norm_anomaly.py replay: N_F, kappa^tw_NORM := S_H/(H!(2 pi i)^H).
B. dictionary: Clifford module Lambda^{0,*}C^H, LM volume element, twisting parameter = vacuum, delta psi = Gamma^mu eps d_mu phi;
   basis-free check in tensor-product gamma matrices with random O(2H) frames; explicit Euclidean 4d N=1 (Q-bar and Q twists);
   (chi, E) ~ ((-1)^{H+1} chi, Ebar).
C. direct twisted anomaly: delta_c log Z, Z = Ber(dbar + A)^{-1} (V even), abelian flat plane waves, momentum space,
   exact (sympy) H = 1, 2, 3 and anisotropic gauge fixing at H = 2; double precision with Grundmann-Moeller cubature H = 2..5.
D. physical side: holomorphic-scheme coefficient = (H+1) x symmetric consistent coefficient (counterterm linear algebra, H = 1, 2, 3);
   kappa^phys = chi (i/2pi)^H/H!; signed table.
E. rows; F. Konishi.

usage (REPO root):
  python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/physics/sign/sign_dictionary.py
stdout only (redirected to subject/physics/sign/sign_dictionary.log); no file is written.
"""
import sys

sys.dont_write_bytecode = True
import contextlib
import io
import itertools
import random
import runpy
import time
from fractions import Fraction as Fr
from math import comb, factorial
from pathlib import Path

import numpy as np
import sympy as sp

T0 = time.time()
np.seterr(all="ignore")   # spurious matmul FP flags of the macOS Accelerate build; every check is np.allclose (NaN fails)
I, pi = sp.I, sp.pi
HERE = Path(__file__).resolve().parent
OK = []


def check(name, cond):
    OK.append(bool(cond))
    print("  [%s] %s" % ("ok" if cond else "FAIL", name))


# =============================================================================================== A
print("A. replay of norm_anomaly.py (silent): N_F, kappa^tw_NORM")
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    NA = runpy.run_path(str(HERE.parent / "norm_anomaly.py"), run_name="norm_anomaly_replay")
na_ok = all(NA["OK"]) and len(NA["OK"]) == 37
check("norm_anomaly.py: 37/37 checks true on replay", na_ok)
NF = NA["NF"]
kNORM = {}
for H in range(1, 6):
    kNORM[H] = sp.simplify(NF[H] * sp.Rational((-1) ** H, factorial(H)))          # (N_F c_H H!)/H! = (omega_1/Delta)/H!
    check("H=%d N_F = (-2 pi i)^-H; NORMALIZATION 1.4: kappa^tw_NORM = N_F c_H H! / H! = %s per unit S_H"
          % (H, kNORM[H]), sp.simplify(kNORM[H] - 1 / (factorial(H) * (2 * pi * I) ** H)) == 0)


# =============================================================================================== B
def subsets(H):
    return [frozenset(s) for k in range(H + 1) for s in itertools.combinations(range(H), k)]


def fock_ops(H):
    """e_b = dzbar^b wedge, i_a = contraction with d/dzbar^a on Lambda^{0,*}C^H (basis: subsets, |S| = q); grading (-1)^q."""
    B = subsets(H)
    idx = {s: i for i, s in enumerate(B)}
    n = len(B)
    E = [np.zeros((n, n)) for _ in range(H)]
    Io = [np.zeros((n, n)) for _ in range(H)]
    for s in B:
        for b in range(H):
            sg = (-1) ** sum(1 for x in s if x < b)
            if b not in s:
                E[b][idx[s | {b}], idx[s]] = sg
            else:
                Io[b][idx[s - {b}], idx[s]] = sg
    grade = np.array([(-1) ** len(s) for s in B], dtype=float)
    return E, Io, grade


print("B1. S = Lambda^{0,*}C^H: c(dzbar^a) = sqrt2 e_a, c(dz^a) = -2 sqrt2 i_a; c(e)^2 = -|e|^2; "
      "omega_C = i^H c(dx^1)c(dy^1)...c(dx^H)c(dy^H) (Lawson-Michelsohn)")
r2 = np.sqrt(2.0)
for H in range(1, 6):
    E, Io, grade = fock_ops(H)
    n = 2 ** H
    cz = [-2 * r2 * Io[a] for a in range(H)]
    czb = [r2 * E[a] for a in range(H)]
    cx = [(cz[a] + czb[a]) / 2 for a in range(H)]
    cy = [(cz[a] - czb[a]) / 2j for a in range(H)]
    frame = [m for a in range(H) for m in (cx[a], cy[a])]                       # complex orientation dx^1 dy^1 ... dx^H dy^H
    cliff = all(np.allclose(frame[m] @ frame[k] + frame[k] @ frame[m], -2 * np.eye(n) * (m == k))
                for m in range(2 * H) for k in range(2 * H))
    om = (1j) ** H * np.linalg.multi_dot(frame) if H > 0 else np.eye(n)
    lam = np.allclose(om, np.diag(grade))
    vac = np.zeros(n)
    vac[0] = 1.0
    kills = all(np.allclose(cz[a] @ vac, 0) for a in range(H))
    ker = np.linalg.matrix_rank(np.vstack(cz)) == n - 1                           # common kernel of c(dz^a) is one-dimensional
    # Dirac operator on plane waves e^{iK.x}: sum_mu c(e_mu) i K_mu = sqrt2 (dbar - Q*/2), dbar -> (i/2) kbar.e, Q* -> 2i k.i
    rng0 = np.random.default_rng(H)
    Kx, Ky = rng0.normal(size=H), rng0.normal(size=H)
    kap, kapb = Kx - 1j * Ky, Kx + 1j * Ky
    Dirac = sum(cx[a] * 1j * Kx[a] + cy[a] * 1j * Ky[a] for a in range(H))
    dbar = sum(0.5j * kapb[a] * E[a] for a in range(H))
    Qs = sum(2j * kap[a] * Io[a] for a in range(H))
    dirac_ok = np.allclose(Dirac, r2 * (dbar - Qs / 2)) and np.allclose(Dirac @ Dirac, -np.sum(Kx ** 2 + Ky ** 2) * np.eye(n) * (-1))
    # Gamma^mu eps d_mu phi at eps = vacuum: coefficient of d_{z^a} vanishes, coefficient of d_{zbar^a} = sqrt2 dzbar^a
    #   sum_mu c(e_mu) d_mu = sum_a c(dz^a) d_{z^a} + c(dzbar^a) d_{zbar^a}
    img = np.array([czb[a] @ vac for a in range(H)])
    img_ok = all(np.isclose(img[a][1 + a], r2) and np.count_nonzero(np.abs(img[a]) > 1e-12) == 1 for a in range(H))
    odd = all(grade[np.argmax(np.abs(img[a]))] == -1 for a in range(H))
    check("H=%d Clifford relations; omega_C = (-1)^q on Lambda^{0,q} (S+ = Lambda^{0,even}); vacuum = unique spinor killed by all "
          "c(dz^a); Dirac = sqrt2(dbar - Q*/2), Dirac^2 = -Delta (convention U); Gamma^mu eps d_mu phi = sqrt2 dbar phi "
          "in Lambda^{0,1} subset S-" % H, cliff and lam and kills and ker and dirac_ok and img_ok and odd)


def gammas(H):
    """Euclidean gamma matrices, {g^m, g^n} = 2 delta (Hermitian), tensor-product construction."""
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]])
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    one = np.eye(2, dtype=complex)
    out = []
    for a in range(H):
        for s in (s1, s2):
            m = np.array([[1.0 + 0j]])
            for b in range(H):
                m = np.kron(m, s3 if b < a else (s if b == a else one))
            out.append(m)
    return out


def twist_data(cmat, eps):
    """from Gamma^mu eps d_mu phi: Qbar-exact directions, holomorphic coordinates, complex orientation sign, omega_c."""
    H = len(cmat) // 2
    M = np.array([cm @ eps for cm in cmat]).T                    # M[i, mu] = (c^mu eps)_i
    rk = np.linalg.matrix_rank(M, tol=1e-9)
    u, s, vh = np.linalg.svd(M)
    Z = vh[rk:].conj()                                            # rows z^a = sum_mu Z[a, mu] x^mu with M Z^T = 0
    real = np.array([v for a in range(Z.shape[0]) for v in (Z[a].real, Z[a].imag)])
    sc = int(np.sign(np.linalg.det(real)))
    om_x = (1j) ** H * np.linalg.multi_dot(cmat)
    om_c = sc * om_x
    return rk, Z, sc, om_c, M


print("B2. basis-free: random O(2H) frame, eps = vacuum of the rotated complex structure; complex structure re-derived from "
      "Gamma^mu eps d_mu phi alone")
rngB = np.random.default_rng(20261214)
for H in range(1, 6):
    g = gammas(H)
    c0 = [1j * m for m in g]                                      # c^2 = -1
    res = []
    for detO in (+1, -1):
        A = rngB.normal(size=(2 * H, 2 * H))
        O, _ = np.linalg.qr(A)
        if np.sign(np.linalg.det(O)) != detO:
            O[:, 0] *= -1
        cr = [sum(O[m, k] * c0[k] for k in range(2 * H)) for m in range(2 * H)]          # c(e'_m), e'_m = O e
        dz = [cr[2 * a] + 1j * cr[2 * a + 1] for a in range(H)]                            # c(dz'^a)
        u, s, vh = np.linalg.svd(np.vstack(dz))
        eps = vh[-1].conj()                                                                  # common null vector
        pure = np.allclose(np.vstack(dz) @ eps, 0)
        rk, Z, sc, om_c, M = twist_data(c0, eps)
        om_x = (1j) ** H * np.linalg.multi_dot(c0)
        chi_x = np.vdot(eps, om_x @ eps).real
        ok = (pure and rk == H and np.allclose(om_c @ eps, eps) and np.allclose(om_c @ M, -M) and sc == detO
              and np.isclose(abs(chi_x), 1))
        res.append((detO, sc, round(chi_x), ok))
    print("  H=%d (det O, complex-orientation sign, x-chirality of eps): %s" % (H, [(a, b, c) for a, b, c, _ in res]))
    check("H=%d eps in S+_c and Gamma^mu eps in S-_c for both orientation classes of the twisting spinor" % H,
          all(r[3] for r in res))

print("B3. Euclidean 4d N=1: sigma^m = (-i sigma_vec, 1), sigmabar^m = (i sigma_vec, 1), gamma^m = [[0, sigma],[sigmabar, 0]] on "
      "(psi_alpha, chibar^alphadot); delta psi_alpha = i sqrt2 (sigma^m xibar)_alpha d_m phi + sqrt2 xi_alpha F")
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]])
sz = np.array([[1, 0], [0, -1]], dtype=complex)
sig = [-1j * sx, -1j * sy, -1j * sz, np.eye(2, dtype=complex)]
sigb = [1j * sx, 1j * sy, 1j * sz, np.eye(2, dtype=complex)]
g4 = [np.block([[np.zeros((2, 2)), sig[m]], [sigb[m], np.zeros((2, 2))]]) for m in range(4)]
cl4 = all(np.allclose(g4[m] @ g4[k] + g4[k] @ g4[m], 2 * np.eye(4) * (m == k)) for m in range(4) for k in range(4))
c4 = [1j * m for m in g4]
om4x = (1j) ** 2 * np.linalg.multi_dot(c4)
undotted_x = np.vdot(np.array([1, 0, 0, 0]), om4x @ np.array([1, 0, 0, 0])).real
out = []
for name, eps in (("Qbar twist, xibar^1 = 1 (BGKWWY eq. 3: Q = Q_{-dot})", np.array([0, 0, 1, 0], dtype=complex)),
                  ("Q twist, xi_1 = 1 (LLC: Q_-)", np.array([1, 0, 0, 0], dtype=complex))):
    rk, Z, sc, om_c, M = twist_data(c4, eps)
    chi_und = np.vdot(np.array([1, 0, 0, 0]), om_c @ np.array([1, 0, 0, 0])).real
    chi_eps = np.vdot(eps, om_c @ eps).real
    out.append((name, sc, chi_und, chi_eps, np.allclose(om_c @ M, -M)))
    print("  %-55s complex orientation = %+d x (x^1x^2x^3x^4); chirality_c(undotted) = %+d, chirality_c(eps) = %+d"
          % (name, sc, round(chi_und), round(chi_eps)))
print("  x-orientation: omega_x(undotted) = %+d" % round(undotted_x))
check("4d N=1: Qbar twist -> psi_alpha (undotted, partner of the Qbar-closed phi in R) in S-_c, xibar in S+_c; Q twist -> "
      "psibar (dotted, partner of phibar in Rbar) in S-_c', orientation c' = - orientation c",
      cl4 and out[0][4] and out[1][4] and round(out[0][2]) == -1 and round(out[0][3]) == 1 and round(out[1][2]) == 1
      and round(out[1][3]) == 1 and out[0][1] == -out[1][1])

print("B4. (chi, E) ~ ((-1)^{H+1} chi, Ebar): charge conjugation C c^mu C^-1 = -(c^mu)^T pairs S+ with S^{(-1)^H}")
for H in range(1, 6):
    c0 = [1j * m for m in gammas(H)]
    n = 2 ** H
    # solve C c^mu + (c^mu)^T C = 0 for all mu
    Lsys = np.vstack([np.kron(np.eye(n), cm.T) + np.kron(cm.T, np.eye(n)) for cm in c0])  # vec(C c) + vec(c^T C), row-major
    ev, V = np.linalg.eigh(Lsys.conj().T @ Lsys)                                           # null vector, n^2 x n^2 only
    Cm = V[:, 0].reshape(n, n)
    inv = all(np.allclose(Cm @ cm, -cm.T @ Cm, atol=1e-9) for cm in c0) and np.linalg.matrix_rank(Cm) == n
    om = (1j) ** H * np.linalg.multi_dot(c0)
    rel = np.allclose(om.T @ Cm, (-1) ** H * Cm @ om, atol=1e-9)
    X = sp.Matrix(2, 2, sp.symbols("x0:4"))
    chdual = sp.expand(((-X.T) ** (H + 1)).trace() - (-1) ** (H + 1) * (X ** (H + 1)).trace()) == 0
    check("H=%d invariant bilinear C exists; omega^T C = (-1)^H C omega  =>  (S^chi)^* = S^{(-1)^H chi}; psibar in "
          "S^{(-1)^{H+1} chi} x Ebar; tr_Ebar X^{H+1} = (-1)^{H+1} tr_E X^{H+1}" % H, inv and rel and chdual)


# =============================================================================================== C
def target_T(K, H):
    """int c dA_1 ^ ... ^ dA_H per (2pi)^{2H} delta, c = 1, A_j = kbar_j.dzbar e^{iP_j x}: (i/2)^H det(k) det(kbar) (-1)^{H(H-1)/2}
    (-1)^{H(H-1)/2} (-2i)^H = |det k|^2."""
    return sp.Abs(sp.Matrix([[K[j][a] for a in range(H)] for j in range(1, H + 1)]).det()) ** 2


def target_wedge(K, H):
    """same, by explicit wedge in the Grassmann algebra (dz^a -> a, dzbar^a -> H+a), complex orientation."""
    res = {(): sp.Integer(1)}
    for j in range(1, H + 1):
        f = {}
        for a in range(H):
            for b in range(H):
                f[(a, H + b)] = f.get((a, H + b), 0) + I / 2 * K[j][a] * sp.conjugate(K[j][b])
        new = {}
        for k1, v1 in res.items():
            for k2, v2 in f.items():
                if set(k1) & set(k2):
                    continue
                w = list(k1 + k2)
                sg = 1
                for i in range(len(w)):
                    for l in range(len(w) - 1 - i):
                        if w[l] > w[l + 1]:
                            w[l], w[l + 1] = w[l + 1], w[l]
                            sg = -sg
                new[tuple(w)] = new.get(tuple(w), 0) + sg * v1 * v2
        res = new
    coef = sp.expand(res.get(tuple(range(2 * H)), 0))
    return sp.expand(coef * (-1) ** (H * (H - 1) // 2) * (-2 * I) ** H)


def momenta(H, seed):
    rng = random.Random(seed)
    K = [[sp.Rational(rng.randint(-5, 5), rng.randint(1, 3)) + I * sp.Rational(rng.randint(-5, 5), rng.randint(1, 3))
          for a in range(H)] for j in range(H)]
    K0 = [-sum(K[j][a] for j in range(H)) for a in range(H)]
    return [K0] + K


def sym_ops(H):
    B = subsets(H)
    idx = {s: i for i, s in enumerate(B)}

    def wedge(u):
        M = sp.zeros(len(B))
        for s in B:
            for b in range(H):
                if b in s or u[b] == 0:
                    continue
                M[idx[s | {b}], idx[s]] += (-1) ** sum(1 for x in s if x < b) * u[b]
        return M

    def iota(m):
        M = sp.zeros(len(B))
        for s in B:
            for a in range(H):
                if a not in s or m[a] == 0:
                    continue
                M[idx[s - {a}], idx[s]] += (-1) ** sum(1 for x in s if x < a) * m[a]
        return M

    return wedge, iota, [(-1) ** len(s) for s in B]


def routing(K, sig, H):
    """propagator j = 1..H+1 (left to right) in Str(P A_sig1 ... P A_sigH P B): momentum K + R_j, R_j = P_0 + sum_{i>=j} P_sig_i."""
    R = []
    for j in range(1, H + 2):
        v = list(K[0])
        for i in range(j, H + 1):
            v = [v[a] + K[sig[i - 1]][a] for a in range(H)]
        R.append(v)
    return R


def direct_exact(H, seed, w=None):
    """kappa from delta_c log Z = (-1)^{H+1} Str((PA)^H P dbar c), P = -2i sum_a w_a k_a i_a / sum_a w_a |k_a|^2, at eps -> 0:
    Schwinger + Gaussian (<k k>_c = 0) + lambda-integral -> pi^H/(prod w) int_simplex str(x)/F(x)."""
    w = w or [1] * H
    K = momenta(H, seed)
    xs = sp.symbols("x1:%d" % (H + 2))
    wedge, iota, grade = sym_ops(H)
    uA = [[sp.conjugate(z) for z in K[j]] for j in range(H + 1)]
    uB = [I / 2 * sp.conjugate(z) for z in K[0]]
    total, local = 0, True
    for sig in itertools.permutations(range(1, H + 1)):
        R = routing(K, sig, H)
        mean = [sum(xs[l] * R[l][a] for l in range(H + 1)) for a in range(H)]
        m = [[w[a] * (R[j][a] - mean[a]) for a in range(H)] for j in range(H + 1)]
        O = sp.eye(2 ** H)
        for j in range(H):
            O = O * iota(m[j]) * wedge(uA[sig[j]])
        O = O * iota(m[H]) * wedge(uB)
        st = sum(grade[i] * O[i, i] for i in range(2 ** H))
        Fq = sum(xs[j] * xs[l] * sum(w[a] * sp.expand((R[j][a] - R[l][a]) * sp.conjugate(R[j][a] - R[l][a])) for a in range(H))
                 for j in range(H + 1) for l in range(j + 1, H + 1))
        sub = {xs[H]: 1 - sum(xs[:H])}
        ratio = sp.cancel(sp.together(sp.expand(st.subs(sub)) / sp.expand(Fq.subs(sub))))
        num, den = sp.fraction(ratio)
        if not sp.Poly(den, *xs[:H]).is_ground:
            local = False
            continue
        q = sp.Poly(sp.expand(num / den), *xs[:H])
        for mon, co in q.terms():
            v = co
            for e in mon:
                v *= sp.factorial(e)
            total += v / sp.factorial(sum(mon) + H)
    pw = 1
    for a in range(H):
        pw *= w[a]
    J = (-1) ** (H + 1) * (-2 * I) ** (H + 1) * pi ** H / (pw * (2 * pi) ** (2 * H)) * total
    T = target_T(K, H)
    return sp.nsimplify(sp.simplify(J / (factorial(H) * T))), local, sp.simplify(T - target_wedge(K, H)) == 0


print("C1. direct delta_c log Z, Z = Ber(dbar+A)^{-1} (V even, Str = Tr_V), exact: kappa^tw with delta_c log Z = kappa int Str c (dA)^H")
KD = {}
for H in (1, 2, 3):
    vals = []
    for seed in (11, 12):
        kap, local, tw = direct_exact(H, seed)
        vals.append(kap)
        print("  H=%d seed %d: str/F polynomial on every ordering: %s ; kappa^tw = %s" % (H, seed, local, kap))
        check("H=%d seed %d: local (str/F polynomial), target wedge = |det k|^2, kappa^tw = -(i/2pi)^H/H!" % (H, seed),
              local and tw and sp.simplify(kap + (I / (2 * pi)) ** H / factorial(H)) == 0)
    KD[H] = vals[0]
kw, local, tw = direct_exact(2, 13, w=[sp.Rational(3, 1), sp.Rational(1, 2)])
print("  H=2 anisotropic gauge fixing Q* = 4 sum w_a d_a i_a, w = (3, 1/2): kappa^tw = %s" % kw)
check("H=2 kappa^tw independent of the gauge-fixing metric", local and sp.simplify(kw - KD[2]) == 0)


def gm_rule(n, s):
    """Grundmann-Moeller rule on the standard n-simplex (volume 1/n!), exact to degree 2s+1; barycentric nodes, Fraction weights."""
    d = 2 * s + 1
    nodes, wts = [], []
    for i in range(s + 1):
        wt = Fr((-1) ** i * (d + n - 2 * i) ** d, 2 ** (2 * s) * factorial(i) * factorial(d + n - i))
        for beta in itertools.product(range(s - i + 1), repeat=n + 1):
            if sum(beta) != s - i:
                continue
            nodes.append([Fr(2 * b + 1, d + n - 2 * i) for b in beta])
            wts.append(wt)
    return nodes, wts


print("C2. Grundmann-Moeller rules: exact on all monomials of degree <= 2s+1 (int x^a = a!/(|a|+n)!)")
gm_ok = True
for n, s in ((2, 1), (3, 1), (3, 2), (4, 1), (4, 2), (5, 2), (5, 3)):
    nodes, wts = gm_rule(n, s)
    for alpha in itertools.product(range(2 * s + 2), repeat=n):
        if sum(alpha) > 2 * s + 1:
            continue
        val = sum(wt * np.prod([Fr(x[k]) ** alpha[k] for k in range(n)]) for wt, x in zip(wts, nodes))
        ex = Fr(int(np.prod([factorial(a) for a in alpha])), factorial(sum(alpha) + n))
        gm_ok &= (val == ex)
check("GM rules (n,s) = (2,1),(3,1),(3,2),(4,1),(4,2),(5,2),(5,3) exact", gm_ok)


def direct_float(H, seed, s):
    rng = np.random.default_rng(seed)
    k = rng.integers(-5, 6, size=(H, H)) + 1j * rng.integers(-5, 6, size=(H, H))
    K = np.vstack([-k.sum(axis=0), k])
    E, Io, grade = fock_ops(H)
    nodes, wts = gm_rule(H, s)
    X = np.array([[float(v) for v in x] for x in nodes])            # (N, H+1) barycentric
    Wt = np.array([float(v) for v in wts])
    eB = sum(0.5j * np.conj(K[0][b]) * E[b] for b in range(H))
    eA = [sum(np.conj(K[j][b]) * E[b] for b in range(H)) for j in range(H + 1)]
    tot = 0
    for sig in itertools.permutations(range(1, H + 1)):
        R = np.array([K[0] + sum(K[sig[i - 1]] for i in range(j, H + 1)) for j in range(1, H + 2)])   # (H+1, H)
        mean = X @ R                                                                                   # (N, H)
        O = np.broadcast_to(np.eye(2 ** H, dtype=complex), (len(X), 2 ** H, 2 ** H)).copy()
        for j in range(H + 1):
            mj = R[j][None, :] - mean
            iot = np.einsum("na,aij->nij", mj, np.array(Io))
            O = O @ iot @ (eA[sig[j]] if j < H else eB)
        st = np.einsum("nii,i->n", O, grade)
        Fv = sum(X[:, j] * X[:, l] * np.sum(np.abs(R[j] - R[l]) ** 2) for j in range(H + 1) for l in range(j + 1, H + 1))
        tot += np.sum(Wt * st / Fv)
    J = (-1) ** (H + 1) * (-2j) ** (H + 1) * np.pi ** H / (2 * np.pi) ** (2 * H) * tot
    T = abs(np.linalg.det(k)) ** 2
    return J / (factorial(H) * T)


print("C3. double precision, GM cubature of two degrees (agreement => str/F polynomial of degree <= H-1)")
KF = {}
for H in (2, 3, 4, 5):
    s1, s2 = {2: (1, 2), 3: (1, 2), 4: (1, 2), 5: (2, 3)}[H]
    a = direct_float(H, 100 + H, s1)
    b = direct_float(H, 100 + H, s2)
    c = direct_float(H, 200 + H, s2)
    pred = complex(sp.N(-(I / (2 * pi)) ** H / factorial(H), 20))
    KF[H] = a
    rel = max(abs(a - pred), abs(b - pred), abs(c - pred)) / abs(pred)
    print("  H=%d kappa^tw (rule s=%d, s=%d, other momenta) = %.15g%+.15gi, %.15g%+.15gi, %.15g%+.15gi ; -(i/2pi)^H/H! = "
          "%.15g%+.15gi ; max rel dev %.1e" % (H, s1, s2, a.real, a.imag, b.real, b.imag, c.real, c.imag, pred.real,
                                                pred.imag, rel))
    check("H=%d kappa^tw = -(i/2pi)^H/H! (rel. dev. < 1e-9; two cubature degrees, two momentum sets)" % H, rel < 1e-9)
check("double precision = exact at H=2,3", all(abs(KF[H] - complex(sp.N(KD[H]))) < 1e-12 for H in (2, 3)))


# =============================================================================================== D
print("D1. holomorphic scheme: int v (dA)^H (symmetric consistent, abelian) + delta_v Gamma_ct independent of A^{1,0} "
      "=> (H+1) int v (d A^{0,1})^H")


def gw(forms):
    res = {(): sp.Integer(1)}
    for f in forms:
        new = {}
        for k1, v1 in res.items():
            for k2, v2 in f.items():
                if set(k1) & set(k2):
                    continue
                wl = list(k1 + k2)
                sg = 1
                for i in range(len(wl)):
                    for l in range(len(wl) - 1 - i):
                        if wl[l] > wl[l + 1]:
                            wl[l], wl[l + 1] = wl[l + 1], wl[l]
                            sg = -sg
                new[tuple(wl)] = new.get(tuple(wl), 0) + sg * v1 * v2
        res = {k: v for k, v in new.items() if v != 0}
    return res


def fadd(*fs):
    out = {}
    for f in fs:
        for k, v in f.items():
            out[k] = out.get(k, 0) + v
    return out


SLOTS = [(D, t) for D in ((), ("d",), ("db",), ("d", "db")) for t in ("p", "pp")]


def bideg(slot):
    D, t = slot
    return (("d" in D) + (t == "p"), ("db" in D) + (t == "pp"))


def holo_ratio(H, seeds=(1, 2, 3), locus=False):
    types = []
    for combo in itertools.combinations_with_replacement(range(len(SLOTS)), H + 1):
        sl = [SLOTS[c] for c in combo]
        if sum(len(s[0]) for s in sl) != H - 1:
            continue
        if tuple(map(sum, zip(*[bideg(s) for s in sl]))) != (H, H):
            continue
        types.append(sl)
    lam = sp.symbols("l0:%d" % len(types))
    eqs, data = [], []
    for seed in seeds:
        K = momenta(H, seed)
        ap = [[sp.Symbol("ap%d_%d" % (j, a)) for a in range(H)] for j in range(H + 1)]
        app = [[sp.Symbol("aq%d_%d" % (j, a)) for a in range(H)] for j in range(H + 1)]
        if locus:                                                        # F^{0,2} = 0: A''_j = dbar phi_j
            app = [[sp.Symbol("s%d" % j) * sp.conjugate(K[j][a]) for a in range(H)] for j in range(H + 1)]
        kf = [{(a,): I / 2 * K[j][a] for a in range(H)} for j in range(H + 1)]
        kbf = [{(H + a,): I / 2 * sp.conjugate(K[j][a]) for a in range(H)} for j in range(H + 1)]
        pf = [{(a,): ap[j][a] for a in range(H)} for j in range(H + 1)]
        ppf = [{(H + a,): app[j][a] for a in range(H)} for j in range(H + 1)]
        pf[0], ppf[0] = kf[0], kbf[0]                                    # field 0 = dv: A' = dv^{1,0}, A'' = dv^{0,1}

        def slot_form(s, j):
            D, t = s
            fs = ([kf[j]] if "d" in D else []) + ([kbf[j]] if "db" in D else []) + [pf[j] if t == "p" else ppf[j]]
            return gw(fs)

        top = tuple(range(2 * H))
        anom = 0
        for sg in itertools.permutations(range(1, H + 1)):
            anom += gw([gw([fadd(kf[j], kbf[j]), fadd(pf[j], ppf[j])]) for j in sg]).get(top, 0)
        hol = 0
        for sg in itertools.permutations(range(1, H + 1)):
            hol += gw([gw([kf[j], ppf[j]]) for j in sg]).get(top, 0)
        tot = sp.expand(anom)
        for lt, sl in zip(lam, types):
            gsum = 0
            for perm in itertools.permutations(range(H + 1)):
                gsum += gw([slot_form(sl[i], perm[i]) for i in range(H + 1)]).get(top, 0)
            tot += lt * sp.expand(gsum)
        tot = sp.expand(tot)
        apsyms = [x for row in ap[1:] for x in row]
        other = sorted(set().union(*[sp.sympify(x).free_symbols for row in app[1:] for x in row]), key=str)
        poly = sp.Poly(tot, *(apsyms + other))
        for mon, co in poly.terms():
            if any(mon[:len(apsyms)]):
                eqs.append(co)
        data.append((poly, apsyms, sp.expand(hol)))
    sol = sp.solve(eqs, lam, dict=True)
    if not sol:
        return None, len(types), None
    sol = sol[0]
    ratios = set()
    for poly, apsyms, hol in data:
        rest = sp.expand(sum(co * sp.prod([v ** e for v, e in zip(poly.gens, mon)]) for mon, co in poly.terms()
                             if not any(mon[:len(apsyms)])).subs(sol))
        ratios.add(sp.nsimplify(sp.simplify(rest / hol)))
    free = set().union(*[sp.sympify(v).free_symbols for v in sol.values()]) & set(lam)
    return ratios, len(types), free


for H in (1, 2, 3):
    r_off, ntypes, _ = holo_ratio(H)
    ratios, ntypes, free = holo_ratio(H, locus=True)
    print("  H=%d: %d form-type counterterm monomials (H+1 fields, H-1 derivatives); general A'': %s ; on F^{0,2} = 0: "
          "A^{1,0}-free representative / int v (dA'')^H = %s, free parameters %s"
          % (H, ntypes, "solvable, ratio %s" % r_off if r_off else "no solution", ratios, sorted(map(str, free))))
    check("H=%d on F^{0,2} = 0: holomorphic-scheme coefficient = (H+1) x symmetric consistent coefficient, same sign, "
          "unique; off F^{0,2} = 0 solvable iff H = 1 (int v (dA'')^H is WZ-closed only mod F^{0,2} for H >= 2)" % H,
          ratios == {H + 1} and not free and ((r_off == {2}) if H == 1 else (r_off is None)))

print("D2. physical: Fujikawa, psi -> e^{-v} psi, A -> A + D_A v: delta_v log Z_(chi,E) = chi int [tr_E v e^{iF/2pi}]_{2H} (covariant);"
      " = (H+1) x consistent (D1, Bardeen-Zumino) => delta_v log Z = -2 pi i int I^(1), I = chi [A ch]")
for H in range(1, 6):
    cov = (I / (2 * pi)) ** H / factorial(H)
    cons = -2 * pi * I * (I / (2 * pi)) ** (H + 1) / factorial(H + 1)          # coefficient of tr v (dA)^H in -2 pi i P_I(v, dA..)
    check("H=%d (H+1) x [-2 pi i P_I(v,dA,..)] = Fujikawa covariant (i/2pi)^H/H! per chi, unit trace" % H,
          sp.simplify((H + 1) * cons - cov) == 0)

print("D3. signed comparison, dictionary (S-_c, R): kappa^phys = -(i/2pi)^H/H! Tr_R ; kappa^tw(direct) ; kappa^tw_NORM")
print("  %-3s %-22s %-22s %-22s %-10s %-10s" % ("H", "kappa^tw direct", "kappa^phys (S-,R)", "kappa^tw_NORM", "dir/phys",
                                               "NORM/dir"))
for H in range(1, 6):
    kd = KD[H] if H in KD else sp.nsimplify(-(I / (2 * pi)) ** H / factorial(H))   # H = 4, 5: C3 (double precision)
    kp = -(I / (2 * pi)) ** H / factorial(H)
    r1 = sp.simplify(kd / kp)
    r2_ = sp.simplify(kNORM[H] / kd)
    print("  %-3d %-22s %-22s %-22s %-10s %-10s" % (H, kd, sp.simplify(kp), kNORM[H], r1, r2_))
    check("H=%d kappa^tw(direct) = kappa^phys ; kappa^tw_NORM = (-1)^{H+1} kappa^tw(direct)" % H,
          r1 == 1 and r2_ == (-1) ** (H + 1))
for H in range(1, 6):
    Ptw = -(I / (2 * pi)) ** H / factorial(H + 1)                                   # O_1 = (H+1) int P^tw(c, dA, .., dA), per S_H
    PI = (I / (2 * pi)) ** (H + 1) / factorial(H + 1) * (-1)                       # P_I per S_H (I_phys = -S_H)
    check("H=%d P^tw_{H+1} = -(i/2pi)^H S_H/(H+1)! = (-1)^{H+1} S_H/((H+1)!(2 pi i)^H) = -2 pi i P_I" % H,
          sp.simplify(Ptw + 2 * pi * I * PI) == 0
          and sp.simplify(Ptw - (-1) ** (H + 1) / (factorial(H + 1) * (2 * pi * I) ** H)) == 0)

# =============================================================================================== E
print("E. rows (S_H of one-loop/REPORT.md section 3; dictionary (S-_c, rep of the Q-closed scalar), I_phys = -S_H):")
ROWS = [("2d (0,2)", 1, "-Tr_adj + Tr_R - Tr_F"), ("2d (4,0)", 1, "-2 Tr_adj + Tr_U"), ("2d (N+,0)", 1, "-(N+/2) Tr_adj"),
        ("4d N=1", 2, "Tr_R"), ("6d (1,0)", 3, "-Tr_adj + 1/2 Tr_U"), ("8d N=1", 4, "-Tr_adj = 0"),
        ("10d N=1", 5, "-1/2 Tr_adj")]
for name, H, S in ROWS:
    print("  %-10s H=%d  delta_c log Z = -(i/2pi)^%d/%d! int [%s](c, dA, .., dA) = delta_v log Z_phys (hol. scheme) ;"
          " P^tw_%d = -2 pi i P_I" % (name, H, H, H, S, H + 1))

# =============================================================================================== F
print("F. Konishi: mixed U(1)_K x G x G term of the same polynomial identity")
x_g, x_K, t = sp.symbols("x_g x_K t", commuting=True)
for H in (2,):
    Ptw = lambda X: -(I / (2 * pi)) ** H * X ** (H + 1) / factorial(H + 1)
    PIm = lambda X: -(I / (2 * pi)) ** (H + 1) * X ** (H + 1) / factorial(H + 1)
    mixed_tw = sp.expand(Ptw(x_g + t * x_K)).coeff(t, 1)
    mixed_ph = sp.expand(-2 * pi * I * PIm(x_g + t * x_K)).coeff(t, 1)
    print("  H=2 mixed (linear in x_K) part: twisted %s ; -2 pi i P_I: %s" % (mixed_tw, mixed_ph))
    check("H=2 U(1)_K-G-G coefficient: P^tw = -2 pi i P_I holds termwise (signed); mixed coefficient 3 p = 1/(8 pi^2) per unit "
          "trace = kappa^tw_2", sp.simplify(mixed_tw - mixed_ph) == 0
          and sp.simplify(mixed_tw / (x_K * x_g ** 2) - 1 / (8 * pi ** 2)) == 0)
kap2 = -(I / (2 * pi)) ** 2 / 2                         # signed twisted coefficient per unit trace, V even (= S-_c fermion)
for s_ in (1, -1):
    a1 = s_ * kap2 * (-1) * (-sp.Rational(1, 8))        # norm_konishi (d): tensor -g^2 C_ARD C_BRE, dc^D dc^E = -(1/8) Omega w^DE
    print("  route B, s = s_O sigma_K = %+d: a_1 = %s g^2   (s_O: source sign Q_1(O) <-> d O_1/d t_O; sigma_K: sign of the "
          "A^{0,2}-component of int P(A, dA, dA) relative to (H+1) int P(c, dA, dA))" % (s_, sp.simplify(a1)))
check("|a_1| = g^2/(64 pi^2) for both s; LLC (8.7) a_1 = +g^2/(64 pi^2) <=> s = +1",
      sp.simplify(kap2 / 8 - 1 / (64 * pi ** 2)) == 0)

print("all checks: %s (%d)   wall %.1f s" % (all(OK), len(OK), time.time() - T0))
