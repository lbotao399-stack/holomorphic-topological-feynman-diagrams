#!/usr/bin/env python3
"""Costello-Paquette trace identities and the defect integral.

arXiv:2201.02595: (1.6.4) against (1.2.3) (row 37); (6.4.5) constant (row 4).
arXiv:2204.05301: (S37)-(S40) (row 26); (S45)-(S48) (row 29); (S42) with (S49) and the converse for sl(4) (rows 17, 27).

Conventions of 2204.05301: [t_a, t_b] = f_ab^c t_c, K_ab = tr(t_a t_b) (fundamental), indices lowered with K,
Tr = adjoint trace, Tr X^4 = lambda^2 tr(X^2)^2, lambda-hat^2 = lambda^2/((2 pi i)^3 12).
"""
import itertools
import sys
sys.dont_write_bytecode = True
import numpy as np
import mpmath as mp

CHK = {}


def sl_basis(N):
    B = []
    for i in range(N):
        for j in range(N):
            if i != j:
                M = np.zeros((N, N))
                M[i, j] = 1
                B.append(M)
    for k in range(N - 1):
        M = np.zeros((N, N))
        M[k, k], M[k + 1, k + 1] = 1, -1
        B.append(M)
    return B


def lie_data(N):
    t = sl_basis(N)
    d = len(t)
    K = np.array([[np.trace(a @ b) for b in t] for a in t])
    Kinv = np.linalg.inv(K)
    flat = np.array([m.flatten() for m in t]).T
    # f[a, b, c]: [t_a, t_b] = f_ab^c t_c
    f = np.zeros((d, d, d))
    for a in range(d):
        for b in range(d):
            com = t[a] @ t[b] - t[b] @ t[a]
            f[a, b] = np.linalg.lstsq(flat, com.flatten(), rcond=None)[0]
    ad = [f[a].T for a in range(d)]              # (ad t_a)_{c b} = f_ab^c
    T4 = np.einsum('aik,bkm,cmo,doi->abcd', np.array(ad), np.array(ad), np.array(ad), np.array(ad), optimize=True)
    return t, d, K, Kinv, f, np.array(ad), T4


def comm(x, y):
    return x @ y - y @ x


H = {2: 2, 3: 3, 4: 4}
LAM2 = {N: 10*H[N]**2/(N*N - 1 + 2) for N in (2, 3, 4)}
TWO_PI_I3 = (2j*np.pi)**3
res = {}
for N in (2, 3, 4):
    t, d, K, Kinv, f, ad, T4 = lie_data(N)
    ad2 = np.einsum('aij,bji->ab', ad, ad)
    KK = np.einsum('ab,cd->abcd', K, K)
    K3 = KK + KK.transpose(0, 2, 1, 3) + KK.transpose(0, 3, 2, 1)      # K_ab K_cd + K_ac K_bd + K_ad K_bc
    # commutator traces Tr([t_a,t_b][t_c,t_d]) in the adjoint
    adc = np.einsum('abk,kij->abij', f, ad)                               # ad [t_a, t_b]
    TC = np.einsum('abij,cdji->abcd', adc, adc)                           # Tr([a,b][c,d])
    res[N] = dict(d=d, K=K, Kinv=Kinv, f=f, ad=ad, T4=T4, ad2=ad2, K3=K3, TC=TC, t=t)

lines = []
# ---------------- 2201 row 37: (1.6.4) vs (1.2.3)
for N in (2, 3):
    r = res[N]
    T4, K3 = r['T4'], r['K3']
    Tsym = sum(np.einsum(''.join(p) + '->abcd', T4) for p in itertools.permutations('abcd'))/24
    KKsym = K3/3
    lam2 = LAM2[N]
    e123 = np.max(np.abs(Tsym - lam2*KKsym))
    e164 = np.max(np.abs(KKsym - lam2*Tsym))
    e164inv = np.max(np.abs(KKsym - Tsym/lam2))
    CHK['37 polarized (1.2.3) N=%d' % N] = e123 < 1e-9
    CHK['37 printed (1.6.4) fails N=%d' % N] = e164 > 1
    lines.append("(2201 row 37) sl(%d), lambda^2 = %g: max|Tr(t_(a..t_d)) - lambda^2 tr(t_(a t_b) tr(t_c t_d))| = %.1e ; printed (1.6.4) "
                 "max|tr(t_(a t_b) tr(t_c t_d)) - lambda^2 Tr(t_(a..t_d))| = %.3g ; with lambda^-2 in place of lambda^2: %.1e"
                 % (N, lam2, e123, e164, e164inv))
VERDICT37 = 'FAIL' if all(CHK['37 printed (1.6.4) fails N=%d' % N] for N in (2, 3)) else 'PASS'

# ---------------- 2201 row 4: (6.4.5) = c/|z|^2, c != 0
mp.mp.dps = 15


def inner_phi(AmB, ApB):
    # int_0^{2pi} dphi (A - B cos phi)^{-3/2} = 4 E(m) / ((A - B) sqrt(A + B)), m = 2B/(A + B)
    m = (ApB - AmB)/ApB
    return 4*mp.ellipe(m)/(AmB*mp.sqrt(ApB))


A0, B0 = mp.mpf(3), mp.mpf(1)
phi_ok = abs(mp.quad(lambda ph: (A0 - B0*mp.cos(ph))**(-1.5), [0, mp.pi, 2*mp.pi]) - inner_phi(A0 - B0, A0 + B0)) < 1e-15


def I645(zabs):
    zabs = mp.mpf(zabs)

    def f_rho_s(rho, s):
        return s*rho/(rho**2 + s**2)**1.5*inner_phi((rho - zabs)**2 + s**2, (rho + zabs)**2 + s**2)
    return mp.quad(lambda s: mp.quad(lambda rho: f_rho_s(rho, s), [0, zabs/2, zabs, 2*zabs, mp.inf]), [0, zabs/4, zabs, mp.inf])


vals = {zz: I645(zz) for zz in (1, 2)}
c_num = {zz: v*zz**2 for zz, v in vals.items()}
CHK['4'] = all(abs(c - 2*mp.pi) < 1e-8 for c in c_num.values()) and phi_ok
lines.append("(2201 row 4) (6.4.5) int_{s>0, z' in C} s ds d^2z' / ((|z'|^2+s^2)^{3/2} (|z-z'|^2+s^2)^{3/2}) * |z|^2 at |z| = 1, 2: %s ; "
             "2 pi = %s (Poisson kernels: int d^2z' P_s P_s = P_2s gives 4 pi/(|z|^2+4s^2)^{3/2}, then int ds = 2 pi/|z|^2), so c = 2 pi "
             "for d^2z' = dRe dIm (c = -4 pi i for ds dz' dzbar'), c != 0: %s"
             % ({k: mp.nstr(v, 15) for k, v in c_num.items()}, mp.nstr(2*mp.pi, 15), CHK['4']))

# ---------------- 2204 row 26: (S36)-(S40)
ok26 = True
for N in (2, 3):
    r = res[N]
    t, d, K, f = r['t'], r['d'], r['K'], r['f']
    # adjoint vs fundamental trace of bilinear forms: Tr(XY) = 2 h tr(XY)
    e_tr = np.max(np.abs(r['ad2'] - 2*H[N]*K))
    # (S37): -1/2 D f_ab^d f_dc^g Jt_g = +1/2 D tr([t_c,[t_a,t_b]] t^g) Jt_g ; lowered: f_ab^d f_dc^e K_eg = -tr([t_c,[t_a,t_b]] t_g)
    lhs37 = np.einsum('abd,dce,eg->abcg', f, f, K)
    rhs37 = np.array([[[[np.trace(comm(t[c], comm(t[a], t[b])) @ t[g]) for g in range(d)] for c in range(d)] for b in range(d)]
                      for a in range(d)])
    e37 = np.max(np.abs(lhs37 + rhs37))
    # (S40): f_ad^g f_bc^d (lowered) = tr([t_a,[t_b,t_c]] t_g) = Tr(...)/(2h)
    lhs40 = np.einsum('ade,bcd,eg->abcg', f, f, K)
    rhs40 = np.array([[[[np.trace(comm(t[a], comm(t[b], t[c])) @ t[g]) for g in range(d)] for c in range(d)] for b in range(d)]
                      for a in range(d)])
    # Tr_ad([t_a,[t_b,t_c]] t_g) via structure constants: [t_a,[t_b,t_c]] = f_bc^d f_ad^e t_e
    nest = np.einsum('bcd,ade->abce', f, f)
    Tr40 = np.einsum('abce,eg->abcg', nest, r['ad2'])
    e40 = max(np.max(np.abs(lhs40 - rhs40)), np.max(np.abs(rhs40 - Tr40/(2*H[N]))))
    ok = e_tr < 1e-9 and e37 < 1e-9 and e40 < 1e-9
    ok26 &= ok
    lines.append("(2204 row 26) sl(%d): max|Tr(XY) - 2h tr(XY)| = %.1e ; (S37) -1/2 D f_ab^d f_dc^g = +1/2 D tr([t_c,[t_a,t_b]] t^g): "
                 "max dev %.1e ; (S40) f_ad^g f_bc^d = tr([t_a,[t_b,t_c]] t^g) = Tr(.)/(2h): max dev %.1e ; so 1/2 D tr = D/(4h) Tr: %s"
                 % (N, e_tr, e37, e40, ok))
CHK['26'] = ok26

# ---------------- 2204 row 29: (S45)-(S48) line by line
ok_lines = {}
for N in (2, 3):
    r = res[N]
    T, TC, K3, lam2 = r['T4'], r['TC'], r['K3'], LAM2[N]
    P = lambda s: np.einsum(s + '->abcd', T)         # P('bacd')[a,b,c,d] = Tr(t_b t_a t_c t_d)
    Q = lambda s: np.einsum(s + '->abcd', TC)        # Q('adbc') = Tr([a,d][b,c])
    # Tr([x,y] u v) in the adjoint
    def CT(x, y, u, v):
        return P(x + y + u + v) - P(y + x + u + v)
    L0 = 3*(P('abcd') + P('bacd')) - 2*(P('abcd') + P('acdb') + P('adbc'))
    steps = {
        'S44': (P('abcd') + P('acdb') + P('adbc'), lam2*K3),
        'S45 line 2': (L0, P('abcd') + P('acdb') - 2*P('adbc')),
        'S45 line 3': (L0, CT('d', 'a', 'b', 'c') + CT('a', 'c', 'd', 'b')),
        'S46': (CT('d', 'a', 'b', 'c'), Q('dabc')/2),
        'S47 line 2': (L0, Q('dabc')/2 + Q('acdb')/2),
        'S47 line 6': (L0, -Q('adbc') - Q('bacd')/2),
        'S48': (1.5*(P('abcd') + P('bacd')) - lam2*K3, -Q('adbc')/2 - Q('bacd')/4),
    }
    # line 3 of (S47): -1/2 Tr([a,d][b,c]) + 1/2 Tr([b,[a,c]] t_d)
    nested = lambda x, y, z, w: (P(x + y + z + w) - P(x + z + y + w) - P(y + z + x + w) + P(z + y + x + w))  # Tr([x,[y,z]] w)
    steps['S47 line 3'] = (L0, -Q('adbc')/2 + nested('b', 'a', 'c', 'd')/2)
    # line 4: -1/2 Tr([a,d][b,c]) + 1/2 Tr([[b,a],c] d) + 1/2 Tr([a,[b,c]] d)
    nested2 = lambda x, y, z, w: (P(x + y + z + w) - P(y + x + z + w) - P(z + x + y + w) + P(z + y + x + w))  # Tr([[x,y],z] w)
    steps['S47 line 4'] = (L0, -Q('adbc')/2 + nested2('b', 'a', 'c', 'd')/2 + nested('a', 'b', 'c', 'd')/2)
    steps['S47 line 5'] = (L0, -Q('adbc') + nested2('b', 'a', 'c', 'd')/2)
    for k, (x, y) in steps.items():
        ok_lines.setdefault(k, []).append(float(np.max(np.abs(x - y))))
    # true coefficients: 3/2 (T_abcd + T_bacd) - lam^2 K3 = alpha Tr([a,d][b,c]) + beta Tr([b,a][c,d])
    A = np.stack([Q('adbc').flatten(), Q('bacd').flatten()], axis=1)
    sol, *_ = np.linalg.lstsq(A, (1.5*(P('abcd') + P('bacd')) - lam2*K3).flatten(), rcond=None)
    resid = np.max(np.abs(np.einsum('ij,j->i', A, sol) - (1.5*(P('abcd') + P('bacd')) - lam2*K3).flatten()))
    ok_lines.setdefault('fit', []).append((tuple(float(np.round(x, 12)) for x in sol), resid))
ORDER = ['S44', 'S45 line 2', 'S45 line 3', 'S46', 'S47 line 2', 'S47 line 3', 'S47 line 4', 'S47 line 5', 'S47 line 6', 'S48', 'fit']
for k in ORDER:
    v = ok_lines[k]
    if k == 'fit':
        lines.append("(2204 row 29) least squares 3/2(Tr_abcd + Tr_bacd) - lambda^2 K3 = alpha Tr([a,d][b,c]) + beta Tr([b,a][c,d]): "
                     "sl(2) (alpha, beta) = %s resid %.1e ; sl(3) %s resid %.1e (printed (S48): (-1/2, -1/4))"
                     % (v[0][0], v[0][1], v[1][0], v[1][1]))
    else:
        lines.append("(2204 row 29) %s: max deviation sl(2) %.3g, sl(3) %.3g -> %s" % (k, v[0], v[1], 'holds' if max(v) < 1e-9 else 'FAILS'))
fails29 = [k for k, v in ok_lines.items() if k != 'fit' and max(v) > 1e-9]
CHK['29 S48 printed fails'] = 'S48' in fails29

# ---------------- 2204 rows 27 and 17: (S42) with (S49); converse for sl(4)
ok42 = True
for N in (2, 3, 4):
    r = res[N]
    T, TC, K3, h = r['T4'], r['TC'], r['K3'], H[N]
    P = lambda s: np.einsum(s + '->abcd', T)
    Q = lambda s: np.einsum(s + '->abcd', TC)
    X1 = P('abcd') + P('bacd')
    X2 = -Q('abcd')/(4*h) - Q('bcad')/(2*h)          # coefficient of D
    if N in (2, 3):
        lam2 = LAM2[N]
        C = 3/(2*TWO_PI_I3*12)
        D = -h/(TWO_PI_I3*12)
        lh2 = lam2/(TWO_PI_I3*12)
        dev = np.max(np.abs(C*X1 + D*X2 - lh2*K3))/abs(lh2)
        ok42 &= dev < 1e-9
        lines.append("(2204 rows 27, 17) sl(%d): (S42) with C = 3/(2(2 pi i)^3 12), D = -h/((2 pi i)^3 12), lambda-hat^2 = lambda^2/((2 pi i)^3 12), "
                     "all %d^4 colour tuples: max relative deviation %.1e" % (N, r['d'], dev))
    # linear system in (C, D, lambda-hat^2): dimension of the solution space
    M = np.stack([X1.flatten(), X2.flatten(), -K3.flatten()], axis=1)
    sv = np.linalg.svd(M, compute_uv=False)
    nullity = int(np.sum(sv < 1e-9*sv[0]))
    if N == 4:
        CHK['17 converse sl(4)'] = nullity == 0
        lines.append("(2204 row 17) sl(4) (Tr X^4 != lambda^2 tr(X^2)^2): solution space of (S42) in (C, D, lambda-hat^2) has dimension %d "
                     "(singular values %s), so (S42) forces C = D = lambda-hat = 0" % (nullity, np.array2string(sv, precision=3)))
    else:
        ok42 &= nullity == 1
        lines.append("(2204 row 17) sl(%d): solution space of (S42) in (C, D, lambda-hat^2) has dimension %d" % (N, nullity))
CHK['27/17 (S42) with (S49)'] = ok42

for ln in lines:
    print(ln)
print("checks: " + " ".join("%s=%s" % kv for kv in CHK.items()))
allok = all(CHK.values())
print("RESULT CP 2201 row 4 (6.4.5) PASS (c = 2 pi); 2201 row 37 (1.6.4) %s (holds with lambda^-2; polarized (1.2.3) holds); "
      "2204 row 26 (S36)-(S40) PASS; 2204 row 29 FAIL: (S44)-(S47) line 5 hold, failing steps %s (last line of (S47) needs "
      "+1/2 Tr([b,a][c,d]), (S48) needs +1/4 Tr([b,a][c,d])); 2204 rows 27, 17: (S42) with (S49) PASS for sl(2), sl(3) (one-dimensional "
      "solution space), only the zero solution for sl(4); replay %s" % (VERDICT37, fails29, 'PASS' if allok else 'FAIL'))
sys.exit(0 if allok else 1)
