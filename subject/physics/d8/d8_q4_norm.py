"""Q4: D8 Chern-Simons coefficient vs the QME value of a (exact arithmetic, sympy).
Inputs:
  [GHT hep-th/9604119 eqs. for L and Sec. 4]  I_8 = m T_8 (1/5!) int omega_9^{(a'F/2pi)},  d omega^{(a'F/2pi)} = tr(a'F/2pi)^5,
      quantization  m T_8 a'^5 = 2 pi nu  (nu integer; e^{i I} single valued).
  [d8_omega9]  twisted image: omega_9[d omega_9 = STr F^5] -> int d^4z eps^{ijkl} STr(A, d_iA, d_jA, d_kA, d_lA), coefficient 1.
  [cs-class REPORT 2.7; d8_q2_small, d8_q3_decomp]  QME:  a^2 [Q_T] = -eps U' [o'] / (1024 pi^8),  |eps U'| = 1.
Outputs: |nu| required (magnitudes; phases/signs are convention, see D8.md Q4)."""
import sympy as sp
from d8_lib import Log

log = Log(__file__)
pi, nu, m, T8, al, N = sp.symbols('pi nu m T_8 alpha N', positive=True)
# GHT: coefficient of int omega_9 with d omega_9 = tr F^5
c_GHT = m * T8 * (al / (2 * pi)) ** 5 / sp.factorial(5)
c_GHT = sp.simplify(c_GHT.subs(m, 2 * pi * nu / (T8 * al ** 5)))
log('GHT: coefficient of int omega_9[tr F^5] =', c_GHT)
# Euclidean weight exp(2 pi i nu int CS_9), d CS_9 = ch_5 = (1/5!) tr (iF/2pi)^5  (anti-Hermitian A, F = dA + A^2)
c_E = sp.simplify(2 * pi * sp.I * nu * (sp.I / (2 * pi)) ** 5 / sp.factorial(5))
log('Euclidean: 2 pi i nu (i/2pi)^5/5! =', c_E, '   |.| equal to GHT:', sp.simplify(sp.Abs(c_E) - c_GHT) == 0)
# QME magnitudes
a23_sl3 = 1 / (512 * pi ** 4)                         # cs-class: a^2 = eps U'/(2^18 pi^8) for T23 on sl_3
a5_sl3 = sp.Rational(6, 5) * a23_sl3                  # T5 = (5/6) T23 on sl_3
x55_sl3 = sp.Rational(-9, 1600)                       # d8_q2_small: [o'] = x [Q55s] on sl_3
a5_sl3_direct = sp.sqrt(-x55_sl3 / (1024 * pi ** 8))  # |a5|^2 = |x| / (1024 pi^8)
log('SU(3): |a5| from T23 route =', sp.simplify(a5_sl3), ' from x55 route =', sp.simplify(a5_sl3_direct),
    ' equal:', sp.simplify(a5_sl3 - a5_sl3_direct) == 0)
nu_sl3 = sp.simplify(a5_sl3 / c_GHT.subs(nu, 1))
log('SU(3): |nu| =', nu_sl3)
# formal SU(N), R44 (2-trace) channel: [o']_R44 = N/1152, [Q55s]_R44 = -25/(2N)
x55N = (N / 1152) / (-sp.Rational(25, 2) / N)
a5N = sp.sqrt(-x55N / (1024 * pi ** 8))
log('formal SU(N): x55 =', sp.simplify(x55N), ' |a5| =', sp.simplify(a5N), ' |nu| =', sp.simplify(a5N / c_GHT.subs(nu, 1)))
# average-flux reading for a stack of N D8: nu_eff = (n_L + n_R)/2, n_R - n_L = N
nL = sp.symbols('n_L')
for NN, target in ((3, nu_sl3), (NN_ := sp.Symbol('N'), NN_ / 2)):
    sol = sp.solve(sp.Eq((2 * nL + NN) / 2, target), nL)
    log('nu_eff = (n_L + n_R)/2 = %s with n_R = n_L + %s  =>  n_L =' % (target, NN), sol,
        '; with nu_eff = -%s: n_L =' % target, sp.solve(sp.Eq((2 * nL + NN) / 2, -target), nL))
log.close()
