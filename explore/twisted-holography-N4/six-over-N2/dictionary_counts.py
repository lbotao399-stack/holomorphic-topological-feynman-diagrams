"""(a) Boundary Euler data r=b=1: f = n - 2h, hbar^n N^f = hbar^{2h} (hbar N)^f.
(b) Normalization chain: bulk term T_{h,f} = nu_in nu_out lam^{2h-2+e} Phi^f A_{h,f},
    dictionary hbar = c lam, Phi = kappa lam N; boundary term mu hbar^n N^f b_h (b_0=1, b_1=6 at n=2).
(c) Repo degree formula (iib/twisted README, 'Laurent inputs in a rooted primary bulk operation'):
    q_out = l - p + 2n + 2 + b + sum s_v ; nonzero primary projection needs q_out in {0,2}."""
import sympy as sp
ok = True
print('(a) n, h, f=n-2h, bulk genus, flux order')
for n in range(2, 6):
    for h in range(0, n // 2 + 1):
        print('   n=%d h=%d f=%d  ->  bulk genus %d, flux order %d' % (n, h, n - 2 * h, h, n - 2 * h))
hb, N, lam, c, kap, nu1, nu2, mu, e = sp.symbols('hbar N lambda c kappa nu_in nu_out mu e', positive=True)
A10, A02 = sp.symbols('A_10 A_02')
# matching each (h,f) term separately at n=2
eqs = {}
for (h, f, b) in ((0, 2, 1), (1, 0, 6)):
    n = 2 * h + f
    bulk = nu1 * nu2 * lam ** (2 * h - 2 + e) * (kap * lam * N) ** f * sp.Symbol('A_%d%d' % (h, f))
    bdy = mu * (c * lam) ** n * N ** f * b
    eqs[(h, f)] = sp.solve(sp.Eq(bulk, bdy), sp.Symbol('A_%d%d' % (h, f)))[0]
ratio = sp.simplify(eqs[(1, 0)] / eqs[(0, 2)])
print('(b) required A_10/A_02 =', ratio)
ok &= sp.simplify(ratio - 6 * kap ** 2) == 0
lam_pow = {k: sp.simplify(sp.diff(sp.log(v), lam) * lam) for k, v in eqs.items()}
print('    lambda-power of each required A (must agree for a uniform external normalization):', lam_pow)
ok &= sp.simplify(lam_pow[(1, 0)] - lam_pow[(0, 2)]) == 0
print('    ratio independent of c, nu, mu, e:', all(sp.diff(ratio, x) == 0 for x in (c, nu1, nu2, mu, e)))
print('(c) genus>=1 one-input/one-output rooted primary operations, all flux orders b<=4, s_sum<=3:')
viol = []
for n in range(1, 5):
    for b in range(0, 5):
        for s in range(0, 4):
            for (l, p) in ((1, 0), (0, 1)):
                q = l - p + 2 * n + 2 + b + s
                if q in (0, 2): viol.append((n, b, s, l, p, q))
print('    cases with q_out in {0,2}:', viol)
ok &= viol == []
print('    genus 0, (l,p)=(0,1): q_out=2 iff b+s=1 ->', [(b, s) for b in range(3) for s in range(3) if 0 - 1 + 0 + 2 + b + s == 2])
print('ALL_OK' if ok else 'FAIL')
