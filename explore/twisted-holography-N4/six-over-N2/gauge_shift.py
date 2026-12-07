"""(i) Independent check of Q_0 on a bilinear cochain P_H = H(d_c, d_gamma) tr(c gamma)|_0,
with Q_0 c = -g c c, Q_0 gamma = -g [c, gamma], odd vector field applied as c -> c + eta*Q_0 c.
Claim: eps+ eps- coefficient = g tr([D,E]F) [H(p,q+s)+H(q,p+s)-H(p+q,s)] (overall sign recorded).
(ii) Gauge shift Q_2 -> Q_2 + [Q_0,S], S(O) = alpha P_K / g, K(p,s) = [ps]^2, on the
constant-scalar two-ghost coefficient kappa2 (N^2+6) [pq]^2 tr([D,E]F)."""
import sympy as sp, itertools, random

# --- Grassmann algebra on generators 0:eta, 1:eps+, 2:eps- ---
def gmul(a, b):
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            if set(ma) & set(mb): continue
            seq = list(ma) + list(mb)
            sign = 1
            for i in range(len(seq)):
                for j in range(i + 1, len(seq)):
                    if seq[i] > seq[j]: sign = -sign
            m = tuple(sorted(seq))
            out[m] = out.get(m, 0) + sign * ca * cb
    return out
# field = list of (grassmann dict, matrix, momentum tuple)
def fmul(A, B):
    return [(gmul(ga, gb), ma * mb, (pa[0] + pb[0], pa[1] + pb[1])) for ga, ma, pa in A for gb, mb, pb in B]
def scal(A, k, g1=None):
    return [({m: k * c for m, c in ga.items()}, ma, pa) if g1 is None else (gmul(g1, {m: k * c for m, c in ga.items()}), ma, pa) for ga, ma, pa in A]
def comm(A, B): return fmul(A, B) + scal(fmul(B, A), -1)

p1, p2, q1, q2, s1, s2, g = sp.symbols('p1 p2 q1 q2 s1 s2 g')
br = lambda u, v: u[0] * v[1] - u[1] * v[0]
sig = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
D, E, F = sig[0] / 2, sig[1] / 2 + sig[2] / 3, sig[2] / 2 + sig[0] / 5
eta = {(0,): 1}
c = [({(1,): 1}, D, (p1, p2)), ({(2,): 1}, E, (q1, q2))]
gam = [({(): 1}, F, (s1, s2))]
dc = scal(fmul(c, c), -g)
dgam = scal(comm(c, gam), -g)
cT = c + scal(dc, 1, eta)
gT = gam + scal(dgam, 1, eta)

def check(H, label):
    tot = 0
    for ga, ma, pa in cT:
        for gb, mb, pb in gT:
            gg = gmul(ga, gb)
            tot += gg.get((0, 1, 2), 0) * (ma * mb).trace() * H(pa, pb)
    tr = (comm([({(): 1}, D, (0, 0))], [({(): 1}, E, (0, 0))])[0][1] - comm([({(): 1}, D, (0, 0))], [({(): 1}, E, (0, 0))])[1][1] * 0)
    trDEF = ((D * E - E * D) * F).trace()
    P, Q, S = (p1, p2), (q1, q2), (s1, s2)
    add = lambda u, v: (u[0] + v[0], u[1] + v[1])
    pred = g * trDEF * (H(P, add(Q, S)) + H(Q, add(P, S)) - H(add(P, Q), S))
    r1 = sp.expand(tot - pred); r2 = sp.expand(tot + pred)
    print(label, ': (coefficient - prediction == 0):', r1 == 0, ' (coefficient + prediction == 0):', r2 == 0)
    return r1 == 0 or r2 == 0, (1 if r1 == 0 else -1)

ok = True
K = lambda u, v: br(u, v) ** 2
r, sgn = check(K, 'H=[ps]^2'); ok &= r
random.seed(1)
cf = {(a, b, cc, d): random.randint(-5, 5) for a in range(3) for b in range(3) for cc in range(3) for d in range(3) if a + b + cc + d <= 4}
Hgen = lambda u, v: sum(k * u[0] ** a * u[1] ** b * v[0] ** cc * v[1] ** d for (a, b, cc, d), k in cf.items())
r, sgn2 = check(Hgen, 'H=random polynomial deg<=4'); ok &= r
print('overall sign of Q_0 P_H relative to g tr([D,E]F)[H(p,q+s)+H(q,p+s)-H(p+q,s)] in this ordering convention:', sgn, sgn2)

# --- (ii) gauge shift on the constant-scalar measurement ---
N, k2, alpha = sp.symbols('N kappa2 alpha')
P_, Q_, Z = (p1, p2), (q1, q2), (0, 0)
add = lambda u, v: (u[0] + v[0], u[1] + v[1])
shift_s0 = sp.expand(alpha * (K(P_, Q_) + K(Q_, P_) - K(add(P_, Q_), Z)))
print('[Q_0,S] constant-scalar component / tr([D,E]F) =', sp.factor(shift_s0))
ok &= sp.expand(shift_s0 - 2 * alpha * br(P_, Q_) ** 2) == 0
new = sp.expand(k2 * (N ** 2 + 6) * br(P_, Q_) ** 2 + shift_s0)
for a_val, lab in ((-3 * k2, 'remove one-handle'), (-k2 * N ** 2 / 2, 'remove planar'), (3 * k2 * (sp.Symbol('x') - 1) * 0 + sp.Symbol('y') * k2 / 2 - 3 * k2, 'one-handle -> y')):
    coef = sp.factor(sp.expand(new.subs(alpha, a_val) / br(P_, Q_) ** 2))
    print('  alpha =', a_val, '(', lab, '): coefficient of kappa2 [pq]^2 tr([D,E]F) ->', sp.simplify(coef / k2))
full = sp.expand(alpha * (K(P_, add(Q_, (s1, s2))) + K(Q_, add(P_, (s1, s2))) - K(add(P_, Q_), (s1, s2))))
rem = sp.expand(full - shift_s0)
print('s-dependent remainder of [Q_0,S] (alpha=1):', sp.factor(rem.subs(alpha, 1)))
ok &= rem != 0
print('ALL_OK' if ok else 'FAIL')
