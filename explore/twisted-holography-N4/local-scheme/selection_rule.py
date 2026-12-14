"""Selection rule for graph-generated redefinitions S = sum_L hbar^L S_L of degree 0.

(a) Topologies.  Cubic f-vertices V, internal edges E, spokes k (letters of the input word),
    outputs m.  Symmetry (Q_n: (lambda)_Y -> (lambda - n d)_{Y+1-n}, d=(1,1,1;-1,-1)) fixes
    m - k = 1 - n for degree 1 and m - k = -L for degree 0 at hbar^L.  Half-edges 3V = 2E+k+m,
    hbar order L = E + k - V.  Connectedness of Gamma\\O: E >= V-1.
(b) SL(2) invariants: Sym^{2L}(C^2) (one output, derivative-free inputs) and bidegree (a,b)
    polynomials in two 2-vectors.
(c) Charge enumeration of every S_1 (k=2,m=1) and S_2 (k=3,m=1) component on the letters of
    O = tr(b1 b2 b3 g^I), of Q_0 O, and of Q_1 O, for I = 1,2,3.
(d) e^S Q e^-S to hbar^2 with noncommuting symbols.
(e) Omega-process singlet projection on bidegree (2,2)."""
import itertools, sympy as sp

OK = True
print('(a) degree-D operators from connected graphs Gamma\\O, hbar^L:')
table = {}
for D in (0, 1):
    for L in range(0, 6):
        sols = []
        for V in range(0, 3 * L + 4):
            for k in range(0, 3 * V + 2):
                for m in range(0, 3 * V + 2):
                    if m - k != (1 - L if D == 1 else -L):
                        continue
                    if (3 * V - k - m) % 2:
                        continue
                    E = (3 * V - k - m) // 2
                    if E < 0 or E + k - V != L or k < 1:
                        continue
                    if V >= 1 and E < V - 1:
                        continue
                    if V == 0 and not (D == 1 and L == 0):
                        continue
                    sols.append((V, E, k, m))
        table[(D, L)] = sols
        if L <= 4:
            print('   D=%d L=%d  (V,E,k,m):' % (D, L), sols)
OK &= all(all(V == L and m <= 1 and E == L - m for V, E, k, m in table[(0, L)]) for L in range(1, 6))
OK &= all(all(V == L + 1 and m <= 2 for V, E, k, m in table[(1, L)]) for L in range(1, 6))
OK &= all((L + 1, L, L + 1, 2) in table[(1, L)] for L in range(1, 6))       # the LLC fans
print('   D=0: V=L, E=L-m, m<=1 (L=1..5): ', OK, '; D=1 contains the fan (L+1, L, L+1, 2):', OK)

print('\n(b) SL(2) invariants')
p1, p2, q1, q2 = sp.symbols('p1 p2 q1 q2')


def inv_dim(monos, vars_):
    """dimension of the span of monos annihilated by e = sum x1 d/dx2 and f = sum x2 d/dx1"""
    cs = sp.symbols('a0:%d' % len(monos))
    P = sum(c * m for c, m in zip(cs, monos))
    e = sum(x1 * sp.diff(P, x2) for x1, x2 in vars_)
    f = sum(x2 * sp.diff(P, x1) for x1, x2 in vars_)
    eqs = sp.Poly(sp.expand(e), *[v for pair in vars_ for v in pair]).coeffs() + \
        sp.Poly(sp.expand(f), *[v for pair in vars_ for v in pair]).coeffs()
    M = sp.Matrix([[sp.diff(eq, c) for c in cs] for eq in eqs]) if eqs else sp.zeros(1, len(cs))
    return len(cs) - M.rank()


for L in (1, 2, 3):
    monos = [p1 ** a * p2 ** (2 * L - a) for a in range(2 * L + 1)]
    d = inv_dim(monos, [(p1, p2)])
    print('   one output, derivative-free inputs, hbar^%d: dim Inv Sym^%d = %d' % (L, 2 * L, d))
    OK &= d == 0
for (a, b) in ((1, 1), (2, 2), (2, 1), (3, 1)):
    monos = [p1 ** i * p2 ** (a - i) * q1 ** j * q2 ** (b - j) for i in range(a + 1) for j in range(b + 1)]
    d = inv_dim(monos, [(p1, p2), (q1, q2)])
    print('   two outputs, bidegree (%d,%d): dim Inv = %d' % (a, b, d))
    OK &= d == (1 if a == b else 0)

print('\n(c) charge enumeration of S_1, S_2 components (one output) on the relevant words')
TH = {'b1': (0, 1, 1), 'b2': (1, 0, 1), 'b3': (1, 1, 0), 'g1': (1, 0, 0), 'g2': (0, 1, 0), 'g3': (0, 0, 1),
      'c': (0, 0, 0), 'b': (1, 1, 1)}
NAME = {v: k for k, v in TH.items() if k != 'b'}
NAME[(1, 1, 1)] = 'b'


def words(I):
    O = [('b1', 0), ('b2', 0), ('b3', 0), ('g%d' % I, 0)]
    Q0 = []
    rep = {'b1': ('g2', 'g3'), 'b2': ('g3', 'g1'), 'b3': ('g1', 'g2')}
    for i, (t, _) in enumerate(O[:3]):
        Q0.append(O[:i] + O[i + 1:] + [(rep[t][0], 0), (rep[t][1], 0)])
    Q1 = []
    for a, b in itertools.combinations(range(4), 2):
        s = tuple(x + y for x, y in zip(TH[O[a][0]], TH[O[b][0]]))
        if s == (1, 1, 1):
            rest = [O[i] for i in range(4) if i not in (a, b)]
            Q1.append(rest + [('c', 1), ('c', 1)])
    # Each pair of different partners also leaves a differentiated
    # ghost and a differentiated scalar of the remaining flavour.
    for k in (1, 2, 3):
        Q1.append([('b%d' % k, 0), ('g%d' % I, 0), ('c', 1), ('g%d' % k, 1)])
    return {'O': [O], 'Q0O': Q0, 'Q1O': Q1}


report = []
for I in (1, 2, 3):
    W = words(I)
    OK &= len(W['Q1O']) == 4       # one scalar-partner and three partner pairs
    for wname, wl in W.items():
        for w in wl:
            for L in (1, 2):
                for idx in itertools.combinations(range(len(w)), L + 1):
                    th = tuple(sum(TH[w[i][0]][r] for i in idx) - L for r in range(3))
                    if any(x not in (0, 1) for x in th):
                        continue
                    input_order = sum(w[i][1] for i in idx)
                    out = NAME[th]
                    rest = [w[i] for i in range(len(w)) if i not in idx]
                    final = sorted([t for t, _ in rest] + [out])
                    target = sorted(['g%d' % I, 'c', 'c'])
                    report.append((I, wname, L, [w[i][0] for i in idx], out, input_order,
                                   final == target))
differentiated = [r for r in report if r[5]]
OK &= len(report) == 63 and len(differentiated) == 9
print('   charge-allowed components: %d; with a differentiated input: %d' % (len(report), len(differentiated)))
for r in report[:12]:
    print('    ', r)
print('    ...')
# The nine additional differentiated choices each select one first jet.
# Test the actual invariant dimension with the output order raised by 2L.
dimensions = {}
for L, order in sorted({(r[2], r[5]) for r in report}):
    assert order in (0, 1)
    m = order + 2 * L
    monomials = [p1**a * p2**(m-a) * q1**b * q2**(order-b)
                 for a in range(m+1) for b in range(order+1)]
    dimensions[L, order] = inv_dim(monomials, [(p1, p2), (q1, q2)])
print('   SL(2) invariant dimensions by (L, input order):', dimensions)
OK &= not any(dimensions.values())
# control: degree-1 Q_2-type component (k=3, m=2) on O does reach {g^I, c, c}
ctrl = []
for I in (1, 2, 3):
    O = words(I)['O'][0]
    for idx in itertools.combinations(range(4), 3):
        th = tuple(sum(TH[O[i][0]][r] for i in idx) - 2 for r in range(3))
        if th == (0, 0, 0):
            ctrl.append((I, [O[i][0] for i in idx]))
print('   control, Q_2-type (k=3,m=2, two c outputs, Inv bidegree (2,2) = 1):', ctrl)
OK &= ctrl == [(I, ['b1', 'b2', 'b3']) for I in (1, 2, 3)]

print('\n(d) e^S Q e^-S to hbar^2')
h = sp.Symbol('h')
Q0, Q1, Q2, S1, S2 = sp.symbols('Q0 Q1 Q2 S1 S2', commutative=False)
Q = Q0 + h * Q1 + h ** 2 * Q2
S = h * S1 + h ** 2 * S2
eS = 1 + S + S * S / 2
emS = 1 - S + S * S / 2
Qp = sp.expand(eS * Q * emS)
c2 = sp.expand(Qp.coeff(h, 2))
comm = lambda a, b: a * b - b * a
pred = sp.expand(Q2 + comm(S2, Q0) + comm(S1, Q1) + comm(S1, comm(S1, Q0)) / 2)
print('   Q_2\' = Q_2 + [S_2,Q_0] + [S_1,Q_1] + 1/2[S_1,[S_1,Q_0]]:', sp.expand(c2 - pred) == 0)
OK &= sp.expand(c2 - pred) == 0
print('   on O: S_L O = S_L Q_0 O = S_1 Q_1 O = 0 (c) => every term but Q_2 O vanishes: Q_2\'O = Q_2 O')

print('\n(e) Omega-process singlet projection on bidegree (2,2): coefficient of [pq]^2')
br = p1 * q2 - p2 * q1
Om = lambda F: sp.diff(F, p1, q2) - sp.diff(F, p2, q1)
norm = Om(Om(br ** 2))
for name, F in (('[pq]^2', br ** 2), ('p1 p2 q1 q2 (torus-only S_1 (x) S_1)', p1 * p2 * q1 * q2),
                ('H(p,q)+H(q,p)-H(p+q,0), H=p1p2 s1s2', 2 * p1 * p2 * q1 * q2)):
    print('   %-40s -> %s' % (name, sp.Rational(Om(Om(F)), norm)))
OK &= sp.Rational(Om(Om(p1 * p2 * q1 * q2)), norm) == sp.Rational(-1, 6)

print('\n(f) bulk rooted primary degree q_out = l - p + 2n + 2 + b + sum s (README l.1667), one input l+p = 1')
l_, p_, n_, b_, s_ = sp.symbols('l p n b s', integer=True, nonnegative=True)
q = l_ - p_ + 2 * n_ + 2 + b_ + s_
qmin = min(q.subs({l_: L0, p_: 1 - L0, n_: 1, b_: 0, s_: 0}) for L0 in (0, 1))
print('   genus n >= 1: q_out >= l - p + 4 >= 3; minimum over (l,p) in {(1,0),(0,1)} at n=1,b=s=0:', qmin)
OK &= qmin == 3
rows = []
for h in range(0, 3):
    for f in range(0, 4):
        for ss in range(0, 3):
            qq = q.subs({l_: 0, p_: 1, n_: h, b_: f, s_: ss})
            if qq in (0, 2):
                rows.append((h, f, ss, int(qq)))
print('   single regular source (l,p)=(0,1), genus h, flux f, sum s: cases with q_out in {0,2}:', rows)
print('   q_out = 1 + (2h+f) + sum s = 1 + n_bdy + sum s: projects iff n_bdy + sum s = 1: (h,f,s) = (0,1,0) or (0,0,1); n_bdy = 2 never')
OK &= rows == [(0, 0, 1, 2), (0, 1, 0, 2)]
print('\nALL_OK' if OK else '\nFAIL')
