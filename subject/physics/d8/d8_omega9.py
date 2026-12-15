"""Q1: twisted image of the D8 Romans-mass Chern-Simons 9-form.
omega_9 = 5 int_0^1 dt STr(A F_t^4), F_t = t dA + t^2 A^2, d omega_9 = STr F^5 (transgression).
Twist on C^4 x R: A^{1,0} = 0, A = A^{0,1} + A_t dt (1-form in dzb_1..dzb_4, dt).
Claim:  [omega_9]_{(4,4,1)} = d^4z ^ eps^{ijkl} STr(A ^ d_iA ^ d_jA ^ d_kA ^ d_lA)   (arity 5 only),
        5-point multilinear part = 120 [p1 p2 p3 p4] STr(x0..x4) theta_0^..^theta_4 = j_{T5} theta_0^..^theta_4,
        arity >= 6 parts have no dz^1 dz^2 dz^3 dz^4 component.
Checked with an explicit exterior algebra on 9 generators (dz1..dz4, dzb1..dzb4, dt), gl_N plane waves
A_v = x_v e^{p.z + q.zb + w t} theta_v, exact rational arithmetic (Fractions, integer matrices)."""
import itertools
import random
from fractions import Fraction as Fr
from d8_lib import Log

log = Log(__file__)
NG = 9          # 0..3 dz, 4..7 dzb, 8 dt


def wsign(a, b):
    """sign of e_a ^ e_b -> e_{a|b} for bitmasks a, b (0 if overlap)."""
    if a & b:
        return 0
    s, n = 0, bin(a).count('1')
    for i in range(NG):
        if a >> i & 1:
            n -= 1
        if b >> i & 1:
            s += n
    return -1 if s % 2 else 1


def mat_mul(X, Y):
    n = len(X)
    return [[sum(X[i][k] * Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def mat_add(X, Y, c=1):
    return [[X[i][j] + c * Y[i][j] for j in range(len(X))] for i in range(len(X))]


def zero(n):
    return [[0] * n for _ in range(n)]


def fw(F, G):
    """wedge of matrix-valued forms {mask: matrix}: (F ^ G) = sum F_a G_b e_a^e_b (matrix product)."""
    out = {}
    for a, X in F.items():
        for b, Y in G.items():
            s = wsign(a, b)
            if s:
                M = mat_mul(X, Y)
                out[a | b] = mat_add(out.get(a | b, zero(len(X))), M, s)
    return out


def ftrace(F):
    return {m: sum(X[i][i] for i in range(len(X))) for m, X in F.items()}


def oneform(coeffs, X):
    """sum_g coeffs[g] e_g (x) X"""
    return {1 << g: [[c * x for x in row] for row in X] for g, c in coeffs.items() if c}


def str_sym(forms):
    """STr(Y_1..Y_k) = (1/k!) sum_sigma tr(Y_s1 ^ .. ^ Y_sk); here at most one odd form, so no Koszul signs."""
    k = len(forms)
    acc = {}
    for perm in itertools.permutations(range(k)):
        F = forms[perm[0]]
        for i in perm[1:]:
            F = fw(F, forms[i])
        for m, v in ftrace(F).items():
            acc[m] = acc.get(m, 0) + v
    fact = 1
    for i in range(2, k + 1):
        fact *= i
    return {m: Fr(v, fact) for m, v in acc.items() if v}


def det(M):
    n = len(M)
    if n == 1:
        return M[0][0]
    return sum((-1) ** j * M[0][j] * det([r[:j] + r[j + 1:] for r in M[1:]]) for j in range(n))


def str_poly(xs):
    """STr(x0..x4) = (1/120) sum_sigma tr(x_s0 .. x_s4) for matrices."""
    acc = 0
    for perm in itertools.permutations(range(len(xs))):
        M = xs[perm[0]]
        for i in perm[1:]:
            M = mat_mul(M, xs[i])
        acc += sum(M[i][i] for i in range(len(M)))
    return Fr(acc, 120)


TOP = (1 << NG) - 1
DZ4 = 0b1111
rnd = random.Random(7)
nok = 0
for trial in range(6):
    N = 2 + trial % 2
    x = [[[rnd.randint(-3, 3) for _ in range(N)] for _ in range(N)] for _ in range(5)]
    p = [[rnd.randint(-3, 3) for _ in range(4)] for _ in range(4)]
    p.append([-sum(r[i] for r in p) for i in range(4)])                 # sum p = 0
    qw = [[rnd.randint(-3, 3) for _ in range(5)] for _ in range(5)]        # dzb, dt momenta (arbitrary)
    th = [[rnd.randint(-3, 3) for _ in range(5)] for _ in range(5)]        # theta_v components on dzb1..4, dt
    A = [oneform({4 + g: th[v][g] for g in range(5)}, x[v]) for v in range(5)]
    kap = [dict([(i, p[v][i]) for i in range(4)] + [(4 + g, qw[v][g]) for g in range(5)]) for v in range(5)]
    dA = [fw({m: [[c if i == j else 0 for j in range(N)] for i in range(N)] for m, c in
              ((1 << g, cc) for g, cc in kap[v].items()) if c}, A[v]) for v in range(5)]
    # 5-point multilinear part of omega_9: sum over assignments of legs to (A, dA, dA, dA, dA); coefficient 5 int t^4 = 1
    lhs = 0
    for perm in itertools.permutations(range(5)):
        if list(perm[1:]) != sorted(perm[1:]):
            continue                                              # dA slots are symmetric inside STr: count once
        val = str_sym([A[perm[0]]] + [dA[v] for v in perm[1:]])
        lhs += 24 * val.get(TOP, 0)                               # 4! orderings of the dA legs
    # J_1-form: d^4z ^ eps^{ijkl} STr(A, d_iA, ..) -> 120 [p1..p4] STr(x) det(theta)
    rhs = 120 * det([p[1], p[2], p[3], p[4]]) * str_poly(x) * det(th)
    ok5 = (lhs == rhs)
    # arity 6: terms STr(A, A^2, dA, dA, dA) (and permutations of slots) have no dz^4 component
    B6 = [oneform({4 + g: rnd.randint(-2, 2) for g in range(5)}, x[v]) for v in range(2)]
    A2 = fw(B6[0], B6[1])
    val6 = str_sym([A[0], A2, dA[1], dA[2], dA[3]])
    ok6 = all((m & DZ4) != DZ4 for m in val6)
    log('trial %d (gl_%d): 5-point top coefficient = %s, 120[p1..p4] STr(x) det(theta) = %s, equal: %s;'
        ' arity-6 term free of dz^4: %s' % (trial, N, lhs, rhs, ok5, ok6))
    nok += ok5 and ok6
log('Q1 exterior-algebra check: %d/6 trials pass' % nok)
# transgression coefficient of the leading term: 5 int_0^1 t^4 dt
log('5 int_0^1 t^4 dt =', Fr(5, 5))
# sign of moving the dz's to the front: A ^ (dz_i b_i) ^ (dz_j b_j) ^ (dz_k b_k) ^ (dz_l b_l) = + dz_i dz_j dz_k dz_l A b_i b_j b_k b_l
a_, bs = 1 << 8, [1 << 4, 1 << 5, 1 << 6, 1 << 7]
lhs_s = {a_: 1}
for i, b in enumerate(bs):
    lhs_s = {m | (1 << i) | b: s * wsign(m, 1 << i) * wsign(m | (1 << i), b) for m, s in lhs_s.items()}
rhs_s = wsign(DZ4, a_ | sum(bs)) * wsign(a_, sum(bs))
log('reordering sign (A=dt, b_i=dzb_i): lhs', list(lhs_s.values())[0], ' rhs', rhs_s)
log.close()
