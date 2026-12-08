"""Colour polynomial of Q_2 on the symmetrized trace Str(b1 b2 b3 g^I) versus tr(b1 b2 b3 g^I).

Q_2 colour operator (LLC fan, spokes = the three beta letters, chain slots 1,2,3):
  sum_{sigma in S_3} sgn(sigma) C_{XDR} C_{YRS} C_{ZSE} X^{DE} d_{b_{s3},Z} d_{b_{s2},Y} d_{b_{s1},X}
with left Grassmann derivatives; sgn(sigma) is the theta-reordering sign (every assignment of
-theta_I d/db_I gives -theta1 theta2 theta3, LLC 'Signed component of the boundary fan').
Str(X1..X4) = (1/24) sum_{pi in S_4} eps(pi) tr(X_pi1 .. X_pi4), eps = Koszul sign of the betas."""
import itertools, json, sys
from ribbon_engine import derivative, times_comm, colour_reduce, poly_str, antisym_DEF
from fractions import Fraction


def perm_sign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


def Q2_colour(terms):
    out = []
    for sig in itertools.permutations((1, 2, 3)):
        t = derivative(terms, 'b%d' % sig[0], 'X')
        t = derivative(t, 'b%d' % sig[1], 'Y')
        t = derivative(t, 'b%d' % sig[2], 'Z')
        t = [(c * perm_sign(sig), tr, le) for c, tr, le in t]
        t = times_comm(t, 'X', 'D', 'R')
        t = times_comm(t, 'Y', 'R', 'S')
        t = times_comm(t, 'Z', 'S', 'E')
        out += t
    fixed = []
    for c, tr, le in out:
        assert len(le) == 1
        lab = le[0][1]
        fixed.append((c, [['F' if x == lab else x for x in q] for q in tr], [(le[0][0], 'F')]))
    return antisym_DEF(colour_reduce(fixed))


OK = True
res = {}
for I in (1, 2, 3):
    letters = [('b1', 'l1'), ('b2', 'l2'), ('b3', 'l3'), ('g%d' % I, 'l4')]
    single_tr, multi_tr = Q2_colour([(1, [['l1', 'l2', 'l3', 'l4']], letters)])
    terms = []
    for pi in itertools.permutations(range(4)):
        word = [letters[i] for i in pi]
        betas = [int(t[1]) for t, _ in word if t.startswith('b')]
        eps = perm_sign(betas)
        terms.append((Fraction(eps, 24), [[lab for _, lab in word]], word))
    single_str, multi_str = Q2_colour(terms)
    print('I=%d  Q_2 tr(b1b2b3g):  %s | multi %s' % (I, poly_str(single_tr), multi_tr))
    print('     Q_2 Str(b1b2b3g): %s | multi %s' % (poly_str(single_str), multi_str))
    OK &= single_tr == {2: 2, 0: 12} and single_str == single_tr and not multi_str
    res[I] = {'tr': {str(k): str(v) for k, v in single_tr.items()}, 'Str': {str(k): str(v) for k, v in single_str.items()}}
json.dump(res, open(sys.argv[1] if len(sys.argv) > 1 else 'str_fan.json', 'w'), indent=1)
print('Str(b1 b2 b3 g^I) has the same colour polynomial (N^2+6) as tr(b1 b2 b3 g^I):', OK)
print('ALL_OK' if OK else 'FAIL')
