"""Ribbon-resolved colour factors of order-hbar^2 redefinitions on O = tr(b1 b2 b3 g^I).

C_{XYZ} = tr([t_X,t_Y]t_Z), tau = 1, U(N) completeness (traceless D,E,F at the end).
Output structure: coefficient of  X^{DE} g^F tr(t_D t_E t_F)  with X^{DE} antisymmetric
(c^D c^E, or M^{DE} = (dd c^D)(dd c^E)), i.e. coef(DEF) - coef(DFE); multi-trace pieces
contain tr D, tr E or tr F and are listed separately.

(0) Engine check: sum_sigma tr(ABCF) C_{s(A)DR} C_{s(B)RS} C_{s(C)SE} = -(N^2+6) C_{DEF}.
(1) S_A: 4->2 contact (b_i b_j -> g^k)(b_k g^k -> c), colour C (x) C, on O, every I.
(2) S_A': 4->2 contact with single-trace tensor tr(t_{pi(1..4)} t_D t_G) (/N), all pi.
(3) S_B: 4->2 contact (b_a g^a -> c^D)(b_b g^b -> c^E), colour C (x) C, on Q_0 O.
(4) S_1 S_1 Q_0 O (two successive 2->1 vertices b_a g^a -> c): colour of the torus-only test."""
import itertools, json, sys
from ribbon_engine import (reduce_traces, derivative, times_comm, colour_reduce, poly_str, PARITY, antisym_DEF)

OK = True
LOG = {}


# ---------- (0) engine check against the Q_2 colour identity ----------
def q2_identity():
    acc = {}
    for s in itertools.permutations('ABC'):
        traces = [['A', 'B', 'C', 'F']]
        terms = [(1, traces, [])]
        terms = times_comm(terms, s[0], 'D', 'R')
        terms = times_comm(terms, s[1], 'R', 'S')
        terms = times_comm(terms, s[2], 'S', 'E')
        for coef, tr, _ in terms:
            st, loops = reduce_traces(tr)
            acc.setdefault(st, {})
            acc[st][loops] = acc[st].get(loops, 0) + coef
    acc = {k: {p: c for p, c in v.items() if c} for k, v in acc.items()}
    acc = {k: v for k, v in acc.items() if v}
    single = {}
    for st, poly in acc.items():
        if len(st) == 1:
            sg = 1 if st[0] in (('D', 'E', 'F'),) else -1
            for p, c in poly.items():
                single[p] = single.get(p, 0) + sg * c
    multi = {k: v for k, v in acc.items() if len(k) > 1}
    return {p: c for p, c in single.items() if c}, multi


s0, m0 = q2_identity()
print("(0) sum_sigma tr(ABCF) CCC -> coef(DEF)-coef(DFE) [C = tr([t,t]t)]:", poly_str(s0), '| multi-trace:', m0)
OK &= s0 == {2: 2, 0: 12}   # = 2(N^2+6): coef(DEF)-coef(DFE) of (N^2+6)(tr DEF - tr DFE); paper sign is the i^3 of its C
LOG['engine_Q2_colour'] = {str(k): v for k, v in s0.items()}

# ---------- words ----------
def O_word(I):
    return [(1, [['l1', 'l2', 'l3', 'l4']], [('b1', 'l1'), ('b2', 'l2'), ('b3', 'l3'), ('g%d' % I, 'l4')])]


QB = {'b1': ('g2', 'g3'), 'b2': ('g3', 'g1'), 'b3': ('g1', 'g2')}   # Q_0 b1=[Y,Z], b2=[Z,X], b3=[X,Y]


def Q0(terms):
    """Odd derivation; gauge-ghost terms cancel on invariant words; only beta -> [g,g]."""
    out = []
    for coef, traces, letters in terms:
        for i, (t, lab) in enumerate(letters):
            if t not in QB:
                continue
            sgn = (-1) ** sum(PARITY[x] for x, _ in letters[:i])
            g1, g2 = QB[t]
            m, n = lab + 'm', lab + 'n'
            newtr = [sum(([m, n] if x == lab else [x] for x in tr), []) for tr in traces]
            rest = letters[:i] + letters[i + 1:]
            out.append((coef * sgn, newtr, rest[:i] + [(g1, m), (g2, n)] + rest[i:]))
            out.append((-coef * sgn, newtr, rest[:i] + [(g2, m), (g1, n)] + rest[i:]))
    return out


# ---------- (1) S_A on O, colour C (x) C ----------
print('\n(1) S_A = C_{XYG} C_{ZWD} [c^D g^G] d_{g^k,W} d_{b_k,Z} d_{b_j,Y} d_{b_i,X},  (i,j,k) cyclic perm of (1,2,3), k = I')
SA = {}
for I in (1, 2, 3):
    i, j = [x for x in (1, 2, 3) if x != I]
    terms = O_word(I)
    terms = derivative(terms, 'b%d' % i, 'X')
    terms = derivative(terms, 'b%d' % j, 'Y')
    terms = derivative(terms, 'b%d' % I, 'Z')
    terms = derivative(terms, 'g%d' % I, 'W')
    terms = times_comm(terms, 'X', 'Y', 'G')
    terms = times_comm(terms, 'Z', 'W', 'D')
    red = colour_reduce(terms)
    out = {}
    for (letters, st), poly in red.items():
        out[str(st)] = poly
    print('   I=%d  pairs (b%d b%d)(b%d g%d): ' % (I, i, j, I, I), {k: poly_str(v) for k, v in out.items()} or 0)
    SA[I] = out
# expected: I=1,3 adjacent pairs -> N^2 tr(DG); I=2 crossed -> 0
OK &= SA[2] == {}
OK &= all(set(SA[I]["(('D', 'G'),)"].keys()) == {2} and set(SA[I]) <= {"(('D', 'G'),)", "(('D',), ('G',))"} for I in (1, 3))
print('   single-trace part: I=1,3 planar N^2 only (multi-trace tr D tr G vanishes for SU(N)); I=2 crossed: 0')
LOG['S_A_CxC_on_O'] = {I: {k: {str(p): c for p, c in v.items()} for k, v in SA[I].items()} for I in SA}

# ---------- (2) single-trace 6-valent tensors on O ----------
print('\n(2) S_A\' with tensor tr(t_{pi(X,Y,Z,W)} t_D t_G): contraction with tr(XYZW) (O letters b1 b2 b3 g -> X Y Z W)')
hf = {}
for pi in itertools.permutations('XYZW'):
    for tail in (('D', 'G'), ('G', 'D')):
        st, loops = reduce_traces([['X', 'Y', 'Z', 'W'], list(pi) + list(tail)])
        hf.setdefault((tuple(pi), tail), (st, loops))
by = {}
for (pi, tail), (st, loops) in hf.items():
    key = (str(st), loops)
    by.setdefault(key, []).append(''.join(pi) + '|' + ''.join(tail))
for key in sorted(by):
    print('   structure %s  N^%d  : %d tensors, e.g. %s' % (key[0], key[1], len(by[key]), by[key][:3]))
gen1 = [k for k in by if k[0] == "(('D', 'G'),)" and k[1] == 1]
OK &= len(gen1) == 1
LOG['six_valent'] = {'%s N^%d' % k: v for k, v in by.items()}

# ---------- (3) S_B on Q_0 O ----------
print('\n(3) S_B = sum_{a,b} C_{XYD} C_{ZWE} [X^{DE}] d_{g^b,W} d_{b_b,Z} d_{g^a,Y} d_{b_a,X} on Q_0 O; spectator g^I -> F')
SB = {}
for I in (1, 2, 3):
    q0 = Q0(O_word(I))
    total = []
    for a, b in itertools.permutations((1, 2, 3), 2):
        terms = derivative(q0, 'b%d' % a, 'X')
        terms = derivative(terms, 'g%d' % a, 'Y')
        terms = derivative(terms, 'b%d' % b, 'Z')
        terms = derivative(terms, 'g%d' % b, 'W')
        terms = times_comm(terms, 'X', 'Y', 'D')
        terms = times_comm(terms, 'Z', 'W', 'E')
        total += terms
    # remaining letter: the spectator g^I with label l4 (or one of the commutator labels)
    fixed = []
    for coef, tr, letters in total:
        assert len(letters) == 1 and letters[0][0] == 'g%d' % I, letters
        lab = letters[0][1]
        fixed.append((coef, [['F' if x == lab else x for x in t] for t in tr], [('g%d' % I, 'F')]))
    red = colour_reduce(fixed)
    single, multi = antisym_DEF(red)
    print('   I=%d: coefficient of X^{DE} g^F tr(DEF) [antisym] =' % I, poly_str(single), '| multi-trace:',
          {str(k): poly_str(v) for k, v in multi.items()})
    SB[I] = (single, multi)
LOG['S_B_on_Q0O'] = {I: {'single': {str(p): c for p, c in v[0].items()},
                          'multi': {str(k): {str(p): c for p, c in m.items()} for k, m in v[1].items()}} for I, v in SB.items()}

# per-pairing ribbon resolution for I = 1 (planar vs crossed in the 5-letter words)
print('\n   ribbon resolution of S_B on Q_0 O, I=1, by word and pairing:')
q0 = Q0(O_word(1))
for wi, w in enumerate(q0):
    for a, b in itertools.permutations((1, 2, 3), 2):
        terms = derivative([w], 'b%d' % a, 'X')
        terms = derivative(terms, 'g%d' % a, 'Y')
        terms = derivative(terms, 'b%d' % b, 'Z')
        terms = derivative(terms, 'g%d' % b, 'W')
        if not terms:
            continue
        terms = times_comm(terms, 'X', 'Y', 'D')
        terms = times_comm(terms, 'Z', 'W', 'E')
        fixed = []
        for coef, tr, letters in terms:
            lab = letters[0][1]
            fixed.append((coef, [['F' if x == lab else x for x in t] for t in tr], [(letters[0][0], 'F')]))
        single, multi = antisym_DEF(colour_reduce(fixed))
        word = ' '.join(t for t, _ in w[2])
        print('     word %d [%s] coef %+d, pairs (b%d g%d)(b%d g%d): %s' % (wi, word, w[0], a, a, b, b, poly_str(single)))

# ---------- (4) S_1 S_1 Q_0 O (composition of two 2->1 vertices) ----------
print('\n(4) S_1 = C_{XYD} [c^D] d_{g^a,Y} d_{b_a,X} summed over a;  S_1 S_1 Q_0 O')
S11 = {}
for I in (1, 2, 3):
    q0 = Q0(O_word(I))
    t1 = []
    for a in (1, 2, 3):
        x = derivative(q0, 'b%d' % a, 'X1')
        x = derivative(x, 'g%d' % a, 'Y1')
        x = times_comm(x, 'X1', 'Y1', 'D')
        t1 += [(c, tr, [('c', 'D')] + le) for c, tr, le in x]
    t2 = []
    for a in (1, 2, 3):
        x = derivative(t1, 'b%d' % a, 'X2')
        x = derivative(x, 'g%d' % a, 'Y2')
        x = times_comm(x, 'X2', 'Y2', 'E')
        t2 += [(c, tr, [('c', 'E')] + le) for c, tr, le in x]
    fixed = []
    for coef, tr, letters in t2:
        # letters: c^E c^D g^I ; bring to c^D c^E: one odd swap
        assert [t for t, _ in letters] == ['c', 'c', 'g%d' % I], letters
        lab = letters[2][1]
        fixed.append((-coef, [['F' if x == lab else x for x in t] for t in tr], [('c', 'D'), ('c', 'E'), ('g%d' % I, 'F')]))
    single, multi = antisym_DEF(colour_reduce(fixed))
    print('   I=%d: coefficient of c^D c^E g^F tr(DEF) [antisym] =' % I, poly_str(single), '| multi:', {str(k): poly_str(v) for k, v in multi.items()})
    S11[I] = single
LOG['S1S1_on_Q0O'] = {I: {str(p): c for p, c in v.items()} for I, v in S11.items()}

OK &= all(SB[I][0] == {2: -2, 0: -12} and not SB[I][1] for I in (1, 2, 3))
OK &= all(S11[I] == {2: -2, 0: -12} for I in (1, 2, 3))
print('\n(3),(4): S_B Q_0 O and S_1 S_1 Q_0 O are proportional to (N^2+6), the Q_2 O polynomial, for I = 1,2,3:', OK)
json.dump(LOG, open(sys.argv[1] if len(sys.argv) > 1 else 'contact_colour.json', 'w'), indent=1, default=str)
print('\nALL_OK' if OK else '\nFAIL')
