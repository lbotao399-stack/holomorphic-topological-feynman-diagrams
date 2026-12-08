"""Exact Q-spans P_q(G) of convergent integer-pole scalar periods from the repository tables.

Every value is a dict label -> Fraction in the fixed basis
  1, z3, z5, z3*z3, z7, z3*z5, z9, z3*z3*z3          (labels as in cores/, graphical/, fiveloop/)
Rank = exact rank over Q of the coefficient vectors (Fraction Gaussian elimination, no numerics).
The numerical dimension of P_q satisfies dim <= rank, with equality iff the listed basis elements
that occur are Q-linearly independent (not known beyond 1, zeta(3); see report).
"""
import itertools
import json
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CG = os.path.abspath(os.path.join(HERE, '..'))
for sub in ('cores', 'fiveloop'):
    p = os.path.join(CG, sub)
    if p not in sys.path:
        sys.path.insert(0, p)

BASIS = ['1', 'z3', 'z5', 'z3*z3', 'z7', 'z3*z5', 'z9', 'z3*z3*z3']


def weight(label):
    return 0 if label == '1' else sum(int(s[1:]) for s in label.split('*'))


def wheel_edges(n):
    return tuple([(0, i) for i in range(1, n + 1)] + [(i, i % n + 1) for i in range(1, n + 1)])


PRISM = ((0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5), (0, 3), (1, 4), (2, 5))
K33 = ((0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4), (2, 5))
K5 = tuple((i, j) for i in range(5) for j in range(i + 1, 5))
SKEL = {r['name']: tuple(tuple(e) for e in r['edges'])
        for r in json.load(open(os.path.join(CG, 'fiveloop', 'skel5.json')))}

GRAPHS = {'K4': wheel_edges(3), 'W4': wheel_edges(4), 'prism': PRISM, 'K33': K33,
          'W5': wheel_edges(5), 'W6': wheel_edges(6), 'K5': K5}
GRAPHS.update({k: v for k, v in SKEL.items() if k != 'W5'})
SIX = ['146', '309', '338', '358', '583', '588', '591', '594', '601', '603']
for idx in SIX:
    d = json.load(open(os.path.join(CG, 'graphical', 'tables', 'K5core_%s_q3.json' % idx)))
    GRAPHS['K5core_' + idx] = tuple(tuple(e) for e in d['edges'])

# q = 2 literature/derived values for graphs with |E| = 2h (alpha = 1 forced); all others P_2 = 0
Q2 = {'K4': {'z3': F(6)}, 'W4': {'z5': F(20)}, 'W5': {'z7': F(70)}, 'W6': {'z9': F(252)},
      'Z5': {'z7': F(441, 8)}, 'K33+e': {'z3*z3': F(36)}, 'K4+K4': {'z3*z3': F(36)}}


def loops(edges):
    vs = {x for e in edges for x in e}
    return len(edges) - len(vs) + 1


def table_files():
    """(core, q) -> path of the complete table used (preferred source first)"""
    out = {}
    for q in range(3, 10):
        for name, sub in (('prism', 'cores/tables'), ('K33', 'cores/tables'),
                          ('prism', 'assembly/tables'), ('K33', 'assembly/tables')):
            p = os.path.join(CG, sub, '%s_q%d.json' % (name, q))
            if os.path.exists(p) and (name, q) not in out:
                out[(name, q)] = p
        p = os.path.join(CG, 'k5', 'tables', 'K5_q%d.json' % q)
        if os.path.exists(p):
            out[('K5', q)] = p
        for name in ('Z5', 'K33+e', 'V7_0', 'V7_2', 'V7_3', 'V8_1', 'V8_2', 'V8_3', 'V8_4'):
            p = os.path.join(CG, 'fiveloop', 'tables', '%s_q%d.json' % (name, q))
            if os.path.exists(p):
                out[(name, q)] = p
        p = os.path.join(CG, 'graphical', 'tables', 'K5-e_q%d.json' % q)
        if os.path.exists(p):
            out[('K5-e', q)] = p
    for idx in SIX:
        out[('K5core_' + idx, 3)] = os.path.join(CG, 'graphical', 'tables', 'K5core_%s_q3.json' % idx)
    return out


def load_table(path):
    d = json.load(open(path))
    rows = []
    for r in d['values']:
        a, val = r[0], r[-1]
        rows.append((tuple(a), {k: F(v) for k, v in val.items() if F(v)}))
    meta = {k: d[k] for k in d if k not in ('values',)}
    return rows, meta


# ---------------- exact linear algebra ----------------
class Span:
    def __init__(self, basis=BASIS):
        self.basis = list(basis)
        self.rows = {}        # pivot label -> reduced row (dict)
        self.witness = []     # (alpha, original value) that raised the rank

    def reduce(self, v):
        v = dict(v)
        for p in sorted(self.rows, key=self.basis.index):
            c = v.get(p)
            if c:
                for k, x in self.rows[p].items():
                    v[k] = v.get(k, 0) - c * x
                v = {k: x for k, x in v.items() if x}
        return v

    def add(self, v, tag=None):
        for k in v:
            if k not in self.basis:
                raise KeyError('label %s outside fixed basis' % k)
        r = self.reduce(v)
        if not r:
            return False
        p = min(r, key=self.basis.index)
        c = r[p]
        r = {k: x / c for k, x in r.items()}
        for q in list(self.rows):
            if self.rows[q].get(p):
                d = self.rows[q][p]
                nr = dict(self.rows[q])
                for k, x in r.items():
                    nr[k] = nr.get(k, 0) - d * x
                self.rows[q] = {k: x for k, x in nr.items() if x}
        self.rows[p] = r
        self.witness.append((tag, v))
        return True

    @property
    def rank(self):
        return len(self.rows)

    def contains(self, v):
        return not self.reduce(v)

    def rref(self):
        return [self.rows[p] for p in sorted(self.rows, key=self.basis.index)]

    def maxweight(self):
        return max((weight(k) for r in self.rows.values() for k in r), default=None)


def span_of(rows, cap=None):
    S = Span()
    labels = set()
    for _, v in rows:
        labels |= set(v)
    cap = len(labels) if cap is None else cap
    for a, v in rows:
        if S.rank >= cap:
            break
        S.add(v, a)
    return S, labels


def fmt(v):
    if not v:
        return '0'
    return ' + '.join('(%s)%s' % (x, '' if k == '1' else '*' + k)
                      for k, x in sorted(v.items(), key=lambda kv: BASIS.index(kv[0])))


def det(M):
    M = [list(r) for r in M]
    n = len(M)
    d = F(1)
    for i in range(n):
        piv = next((r for r in range(i, n) if M[r][i]), None)
        if piv is None:
            return F(0)
        if piv != i:
            M[i], M[piv] = M[piv], M[i]
            d = -d
        d *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            if f:
                for c in range(i, n):
                    M[r][c] -= f * M[i][c]
    return d


# ---------------- generated tables (wheels, 2-sums) ----------------
def wheel_rows(n, q):
    import wheel
    import gutil
    E = wheel_edges(n)
    hist = {}
    cnt = 0
    for alpha in gutil.compositions(n * q, 2 * n, 1, q - 1):
        sp, rim = alpha[:n], alpha[n:]
        try:
            h, f = wheel.indices(sp, rim, q)
        except ValueError:
            continue
        cnt += 1
        if h not in hist:
            hist[h] = (alpha, f)
    rows = []
    for h, (alpha, f) in hist.items():
        val = {}
        for w, c in wheel.period(q, h):
            lab = '1' if w == 0 else 'z%d' % w
            val[lab] = c * f
        rows.append((alpha, {k: v for k, v in val.items() if v}))
    return rows, {'convergent_compositions': cnt, 'distinct_histograms': len(hist)}


def per5_rows(name, q):
    import gutil
    import per5
    E = GRAPHS[name]
    h = loops(E)
    autos = gutil.edge_automorphisms(E)
    seen = set()
    rows = []
    for alpha in gutil.compositions(h * q, len(E), 1, q - 1):
        rep = gutil.orbit_rep(alpha, autos)
        if rep in seen:
            continue
        seen.add(rep)
        if not gutil.convergent(E, rep, q):
            continue
        rows.append((rep, per5.period(list(E), list(rep), q)))
    return rows, {'orbits': len(rows)}
