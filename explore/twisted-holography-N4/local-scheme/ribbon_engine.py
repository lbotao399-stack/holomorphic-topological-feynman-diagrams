"""Exact U(N) ribbon reduction and a component Grassmann engine for trace words.

reduce_traces(traces): traces = list of cyclic label lists; a label occurring twice is
summed with sum_X (t_X)_{ab}(t_X)_{cd} = delta_ad delta_bc (tau = 1); labels occurring once
are free.  Returns {(canonical free multi-trace, N-power): integer coefficient}.

Terms of the Grassmann engine: (coef, traces, letters), letters = list of (type, label),
type parity from PARITY.  Left derivatives d/d(type)^X carry (-1)^{#odd letters before}."""
from collections import defaultdict
from fractions import Fraction

PARITY = {'b1': 1, 'b2': 1, 'b3': 1, 'g1': 0, 'g2': 0, 'g3': 0, 'c': 1}


def reduce_traces(traces):
    occ = [(t, i, lab) for t, tr in enumerate(traces) for i, lab in enumerate(tr)]
    n = len(occ)
    par = list(range(2 * n))

    def f(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    def u(a, b):
        par[f(a)] = f(b)
    IN = lambda k: 2 * k
    OUT = lambda k: 2 * k + 1
    pos = {}
    k = 0
    for t, tr in enumerate(traces):
        idx = list(range(k, k + len(tr)))
        for a, b in zip(idx, idx[1:] + idx[:1]):
            u(OUT(a), IN(b))
        k += len(tr)
    where = defaultdict(list)
    for k, (_, _, lab) in enumerate(occ):
        where[lab].append(k)
    free = {}
    for lab, ks in where.items():
        if len(ks) == 2:
            a, b = ks
            u(IN(a), OUT(b))
            u(OUT(a), IN(b))
        elif len(ks) == 1:
            free[lab] = ks[0]
        else:
            raise ValueError('label %r occurs %d times' % (lab, len(ks)))
    used = set()
    for lab, k in free.items():
        used.add(f(IN(k)))
        used.add(f(OUT(k)))
    loops = len({f(x) for x in range(2 * n)} - used)
    inof = {f(IN(k)): lab for lab, k in free.items()}
    nxt = {lab: inof[f(OUT(k))] for lab, k in free.items()}
    cyc, seen = [], set()
    for lab in sorted(free):
        if lab in seen:
            continue
        c = [lab]
        seen.add(lab)
        y = nxt[lab]
        while y != lab:
            c.append(y)
            seen.add(y)
            y = nxt[y]
        r = min(range(len(c)), key=lambda j: c[j:] + c[:j])
        cyc.append(tuple(c[r:] + c[:r]))
    return tuple(sorted(cyc)), loops


def add_term(acc, key, coef):
    acc[key] = acc.get(key, 0) + coef
    if acc[key] == 0:
        del acc[key]


def odd_before(letters, i):
    return sum(PARITY[t] for t, _ in letters[:i])


def derivative(terms, typ, label):
    """Left derivative d/d(typ)^label applied to a list of terms."""
    out = []
    for coef, traces, letters in terms:
        for i, (t, lab) in enumerate(letters):
            if t != typ:
                continue
            sgn = (-1) ** (odd_before(letters, i) * PARITY[typ])
            newtr = [[label if x == lab else x for x in tr] for tr in traces]
            out.append((coef * sgn, newtr, letters[:i] + letters[i + 1:]))
    return out


def times_comm(terms, x, y, d):
    """Multiply the colour by C_{xyd} = tr(t_x t_y t_d) - tr(t_y t_x t_d)."""
    out = []
    for coef, traces, letters in terms:
        out.append((coef, traces + [[x, y, d]], letters))
        out.append((-coef, traces + [[y, x, d]], letters))
    return out


def colour_reduce(terms):
    """Sum terms: key = (letters as tuple, free trace structure), value = {N-power: coef}."""
    res = defaultdict(lambda: defaultdict(int))
    for coef, traces, letters in terms:
        st, loops = reduce_traces(traces)
        res[(tuple(letters), st)][loops] += coef
    return {k: {p: c for p, c in v.items() if c} for k, v in res.items() if any(v.values())}


def poly_str(d):
    return ' + '.join('%s*N^%d' % (c, p) for p, c in sorted(d.items(), reverse=True)) or '0'


def antisym_DEF(red, outs=('D', 'E'), spect='F'):
    """red: {(letters, structure): {pow: c}}; return {letters: (single-trace antisym poly, multi)}."""
    D, E = outs
    F = spect
    single, multi = {}, {}
    for (letters, st), poly in red.items():
        if len(st) == 1:
            w = st[0]
            cyc = lambda s: min(s[i:] + s[:i] for i in range(3))
            if w == cyc((D, E, F)):
                sg = 1
            elif w == cyc((D, F, E)):
                sg = -1
            else:
                raise ValueError(w)
            for p, c in poly.items():
                single[p] = single.get(p, 0) + sg * c
        else:
            multi[st] = poly
    return {p: c for p, c in single.items() if c}, multi
