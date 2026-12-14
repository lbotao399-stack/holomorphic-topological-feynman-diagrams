"""Exact neutral-charge derivatives and rank computations."""
import json
from functools import cache
from math import comb
from itertools import permutations, combinations
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
import ilevel as I
from flint import fmpq_poly as R
t = R([0, 1])
ZERO = R(0)
ONE = R(1)
Q1 = (ONE, t)
Q3 = (ONE, t ** 3)

def add(v, x, c):
    if not c:
        return
    c = c + v.get(x, ZERO)
    if c:
        v[x] = c
    elif x in v:
        del v[x]

def accumulate(v, w, s=ONE):
    if s:
        for k, c in w.items():
            add(v, k, s * c)

def lin(cols, v):
    out = {}
    for k, c in v.items():
        accumulate(out, cols(k), c)
    return out

def unit(p):
    assert p
    return p.is_constant() or not pow_t[p.degree()] % p

class Powers(dict):

    def __missing__(self, n):
        self[n] = self.delta ** n
        return self[n]
pow_t = Powers()
pow_t.delta = t * (t ** 4 - 1)

def pair_op(v, w, x, y, c, d):
    """Combine two image columns with the identical source-column operations."""
    vs = {i: u * c for i, u in v.items()} if c else {}
    ws = {i: u * c for i, u in w.items()} if c else {}
    accumulate(vs, x, d)
    accumulate(ws, y, d)
    if vs or ws:
        g = ZERO
        for u in (vs, ws):
            for poly in u.values():
                g = poly.gcd(g)
                if g.degree() == 0:
                    break
        if g.degree() > 0:
            assert unit(g)
            vs = {i: v // g for i, v in vs.items()}
            ws = {i: v // g for i, v in ws.items()}
    return (vs, ws)

def reduce(v, tab):
    """Clear pivot rows by scaling only by units in the localized ring."""
    for k, (x, y) in tab.items():
        if k not in v:
            continue
        g = v[k].gcd(x[k])
        d = x[k] // g
        w = {i: p * d for i, p in v.items()}
        accumulate(w, x, -(v[k] // g))
        v = w
    return v

def gauss(cols):
    """Column elimination over Q[t,1/t,1/(1−t^4)], with tracked kernel."""
    tab = {}
    ker = []
    left = [(dict(v), {k: ONE}) for k, v in cols.items()]
    while left:
        head = None
        nc = {}
        for v, w in left:
            for a in v:
                nc[a] = nc.get(a, 0) + 1
        for i, (v, w) in enumerate(left):
            for a, z in v.items():
                score = ((len(v) - 1) * (nc[a] - 1), z.degree(), len(v), len(w), nc[a])
                if (head is None or score < head[0]) and unit(z):
                    head = (score, a, i)
        if head is None:
            # Form a Bezout combination before accepting any nonunit pivot.
            for a in sorted(nc, key=nc.get):
                indices = [i for i, pair in enumerate(left) if a in pair[0]]
                g = ZERO
                for i in indices:
                    g = g.gcd(left[i][0][a])
                if not unit(g):
                    continue
                i = indices[0]
                for j in indices[1:]:
                    x, y = left[i]
                    v, w = left[j]
                    g, c, d = x[a].xgcd(v[a])
                    left[i] = pair_op(x, y, v, w, c, d)
                    left[j] = pair_op(x, y, v, w, -(v[a] // g), x[a] // g)
                    if unit(g):
                        break
                head = (0, a, i)
                break
            if head is None:
                if nc:
                    raise ValueError('no admissible pivot')
                ker.extend((w for v, w in left))
                break
        _, a, i = head
        x, y = left.pop(i)
        z = x[a].leading_coefficient()
        x = {i: v / z for i, v in x.items()}
        y = {i: v / z for i, v in y.items()}
        tab[a] = (x, y)
        updated = []
        for v, w in left:
            if a in v:
                g = v[a].gcd(x[a])
                v, w = pair_op(v, w, x, y, x[a] // g, -(v[a] // g))
            if v:
                updated.append((v, w))
            else:
                ker.append(w)
        left = updated
    return (tab, ker)

def rising(r, n):
    return prod((r + i for i in range(n)))

def prod(arr):
    r = 1
    for i in arr:
        r *= i
    return r
S, a, b, u, v, U, V = ring('a,b,u,v,U,V', QQ)
spokes = (a * (1 - u * v - u * U * (1 - v)) + b * V * (1 - v), a * u * v * (1 - U) + b * V * v, a * u * U + b * (1 - V))

@cache
def moments(ds):
    """Exact interval and triangle moments for either rooting, divided by pi."""
    if len(ds) == 3:
        mon = prod((s ** j for s, j in zip(spokes, ds))) * a * b
    else:
        f = u * U + V
        mon = f ** ds[0] * (1 - f) ** ds[1] * a ** (2 + sum(ds))
    out = {}
    for (i, j, k, l, m, n), c in mon.items():
        c *= QQ.one / (k + 1) * rising(QQ(3, 2), l) / rising(2, l)
        c *= QQ.one * rising(QQ(1, 2), m) * rising(1, n) / rising(QQ(5, 2), m + n)
        out[i, j] = out.get((i, j), QQ.zero) + c / 3
    return {k: R(int(c.numerator)) / int(c.denominator) for k, c in out.items() if c}

@cache
def letters(j):
    # Flavor zero enforces gauge zero for every choice of charges.
    th, gw = I.make('U1_1,1')
    A = I.Alg(th, 4 * j, gw)
    sec = I.enumerate_sectors(A, [L for L in A.letters if L != ('c', 0, 0)])
    return {(r // 4, k): [tuple((A.letters[i] for i in m)) for m in b] for (f, r, k), b in sec.items() if f == (0, 0)}

def odd(x):
    return x[0][0] in 'cs'

def perm(par):
    return (-1) ** sum((i > j for i, j in combinations(par, 2)))

def append(out, w, c):
    flags = [i for i in w if odd(i)]
    if len(flags) == len(set(flags)):
        add(out, tuple(sorted(w)), perm(flags) * c)

def B(d=0):
    return ('B', 0, d)

def G(d):
    return ('c', 0, d)

def X(i, d=0):
    return ('p' + str(i), 0, d)

def Y(i, d=0):
    return ('s' + str(i), 0, d)

@cache
def q0(w):
    """Classical differential on the neutral algebra with c_0 removed."""
    out = {}
    for i, (f, _, d) in enumerate(w):
        if f == 'c':
            continue
        s = (-1) ** sum((odd(j) for j in w[:i]))
        for j in range(d + 1):
            weight = s * comb(d, j)
            if f == 'B':
                for h in (0, 1):
                    append(out, w[:i] + (X(h, j), Y(h, d - j)) + w[i + 1:], -weight * Q1[h])
            elif j:
                append(out, w[:i] + (G(j), (f, 0, d - j)) + w[i + 1:], weight * Q1[int(f[1])] * (-1 if odd(w[i]) else 1))
    return out

@cache
def q2(w):
    """Bitriangle only. Cycle vertex without a spoke first, then fan."""
    out = {}
    for i, z in enumerate(w):
        if z[0] != 'B':
            continue
        for l in range(i):
            y = w[l]
            if y[0] != 'B':
                continue
            c = moments((z[2], y[2]))[2 + z[2] + y[2], 0]
            append(out, (G(2 + z[2] + y[2]),) + w[:l] + w[l + 1:i] + w[i + 1:], 2 * c * (1 + t ** 3))
    for r, s, k in permutations(range(len(w)), 3):
        p, m, z = (w[r], w[s], w[k])
        if m[0] != 'B' or p[0][0] not in 'Bp' or z[0][0] not in 'Bs':
            continue
        for h in (0, 1):
            if p[0] not in ('B', X(h)[0]) or z[0] not in ('B', Y(h)[0]):
                continue
            pB = p[0] == 'B'
            zB = z[0] == 'B'
            # Odd positions are psi0,c0,psi1,c1,psi2,c2 followed by root flags.
            order = [2, int(pB), 4, 3, 5 if zB else 6 + k, 1 - int(pB)]
            if not zB:
                order.append(5)
            order.extend((6 + i for i, e in enumerate(w) if odd(e) and i != k))
            sign = perm(order)
            rem = tuple((v for i, v in enumerate(w) if i not in (r, s, k)))
            for (d, e), c in moments((p[2], m[2], z[2])).items():
                append(out, (Y(h, d) if pB else G(d), X(h, e) if zB else G(e)) + rem, sign * c * Q3[h])
    return out


@cache
def jet(w):
    out = {}
    for k,(f,i,j) in enumerate(w):
        append(out,w[:k]+((f,i,j+1),)+w[k+1:],ONE)
    return out


def starting_pair():
    source = {}
    append(source,(B(),B(),X(0,1),Y(0),X(1,1),Y(1)),ONE)
    for i,sign in enumerate((-1,1)):
        append(source,(B(),B(),B(),X(i,1),Y(i),G(1)),sign*ONE/3)
    target = {(G(1),G(2),G(3)):ONE}
    return source,target


def verify(J):
    sec = letters(J)

    @cache
    def Q(r,k):
        return gauss({m:q0(m) for m in sec.get((r,k),[])})

    def H(r,k):
        return len(sec.get((r,k),[]))-len(Q(r,k)[0])-len(Q(r-1,k)[0])

    # All possible d4 sources have k>=4. Compute the entire classical
    # columns in those k, not just the component containing the example.
    H_high = {}
    classical = [0]*4
    for r,k in sorted(sec):
        for w in sec[r,k]:
            assert not lin(q0,q0(w))
        if H(r,k):
            assert 0<r<4
            classical[r] += H(r,k)
        if k>=4:
            if H(r,k):
                H_high[r,k] = H(r,k)

    # All other pairs of classical cells have at least one endpoint zero.
    for r,k in sec:
        if k>=2 and H(r,k) and H(r+1,k-2):
            assert r==2 and k in (2,3,4,5,6)
    ranks = {}
    nil_checks = 0
    for k in (2,3,4,5,6):
        _,ker = Q(2,k)
        pre = Q(2,k-2)[0]
        for r in (1,2):
            for w in sec.get((r,k),()):
                anticommutator = lin(q0,q2(w))
                accumulate(anticommutator,lin(q2,q0(w)))
                assert not anticommutator and not lin(q0,q0(w))
                nil_checks += 1
                if J<8:
                    assert lin(jet,q2(w)) == lin(q2,jet(w))
        images = []
        for w in ker:
            assert not lin(q0,w)
            image = reduce(lin(q2,w),pre)
            assert not lin(q0,image)
            if image:
                images.append(image)
        ranks[k] = len(gauss(dict(enumerate(images)))[0])

    assert ranks == {6:{2:0,3:1,4:0,5:0,6:0},
                     7:{2:0,3:1,4:1,5:1,6:0},
                     8:{2:0,3:1,4:1,5:2,6:1}}[J]
    remaining = {}
    for (r,k),dim in H_high.items():
        dim -= (r==2)*ranks.get(k,0)+(r==3)*ranks.get(k+2,0)
        if dim:
            remaining[r,k] = dim
    assert remaining == {(2,4):1}
    assert not H(1,6)

    source,target = starting_pair()
    for _ in range(J-6):
        source,target = lin(jet,source),lin(jet,target)
    assert set(source)<=set(sec[2,4]) and not lin(q0,source)
    source_class = reduce(source,Q(1,4)[0])
    assert len(gauss({0:source_class})[0])==1
    assert not reduce(lin(q2,source),Q(2,2)[0])
    assert set(target)<=set(sec[3,0])
    assert all(c==ONE for c in target.values())
    assert not ranks[2] and H(3,0)==len(target)

    def rows(data):
        return [[r,k,v] for (r,k),v in sorted(data.items())]

    third = list(classical)
    for r in (2,3):
        third[r] -= sum(ranks.values())
    final = list(third)
    for r in (2,3):
        final[r] -= 1
    assert final == {6:[0,3,18,1],7:[0,3,24,5],8:[0,3,27,20]}[J]
    return dict(J=J,H=classical,E3=third,final=final,H_high=rows(H_high),d2_at_R2=ranks,E3_high=rows(remaining),
                anti_checks=nil_checks,source_terms=len(source),
                target_ghost_orders=[list(a[2] for a in m) for m in sorted(target)])


@cache
def full_level(w):
    # No elimination of (B, Q(B)) pairs. Put k=1 by rescaling B, psi.
    out = dict(q0(w))
    for i,(f,_,d) in enumerate(w):
        if f=='B':
            sign = (-1)**sum(odd(flag) for flag in w[:i])
            append(out,w[:i]+(G(d+1),)+w[i+1:],sign*ONE)
    return out


def six_levels():
    global pow_t
    saved = pow_t
    pow_t = Powers()
    pow_t.delta = t*(t**2-1)
    sec = letters(6)
    checks = {}
    for a in (None,-1,0,1):
        ranks = []
        H = []
        for r in range(5):
            inputs = [m for (d,k),words in sec.items() if r==d for m in words]
            cols = {}
            for w in inputs:
                assert not lin(full_level,full_level(w))
                col = full_level(w)
                if a is not None:
                    col = {i:R(p(a)) for i,p in col.items() if p(a)}
                cols[w] = col
            rank = len(gauss(cols)[0])
            H.append(len(inputs)-rank-(ranks[-1] if ranks else 0))
            ranks.append(rank)
        assert H == {None:[0,3,18,1,0], -1:[0,3,20,3,0],
                     0:[0,8,36,14,0], 1:[0,3,19,2,0]}[a]
        checks['generic' if a is None else str(a)] = dict(ranks=ranks,H=H)
    pow_t = saved
    return checks


if __name__=='__main__':
    print(json.dumps(dict(spins=[verify(j) for j in range(6,9)],
                          full_nonzero_six=six_levels()),indent=2))
