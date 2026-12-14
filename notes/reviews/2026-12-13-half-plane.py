"""Independent exact sign, factor and lattice checks on the half-plane table."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import ceil, comb, factorial, lcm
from pathlib import Path
import json
import sys
import numpy as np

SRC = Path(__file__).resolve().parents[2]/'explore/circuit-general/topological/boundary-four'
sys.path.insert(0, str(SRC))
from angular import cones  # The only production function, compared with the independent enumeration.


def parity(p):
    return (-1)**sum(a > b for a,b in combinations(p, 2))


def det(rows):
    # Integer Euclidean elimination on rows.
    a = [list(map(int, row)) for row in rows]
    s = 1
    for i in range(len(a)):
        for j in range(i+1, len(a)):
            while a[j][i]:
                q = a[i][i]//a[j][i]
                a[i] = [x-q*y for x,y in zip(a[i], a[j])]
                a[i], a[j] = a[j], a[i]
                s = -s
        s *= a[i][i]
    return s


def detbatch(a):
    # Exact vectorized Leibniz formula. Dimension <= 4, entries <= 16.
    m = a.shape[-1]
    assert m <= 4 and int(abs(a).max()) <= 16 and a.dtype == np.int64
    v = np.zeros(a.shape[:-2], dtype=np.int64)
    for p in permutations(range(m)):
        v += parity(p)*a[..., range(m), p].prod(axis=-1)
    return v


def rank(a):
    # Fraction-free rational rank.
    rows = {}
    for row in a:
        x = list(map(int, row))
        for i, c in enumerate(x):
            if not x[i]:
                continue
            if i not in rows:
                rows[i] = x
                break
            x = [rows[i][i]*u-x[i]*v for u,v in zip(x, rows[i])]
    return len(rows)


def pull(rays, dim):
    if len(rays)==dim:
        yield tuple(rays)
        return
    base = rays[0]
    faces = {tuple(r for r in rays if not r[i]) for i,b in enumerate(base) if b}
    for face in faces:
        if rank(face) != dim-1:
            continue
        for piece in pull(face, dim-1):
            yield (base,)+piece


def index(r):
    return tuple(j for j,x in enumerate(r) if x)


def graph_tests(g):
    n = len(g)
    e = list(range(2*n))
    targets = [j for pair in g for j in pair]
    E = np.eye(n, dtype=np.int64)
    tails = E[np.array(e)//2]
    heads = np.array([E[j-2] if j>=2 else [0]*n for j in targets])
    B = tails-heads
    # Keep only individual integral circuits by inclusion, without a graph walk.
    bits = np.array(list(product((0, 1), repeat=2*n))[1:], dtype=np.int64)
    rays_by_sign = []
    T = next(t for t in reversed(list(combinations(e, n))) if det(B[list(t)]))
    W = [i for i in e if i not in T]
    assert abs(det(B[list(T)])) == 1
    full = 0
    direct = []
    for q in product((1, -1), repeat=2*n):
        cand = bits[~np.any((bits*np.array(q)) @ B, axis=1)]
        if len(cand)<n or len(cand) == 0 or not np.all(cand.sum(axis=0)):
            continue
        simple = []
        for u in sorted(map(tuple, cand.tolist()), key=sum):
            if not any(all(i <= j for i,j in zip(v,u)) for v in simple):
                simple.append(u)
        simple.sort(key=index)
        assert rank(simple)==n
        full += 1
        for simplex in pull(simple,n):
            R = np.array(simplex, dtype=np.int64)
            jac = abs(det(R[:, W]))
            assert jac > 0
            d = det(np.hstack((B, R.T*np.array(q)[:,None])))
            v = det(R @ R.T)
            assert v>0 and abs(d)*jac == v
            s = 1 if d>0 else -1
            phase = tuple(map(int, -(R @ ((np.array(targets)==1)*np.array(q)))))
            direct.append((s, tuple(map(index,simplex)), phase))
            rays_by_sign.append((q, jac, R, s))
    assert Counter(direct) == Counter(cones(g))

    # Direct raw height-coordinate determinant, before changing to height gaps.
    # Integers never exceed 8! * 16^4 here.
    signs = list(product(*[((1, -1) if j>=2 else (1,)) for j in targets]))
    orders = list(permutations(range(n)))
    eps = np.array([x[0] for x in rays_by_sign], dtype=np.int64)
    jac = np.array([x[1] for x in rays_by_sign], dtype=np.int64)
    R = np.array([x[2] for x in rays_by_sign], dtype=np.int64)
    angular_sign = np.array([x[3] for x in rays_by_sign], dtype=np.int64)
    G = np.array([[[int(p.index(i)<=k) for k in range(n)] for i in range(n)]
                  for p in orders], dtype=np.int64)
    psign = np.array(list(map(parity, orders)), dtype=np.int64)
    Y = tails + np.array(signs, dtype=np.int64)[:,:,None]*heads
    L = Y[:,None] @ G[None,:]
    sgn = np.sign(L.sum(axis=-1))
    assert sgn.all() and np.all(sgn[...,None]*L >= 0)
    raw = np.zeros((len(signs),len(orders),len(direct)), dtype=np.int64)
    for T in combinations(e,n):
        U = tuple(i for i in e if i not in T)
        c = det(B[list(T)])*parity(T+U)
        if not c:
            continue
        v = detbatch(Y[:,U,:])
        raw += c*v[:,None,None]*sgn[:,:,T].prod(axis=2)[:,:,None]*eps[:,U].prod(axis=1)
    raw *= jac
    RY = R @ abs(L)[:,:,None,:,:]
    assert not np.any(RY%2)
    check = detbatch(RY//2) * (2**n) * angular_sign
    check *= psign[None,:,None]*sgn.prod(axis=2)[:,:,None]
    assert np.array_equal(raw, check)
    return Counter(graphs=1, full_orientation_chambers=full, simplices=len(direct),
                   determinant_checks=int(raw.size), nonzero_determinants=int(np.count_nonzero(raw)))


def error_bound():
    # Slightly tighter halving constant log(129)<5 by exp series.
    assert sum(F(5**k,factorial(k)) for k in range(12)) > 129
    eps = F(1, 2**84)
    K, N = 48, 126
    T = [F(0)] + [F(m*m*5**(m-1)*comb(N+m-1,m-1),2**N) for m in range(1,6)]
    # Delta infinity to two, then steps ending at 1/256.
    err = [F(0)]*6
    H = sum(F(1,k) for k in range(1,N+1))
    for _ in range(10):
        v = F(0)
        for m in range(1,6):
            err[m] += m*m*(H*v + 3*T[m-1]/(N+1)) + N*eps
            v = 2*err[m]+(N+1)*eps+T[m]
    v = F(0)
    M = 0
    for m in range(1,6):
        mass = sum(factorial(j) for j in range(m))
        assert mass <= factorial(m)
        M = 12**(m-1)+(1+2*m)*m*m*M
        err[m] += (1+2*m)*(m*m*v+(K+1)*mass*eps)+F(M,4**(K+1))
        v = err[m]+2*(K+1)*mass*eps
    assert max(err) < F(1,10**11)
    return [ceil(e*10**24) for e in err[1:]]


def enclosure():
    # pi/4 = atan(1/2) + atan(1/3), both by alternating series.
    lo = hi = F(0)
    for t in (2, 3):
        z = sum(F(4*(-1)**k, (2*k+1)*t**(2*k+1)) for k in range(80))
        lo += z
        hi += z + F(4,161*t**161)
    known = {}
    worst = F(0)
    for line in (SRC/'volumes.txt').read_text().splitlines():
        n, g, l, w = line.split()
        n = int(n)
        assert g not in known
        # Use only the coarser uniform absolute error 10^(-11).
        scale = [1,2,24,48,5760][n]
        k = sum(c not in '01' for c in g)
        center, rad = F(int(w),2**84),F(int(l),10**11)
        region = [scale*(center+v)*(1 if n%2==0 else -p/2)/(2*p)**n
                  for v,p in product((-rad,rad), (lo,hi))]
        best = round(min(region))
        worst = max(worst, max(abs(x-best) for x in region))
        known[g] = F(best,2**k*scale)
    assert worst < F(1,1000)
    return known


def encode(g):
    return ''.join(str(x) for pair in g for x in pair)


def decode(k):
    return tuple((int(a),int(b)) for a,b in zip(k[::2],k[1::2]))


def orbit(k):
    n = len(k)//2
    g = decode(k)
    for perm in permutations(range(2,n+2)):
        for mirrors in ((0,1),(1,0)):
            p = mirrors+perm
            word = [None]*n
            s = parity(mirrors)**n
            for i,(x,y) in enumerate(g):
                x,y = p[x],p[y]
                if x > y:
                    x,y = y,x
                    s = -s
                word[p[2+i]-2] = (x,y)
            yield encode(word),s


def parts(k):
    g = decode(k)
    V = set(range(2,len(g)+2))
    for r in range(1,len(g)):
        for A in combinations(sorted(V),r):
            if A[0] != 2:
                continue
            B = tuple(sorted(V-set(A)))
            if all(all(j<2 or (j in A)==(i in A) for j in pair)
                   for i,pair in enumerate(g,2)):
                def restrict(sub):
                    order=(0,1)+sub
                    return encode(tuple(tuple(order.index(j) for j in g[i-2]) for i in sub))
                return restrict(A),restrict(B)


def verify():
    data = json.loads((SRC/'weights.json').read_text())
    known = enclosure()
    seen = {}
    out = {}
    for n in range(1,5):
        stats = Counter()
        denom = 1
        for k,w in data['weights'].items():
            if len(k) != 2*n:
                continue
            orbit_values = list(orbit(k))
            flags = {s for j,s in orbit_values if j==k}
            if flags == {-1,1} or '0' not in k or '1' not in k:
                raw = F(0)
            elif parts(k):
                a,b = parts(k)
                raw = seen[a]*seen[b]
            else:
                raw = known.pop(k)
                stats += graph_tests(decode(k))
            assert F(w['raw']) == raw and k == min(j for j,s in orbit_values)
            words = {j for j,s in orbit_values}
            assert len(words)==w['orbit'] and not (words & seen.keys())
            for j,s in orbit_values:
                assert seen.setdefault(j,s*raw) == s*raw
            stats.update(orbits=1, ordered=len(words)*2**n,
                         nonzero_ordered=bool(raw)*len(words)*2**n)
            denom = lcm(denom,raw.denominator)
            star = {}
            while words and raw:
                h = min(words)
                # Internal relabelling fixes the ground labels.
                sub = {j for j,s in list(orbit(h))[::2]}
                star[h] = str(seen[h]*len(sub)*2**n/factorial(n))
                words -= sub
            assert star == w.get('coefficients',{})
        assert stats['ordered']==(n*(n+1))**n
        stats['raw_denominator']=denom
        out[n] = dict(stats)
    assert not known
    return out


if __name__ == '__main__':
    print(json.dumps({'orders': verify(), 'ceiling_error_times_10_to_24': error_bound()}, indent=2, sort_keys=True))
