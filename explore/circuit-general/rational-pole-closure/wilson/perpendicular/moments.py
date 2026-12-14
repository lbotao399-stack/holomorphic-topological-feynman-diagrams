"""Exact perpendicular ordered direct exchanges with arbitrary endpoint jets.

Each chamber answer is the three coefficients of 1, 1/pi^2, zeta(3)/pi^2.
The same tuples are used for integrals in the basis pi^2, 1, zeta(3)
before division by pi^2. Standard library only.
"""
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial as fac, prod
from collections import Counter

half = Q(1, 2)
zero = (Q(0),) * 3


def vec(x):
    return (Q(x), Q(0), Q(0))


def scale(a, v):
    return tuple(a*x for x in v)


def add(*vv):
    return tuple(map(sum, zip(*vv))) if vv else zero


def signed_binom(m):
    return [(-1)**i * comb(m, i) for i in range(m+1)]


@cache
def principal(h, den):
    """Principal parts of binom(k+h-1,h-1)/prod(k+r for r in den)."""
    out = []
    for a, m in Counter(den).items():
        assert 1 <= m <= 3
        c = [Q(1, fac(h-1)), Q(0), Q(0)]
        for i in range(1, h):
            b = i-a
            c = [b*c[0], b*c[1]+c[0], b*c[2]+c[1]]
        for r in den:
            if r != a:
                b = r-a
                c[0] /= b
                c[1] = (c[1]-c[0])/b
                c[2] = (c[2]-c[1])/b
        out.extend(((a,m-j), v) for j, v in enumerate(c[:m]) if v)
    return tuple(out)


class Series:
    """Accumulate an absolutely summable sequence of rational functions."""
    def __init__(self):
        self.parts = Counter()
        self.test = []

    def put(self, c, h, *den):
        if c:
            den = tuple(sorted(Q(x) for x in den))
            for key, b in principal(h, den):
                self.parts[key] += c*b
            self.test.append((c,h,den))

    def check(self, offset):
        assert sum(v for (_,m), v in self.parts.items() if m == 1) == 0
        assert all(a >= offset and (a-offset).denominator == 1
                   for (a,_), v in self.parts.items() if v)
        # Check the polynomial part vanishes at more points than its degree.
        for k in range(max([0]+[h-len(den) for _, h, den in self.test])):
            assert sum(c*comb(k+h-1,h-1)/prod(k+a for a in den)
                       for c,h,den in self.test) == sum(
                v/(k+a)**m for (a,m), v in self.parts.items())

    def total(self, offset=half):
        self.check(offset)
        ans = [Q(0)]*3
        for (a,m), c in self.parts.items():
            if c:
                ans[1] -= c*sum((i+offset)**(-m) for i in range(int(a-offset)))
                if m == 2:
                    ans[0] += c*(half if offset == half else Q(1,6))
                if m == 3:
                    ans[2] += c*(7 if offset == half else 1)
        return tuple(ans)

    def tail(self, rational):
        """Sum coefficients times T(k), updating the rational remainder."""
        self.check(half)
        ans = zero
        for (a,m), c in self.parts.items():
            if not c:
                continue
            assert m == 1
            for j in range(int(a-half)):
                tj = (half, -sum((half+i)**-2 for i in range(j)), Q(0))
                ans = add(ans, scale(-c/(half+j), tj))
                rational.put(c,1,a,half+j,half+j)
        return ans


def beta(a,b):
    return Q(fac(a-1)*fac(b-1), fac(a+b-1))


def ga(a):
    """Gamma(a+1/2) / sqrt(pi)."""
    return Q(fac(2*a), 4**a*fac(a))


def response(a,b,c):
    """Mean R_ab / pi at the three shapes a,b,c."""
    return (ga(a)*ga(b)/fac(a+b) * ga(c)*fac(a+b-1)/ga(a+b+c)
            / (beta(a,b)*beta(c,a+b)))


@cache
def angle_end(a,b):
    out = [Q(0)]*3
    for j in range(2*a+1):
        for k in range(2*b+1):
            h = abs(a+b-j-k)
            c = Q((-1)**(b+k) * comb(2*a,j)*comb(2*b,k), 4**(a+b))
            if h:
                out[1] += c*Q((-1)**h-1, 2*h*h)
            else:
                out[0] += c/4
    return tuple(out)


@cache
def geometric(p,q,r):
    s = Series()
    s.put(fac(p)*fac(r),1,*range(q+1,q+p+2),*range(1,r+2))
    return s.total(Q(1))


@cache
def identical(a,b,c,i):
    """E[R_ab A_i(abc)] / pi^2, i in (0,1,2)."""
    end = (angle_end(a,b), angle_end(b,a), zero)[i]
    terms = []
    for ell, f in enumerate(signed_binom(a+b-1)):
        parts = [end]
        for j, (p,q) in enumerate(((a,b),(b,a))):
            parts.append(scale(half*((i == 2)-(i == j)), geometric(p,q,c+ell)))
        terms.append(scale(f/(c+ell+half), add(*parts)))
    return scale(1/(beta(a,b)*beta(c,a+b)), add(*terms))


@cache
def H(p,q):
    """Coefficients of polynomial part and log part of (1-z)^(p+q) H_pq."""
    m = p+q
    poly = [Q(0)]*(m+1)
    for k, c in enumerate(signed_binom(q)):
        for ell in range(1,p+k+1):
            for i, v in enumerate(signed_binom(q-k+ell)):
                poly[i] -= Q(c*v,ell)
    return poly, [0]*q+[(-1)**(q+1)]


def product(a,b):
    return Counter({(i,j): u*v for i,u in enumerate(a)
                    for j,v in enumerate(b) if u and v})


def divide(poly):
    """Exact division by v-u in Q[u,v]."""
    out = Counter()
    for (i,j), c in poly.items():
        if c:
            for k in range(j):
                out[i+k,j-k-1] += c
    check = Counter()
    for (i,j), c in out.items():
        check[i,j+1] += c
        check[i+1,j] -= c
    assert poly == check
    return out


@cache
def integral(p,q,c,L,kind):
    """T_e in the proof, kind=0 common pair, 1 opposite, 2 same."""
    m = p+q
    s, t = Series(), Series()
    def terms(poly, h, lu=False, lv=False):
        for (i,j), coeff in poly.items():
            a, b = half+c+i, half+j
            s.put((-1)**(lu+lv)*coeff,h,a,b,*([a]*lu),*([b]*lv))

    for log in (False,True):
        r = H(p,q)[log]
        if kind == 0:
            poly = product(signed_binom(m-1),[1])
            top = Counter()
            for j, v in enumerate(signed_binom(L-m-1)):
                for k, w in enumerate(r):
                    for (i,_), coeff in poly.items():
                        top[i,j+k] += coeff*v*w
            terms(top,L,lv=log)
        else:
            poly = product(H(q,p)[log] if kind == 1 else r,signed_binom(L))
            second = Counter()
            for j, v in enumerate(signed_binom(L-m)):
                for k, w in enumerate(r):
                    for i, coeff in enumerate(signed_binom(m)):
                        second[i,j+k] += coeff*v*w
            if kind == 1:
                terms(poly,L+1,lu=log)
                terms(second,L+1,lv=log)
            else:
                poly.subtract(second)
                terms(divide(poly),L,lv=log)

    if kind == 2:
        d = c+q
        assert 1 <= d < L
        for n, coeff in enumerate(signed_binom(L)):
            f = (-1)**(q+1)*coeff
            a = Q(d+n,2)
            t.put(-f,L,a)
            for j in (d,n):
                for i in range(j):
                    s.put(half*f,L,a,half+i,half+i)
    return add(t.tail(s),s.total())


@cache
def overlap(a,b,c,d,pair,i):
    """E[R_pair(abc) A_i(abd)] / pi^2, i in (0,1,2) with 2 meaning d."""
    N = a+b+c+d
    rem = next(j for j in range(3) if j not in pair)
    abc = (a,b,c)
    ans = vec(half*(i==2)*response(abc[pair[0]],abc[pair[1]],abc[rem]))
    pieces = []
    for r, coeff in enumerate(signed_binom(d-1)):
        L = N-d+r
        for j, (p,q) in enumerate(((b,a),(a,b))):
            f = (i==j)-(i==2)
            if f:
                kind = 0 if 2 not in pair else (2 if j in pair else 1)
                pieces.append(scale(Q(f*coeff,L),integral(p,q,c,L,kind)))
    return add(ans,scale(Q(fac(N-1),2*prod(fac(m-1) for m in (a,b,c,d))),
                         add(*pieces)))


def derivative(a, triple):
    T, i = triple
    if a in T:
        for b in T:
            if a != b and i in (a,b):
                yield tuple(sorted((a,b))), half*((i==b)-(i==a))


def shift(m, labels):
    a = next((a for a in sorted(labels) if m[a] > 1), None)
    return a, tuple(v-(j==a) for j,v in enumerate(m))


@cache
def first(m, t):
    T, i = t
    a, u = shift(m,T)
    if a is None:
        return Q(1,6)
    ans = first(u,t)
    for pair,f in derivative(a,t):
        k = next(k for k in T if k not in pair)
        ans += f*response(u[pair[0]],u[pair[1]],u[k])/u[a]
    return ans


def initial(t, s):
    T, i = t
    U, j = s
    if T == U:
        same = (-Q(1,9), Q(8,3), Q(0))
        val = same if i == j else scale(half,add(vec(Q(1,3)), scale(-1,same)))
    else:
        A = (-half,Q(-2),Q(7))
        D = (-Q(4,3),Q(6),Q(7))
        mixed = scale(half,add(vec(Q(1,3)),scale(-1,D)))
        if i == j:
            val = A
        elif i not in U and j not in T:
            val = D
        elif i not in U or j not in T:
            val = mixed
        else:
            val = add(vec(Q(1,3)),scale(-1,A),scale(-1,mixed))
    return scale(Q(1,4),val)


@cache
def cross(m,t,s):
    a,u = shift(m,set(t[0]+s[0]))
    if a is None:
        return initial(t,s)
    ans = cross(u,t,s)
    for left, right in ((t,s),(s,t)):
        T, (U,i) = left[0],right
        for pair, f in derivative(a,left):
            if T == U:
                order = pair + tuple(j for j in T if j not in pair)
                term = identical(*(u[j] for j in order),order.index(i))
            else:
                shared = tuple(j for j in T if j in U)
                c = next(j for j in T if j not in U)
                d = next(j for j in U if j not in T)
                order = shared+(c,d)
                term = overlap(*(u[j] for j in order),
                               tuple(sorted(order.index(j) for j in pair)),
                               (shared+(d,)).index(i))
            ans = add(ans, scale(f/u[a],term))
    return ans


def triples(order):
    return tuple((tuple(sorted(order[k:k+3])),order[k+1])
                 for k in range(len(order)-2))


def probability(m,left,right):
    """Normalized probabilities, m=1+total derivative count per exchange."""
    n = len(m)
    assert 1 <= n <= 4 and all(k >= 1 and int(k)==k for k in m)
    assert sorted(left) == sorted(right) == list(range(n))
    T, U = triples(left), triples(right)
    ans = vec(1-2*sum(first(m,t) for t in T+U))
    for t in T:
        for s in U:
            ans = add(ans, scale(4,cross(m,t,s)))
    return scale(Q(1,4**(n-1)),ans)


def chamber(A,B,left,right):
    """Endpoint jet tuples by edge label, factors hbar^n/z^(n+sum(A+B)) removed."""
    assert len(A) == len(B) and all(int(i)==i and i>=0 for i in A+B)
    m = tuple(1+a+b for a,b in zip(A,B))
    return scale((-1)**sum(A)*prod(fac(k-1) for k in m),
                 probability(m,left,right))
