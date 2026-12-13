"""A Hilbert bound and spinorial stabilizer check for the eleven quadrics."""
from collections import Counter
from functools import cache
from itertools import combinations, zip_longest
import heapq
import json
from fractions import Fraction
from math import comb, prod
space = tuple(range(11))
transverse = (0,1,2,5,6,7,10)
states = (0,7)
two = list(combinations(transverse,2))
def dual(i):
    return (5+i)%10 if i<10 else i
def sign(i):
    return -1 if i%2 else 1
def pair(p):
    j = p.bit_count()
    inversions = sum((i-j) for j,i in enumerate(h for h in range(5) if p>>h & 1))
    return sign(j*(j+1)//2 + inversions)
def gamma(i,p):
    if i == 10:
        return p, sign(p.bit_count())
    bit = 1<<(i%5)
    w = sign((p&(bit-1)).bit_count())
    if i<5:
        return (p|bit, 0 if p&bit else w)
    return (p&~bit, 2*w if p&bit else 0)
@cache
def exterior(word,p):
    if not word:
        return {p:1}
    a,rest = word[0],word[1:]
    out = Counter()
    for q,z in exterior(rest,p).items():
        r,x = gamma(a,q)
        out[r] += x*z
    for i,b in enumerate(rest):
        if dual(a)==b:
            for r,x in exterior(rest[:i]+rest[i+1:],p).items():
                out[r] -= sign(i)*x
    return {r:x for r,x in out.items() if x}
def bilinear(word):
    return sum(pair(p)*exterior(word,q).get(31-p,0) for p in states for q in states)
def rank(rows):
    piv={}
    for r in rows:
        v=list(map(Fraction,r))
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in piv:
                piv[i]=[z/v[i] for z in v]
                break
            v=[x-v[i]*y for x,y in zip(v,piv[i])]
    return len(piv)
def products(A,B):
    return [[sum(a*b for a,b in zip(r,c)) for c in zip(*B)] for r in A]
def trace(A):
    return sum(r[i] for i,r in enumerate(A))
def block():
    t2 = bilinear((3,4))
    assert t2
    M = [[2*t2*(i==j)+bilinear(i+(3,4)+tuple(map(dual,j))) for j in two] for i in two]
    A = [[sum(exterior(tuple(map(dual,j)),p).get(i,0) for p in states) for j in two] for i in range(8)]

    assert (t2,rank(M),rank(A)) == (2,14,7)
    assert products(M,M) == [[6*z for z in row] for row in M]
    assert not any(sum(products(A,M), []))
    diag = [1,2,-3]
    regular = [diag[i] if i<3 and j==5+i else 0 for i,j in two]
    assert not any(z for r in A if (z:=sum(a*b for a,b in zip(r,regular))))
    assert not any(bilinear((i,)) for i in space)
    assert [w for w in combinations(space,2) if bilinear(w)] == [(3,4)]
    blades = [w for w in combinations(space,6) if bilinear(w)]
    assert all({3,4} <= set(w) and not {8,9}.intersection(w) for w in blades)
    return dict(two_form=t2, six_blades=len(blades), spin_action_rank=rank(A),
                curvature_rank=rank(M), trace=trace(M), square_trace=trace(products(M,M)))


# Monomial exponents are packed as base-64 digits, variable i in digit i.
digits = [1 << (6*i) for i in range(32)]
high = sum(digits)*32


def divides(x,y):
    return ((y+high-x) & high) == high


def common(x,y):
    mask = (((y+high-x) & high) >> 5)*63
    return (x & mask) | (y & ~mask)


def degree(x):
    return sum((x//d)%64 for d in digits)


def subtract(f,g,shift,c):
    for k,v in g.items():
        y = f.get(k+shift,0)-v*c
        if y:
            f[k+shift] = y
        else:
            f.pop(k+shift,None)


def normal(f,basis):
    rest = {}
    while f:
        a = min(f)
        for b,g in basis:
            if divides(b,a):
                subtract(f,g,a-b,f[a])
                break
        else:
            rest[a] = f.pop(a)
    return rest


def heads():
    basis = []
    todo = []

    def insert(f):
        f = normal(f,basis)
        if not f:
            return
        a = min(f)
        assert degree(a) <= 6
        g = {j:(t//f[a] if t%f[a]==0 else Fraction(t,f[a])) for j,t in f.items()}
        for b,h in basis:
            d = common(a,b)
            if d:
                lcm = a+b-d
                heapq.heappush(todo,(degree(lcm),-lcm,a,b,d,g,h))
        basis.append((a,g))

    for i in space:
        q = Counter()
        for p in range(32):
            k,c = gamma(i,p)
            if c:
                q[digits[p]+digits[31-k]] += c*pair(31-k)
        insert(dict(q))
    assert len(basis) == 11
    while todo:
        n,t,a,b,d,g,h = heapq.heappop(todo)
        if n > 6:
            break
        # Skipping a pair cannot weaken validity of the upper bound.
        if any(c!=a and c!=b and divides(c,-t) and c+a-common(c,a)!=-t
               and c+b-common(c,b)!=-t for c,_ in basis):
            continue
        f = {}
        subtract(f,g,b-d,-1)
        subtract(f,h,a-d,1)
        insert(f)
    return tuple(sorted(a for a,_ in basis))


def minimal(z):
    out = []
    for a in sorted(z,key=degree):
        if not any(divides(b,a) for b in out):
            out.append(a)
    return tuple(sorted(out))


@cache
def numerator(u):
    if not u:
        return (1,)
    if not u[0]:
        return (0,)
    d = max((sum(bool(m//k%64) for m in u), k) for k in digits)[1]
    p = tuple(m for m in u if not m//d%64)
    q = minimal(m-d if m//d%64 else m for m in u)
    a,b = numerator(p), numerator(q)
    out = [i+j-k for i,j,k in zip_longest(a,(0,)+b,(0,)+a,fillvalue=0)]
    while out and not out[-1]:
        out.pop()
    return tuple(out)


def weyl(x):
    return prod(x)*prod(a*a-b*b for a,b in combinations(x,2))


def multiplicities(n):
    rho = (9,7,5,3,1)
    dims = []
    for k in range(n//2+1):
        x = [r+n-(2*k if i>=2 else 0) for i,r in enumerate(rho)]
        d,rem = divmod(weyl(x), weyl(rho))
        assert not rem
        dims.append(d)
    return dims


def hilbert():
    u = heads()
    assert len(u) == 119 and minimal(u) == u
    a = numerator(u)
    assert len(a) <= 32
    for n in range(64):
        assert sum(multiplicities(n)) == sum(t*comb(n+31-j,31) for j,t in enumerate(a))
    b = list(a)
    for _ in range(9):
        for i in range(1,len(b)):
            b[i] += b[i-1]
        assert b.pop() == 0
    assert sum(b) != 0
    return dict(head_counts=sorted(Counter(map(degree,u)).items()),
                numerator_32=a, numerator_23=b, degree=sum(b),
                interpolation_degrees=[0,63], degree_eight=multiplicities(8),
                degree_eight_total=sum(multiplicities(8)))


if __name__ == '__main__':
    print(json.dumps(dict(stabilizer=block(), algebra=hilbert()),indent=2))
