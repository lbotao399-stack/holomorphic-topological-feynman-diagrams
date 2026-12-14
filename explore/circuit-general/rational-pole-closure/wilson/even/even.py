"""Even angular Taylor coefficients of four direct Wilson exchanges."""
from itertools import product
from math import factorial as fac, prod
from functools import cache
from fractions import Fraction as Q
from flint import fmpq_mpoly_ctx
from sums import (ZERO, add, scale, beta, half, same_denom, pair_triple,
                  same_triple, plain)
from pair import crossed

x,u = fmpq_mpoly_ctx.get(('x','u')).gens()
one = 1+0*x
X = (x*(1-x),-x*(1-x),0*x)
U = (-x*u*(1-u),-(1-x)*u*(1-u),u*(1-u))
logs = ((1-x,x-1,0),(-x,x,0),(-x*(1-u),-(1-x)*(1-u),1-u))


def diff(f,j,root):
    h = sum(logs[r][j] for r in root)
    return X[j]*f.derivative(0)+U[j]*f.derivative(1)+f*h/2


def terms(f):
    return tuple(sorted(((int(i),int(j)),Q(str(c))) for (i,j),c in f.to_dict().items()))


@cache
def triple(i,k):
    """Return the response stripped of sqrt(u) or sqrt(x*(1-x)*u).
    The two odd slots, or two positive even slots, come first."""
    if k[0]%2:
        assert k[1]%2 and not k[2]%2
        f = (-x,x-1,one)[i]
        base = (0,0,0)
        root = (2,)
    else:
        assert min(k[:2])>=2 and all(not h%2 for h in k)
        f = (((i==1)-(i==0))*(1-(1-x)*(1-u)-2*(1-x))
             + ((i==2)-(i==0))*(1-u))/4
        base = (1,1,0)
        root = (0,1,2)
    for j in range(3):
        for r in range(base[j],k[j]//2):
            f = diff(f,j,root)+f*(2*r+k[j]%2)/2
    return terms(f*(-2)**sum(d//2 for d in k))


@cache
def unit(r):
    # (-2)^(r+1) (D_a+1)_r R_ab, divided by R_ab
    f = one
    for i in range(1,r+1):
        f = diff(f,0,(0,1,2))+f*i
    return terms(f*(-2)**(r+1))


@cache
def raw(n,kind):
    # derivative of R_ab or of R_ab (1-u)
    f = one if kind=='p' else 1-u
    for _ in range(n):
        f = diff(f,0,(0,1,2))
    return terms(f)


def norm(*m):
    return Q(fac(sum(m)-1),prod(fac(v-1) for v in m))


@cache
def integrate(A,B,C,D,F,G,odd):
    # D==0 means identical triples. Otherwise c,d are distinct.
    out = []
    r = 1-odd
    for (i,j),v in F:
        for (k,l),w in G:
            h = v*w*beta(A+i+k+r,B+r)
            if D:
                out.append(scale(h,plain(C+j,D+l,A+B+D-1,A+B+C-1,A+B+C+D)))
            else:
                out.append((Q(0),h*beta(C+j+l+1,A+B),Q(0),Q(0)))
    return scale(norm(A,B,C,D) if D else norm(A,B,C),add(*out))


@cache
def single(A,B,C,D,F,G,m,n):
    """Mean of D_a^m F times D_a^n G at two different triples.
    p=R_ab, f=R_ac or R_ad, v=R_ab (1-u) or R_ab (1-v)."""
    if F!='f' and G!='f':
        return integrate(A,B,C,D,raw(m,F),raw(n,G),False)
    if F!='f' or (G=='f' and n>m):
        return single(A,B,D,C,G,F,n,m)
    if m:
        return add(scale(C,single(A,B,C,D,F,G,m-1,n)),
                   scale(-C,single(A,B,C+1,D,F,G,m-1,n)),
                   scale(-half,single(A,B,C,D,'v',G,m-1,n)))
    if n:
        return add(scale(A,single(A+1,B,C,D,F,G,0,n-1)),
                   scale(-A,single(A,B,C,D,F,G,0,n-1)),
                   scale(-1,single(A,B,C,D,F,G,1,n-1)))
    return scale(norm(A,B,C,D),same_denom(A,B,C,D,G=='f',int(G=='v')))


@cache
def univar(r):
    d = [Q((-2)**(r+1))]
    for i in range(1,r+1):
        d = [i*v+w for v,w in zip(d+[0],[0]+d)]
    return tuple(d)


@cache
def one_label(A,B,C,D,l,r,j):
    # l,r: 0 common and 1 other, j half-index minus one
    if D:
        out = []
        for k,v in enumerate(univar(j)):
            for h,w in enumerate(univar(j)):
                out.append(scale(v*w,single(A,B,C,D,'pf'[l],'pf'[r],k,h)))
        return add(*out)
    if l==r:
        a,b,c = (A,B,C) if not l else (A,C,B)
        return integrate(a,b,c,0,unit(j),unit(j),False)
    return scale(norm(A,B,C),add(*(
        scale(v*w,same_triple(A,B,C,i,k,h,n))
        for (i,k),v in unit(j) for (h,n),w in unit(j))))


def TT(m,k,T,U):
    # T=(central label,other label,other label)
    i,j = T[0],U[0]
    active = [a for a,r in enumerate(k) if r]
    if any(a not in T or a not in U for a in active):
        return ZERO
    if len(active)==1:
        a = active[0]
        b = min(b for b in T if b!=a and b in U)
        c = next(v for v in T if v not in (a,b))
        d = next(v for v in U if v not in (a,b))
        out = []
        for l,s in enumerate((b,c)):
            for r,t0 in enumerate((b,d)):
                f = ((i==s)-(i==a))*((j==t0)-(j==a))
                if f:
                    out.append(scale(f*Q(1,4),one_label(
                        m[a],m[b],m[c],m[d] if c!=d else 0,l,r,k[a]//2-1)))
        return add(*out)
    odd = [a for a in active if k[a]%2]
    a,b = (odd or active)[:2]
    c = next(v for v in T if v not in (a,b))
    d = next(v for v in U if v not in (a,b))
    def row(w,r):
        return triple((a,b,w).index(r),(k[a],k[b],k[w]))
    return integrate(m[a],m[b],m[c],m[d] if c!=d else 0,row(c,i),row(d,j),bool(odd))


def sign(k,pair):
    a,b = pair
    j = k[a]+k[b]
    if j%2==0:
        return 0
    return (-1)**(k[a]+j//2)*prod(range(1,j,2))


def TP(m,k,T,W):
    f = sign(k,W[:2])*sign(k,W[2:])
    d = next(i for i in W if i not in T)
    if not f or k[d]:
        return ZERO
    i,j = (W[:2],W[2:]) if d in W[2:] else (W[2:],W[:2])
    a,b = sorted(i,key=lambda z:k[z]%2,reverse=True)
    c = next(z for z in j if z!=d)
    poly = triple((a,c,b).index(T[0]),(k[a],k[c],k[b]))
    return scale(f*norm(*m),pair_triple(m[a],m[b],m[c],m[d],k[a]//2,
                                        k[b]//2,k[c]//2,poly))


def PP(m,k,T,U):
    f = prod(sign(k,edge) for W in (T,U) for edge in (W[:2],W[2:]))
    if not f:
        return ZERO
    a,b,c,d = T
    if set(T[:2]) in (set(U[:2]),set(U[2:])):
        val = Q(f)
        for i,j in ((a,b),(c,d)):
            val *= beta(m[i]+k[j],m[j]+k[i])/beta(m[i],m[j])
        return (Q(0),val,Q(0),Q(0))
    if not any(a in P and c in P for P in (U[:2],U[2:])):
        c,d = d,c
    e,h = (k[b]+k[c])//2,(k[a]+k[d])//2
    shifts = ((k[a]+k[b])//2,(k[c]+k[d])//2,(k[a]+k[c])//2,(k[b]+k[d])//2)
    return scale(f*norm(*m),crossed(m[a]-1+e,m[b]-1+h,m[c]-1+h,m[d]-1+e,*shifts))


def words(n,k):
    if n==1:
        yield (k,)
    else:
        for j in range(k+1):
            for tail in words(n-1,k-j):
                yield (j,)+tail


@cache
def correlate(m,T,U,r):
    if len(T)>len(U):
        return correlate(m,U,T,r)
    if len(T)==len(U) and U<T:
        return correlate(m,U,T,r)
    fun = PP if len(T)==4 else (TT if len(U)==3 else TP)
    return add(*(scale(Q(1,prod(fac(i) for i in k)),fun(m,k,T,U))
                 for k in words(4,2*r)))


def pieces(order):
    a,b,c,d = order
    return ((b,a,c),(c,b,d),tuple(order))


def probability(m,left,right,r):
    """Coefficient of cos(theta)^(2r), r>=1. Output in basis
    1, 1/pi^2, zeta(3)/pi^2, log(2)/pi^2."""
    assert sorted(left)==sorted(right)==[0,1,2,3] and r>=1 and len(m)==4
    assert all(h>=1 and isinstance(h,int) for h in m)
    return scale(Q(1,16),add(*(scale((-1)**(len(T)+len(U)),correlate(m,T,U,r))
                                for T in pieces(left) for U in pieces(right))))
