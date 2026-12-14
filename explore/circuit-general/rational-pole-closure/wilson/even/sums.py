"""Exact half-integer sums arising in the even angular coefficients."""
from pathlib import Path
from fractions import Fraction as Q
from functools import cache
from math import factorial as fac, prod, comb
from collections import Counter
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'perpendicular'))
from moments import H, principal, signed_binom, divide, beta, Series
sys.path.pop(0)

half = Q(1,2)
ZERO = (Q(0),)*4


def add(*rows):
    return tuple(map(sum,zip(*rows))) if rows else ZERO


def scale(c,row):
    return tuple(c*v for v in row)


def shifts(a):
    return range(a) if a>=0 else range(a,0)


def sign(a):
    return 1 if a>=0 else -1


def start(a,m):
    return sign(a)*sum(((half+j)**(-m) for j in shifts(a)),Q(0))


class Half:
    """Principal parts of R(k)+U(k)*T(k)+V(k)*(psi(k+1/2)+gamma)."""
    def __init__(self):
        self.parts = [Counter() for _ in range(3)]

    def put(self,c,h,*den,kind=0):
        if not c:
            return
        den = tuple(sorted(Q(d) for d in den))
        for pole,b in principal(h,den):
            self.parts[kind][pole] += c*b

    def mon(self,c,h,i,j,lu=False,lv=False):
        a,b = i+half,j+half
        self.put(c*(-1)**(lu+lv),h,a,b,*([a]*lu),*([b]*lv))

    def tail(self,c,h,i,j):
        # c times (log u-log v)/(v-u).
        a = Q(i+j,2)
        assert a>0
        self.put(-c,h,a,kind=1)
        for n in (i,j):
            for k in range(n):
                self.put(c*half,h,a,k+half,k+half)

    def harmonic(self,c,h,i,j):
        # c times log(1-u) with powers i-1/2,j-1/2.
        a,b = i+half,j+half
        self.put(-c,h,a,b,kind=2)
        for k in shifts(i+1):
            self.put(-c*sign(i+1),h,a,b,k+half)

    def total(self):
        ans = ZERO
        for kind in (1,2,0):
            parts = self.parts[kind]
            assert not sum(v for (_,k),v in parts.items() if k==1)
            for (a,k),c in parts.items():
                if not c:
                    continue
                r = int(a-half)
                assert a==half+r
                if kind == 1:
                    assert k==1
                    for j in shifts(r):
                        T = (half,-start(j,2),Q(0),Q(0))
                        ans = add(ans,scale(-c*sign(r)/(j+half),T))
                        self.put(c*sign(r),1,a,j+half,j+half)
                elif kind == 2:
                    assert k<=2
                    if k==2:
                        ans = add(ans,(Q(0),Q(0),-Q(7,2)*c,Q(0)))
                    for j in shifts(r):
                        Hj = (Q(0),start(j,1),Q(0),Q(-2))
                        ans = add(ans,scale(-c*sign(r)/(j+half)**k,Hj))
                        self.put(-c*sign(r),1,*([a]*k),j+half)
                else:
                    assert k<=3
                    ans = add(ans,scale(c,(half if k==2 else Q(0),-start(r,k),
                                           Q(7) if k==3 else Q(0),Q(0))))
        return ans


@cache
def plain(i,j,l,r,h):
    # u^(i-1/2) v^(j-1/2) (1-u)^l (1-v)^r (1-uv)^(-h)
    s = Half()
    s.put(fac(l)*fac(r),h,*(half+i+k for k in range(l+1)),
          *(half+j+k for k in range(r+1)))
    return s.total()


@cache
def same_denom(A,B,C,D,both,extra):
    """x^A (1-x)^B, f(u) and either f(v) or (1-v)^extra."""
    m,N = A+B,A+B+C+D
    s = Half()
    for log in (False,True):
        poly = H(B,A)[log]
        top = Counter()
        for i,x in enumerate(poly):
            for j,y in enumerate(signed_binom(D-1+both)):
                for k,z in enumerate(signed_binom(m+C-1+both+extra)):
                    top[i+j,k] += x*y*z
        if both:
            for i,x in enumerate(poly):
                for j,y in enumerate(signed_binom(C)):
                    for k,z in enumerate(signed_binom(m+D)):
                        top[k,i+j] -= x*y*z
            top = divide(top)
        for (i,j),c in top.items():
            s.mon(c,N,C+i,D+j,lu=log and not both,lv=log and both)
    if both:
        for i,v in enumerate(signed_binom(D)):
            for j,w in enumerate(signed_binom(m+C)):
                s.tail((-1)**(A+1)*v*w,N,C+A+i,D+j)
    return s.total()


@cache
def xint(i,j,h):
    """Integral x^i (1-x)^j /(1-u+xu)^h as a Laurent polynomial plus log(1-u)."""
    if not h:
        return {(0,False):beta(i+1,j+1)}
    out = Counter()
    for l,c in enumerate(signed_binom(i)):
        # z=1-u+xu. (z-(1-u))^i, with factor (1-u)^l.
        for k,v in enumerate(signed_binom(j)):
            e = i-l+k-h+1
            if e:
                for r,sgn in ((l,1),(l+e,-1)):
                    for d,w in enumerate(signed_binom(r)):
                        out[d-i-j-1,False] += Q(c*v*w*sgn,e)
            else:
                for d,w in enumerate(signed_binom(l)):
                    out[d-i-j-1,True] -= c*v*w
    return {k:c for k,c in out.items() if c}


@cache
def pair_triple(A,B,C,D,r,l,z,monomials):
    N = A+B+C+D
    terms = Counter()
    for (i,j),v in monomials:
        for (h,log),w in xint(A-1+l+i,B+r+j,i).items():
            terms[h+i+j,log] += v*w
    s = Half()
    for (h,log),coeff in terms.items():
        if not coeff:
            continue
        for i,x in enumerate(signed_binom(C+D-1)):
            for j,y in enumerate(signed_binom(A+B+C-1)):
                if log:
                    s.harmonic(coeff*x*y,N,A+B+h+i,D+z+j)
                else:
                    s.mon(coeff*x*y,N,A+B+h+i,D+z+j)
    return s.total()


@cache
def same_triple(A,B,C,i,j,r,w):
    # x^(A+i+r) (1-x)^(B+w) u^(C+j) (1-u)^(A+B+r+w) /d_a(u)^(1+r)
    f,g,t,l = A+i+r,B+w,C+j,A+B+r+w
    s = Series()
    s.put(fac(f)*fac(t),1+r,*range(g+1,g+f+2),*range(l+1,l+t+2))
    return s.total(Q(1))+(Q(0),)
