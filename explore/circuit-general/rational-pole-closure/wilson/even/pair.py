"""Two different pairings. Iterate constant terms in one variable at a time."""
from functools import cache
from math import comb
from collections import Counter
from fractions import Fraction as Q
from flint import fmpq_mpoly_ctx


@cache
def split(i,j):
    """y^i (1+y)^j split by its two possible finite poles."""
    if i>=0:
        ans = Counter()
        for k in range(i+1):
            v = comb(i,k)*(-1)**(i-k)
            if k+j<0:
                ans[0,k+j]+=v
            else:
                for h in range(k+j+1):
                    ans[h,0]+=v*comb(k+j,h)
        return ans
    if j>=0:
        return {(i+k,0):comb(j,k) for k in range(j+1)}
    ans = Counter(split(i,j+1))
    ans.subtract(split(i+1,j))
    return ans


@cache
def primitive(i,j):
    """Primitive of 2*t^(2i)*(1+t^2)^(-i-j-1), zero finite constant at 0."""
    ans = Counter()
    angle = Q(0)
    for (r,s),v in split(i,-i-j-1).items():
        c = Q(2*v)
        if not s:
            ans[r,0]+=c/(2*r+1)
        else:
            while s<-1:
                ans[0,s+1]+=c/(-2*s-2)
                c *= Q(-2*s-3,-2*s-2)
                s += 1
            angle+=c
    return angle,ans


@cache
def odd(i,j):
    """Finite part of integral of t^(2i+1)*(1+t^2)^j."""
    return sum((Q(v,-2*s-2) for (r,s),v in split(i,j).items() if s<-1),Q(0))


def endpoint(i,j):
    """Upper minus lower constant of t^(2i+1)*(1+t^2)^j atan(t)."""
    def coeff(n):
        v = Q(1)
        ans = Q(0)
        for k in range(n+1):
            ans += v*Q((-1)**(n-k),2*(n-k)+1)
            v *= Q(j-k,k+1)
        return ans
    return -coeff(i+j)-coeff(-i-1)


@cache
def triangle(a,b,c,d):
    """Integral x<y, powers (a,b) on x,1-x and (c,d) on y,1-y minus 1/2."""
    A,F = primitive(a,b)
    B,G = primitive(c,d)
    result = sum(v*2*odd(i+c,j-c-d-1) for (i,j),v in F.items())
    result += A*sum(v*(endpoint(i,j)-odd(i,j-1)) for (i,j),v in G.items())
    return A*B/8,result


ctx = fmpq_mpoly_ctx.get(('x','y','z'))
x,y,z = ctx.gens()


@cache
def crossed(A,B,C,D,r,s,t,u):
    # Cell a=z, b=x-z, c=y-z, d=1-x-y+z.
    # Denominator x^(r+1/2)(1-x)^(s+1/2)y^(t+1/2)(1-y)^(u+1/2).
    poly = z**A*(x-z)**B*(y-z)**C*(1-x-y+z)**D
    F = poly.integral(2)
    rectangle = F.compose(x,y,y)
    rows = ((F.compose(x,y,x)-rectangle,r,s,t,u,1),
            (F.compose(1-x,y,y-x),s,r,t,u,-1))
    v = w = Q(0)
    for (a,b,_),f in rectangle.to_dict().items():
        A = primitive(int(a)-r,-s)[0]
        B = primitive(int(b)-t,-u)[0]
        v += Q(str(f))*A*B/4
    for p,i,j,k,l,sgn in rows:
        for (a,b,_),f in p.to_dict().items():
            h = sgn*Q(str(f))
            L,M = triangle(int(a)-i,-j,int(b)-k,-l)
            v += h*L
            w += h*M
    return v,w,Q(0),Q(0)
