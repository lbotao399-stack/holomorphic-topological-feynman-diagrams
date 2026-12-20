#!/usr/bin/env python3
"""Exact filtered projection of the next ordinary ray in strict odd-star samples."""
import sys,types
def M(n,s):
 m=types.ModuleType(n);sys.modules[n]=m;exec(s,m.__dict__);return m
flint=M('flint',"from sympy.polys.rings import ring\nfrom sympy import QQ\nclass C:\n @staticmethod\n def get(names):\n  obj=C()\n  obj.rr,*obj.gg=ring(names,QQ)\n  return obj\n def gens(self):return self.gg\n def constant(self,k):return self.rr(k)\n def from_dict(self,d):return self.rr.from_dict(d)\nfrom sympy.polys.rings import PolyElement\nPolyElement.total_degree=lambda p:max((sum(m) for m in p),default=0)\nfmpq=QQ\nfmpq_mpoly_ctx=C\nfrom sympy.polys.rings import PolyElement\n_orig_diff=PolyElement.diff\nPolyElement.derivative=lambda p,i:_orig_diff(p,p.ring.gens[i])\n_orig_compose=PolyElement.compose\nPolyElement.compose=lambda p,*a:_orig_compose(p,list(zip(p.ring.gens,a)))\n")
star=M('star',"\"\"\"Exact one-loop triangle functions at positive integer powers in dimension 2q.\n\nFinite vertices 0, 1, z carry powers u, v, w. A = |z|², B = |1-z|²,\nU = log A, V = log B and T = (P01-P10)/(z-zbar) is the unit triangle.\nEvery returned value is p/(A**a B**b D**d) with D = (z-zbar)**2.\n\"\"\"\nfrom collections import namedtuple\nfrom functools import lru_cache\nfrom math import comb, factorial as fac\n\nfrom flint import fmpq as Q, fmpq_mpoly_ctx\n\n\nctx = fmpq_mpoly_ctx.get(('a', 'b', 'u', 'v', 't'))\nA, B, U, V, T = ctx.gens()\nD = (1-A-B)**2 - 4*A*B\nRat = namedtuple('Rat', 'p a b d')\n\n\ndef norm(p, a=0, b=0, d=0):\n    \"\"\"Cancel each possible denominator factor by exact polynomial division.\"\"\"\n    if not p:\n        return Rat(p, 0, 0, 0)\n    if min(a, b, d) < 0:\n        p *= A**max(0, -a) * B**max(0, -b) * D**max(0, -d)\n        a, b, d = max(a, 0), max(b, 0), max(d, 0)\n    out = []\n    for var, n in ((A, a), (B, b), (D, d)):\n        while n:\n            quotient, remainder = divmod(p, var)\n            if remainder:\n                break\n            p = quotient\n            n -= 1\n        out.append(n)\n    return Rat(p, *out)\n\n\ndef seed(q):\n    \"\"\"All three finite powers equal q-1. Invert about z and take Gaussian moments.\"\"\"\n    n = q-3\n    result = ctx.constant(0)\n    for j in range(n+1):\n        coefficient = Q(comb(n, j)*fac(q+n-1)*fac(q-3-j), fac(q+n-1-j)*fac(q-2)**2)\n        for k in range(n-j+1):\n            for l in range(n-j-k+1):\n                m = n-j-k-l\n                beta = Q(fac(j+l+m)*fac(j+k+m), fac(2*j+k+l+2*m+1))\n                result += coefficient * comb(n-j, k) * comb(n-j-k, l) * (-1)**m * A**k * B**l * beta\n    return norm(result, q-2, q-2)\n\n\ndef partial(value, axis):\n    \"\"\"Return the A or B derivative with a predictable common denominator.\"\"\"\n    p, a, b, d = value\n    x, y, logx, logy, r = (A, B, U, V, a) if axis == 0 else (B, A, V, U, b)\n    numerator = (x*p.derivative(axis) + p.derivative(2+axis) - r*p)*D - d*x*D.derivative(axis)*p\n    numerator += p.derivative(4)*(x*(1+y-x)*T + 2*x*logx + (1-x-y)*logy)\n    return Rat(numerator, a + (axis == 0), b + (axis == 1), d+1)\n\n\n@lru_cache(None)\ndef star(q, u, v, w):\n    \"\"\"Evaluate the convergent star with measure d^(2q)x/pi^q.\"\"\"\n    t = 2*q-u-v-w\n    if q < 2 or max(u, v, w, t) >= q or min(u, v, w) <= 0:\n        raise ValueError('Expected positive convergent powers below q.')\n    if q == 2:\n        return Rat(T, 0, 0, 0)\n    if u == v == w == q-1:\n        return seed(q)\n    if t == q-1:\n        if w < q-1:\n            p, a, b, d = star(q, u, v, t)\n            # Kelvin inversion at z followed by rescaling the hubs to unit distance.\n            return norm(p.compose(B, A, V, U, T), b+u+w-q, a+v+w-q, d)\n        # Kelvin inversion at 0. The substitution is A -> 1/A and B -> B/A.\n        p, a, b, d = star(q, t, v, w)\n        p = p.compose(A, B, -U, V-U, T)\n        degree = int(p.total_degree())\n        r = ctx.from_dict({(degree-int(i)-int(j)+int(m), j, k, l, m): c\n                           for (i, j, k, l, m), c in p.terms()})\n        return norm(r, degree+w-a-b-2*d, b, d)\n    # Differentiate with respect to one squared separation. Each step\n    # raises the dimension by two and both incident powers by one.\n    if min(u, w) >= 2 and v <= q-2:\n        value = star(q-1, u-1, v, w-1)\n        r, a, b, d = partial(value, 0)\n        return norm(-r*Q(1, (u-1)*(w-1)), a, b, d)\n    if min(v, w) >= 2 and u <= q-2:\n        value = star(q-1, u, v-1, w-1)\n        r, a, b, d = partial(value, 1)\n        return norm(-r*Q(1, (v-1)*(w-1)), a, b, d)\n    if min(u, v) < 2 or w > q-2:\n        raise ArithmeticError('No lower-dimensional triangle for these powers.')\n    value = star(q-1, u-1, v-1, w)\n    p, a, b, d = value\n    # Homogeneity supplies the derivative with respect to the hub separation.\n    r = (partial(value, 0).p + partial(value, 1).p - (q+1-u-v-w)*D*p) * Q(1, (u-1)*(v-1))\n    return norm(r, a, b, d+1)\n")
from fractions import Fraction
from collections import Counter,defaultdict
from functools import lru_cache
from math import comb,factorial,prod,lcm

def choose(a, t):
    return comb(a,t) if a >= 0 else (-1)**t * comb(t-a-1,t)


@lru_cache(None)
def split(i,j):
    """Polynomial and principal parts of z^i(z-1)^j."""
    if j == 0 or (i == 0 and j < 0):
        return ((i, j, 1),)
    out = []
    # Principal parts at zero and one.
    for t in range(-i):
        out.append((i+t, 0, (-1)**((j+t)%2)*choose(j,t)))
    for t in range(-j):
        out.append((0, j+t, choose(i,t)))
    for t in range(i+j+1):
        out.append((i+j-t, 0, (-1)**t*choose(j,t)))
    return tuple(v for v in out if v[2])


def simple_parts(i,j):
    if i<0:
        t=-i-1
        c=(-1)**((j+t)%2)*choose(j,t)
        if c:yield -1,0,c
    if j<0:
        c=choose(i,-j-1)
        if c:yield 0,-1,c

def divisions17(i,j,k,l,r):
    out=defaultdict(int)
    if r<=0:
        for t in range(1-r):
            for a,b,c in simple_parts(i-r-t,j):
                for u,w,f in simple_parts(k+t,l):
                    out[(a,b,u,w,0)]+=(-1)**t*comb(-r,t)*c*f
        return out.items()
    for a,b,c in split(i,j):
        power, hub=a+b,int(b!=0)
        t=r-1
        if power<0 or t<=power:
            u=k+(power-t if not hub else 0);w=l+(power-t if hub else 0)
            for h,jj,f in simple_parts(u,w):out[(0,0,h,jj,1)]+=c*choose(power,t)*f
        if power<0:
            t=-power-1
            u=k+(-r-t if not hub else 0);w=l+(-r-t if hub else 0)
            for h,jj,f in simple_parts(u,w):out[(-int(not hub),-hub,h,jj,0)]+=c*(-1)**r*comb(r-1+t,t)*f
    return out.items()

def calculate(q):
 N=2*q-3
 vt=[(q-1,1,1)]*N
 fac=Fraction(factorial(q-2)**N,factorial(q-1))
 from collections import defaultdict
 from math import lcm
 assert len(set(vt))==1
 w,u,v=vt[0]
 poly,aa,bb,dd=star.star(q,u,v,w)
 den=lcm(*(Fraction(str(c)).denominator for k,c in poly.terms()))
 forms=[{}, {}, {}, {}]
 for (i,j,x,y,z),c in poly.terms():
    cell=0 if x+y+z==0 else 1 if x else 2 if y else 3
    forms[cell][i,j]=int(Fraction(str(c))*den)
 def pm(A,B):
    C=defaultdict(int)
    for (a,b),c in A.items():
       for (x,y),d in B.items():
          C[a+x,b+y]+=c*d
    return {k:c for k,c in C.items() if c}
 @lru_cache(None)
 def ps(e):
    if not any(e):return {(0,0):1}
    i=max(i for i,x in enumerate(e) if x)
    r=tuple(x-(t==i) for t,x in enumerate(e))
    return pm(ps(r),forms[i])
 N=len(vt);rows=[];cnt=0
 for n in range(N-1,N+1):
   for x in range(N-n+1):
    for y in range(N-n-x+1):
      z=N-n-x-y
      if 2*n+x+y<2*N-1:continue
      c=factorial(N)//prod(factorial(k) for k in (z,x,y,n))
      for (i,j),h in ps((z,x,y,n)).items():
        if h:rows.append((i-N*aa-1,j-N*bb-1,-N*dd,n,x,y,c*h))
   if n==N:print('Generated plane raw rows',len(rows),flush=True)
 rr=sorted(rows,key=lambda row:(row[3],row[0],row[1]))

 def project17(i,j,k,l,r,p,q):
    ans=Fraction(0)
    for (a,b,c,d,t),v in divisions17(i,j,k,l,r):
       if not v:continue
       if t:ans+=Fraction(v*(q if c==-1 else p),2)
       elif (a,b)!=(c,d):ans+=v
       else:ans+=v*(q if a==-1 else p)
    return ans
 def Fder(i,j,k,l,r):
    return N*(project17(i,j-1,k,l,r,1,0)-project17(i-1,j,k,l,r,0,1))
 def R18(i,j,k,l,r):
    ans=Fraction(0)
    for a,b,c in split(i,j):
        m=a+b;h=int(b!=0)
        tmax=r if m<0 else min(r,m+1)
        for t in range(tmax):
           cc=c*choose(m,t)
           u=k+(m-t if not h else 0);w=l+(m-t if h else 0)
           d=r-t
           if d>=2:
              ans+=cc*Fder(0,0,u,w,d-1)/(d-1)
           else:
              for k0,l0,ob in split(u,w):
                 if min(k0,l0)<0:continue
                 h0,d0=(k0+1,0) if l0==0 else (0,l0+1)
                 ans-=cc*ob*(Fder(0,0,h0,d0,1)+Fder(h0,d0,0,0,1))/(h0+d0)
        # m < r for every original z term in this high-sector row.
        assert m<r
        if m<0:
           assert m==-1
           u=k-(r if not h else 0);w=l-(r if h else 0)
           for k0,l0,ob in split(u,w):
               if -1 in (k0,l0): continue
               U,V=(k0+1,0) if l0==0 else (0,l0+1)
               ans+=c*(-1)**r*ob*Fder(U,V,a,b,0)/(U+V)
    return ans
 out=Counter(); nwork=0
 for i,j,negd,n,x,y,c in rr:
    r=n-2*negd-2*q+2
    if n==N-1:
       out[n]+=c*project17(i,j,i,j,r,x,y)
    else:
       out[n]+=c*R18(i,j,i,j,r)
    nwork+=1

 g=fac*Fraction((-1)**(q-1)*factorial(q-1),factorial(2*q-2)*den**N)
 return {n:g*v for n,v in out.items()}

if __name__=="__main__":
    A=calculate(5); B=calculate(6)
    assert sum(A.values())==Fraction(27382711,44696171520),(5,A)
    assert B=={8:Fraction(1,96768),9:Fraction(-54437269998109,2646523296668160000)},(6,B)
    assert sum(B.values())==Fraction(-27088112253109,2646523296668160000)
    print(A,B,sum(B.values()),flush=True)
