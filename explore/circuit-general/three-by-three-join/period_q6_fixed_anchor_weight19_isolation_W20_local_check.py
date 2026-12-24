#!/usr/bin/env python3
"""Exact filtered projection of the next ordinary ray in strict odd-star samples."""
import sys,types
def M(n,s):
 m=types.ModuleType(n);sys.modules[n]=m;exec(s,m.__dict__);return m
flint=M('flint',"from sympy.polys.rings import ring\nfrom sympy import QQ\nclass C:\n @staticmethod\n def get(names):\n  obj=C()\n  obj.rr,*obj.gg=ring(names,QQ)\n  return obj\n def gens(self):return self.gg\n def constant(self,k):return self.rr(k)\n def from_dict(self,d):return self.rr.from_dict(d)\nfrom sympy.polys.rings import PolyElement\nPolyElement.total_degree=lambda p:max((sum(m) for m in p),default=0)\nfmpq=QQ\nfmpq_mpoly_ctx=C\nfrom sympy.polys.rings import PolyElement\n_orig_diff=PolyElement.diff\nPolyElement.derivative=lambda p,i:_orig_diff(p,p.ring.gens[i])\n_orig_compose=PolyElement.compose\nPolyElement.compose=lambda p,*a:_orig_compose(p,list(zip(p.ring.gens,a)))\n")
star=M('star',"\"\"\"Exact one-loop triangle functions at positive integer powers in dimension 2q.\n\nFinite vertices 0, 1, z carry powers u, v, w. A = |z|², B = |1-z|²,\nU = log A, V = log B and T = (P01-P10)/(z-zbar) is the unit triangle.\nEvery returned value is p/(A**a B**b D**d) with D = (z-zbar)**2.\n\"\"\"\nfrom collections import namedtuple\nfrom functools import lru_cache\nfrom math import comb, factorial as fac\n\nfrom flint import fmpq as Q, fmpq_mpoly_ctx\n\n\nctx = fmpq_mpoly_ctx.get(('a', 'b', 'u', 'v', 't'))\nA, B, U, V, T = ctx.gens()\nD = (1-A-B)**2 - 4*A*B\nRat = namedtuple('Rat', 'p a b d')\n\n\ndef norm(p, a=0, b=0, d=0):\n    \"\"\"Cancel each possible denominator factor by exact polynomial division.\"\"\"\n    if not p:\n        return Rat(p, 0, 0, 0)\n    if min(a, b, d) < 0:\n        p *= A**max(0, -a) * B**max(0, -b) * D**max(0, -d)\n        a, b, d = max(a, 0), max(b, 0), max(d, 0)\n    out = []\n    for var, n in ((A, a), (B, b), (D, d)):\n        while n:\n            quotient, remainder = divmod(p, var)\n            if remainder:\n                break\n            p = quotient\n            n -= 1\n        out.append(n)\n    return Rat(p, *out)\n\n\ndef seed(q):\n    \"\"\"All three finite powers equal q-1. Invert about z and take Gaussian moments.\"\"\"\n    n = q-3\n    result = ctx.constant(0)\n    for j in range(n+1):\n        coefficient = Q(comb(n, j)*fac(q+n-1)*fac(q-3-j), fac(q+n-1-j)*fac(q-2)**2)\n        for k in range(n-j+1):\n            for l in range(n-j-k+1):\n                m = n-j-k-l\n                beta = Q(fac(j+l+m)*fac(j+k+m), fac(2*j+k+l+2*m+1))\n                result += coefficient * comb(n-j, k) * comb(n-j-k, l) * (-1)**m * A**k * B**l * beta\n    return norm(result, q-2, q-2)\n\n\ndef partial(value, axis):\n    \"\"\"Return the A or B derivative with a predictable common denominator.\"\"\"\n    p, a, b, d = value\n    x, y, logx, logy, r = (A, B, U, V, a) if axis == 0 else (B, A, V, U, b)\n    numerator = (x*p.derivative(axis) + p.derivative(2+axis) - r*p)*D - d*x*D.derivative(axis)*p\n    numerator += p.derivative(4)*(x*(1+y-x)*T + 2*x*logx + (1-x-y)*logy)\n    return Rat(numerator, a + (axis == 0), b + (axis == 1), d+1)\n\n\n@lru_cache(None)\ndef star(q, u, v, w):\n    \"\"\"Evaluate the convergent star with measure d^(2q)x/pi^q.\"\"\"\n    t = 2*q-u-v-w\n    if q < 2 or max(u, v, w, t) >= q or min(u, v, w) <= 0:\n        raise ValueError('Expected positive convergent powers below q.')\n    if q == 2:\n        return Rat(T, 0, 0, 0)\n    if u == v == w == q-1:\n        return seed(q)\n    if t == q-1:\n        if w < q-1:\n            p, a, b, d = star(q, u, v, t)\n            # Kelvin inversion at z followed by rescaling the hubs to unit distance.\n            return norm(p.compose(B, A, V, U, T), b+u+w-q, a+v+w-q, d)\n        # Kelvin inversion at 0. The substitution is A -> 1/A and B -> B/A.\n        p, a, b, d = star(q, t, v, w)\n        p = p.compose(A, B, -U, V-U, T)\n        degree = int(p.total_degree())\n        r = ctx.from_dict({(degree-int(i)-int(j)+int(m), j, k, l, m): c\n                           for (i, j, k, l, m), c in p.terms()})\n        return norm(r, degree+w-a-b-2*d, b, d)\n    # Differentiate with respect to one squared separation. Each step\n    # raises the dimension by two and both incident powers by one.\n    if min(u, w) >= 2 and v <= q-2:\n        value = star(q-1, u-1, v, w-1)\n        r, a, b, d = partial(value, 0)\n        return norm(-r*Q(1, (u-1)*(w-1)), a, b, d)\n    if min(v, w) >= 2 and u <= q-2:\n        value = star(q-1, u, v-1, w-1)\n        r, a, b, d = partial(value, 1)\n        return norm(-r*Q(1, (v-1)*(w-1)), a, b, d)\n    if min(u, v) < 2 or w > q-2:\n        raise ArithmeticError('No lower-dimensional triangle for these powers.')\n    value = star(q-1, u-1, v-1, w)\n    p, a, b, d = value\n    # Homogeneity supplies the derivative with respect to the hub separation.\n    r = (partial(value, 0).p + partial(value, 1).p - (q+1-u-v-w)*D*p) * Q(1, (u-1)*(v-1))\n    return norm(r, a, b, d+1)\n")
from collections import Counter
from fractions import Fraction as F
from math import comb,factorial,lcm
def C(n,k):return comb(n,k) if 0<=k<=n else 0
def pm(A,B):
 D=Counter()
 for (a,b),c in A.items():
  for (u,v),d in B.items():D[a+u,b+v]+=c*d
 return {k:v for k,v in D.items() if v}
def coefficient(q,beta,N):
 P,a,b,d=star.star(q,*beta)
 assert not a and not b
 h=2*q-N
 fac=F((-1)**q,factorial(2*q-2))*prod_gamma(beta)**N*factorial(max(h-1,0))
 g={(i,j):F(str(c)) for (i,j,p,r,n),c in P.terms() if n}
 den=lcm(*(c.denominator for c in g.values()))
 G={k:int(c*den) for k,c in g.items()}
 V={(0,0):1}
 for _ in range(N):V=pm(V,G)
 R=2+2*N*d-h
 def local(a,b):
  T=0
  for m in range(a,min(a+b,R-2)+1):
   k0=R-2-a-m
   T+=C(b,m-a)*factorial(R-2-m)*factorial(m)*(-1)**((b+k0)%2)*C(b,k0)
  return (-1)**((a+b+R-2)%2)*T
 return fac*sum(c*(local(a,b)+local(b,a)) for (a,b),c in V.items())/F(den**N*factorial(R-1))
def prod_gamma(beta):
 from math import prod
 return prod(factorial(a-1) for a in beta)

assert coefficient(6,(1,1,5),10)==F(36765312500,38505132923878569324519)
assert coefficient(6,(5,1,1),10)==F(1,2169720)
print('Independent local beta residues for both W20 coefficients match.')
