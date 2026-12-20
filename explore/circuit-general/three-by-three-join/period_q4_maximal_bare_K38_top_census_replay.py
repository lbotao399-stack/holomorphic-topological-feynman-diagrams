#!/usr/bin/env python3
"""Exact leading-weight census of all 242 maximal bare K3,8 classes."""
import sys,types
def M(n,s):
 m=types.ModuleType(n);sys.modules[n]=m;exec(s,m.__dict__);return m
flint=M('flint',"from sympy.polys.rings import ring\nfrom sympy import QQ\nclass C:\n @staticmethod\n def get(names):\n  obj=C()\n  obj.rr,*obj.gg=ring(names,QQ)\n  return obj\n def gens(self):return self.gg\n def constant(self,k):return self.rr(k)\n def from_dict(self,d):return self.rr.from_dict(d)\nfrom sympy.polys.rings import PolyElement\nPolyElement.total_degree=lambda p:max((sum(m) for m in p),default=0)\nfmpq=QQ\nfmpq_mpoly_ctx=C\nfrom sympy.polys.rings import PolyElement\n_orig_diff=PolyElement.diff\nPolyElement.derivative=lambda p,i:_orig_diff(p,p.ring.gens[i])\n_orig_compose=PolyElement.compose\nPolyElement.compose=lambda p,*a:_orig_compose(p,list(zip(p.ring.gens,a)))\n")
star=M('star',"\"\"\"Exact one-loop triangle functions at positive integer powers in dimension 2q.\n\nFinite vertices 0, 1, z carry powers u, v, w. A = |z|², B = |1-z|²,\nU = log A, V = log B and T = (P01-P10)/(z-zbar) is the unit triangle.\nEvery returned value is p/(A**a B**b D**d) with D = (z-zbar)**2.\n\"\"\"\nfrom collections import namedtuple\nfrom functools import lru_cache\nfrom math import comb, factorial as fac\n\nfrom flint import fmpq as Q, fmpq_mpoly_ctx\n\n\nctx = fmpq_mpoly_ctx.get(('a', 'b', 'u', 'v', 't'))\nA, B, U, V, T = ctx.gens()\nD = (1-A-B)**2 - 4*A*B\nRat = namedtuple('Rat', 'p a b d')\n\n\ndef norm(p, a=0, b=0, d=0):\n    \"\"\"Cancel each possible denominator factor by exact polynomial division.\"\"\"\n    if not p:\n        return Rat(p, 0, 0, 0)\n    if min(a, b, d) < 0:\n        p *= A**max(0, -a) * B**max(0, -b) * D**max(0, -d)\n        a, b, d = max(a, 0), max(b, 0), max(d, 0)\n    out = []\n    for var, n in ((A, a), (B, b), (D, d)):\n        while n:\n            quotient, remainder = divmod(p, var)\n            if remainder:\n                break\n            p = quotient\n            n -= 1\n        out.append(n)\n    return Rat(p, *out)\n\n\ndef seed(q):\n    \"\"\"All three finite powers equal q-1. Invert about z and take Gaussian moments.\"\"\"\n    n = q-3\n    result = ctx.constant(0)\n    for j in range(n+1):\n        coefficient = Q(comb(n, j)*fac(q+n-1)*fac(q-3-j), fac(q+n-1-j)*fac(q-2)**2)\n        for k in range(n-j+1):\n            for l in range(n-j-k+1):\n                m = n-j-k-l\n                beta = Q(fac(j+l+m)*fac(j+k+m), fac(2*j+k+l+2*m+1))\n                result += coefficient * comb(n-j, k) * comb(n-j-k, l) * (-1)**m * A**k * B**l * beta\n    return norm(result, q-2, q-2)\n\n\ndef partial(value, axis):\n    \"\"\"Return the A or B derivative with a predictable common denominator.\"\"\"\n    p, a, b, d = value\n    x, y, logx, logy, r = (A, B, U, V, a) if axis == 0 else (B, A, V, U, b)\n    numerator = (x*p.derivative(axis) + p.derivative(2+axis) - r*p)*D - d*x*D.derivative(axis)*p\n    numerator += p.derivative(4)*(x*(1+y-x)*T + 2*x*logx + (1-x-y)*logy)\n    return Rat(numerator, a + (axis == 0), b + (axis == 1), d+1)\n\n\n@lru_cache(None)\ndef star(q, u, v, w):\n    \"\"\"Evaluate the convergent star with measure d^(2q)x/pi^q.\"\"\"\n    t = 2*q-u-v-w\n    if q < 2 or max(u, v, w, t) >= q or min(u, v, w) <= 0:\n        raise ValueError('Expected positive convergent powers below q.')\n    if q == 2:\n        return Rat(T, 0, 0, 0)\n    if u == v == w == q-1:\n        return seed(q)\n    if t == q-1:\n        if w < q-1:\n            p, a, b, d = star(q, u, v, t)\n            # Kelvin inversion at z followed by rescaling the hubs to unit distance.\n            return norm(p.compose(B, A, V, U, T), b+u+w-q, a+v+w-q, d)\n        # Kelvin inversion at 0. The substitution is A -> 1/A and B -> B/A.\n        p, a, b, d = star(q, t, v, w)\n        p = p.compose(A, B, -U, V-U, T)\n        degree = int(p.total_degree())\n        r = ctx.from_dict({(degree-int(i)-int(j)+int(m), j, k, l, m): c\n                           for (i, j, k, l, m), c in p.terms()})\n        return norm(r, degree+w-a-b-2*d, b, d)\n    # Differentiate with respect to one squared separation. Each step\n    # raises the dimension by two and both incident powers by one.\n    if min(u, w) >= 2 and v <= q-2:\n        value = star(q-1, u-1, v, w-1)\n        r, a, b, d = partial(value, 0)\n        return norm(-r*Q(1, (u-1)*(w-1)), a, b, d)\n    if min(v, w) >= 2 and u <= q-2:\n        value = star(q-1, u, v-1, w-1)\n        r, a, b, d = partial(value, 1)\n        return norm(-r*Q(1, (v-1)*(w-1)), a, b, d)\n    if min(u, v) < 2 or w > q-2:\n        raise ArithmeticError('No lower-dimensional triangle for these powers.')\n    value = star(q-1, u-1, v-1, w)\n    p, a, b, d = value\n    # Homogeneity supplies the derivative with respect to the hub separation.\n    r = (partial(value, 0).p + partial(value, 1).p - (q+1-u-v-w)*D*p) * Q(1, (u-1)*(v-1))\n    return norm(r, a, b, d+1)\n")
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import comb,factorial
from hashlib import sha256
import json
types=tuple(sorted(set(permutations((3,1,1)))|set(permutations((2,2,1)))))
forms=[]
for tri in types:
    P,a,b,d=star.star(4,*tri)
    assert (a,b,d)==(0,0,2)
    f=2 if 3 in tri else 1
    D={(int(i),int(j)):F(str(c))*f for (i,j,x,y,t),c in P.terms() if t}
    assert all(c.denominator==1 for c in D.values())
    forms.append({ij:c.numerator for ij,c in D.items()})
@lru_cache(None)
def power(exps):
    if not any(exps):return {(0,0):1}
    i=next(i for i,x in enumerate(exps) if x)
    prev=tuple(x-(k==i) for k,x in enumerate(exps))
    T=Counter()
    for (a,b),c in power(prev).items():
      for (u,v),f in forms[i].items():T[a+u,b+v]+=c*f
    return {k:c for k,c in T.items() if c}
def C(n,k):return comb(n,k) if 0<=k<=n else 0
@lru_cache(None)
def ray(a,b):
    R=34
    assert a+b<=32
    def local(A,B):
        T=0
        for m in range(A,A+B+1):
          k0=R-2-A-m
          z0=(-1)**((B+k0)%2)*C(B,k0)
          T+=C(B,m-A)*factorial(R-2-m)*factorial(m)*z0
        return (-1)**((A+B+R-2)%2)*T
    return F(local(a,b)+local(b,a),720*factorial(R-1))

def coeff(exps):
    return sum(c*ray(a,b) for (a,b),c in power(exps).items())
def comp(n,k):
    if k==1:yield (n,);return
    for i in range(n+1):
        for r in comp(n-i,k-1):yield (i,)+r
act=[]
for p in permutations(range(3)):
    act.append(tuple(types.index(tuple(t[i] for i in p)) for t in types))
def check(switched):
    e=tuple((8-switched if t==(2,2,1) else 0)+(switched if t==(2,1,2) else 0) for t in types)
    return coeff(e)
assert [check(j) for j in range(3)]==[F(19721,11901391722000),F(45479,618872369544000),F(-3581,69872686884000)]
R=[]
for e in comp(8,6):
    if e!=min(tuple(e[i] for i in p) for p in act):continue
    c=coeff(e);R.append((e,c))
    assert all(coeff(tuple(e[i] for i in p))==c for p in act)
assert len(R)==242
assert Counter((c>0)-(c<0) for e,c in R)==Counter({1:148,-1:94})
print('sign counts',Counter((c>0)-(c<0) for e,c in R),flush=True)
print('stratum',Counter((sum(e[i] for i,t in enumerate(types) if 3 in t),(c>0)-(c<0)) for e,c in R),flush=True)
data=json.dumps([(e,str(c)) for e,c in R],separators=(',',':'))
digest=sha256(data.encode()).hexdigest()
assert digest=='77a518145043b294c19bf64bb1b06e54d9a3861e73b682f5e7ea34b95a455594'
print('digest',digest,flush=True)
if '--json' in __import__('sys').argv:print(data)
print('zeros',[(e,str(c)) for e,c in R if not c],flush=True)
print('fallback',R[:6],flush=True)
