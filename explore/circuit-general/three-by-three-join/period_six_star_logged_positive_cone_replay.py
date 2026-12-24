#!/usr/bin/env python3
"""Independent direct lane: dimension labels and parity-free cone."""
from fractions import Fraction as F
from math import factorial
from itertools import product
from hashlib import sha256

def multiplicity(ns):
    a,b,c,d=ns
    lo=max(abs(a-b),abs(c-d))+1
    hi=min(a+b,c+d)-1
    if (a+b-c-d)%2:return 0
    lo+=(1-a-b-lo)%2
    return max(0,1+(hi-lo)//2)

def kernel(ns):
    S=sum(ns)
    w=[F(1)]
    for n in ns:
        x=[F(0)]*(len(w)+1)
        for j,v in enumerate(w):
            x[j]+=v/n**2
            x[j+1]+=v/n
        w=x
    return sum((v*F(factorial(j+2),S**(j+3)) for j,v in enumerate(w)),F())

def label(L):
    z=F()
    for ns in product(range(1,L-2),repeat=4):
        if sum(ns)>L:continue
        M=multiplicity(ns)
        if M:z+=M*kernel(ns)
    return 384*z

def cone(L):
    z=F()
    n=L//2-2
    for a in range(n+1):
      for d in range(n-a+1):
       for j in range(n-a-d+1):
        for h in range(n-a-d-j+1):
          for k in range(n-a-d-j-h+1):
            ns=(a+j+k+1,a+h+1,d+j+1,d+h+k+1)
            z+=(1+bool(k))*kernel(ns)
    return 384*z

for L in range(4,19):
    assert label(L)==cone(L)
assert sha256(str(cone(12)).encode()).hexdigest()=='cc5866cdc7328d9f9e15d5ae650e1660df9d3e74e20a3e58c6b79db50abd39fe'
print('Exact dimension labels = parity-free cone at L=4..18; pinned independent L=12 digest verified.')
