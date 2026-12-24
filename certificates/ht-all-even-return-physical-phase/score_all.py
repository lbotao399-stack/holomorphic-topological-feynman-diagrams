"""Integer polynomial replay for translated and scaled uniform-sum scores."""
from math import comb,lcm
from functools import cache
from fractions import Fraction as F
from collections import Counter
import sys

def strip(p):
    while len(p)>1 and p[-1]==0:p.pop()
    return p
def mul(a,b):
    p=[0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        if u:
            for j,v in enumerate(b):
                p[i+j]+=u*v
    return p
def minus(a,b):
    return strip([(a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))])
@cache
def basis(n):
    den=lcm(*(comb(n,k) for k in range(n+1)))
    return tuple(tuple(comb(i,k)*(den//comb(n,k)) for k in range(i+1)) for i in range(n+1))
def certify(p):
    controls=tuple(sum(a*b for a,b in zip(row,p)) for row in basis(len(p)-1))
    if min(controls)>=0:
        assert max(controls)>0
        return 1
    def side(x,depth):
        if min(x)>=0:
            assert max(x)>0
            return 1
        assert depth
        seq=x[:];l=[seq[0]];r=[seq[-1]]
        while len(seq)>1:
            seq=tuple((a+b)/2 for a,b in zip(seq,seq[1:]))
            l.append(seq[0]);r.append(seq[-1])
        return side(tuple(l),depth-1)+side(tuple(r[::-1]),depth-1)
    return side(tuple(map(F,controls)),10)

def scores(m):
    n=m-1
    sign=[(-1)**j*comb(m,j) for j in range(m//2)]
    power=[[j**e for e in range(n+1)] for j in range(m//2)]
    bc=[comb(n,k) for k in range(n+1)]
    out=Counter()
    for j in range(1,m//2):
        p=[bc[k]*sum(sign[z]*power[j-z][n-k] for z in range(j+1)) for k in range(n+1)]
        d=[k*p[k] for k in range(1,len(p))]
        dd=[k*d[k] for k in range(1,len(d))]
        L=minus(mul(d,d),mul(p,dd))
        E=minus([j*L[0]]+[j*L[i]+L[i-1] for i in range(1,len(L))]+[L[-1]],mul(p,d))
        out.update({'translate':certify(L),'scale':certify(E)})
    print(m,dict(out),flush=True)

for n in range(int(sys.argv[1]),int(sys.argv[2])+1,2):scores(n)
