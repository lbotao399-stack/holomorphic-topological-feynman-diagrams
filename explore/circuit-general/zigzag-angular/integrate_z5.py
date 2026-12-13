"""Exact plane integration of two-loop ladders and triangle factors."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import os
import sys

os.environ.setdefault("SV_WMAX", "7")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'three-stars'))
from plane import derivative, divisions
from boundary_words import coefficients
from ordinary_words import labels


@lru_cache(None)
def lower(n,p,q,factor):
    """Differentiate the single-valued factor with respect to z."""
    out = [(a,b,m,x,y,factor,t) for a,b,m,x,y,t in derivative(n,p,q)]
    for i, letter in enumerate(factor):
        other = factor[:i]+factor[i+1:]
        if letter == "G":
            out += [(-1,0,n+1,p,q,other,Q(1,2)),(-1,0,n,p+1,q+1,other,Q(1,2))]
        elif letter == "K":
            out += [(-1,0,n,p,q,other+'G',Q(3,2)),(-1,0,n+1,p+1,q,other,Q(-1,4)),
                    (-1,0,n,p+2,q+1,other,Q(-1,4))]
        elif letter == "g":
            out += [(0,-1,n+1,p,q,other,Q(-1,2)),(0,-1,n,p+1,q+1,other,Q(1,2))]
        elif letter == "k":
            out += [(0,-1,n,p,q,other+'g',Q(3,2)),(0,-1,n+1,p,q+1,other,Q(1,4)),
                    (0,-1,n,p+1,q+2,other,Q(-1,4))]
        else:
            raise ValueError(letter)
    return out


def integrate(rows, *, receipt=None, tangent=False):
    levels = [defaultdict(int) for _ in range(9)]
    def put(i,j,k,l,r,n,p,q,factor,v):
        if v:
            factor = ''.join(sorted(factor))
            level = levels[2*n+p+q+sum(3 if t in 'Gg' else 4 for t in factor)]
            for key,w in divisions(i,j,k,l,r):
                level[key+(n,p,q,factor)] += v*w
    for i,j,k,l,r,n,p,q,factor,c in rows:
        put(i,j,k,l,r,n,p,q,factor,Q(c))
    answer,ordinary,diagonal = defaultdict(int),defaultdict(int),defaultdict(int)
    def accumulate(values,v):
        for channel,c in values.items():
            answer[channel] += v*c
    for level in reversed(levels):
        while level:
            (i,j,k,l,r,n,p,q,factor),v = level.popitem()
            if not v:
                continue
            sign = (-1)**(n+factor.upper().count('K'))
            if r:
                if i or j:
                    raise ArithmeticError("The diagonal coefficient depends on z")
                if r>1:
                    c = v/(r-1)
                    accumulate(coefficients(0,0,k,l,r-1,n,p,q,factor),-c)
                    for a,b,m,x,y,f,w in lower(n,p,q,factor):
                        put(a,b,k,l,r-1,m,x,y,f,c*w)
                elif sign == 1:
                    # Average with reflection, cancelling the pole algebraically.
                    for key,u in divisions(k,l,0,0,1):
                        if not key[-1]:
                            level[key+(n,p,q,factor)] -= v*u/2
                elif tangent and k != -1 and l != -1:
                    # Integrate the rational coefficient along the diagonal.
                    a,b = (k+1,0) if l==0 else (0,l+1)
                    c = v/(a+b)
                    accumulate(coefficients(0,0,a,b,1,n,p,q,factor),c)
                    accumulate(coefficients(a,b,0,0,1,n,p,q,factor),c)
                    for u,t,m,x,y,f,w in lower(n,p,q,factor):
                        put(u,t,a,b,1,m,x,y,f,-c*w)
                        put(a+u,b+t,0,0,1,m,x,y,f,-c*w)
                elif (tangent and (k,l)==(-1,0) and q==0
                      and ((n==3 and factor=='') or (n==2 and factor=='K'))):
                    # Logarithmic tangential primitive. Its three odd factors
                    # force every boundary contribution to vanish.
                    put(-1,0,-1,0,0,n,p,0,factor,v/2)
                    c = v/(2*(p+1))
                    for u,t,m,x,y,f,w in lower(n,0,0,factor):
                        put(u,t,0,0,1,m,x+p+1,y,f,-2*c*w)
                else:
                    diagonal[(k,l,n,p,q,factor)] += v
                continue
            if -1 in (i,j):
                if -1 in (k,l):
                    ordinary[(i,j,k,l,n,p,q,factor)] += v
                    continue
                i,j,k,l = k,l,i,j
                v *= sign
            a,b = (i+1,0) if j==0 else (0,j+1)
            c = v/(a+b)
            accumulate(coefficients(a,b,k,l,0,n,p,q,factor),c)
            for u,t,m,x,y,f,w in lower(n,p,q,factor):
                put(a+u,b+t,k,l,0,m,x,y,f,-c*w)
    if receipt is not None:
        receipt.update(boundary={k:str(v) for k,v in sorted(answer.items()) if v},
                       simple_poles=[[list(k),str(v)] for k,v in sorted(ordinary.items()) if v],
                       diagonal_terms=sum(bool(v) for v in diagonal.values()))
    for key,v in ordinary.items():
        if v:
            accumulate(labels(*key),v)
    remaining = {k:str(v) for k,v in diagonal.items() if v}
    if remaining:
        raise ArithmeticError(("Remaining diagonal terms",remaining))
    return {k:str(v) for k,v in sorted(answer.items()) if v}
