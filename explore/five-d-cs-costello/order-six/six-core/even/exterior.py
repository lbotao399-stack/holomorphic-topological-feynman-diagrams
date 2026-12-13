"""Three exterior coefficients for all even depths on the six-vertex single-arm cores."""
from collections import defaultdict
from functools import cache
from itertools import combinations
from math import prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import single_base as common
import single_mixed_base as distinct
from single_base import T,ZERO,det,parity,setup,require

BASES = sorted(common.BASES+distinct.BASES)


def core(index):
    if index in common.BASES:
        C,U,M,V = setup(index)
        # Use V_e Z+V_f(f,g)+V_P P with z,c,w denoting z,f,zg-yf.
        V = tuple((z,f,ZERO,h,ZERO) for z,f,h in V)
        return C,U,M,V
    edges,chords,C,(f,h) = distinct.geometry(index)
    C,U,M,V = setup(index,lambda i:(edges,chords,C,f))
    # Coefficients of Z, F, rF, H, sH in the core voltage times U.
    V = tuple((z,v,w,U*h[i]-sum(T[j]*x*M[i][j] for j,x in enumerate(h) if x),
               U*int(i==2)-T[2]*M[i][2]) for i,(z,w,v) in enumerate(V))
    return C,U,M,V


def make(index):
    C,U,M,V = core(index)
    same = index in common.BASES
    @cache
    def brackets(i,j):
        # U times [W_i,W_j]. Keys include one of z, c, w and powers of r,s.
        out = defaultdict(lambda:ZERO)
        pieces = ((0,1,[(2,1)]),(0,2,[(2,1)]),(0,3,[(2,-1),(0,-1)]),
                          (0,4,[(2,-1),(0,-1)]),(1,3,[(1,-1)]),(1,4,[(1,-1)]),
                          (2,3,[(1,-1)]),(2,4,[(1,-1)]))
        if same:
            pieces = ((0,3,[(0,1)]),(1,3,[(1,1)]),(0,1,[(2,1)]))
        for p,q,terms in pieces:
            d,rem = divmod(V[i][p]*V[j][q]-V[i][q]*V[j][p],U)
            assert not rem
            for n,c in terms:
                out[n,int(2 in (p,q)),int(4 in (p,q))] += c*d
        return {k:v for k,v in out.items() if v}

    def F(i):
        z,f,r,h,s = V[i]
        return {(2,0,0):-z, (1,0,0):-h, (1,0,1):-s}

    def H(i):
        z,f,r,h,s = V[i]
        return {(2,0,0):z,(0,0,0):z,(1,0,0):f,(1,1,0):r}

    def columns(i):
        z,f,r,h,s = V[i]
        if same:
            return {(0,0,0):z,(1,0,0):f}
        return {(0,0,0):z,(1,0,0):f-h,(1,1,0):r,(1,0,1):-s}

    N = {(r,s):x for (n,r,s),x in columns(0).items() if n and x}

    def top(I,J,sector):
        ans = defaultdict(lambda:ZERO)
        sign = det([C[i] for i in I])*parity(I+J)
        a,b,c,d = I
        if sector==0:
            if sign:
                haf = M[a][b]*M[c][d]+M[a][c]*M[b][d]+M[a][d]*M[b][c]
                ans[(),0,0] = sign*haf
            return ans
        if sign and sector==2:
            for a,b in combinations(I,2):
                c,d = [i for i in I if i not in (a,b)]
                ans[(0,),0,0] += sign*T[0]*M[0][a]*M[0][b]*M[c][d]
        if sign and sector==4:
            ans[(0,0),0,0] = sign*T[0]**2*prod(M[0][i] for i in I)
        for j in I:
            if not C[j][0]:
                continue
            aa = tuple(i for i in I if i!=j)
            bb = tuple(sorted(J+(j,)))
            delta = det([C[i] for i in (0,)+aa])
            if delta:
                a,b,c = aa
                term = -delta*parity(aa+bb)*(-1)**bb.index(j)*C[j][0]
                if sector==2:
                    term *= M[0][a]*M[b][c]+M[0][b]*M[a][c]+M[0][c]*M[a][b]
                else:
                    term *= T[0]*M[0][a]*M[0][b]*M[0][c]
                for (key,r,s),v in columns(j).items():
                    ans[((0,key) if sector==4 else (key,)),r,s] += term*v
        return {k:v for k,v in ans.items() if v}

    def sector_sum(sector):
        @cache
        def minor(J):
            I = tuple(i for i in range(1,9) if i not in J)
            if len(J)==4:
                return top(I,J,sector)
            ans = defaultdict(lambda:ZERO)
            if not same and len(J) in (2,3):
                slot = 4-len(J)
                for a in I:
                    if not C[a][slot]:
                        continue
                    L = tuple(sorted(J+(a,)))
                    sign = (-1)**L.index(a)*C[a][slot]
                    for (k,g,h),x in minor(L).items():
                        for (l,r,s),y in (F if slot==1 else H)(a).items():
                            ans[tuple(sorted(k+(l,))),g+r,h+s] += sign*x*y
            else:
                slot = 2 if J else 3
                for a,b in combinations(I,2):
                    sign = C[a][slot]*C[b][slot]
                    if not sign:
                        continue
                    L = tuple(sorted(J+(a,b)))
                    sign *= -1 if J and (L.index(a)+L.index(b))%2 else 1
                    for (k,g,h),x in minor(L).items():
                        for (l,r,s),y in brackets(a,b).items():
                            ans[tuple(sorted(k+(l,))),g+r,h+s] += sign*x*y
            ans = {k:v for k,v in ans.items() if v}
            if len(J) in (0,3):
                for key,v in ans.items():
                    quotient,rem = divmod(v,U)
                    require(not rem,('Uncancelled pole',index,J,key))
                    ans[key] = quotient
            return ans
        sums = {(k.count(0),k.count(1),k.count(2),g,h):v for (k,g,h),v in minor(()).items()}
        minor.cache_clear()
        require(sums,('Sector',index,sector))
        return sums

    return U,N,sector_sum


def times_N(row,N):
    out = defaultdict(lambda:ZERO)
    for (i,j,k,g,h),v in row.items():
        for (r,s),x in N.items():
            out[i,j+1,k,g+r,h+s] += x*v
    return {k:v for k,v in out.items() if v}


def subtract(a,b):
    result = {k:a.get(k,ZERO)-b.get(k,ZERO) for k in set(a)|set(b)}
    return {k:v for k,v in result.items() if v}


if __name__=='__main__':
    for i in map(int,sys.argv[1:]):
        U,N,sector = make(i)
        parts = {}
        for k in (0,2,4):
            row = sector(k)
            print(i,k,len(row),sum(map(len,row.values())),all(not v%U for v in row.values()),flush=True)
            parts[k] = row
        delta = subtract(parts[2],times_N(parts[0],N))
        relation = subtract(times_N(delta,N),{k:v*3 for k,v in parts[4].items()})
        print('relation',i,len(delta),len(relation),flush=True)
