"""Ordinary tails on different edges, in a three-chord adapted cycle basis."""
from collections import defaultdict
from functools import cache
from itertools import combinations
import sys

from single_base import GRAPHS, Graph, T, ZERO, det, parity, setup, require

BASES = tuple(i for i in range(11,43) if (i<=16 or 23<=i<=26 or i>=31) and i not in (14,37,41))
SPLIT = {i:i+(6 if i<=16 else 4 if i<=26 else 12) for i in BASES}


@cache
def geometry(index):
    chains = GRAPHS[index]['chains']
    tails = [(p[0],p[-1]) for v in (12,13) for p in chains if p[1:-1]==[v]]
    ordinary = sorted((p[0],p[-1]) for p in chains if len(p)==2
                      and p[0] in range(2,8) and p[-1] in range(2,8))
    edges = [(2,7)]+tails+ordinary
    graph = Graph(6,[(a-2,b-2) for a,b in edges])
    tree = [i+3 for i in Graph(6,graph.edges[3:]).spanning_tree()]
    cycles = tuple(zip(*graph.fundamental_cycles(tree)))
    require(cycles[:3]==((1,0,0,0),(0,1,0,0),(0,0,1,0)) and len(cycles)==9,'Three chords')
    def particular(start):
        flow = [0]*9
        stack = [(start,[])]
        while stack:
            u,path = stack.pop()
            if u==7:
                for i,s in path:
                    flow[i] = s
                break
            for i in tree:
                a,b = edges[i]
                if u in (a,b) and not any(j==i for j,_ in path):
                    stack.append((a+b-u,path+[(i,1 if a==u else -1)]))
        for v in range(2,8):
            assert sum((int(a==v)-int(b==v))*x for (a,b),x in zip(edges,flow))==int(v==start)-int(v==7)
        return tuple(flow)
    return tuple(edges),tuple(graph.cotree(tree)),cycles,tuple(particular(t[1]) for t in tails)


def build(index,verbose=False):
    edges,chords,C,(f,h) = geometry(index)
    C,U,M,V = setup(index,lambda i:(edges,chords,C,f))
    # Coefficients of Z, F, rF, H, sH in the core voltage times U.
    V = tuple((z,v,w,U*h[i]-sum(T[j]*x*M[i][j] for j,x in enumerate(h) if x),
               U*int(i==2)-T[2]*M[i][2]) for i,(z,w,v) in enumerate(V))

    @cache
    def brackets(i,j):
        # U times [W_i,W_j]. Keys include one of z, c, w and powers of r,s.
        out = defaultdict(lambda:ZERO)
        for p,q,terms in ((0,1,[(2,1)]),(0,2,[(2,1)]),(0,3,[(2,-1),(0,-1)]),
                          (0,4,[(2,-1),(0,-1)]),(1,3,[(1,-1)]),(1,4,[(1,-1)]),
                          (2,3,[(1,-1)]),(2,4,[(1,-1)])):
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
        return {(0,0,0):z,(1,0,0):f-h,(1,1,0):r,(1,0,1):-s}

    def top(I,J):
        ans = defaultdict(lambda:ZERO)
        sign = det([C[i] for i in I])*parity(I+J)
        if sign:
            a,b,c,d = I
            haf = M[a][b]*M[c][d]+M[a][c]*M[b][d]+M[a][d]*M[b][c]
            for key,u in columns(0).items():
                if key[0]:
                    ans[key] += u*sign*haf
            for a,b in combinations(I,2):
                c,d = [i for i in I if i not in (a,b)]
                ans[0,0,0] += 2*sign*T[0]*M[0][a]*M[0][b]*M[c][d]
        for j in I:
            if not C[j][0]:
                continue
            aa = tuple(i for i in I if i!=j)
            bb = tuple(sorted(J+(j,)))
            delta = det([C[i] for i in (0,)+aa])
            if delta:
                a,b,c = aa
                term = -2*delta*parity(aa+bb)*(-1)**bb.index(j)*C[j][0]
                term *= M[0][a]*M[b][c]+M[0][b]*M[a][c]+M[0][c]*M[a][b]
                for key,v in columns(j).items():
                    ans[key] += term*v
        return {k:v for k,v in ans.items() if v}



    @cache
    def minor(J):
        I = tuple(i for i in range(1,9) if i not in J)
        if len(J)==4:
            return {((n,),g,h):x for (n,g,h),x in top(I,J).items()}
        ans = defaultdict(lambda:ZERO)
        if len(J) in (2,3):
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
            assert not J
            for a,b in combinations(I,2):
                sign = C[a][3]*C[b][3]
                if not sign:
                    continue
                for (k,g,h),x in minor((a,b)).items():
                    for (l,r,s),y in brackets(a,b).items():
                        ans[tuple(sorted(k+(l,))),g+r,h+s] += sign*x*y
        ans = {k:v for k,v in ans.items() if v}
        if not ans:
            return ans
        if len(J) in (0,3):
            for key,v in ans.items():
                quotient,rem = divmod(v,U)
                require(not rem,('Uncancelled pole',index,J,key))
                ans[key] = quotient
        return ans

    sums = {(k.count(0),k.count(1),k.count(2),g,h):v for (k,g,h),v in minor(()).items()}
    minor.cache_clear()
    require(sums and not all(not v%U for v in sums.values()),'Pole order')
    if verbose:
        print(index,len(sums),sum(map(len,sums.values())),flush=True)
    return U,6,sums


if __name__=='__main__':
    for i in map(int,sys.argv[1:]):
        build(i,True)
