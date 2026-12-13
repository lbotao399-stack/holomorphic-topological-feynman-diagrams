"""Pluecker-factorized core on six vertices with both ordinary tails on one edge."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations
from math import prod
from pathlib import Path
import sys

from flint import fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path[:0] = [str(HERE.parent/'k4'), str(ROOT/'code'), str(ROOT/'explore/circuit-general/cores')]
from htk.graph import Graph
from original import GRAPHS, parity, require

BASES = (14,37,41)
SPLIT = {14:20,37:49,41:53}
CTX = fmpz_mpoly_ctx.get(tuple(f't{i}' for i in range(9)))
T = CTX.gens()
ZERO, ONE = CTX.constant(0),CTX.constant(1)


def det(matrix):
    return sum(parity(p)*prod(matrix[i][j] for i,j in enumerate(p))
               for p in permutations(range(len(matrix))))


def dot(left,right):
    return sum(x*y for x,y in zip(left,right,strict=True))


@cache
def geometry(index):
    chains = GRAPHS[index]['chains']
    tail, = [(p[0],p[-1]) for p in chains if p[1:-1]==[12,13]]
    ordinary = sorted((p[0],p[-1]) for p in chains if len(p)==2
                      and p[0] in range(2,8) and p[-1] in range(2,8))
    edges = [(2,7),tail]+ordinary
    graph = Graph(6,[(a-2,b-2) for a,b in edges])
    tree = [i+2 for i in Graph(6,graph.edges[2:]).spanning_tree()]
    cycles = tuple(zip(*graph.fundamental_cycles(tree)))
    assert cycles[:2]==((1,0,0,0),(0,1,0,0)) and len(cycles)==9
    # Unit total injection at the downstream end of the arm, extraction on the other edge.
    flow = [0]*9
    stack = [(7,[])]
    while stack:
        u,path = stack.pop()
        if u==tail[1]:
            for i,s in path:
                flow[i] = s
            break
        for i in tree:
            a,b = edges[i]
            if u in (a,b) and not any(j==i for j,_ in path):
                stack.append((a+b-u,path+[(i,1 if a==u else -1)]))
    for v in range(2,8):
        assert sum((int(a==v)-int(b==v))*x for (a,b),x in zip(edges,flow))==int(v==7)-int(v==tail[1])
    return tuple(edges),tuple(graph.cotree(tree)),cycles,tuple(flow)


def setup(index,chart=geometry):
    edges,chords,C,flow = chart(index)
    G = [[sum(T[i]*c[a]*c[b] for i,c in enumerate(C)) for b in range(4)] for a in range(4)]
    U = det(G)
    adj = [[(-1)**(a+b)*det([[G[i][j] for j in range(4) if j!=a]
                      for i in range(4) if i!=b]) for b in range(4)] for a in range(4)]
    assert set(U.coeffs())=={1}
    M = [[dot(x,[dot(z,y) for z in adj]) for y in C] for x in C]
    # Columns of U W for offsets z on e, r on f and the particular P flow.
    V = [(U*int(i==0)-T[0]*M[i][0], U*int(i==1)-T[1]*M[i][1],
          U*flow[i]-sum(T[j]*x*M[i][j] for j,x in enumerate(flow) if x)) for i in range(9)]
    return C,U,M,V


def build(index,verbose=False,chart=geometry):
    C,U,M,V = setup(index,chart)
    @cache
    def brackets(i,j):
        # U times the voltage determinant: coefficients of z, r, z*s-y*r.
        pieces = []
        for p,q in ((0,2),(1,2),(0,1)):
            quotient,rem = divmod(V[i][p]*V[j][q]-V[j][p]*V[i][q],U)
            assert not rem
            pieces.append(quotient)
        return pieces

    def plucker(i,j):
        return C[i][2]*C[j][3]-C[i][3]*C[j][2]

    @cache
    def reduced_holo(J):
        a,b,c,d = J
        z = plucker(a,b)*plucker(c,d)
        r = plucker(a,c)*plucker(b,d)
        holo = defaultdict(lambda:ZERO)
        for p,q,h in (((a,c),(b,d),z),((a,b),(c,d),-r)):
            if h:
                for i,u in enumerate(brackets(*p)):
                    for j,v in enumerate(brackets(*q)):
                        holo[tuple(sorted((i,j)))] += h*u*v
        return {k:v for k,v in holo.items() if v}

    sums = defaultdict(lambda:ZERO)
    for rest in combinations(range(2,9),3):
        I = (1,)+rest
        delta = det([C[i] for i in I])
        if not delta:
            continue
        J = tuple(i for i in range(2,9) if i not in I)
        holo = reduced_holo(J)
        if not holo:
            continue
        # Pfaffian rows in I. Remove U^3 and T0*z.
        a,b,c,d = I
        haf = M[a][b]*M[c][d]+M[a][c]*M[b][d]+M[a][d]*M[b][c]
        rr = -M[0][1]*T[1]*haf
        zz = ZERO
        for a,b in combinations(I,2):
            c,d = [i for i in I if i not in (a,b)]
            zz += 2*T[0]*M[0][a]*M[0][b]*M[c][d]
        sign = delta*parity(I+J)
        if verbose:
            print(I,sign,len(zz),len(rr),list(map(len,holo.values())),flush=True)
        for key,x in holo.items():
            for n,m in enumerate((zz,rr)):
                slots = tuple(key.count(i)+int(n==i) for i in range(3))
                sums[slots] += sign*x*m
    # One A may supply dz/z instead of taking all four arms in the holomorphic forms.
    for rest in combinations(range(2,9),2):
        I = (1,)+rest
        delta = det([C[i] for i in (0,)+I])
        if not delta:
            continue
        J = tuple(i for i in range(2,9) if i not in I)
        a,b,c = I
        term = -2*delta*parity(I+J)*(M[0][a]*M[b][c]+M[0][b]*M[a][c]+M[0][c]*M[a][b])
        for pos,j in enumerate(J):
            if not C[j][0]:
                continue
            for key,x in reduced_holo(J[:pos]+J[pos+1:]).items():
                for n in (0,1):
                    slots = tuple(key.count(i)+int(n==i) for i in range(3))
                    sums[slots] += term*((-1)**pos*C[j][0])*V[j][n]*x
    sums = {k:v for k,v in sums.items() if v}
    assert sums
    q = 7
    while all(not v%U for v in sums.values()):
        sums = {k:v//U for k,v in sums.items()}
        q -= 1
    return U,q,sums


if __name__=='__main__':
    for i in map(int,sys.argv[1:]):
        U,q,terms=build(i,True)
        print(i,len(U),q,{k:len(v) for k,v in terms.items()},flush=True)
