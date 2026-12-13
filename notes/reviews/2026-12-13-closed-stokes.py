"""Original signed five-slot Stokes tests with closed current insertions."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,permutations
from math import factorial,prod
from pathlib import Path
from runpy import run_path
import json

import networkx as nx
from flint import fmpz_mat,fmpz_mpoly_ctx

BASE = run_path(str(Path(__file__).with_name('2026-12-13-closed.py')))
require = BASE['require']
det = BASE['determinant']
P = ((2,1,0),(0,1,2),(1,2,1),(1,0,-2),(-4,-4,-1))
DIRECTIONS = ((-1,2,3),(1,2,-1),(1,1,-3),(2,-3,1),(-1,2,-4))
PENTAGON = tuple((i,(i+1)%5) for i in range(5))
BRIDGE = ((0,1),(1,2),(2,3),(3,0),(0,4))
THETA = ((0,2),(2,1),(0,3),(3,1),(0,4),(4,5),(5,6),(6,1))


LONG = ((0,5),(0,1),(1,2),(2,5),(0,3),(3,4),(4,5),(1,6))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def parity(seq):
    return (-1)**sum(i>j for i,j in combinations(seq,2))


def orientation(edges,A,B,legs,C,b):
    """Compare the direct face sign to separate inside and rooted outside permutations."""
    n = len(edges)
    v = max(max(e) for e in edges)+1
    inside = sorted({i for e in A for i in edges[e]})
    outside = [i for i in range(v) if i not in inside]

    def sign(vertices,slots,rows):
        incidence = [[int(edges[e][0]==j)-int(edges[e][1]==j) for e in slots] for j in vertices]
        m = fmpz_mat(incidence+[[row[e] for e in slots] for row in rows]).det()
        require(m,'cycle sign')
        return 1 if m>0 else -1

    # All times one. First radial column, then the outward negative
    # shrinking derivative, independent inside coordinates, and outside.
    axes = A[:-1]+B[:-1]
    jac = int(fmpz_mat([[1,-int(e in A)]+[int(e==j) for j in axes] for e in range(n)]).det())
    require(abs(jac)==1,'face volume')
    direct = jac*sign(range(v-1),range(n),C)
    sewn = (-1)**len(C)*sign(inside[:-1],A,C[:b])*sign(outside,B,C[b:])

    words = [[j for j,x in enumerate(legs) if x==i]+
             [5+2*j+e.index(i) for j,e in enumerate(edges) if i in e] for i in range(v)]
    require(all(len(w)==3 for w in words),'trivalent')
    def remove(word,slots):
        s = 1
        for e in slots:
            for x in (5+2*e,6+2*e):
                i = word.index(x)
                word.pop(i)
                s *= (-1)**i
        return s,word
    s,w = remove(sum(words,[]),range(n))
    s *= parity(w)
    inner,root = remove(sum((words[i] for i in inside),[]),A)
    outer,w = remove(sum((words[i] for i in outside),[])+root,B)
    require(s*direct==-inner*outer*parity(w)*sewn,'oriented sewing',A,B,s,direct,inner,outer,parity(w),sewn)
    return direct


def faces(edges):
    """All proper connected induced shrinking sets of top degree."""
    vertex = sorted({x for e in edges for x in e})
    for count in range(2,len(vertex),2):
        for S in combinations(vertex,count):
            inside = set(S)
            A = [i for i,e in enumerate(edges) if set(e)<=inside]
            b = (count-2)//2
            if len(A)!=3*b+1 or not nx.is_connected(nx.Graph([edges[i] for i in A])):
                continue
            B = [i for i in range(len(edges)) if i not in A]
            yield A,B,b


def prepare(edges,A,B,b,legs):
    """Read the leading cycle equations at a shrinking face in an adapted basis."""
    incidence,C = BASE['incidence'](edges)
    L = len(C)
    n = len(edges)
    if b==L:
        require(all(not row[e] for e in B for row in C),'outer bridge')
    elif b:
        require(L==2 and b==1,'example loops')
        p,q = next((C[0][e],C[1][e]) for e in B if C[0][e] or C[1][e])
        C = [[q*x-p*y for x,y in zip(*C)],C[int(bool(q))]]
        require(not any(C[0][e] for e in B),'inner cycle')
    context = fmpz_mpoly_ctx.get(tuple('x'+str(j) for j in range(n)))
    t = context.gens()
    active = [A]*b+[B]*(L-b)
    G = [[sum(t[e]*C[i][e]*C[j][e] for e in active[i]) for j in range(L)] for i in range(L)]
    U = det(G)
    adj = [[G[1][1],-G[0][1]],[-G[1][0],G[0][0]]] if L==2 else [[1]]
    # If a loop column vanishes the differential form is zero.
    for group,rows in ((A,C[:b]),(B,C[b:])):
        if rows and any(not any(row[j] for row in rows) for j in group):
            return None
    source = [[sum(P[j][a] for j,v in enumerate(legs) if v==i) for a in range(3)] for i in range(len(incidence))]
    for tree in combinations(range(n),len(incidence)):
        D = fmpz_mat([[r[j] for j in tree] for r in incidence])
        if D.det():
            break
    y0 = [[0,0,0] for e in edges]
    F = D.solve(fmpz_mat(source)).tolist()
    for e,row in zip(tree,F):
        y0[e] = list(map(int,row))
    Y = [[x*U for x in row] for row in y0]
    for a in range(3):
        drop = [sum(C[i][e]*t[e]*y0[e][a] for e in active[i]) for i in range(L)]
        solution = [dot(row,drop) for row in adj]
        for j in range(n):
            Y[j][a]-=sum(C[i][j]*solution[i] for i in range(L))
        require(all(sum(C[i][e]*t[e]*Y[e][a] for e in active[i])==0 for i in range(L)),'face voltage')
        require(all(dot(row,[y[a] for y in Y])==source[i][a]*U for i,row in enumerate(incidence)),'face balance')
    psi = [[C[i][e]*Y[e][a] if e in active[i] else 0 for e in A[:-1]+B[:-1]]
           for i in range(L) for a in range(3)]
    coeff = det(psi)
    if not coeff:
        return None
    coeff *= orientation(edges,A,B,legs,C,b)
    radial = (t[A[-1]] if b else 1)*(t[B[-1]] if L>b else 1)
    require(not coeff%radial,'two projective cofactors')
    return Y,C,U,coeff//radial,t

BASIS = tuple(tuple(int(i==j) for j in range(3)) for i in range(3))


def pairing(y):
    F = [[det((a,b,y)) for b in BASIS] for a in BASIS]
    require(all(not dot(row,y) for row in F) and all(not dot(col,y) for col in zip(*F)),'transversality')
    return F


def pentagon(Y,U,corrected):
    # Off the transverse locus one can either keep the ordered correction
    # or use its negative with the two internal vectors exchanged.
    def loop(exchange):
        M = [list(v) for v in BASIS]
        for i in range(5):
            u = DIRECTIONS[i]
            matrices = []
            for a in BASIS:
                row = []
                for b in BASIS:
                    if i not in corrected:
                        value = det((u,a,b))
                    elif i in exchange:
                        value = dot(u,Y[i])*dot(b,Y[i-1])*dot(a,P[i])
                    else:
                        value = -dot(u,Y[i-1])*dot(a,Y[i])*dot(b,P[i])
                    row.append(value)
                matrices.append(row)
            for H in (matrices,pairing(Y[i])):
                M = [[dot(row,col) for col in zip(*H)] for row in M]
        return sum(M[j][j] for j in range(3))
    standard = loop(())
    for i in corrected:
        require(standard==loop((i,)),'off-transverse extension',corrected,i)
    return standard,5+2*len(corrected)


def bridge(Y,U,corrected):
    def sums(i):
        return tuple(-x-y for x,y in zip(Y[(i-1)%4],Y[i]))
    disks = prod(dot(DIRECTIONS[j-1],sums(j)) for j in range(1,4))
    u,v = DIRECTIONS[-2:]
    sphere = [dot(u,P[4])*dot(v,Y[4])*dot(b,P[3]) if corrected else det((u,v,b)) for b in BASIS]
    return disks*det((sums(0),sphere,Y[4])),5+int(bool(corrected))


def theta(Y,U,corrected):
    a = [x-y for x,y in zip(Y[0],Y[2])]
    b = [x-y for x,y in zip(Y[3],Y[1])]
    c = [-x-U*y for x,y in zip(Y[5],P[2])]
    d = [x-U*y for x,y in zip(Y[6],P[4])]
    return det((a,c,Y[4]))*det((d,b,Y[7])),6


def integrate(prepared,A,B,b,insertion,corrected):
    Y,C,U,top,t = prepared
    L = len(C)
    extra,q = insertion(Y,U,corrected)
    if not extra:
        return Q(),0,0
    q += 3+3*L
    value = top
    while q and not value%U:
        value//=U
        q-=1
    value *= extra
    while q and not value%U:
        value//=U
        q-=1
    paths = None
    if b==L or b==0:
        active = A if b else B
        if L==2:
            groups = {}
            for e in active:
                column = tuple(row[e] for row in C)
                groups.setdefault(min(column,tuple(-x for x in column)),[]).append(e)
            paths = list(groups.values())
            require(len(paths)==3 and U==sum(sum(t[e] for e in p)*sum(t[e] for e in r)
                                            for p,r in combinations(paths,2)), 'theta')
    result = Q()
    for indices,coefficient in value.terms():
        a = tuple(int(v)+1 for v in indices)
        weight = Q(int(coefficient)*prod(factorial(x-1) for x in a))
        if paths:
            lengths = [sum(a[j] for j in h) for h in paths]
            require(max(lengths)<q and sum(lengths)==2*q,'theta convergence',lengths,q)
            weight *= Q(prod(factorial(q-x-1) for x in lengths),
                        factorial(q-1)*prod(factorial(x-1) for x in lengths))
        else:
            for group in (A,B):
                total = sum(a[j] for j in group)
                require(total==(q if len(group)>1 else 1),'simplex',total,q,A,B)
                weight /= factorial(total-1)
        result += weight
    return result,q,len(value)


def open_spoke(Y,U,corrected):
    factors = [dot(DIRECTIONS[i-1],[-a-b for a,b in zip(Y[i-1],Y[i])]) for i in (1,2)]
    return prod(factors),2


def closed_spoke(Y,U,corrected):
    factors = [dot(DIRECTIONS[i-1],[-a-b for a,b in zip(Y[i-1],Y[i])]) for i in (1,2,3)]
    derivative = [-a-b for a,b in zip(Y[3],Y[0])]
    external = [b-a for a,b in zip(P[3],P[4])]
    return prod(factors)*det((derivative,external,Y[4])),5


def long_spoke(Y,U,corrected):
    derivative = [-a-b for a,b in zip(Y[1],Y[2])]
    external = [b-a for a,b in zip(P[3],P[4])]
    return det((derivative,external,Y[7])),2

def examples():
    for size in range(6):
        for corrected in combinations(range(5),size):
            yield PENTAGON,(0,1,2,3,4),pentagon,corrected,tuple(range(5)),tuple(range(5))
    for corrected in ((),(4,)):
        yield BRIDGE,(1,2,3,4,4),bridge,corrected,(4,),tuple(range(5))
    yield BRIDGE,(1,2,3,4,4),open_spoke,(),(),(0,1)
    yield BRIDGE,(1,2,3,4,4),closed_spoke,(),(4,),(0,1,2)
    yield THETA,(2,3,4,5,6),theta,(),(4,7),()
    yield LONG,(2,3,4,6,6),long_spoke,(),(7,),()


def shift(edges,legs,A,B,b,closed,external,corrected):
    inside = {i for e in A for i in edges[e]}
    outside = {i for e in B for i in edges[e]}-inside
    h = (len(B)-1)//3
    d = v = a = 0
    for i in outside:
        slots = sum(i in edges[e] for e in closed)+sum(legs[j]==i for j in external)
        require(slots in (0,1,3),'vertex type')
        v += slots==3
        d += slots==1
        a += slots==0
    t = len(set(corrected)&outside)
    j = sum(legs[e] in outside for e in external)
    s = sum(len(set(edges[e])&inside)==1 for e in closed)
    q = len(set(B)-set(closed))-a+v+t
    require(q==h+Q(d+v+j-s,2)+t and q>=0 and s<=h+1, 'outer order',q,h,d,v,s)
    if not q:
        require(not h and not t and not j and (a,d,s) in ((1,0,0),(0,1,1)),'leading operation')
    return q,s


def leading_response():
    """Spanning check at fixed total momentum, including the zero case."""
    for k in (*P,(0,0,0)):
        D = [[det((x,b,k)) for b in BASIS] for x in BASIS]
        require(fmpz_mat(D).rank()==(2 if any(k) else 0),'closed response rank')
        require(all(not dot(r,k) for r in D), 'response divergence')


def run():
    require(not any(map(sum,zip(*P))) and all(not dot(u,v) for u,v in zip(P,DIRECTIONS)), 'input')
    leading_response()
    archive = []
    counts = Counter()
    for edges,legs,f,corrected,closed,external in examples():
        terms = []
        for A,B,b in faces(edges):
            payload = prepare(edges,A,B,b,legs)
            if payload is None:
                continue
            value,q,count = integrate(payload,A,B,b,f,corrected)
            degree,s = shift(edges,legs,A,B,b,closed,external,corrected)
            terms.append(dict(edges=A,inside_loops=b,outside_loops=(len(B)-1)//3,
                              closed_spokes=s,added_order=degree,pole=q,terms=count,value=str(value)))
            counts['faces']+=1
            counts['nonzero']+=bool(value)
            counts['two_spokes']+=s==2
            counts['leading']+=degree==0
            counts['transverse_extensions']+=len(corrected) if f==pentagon else 0
        require(not sum(Q(row['value']) for row in terms),'signed boundary',f.__name__,terms)
        require(len(terms)==(5 if edges in (PENTAGON,THETA) else 2),'face count')
        archive.append(dict(graph=f.__name__,corrections=corrected,faces=terms))
    return dict(momenta=P,transverse=DIRECTIONS,counts=counts,examples=archive)


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    target = Path(__file__).with_suffix('.json')
    result = run()
    print(len(result['examples']),result['counts'])
    text = json.dumps(result,indent=2,sort_keys=True)+'\n'
    if args.write:
        target.write_text(text)
    else:
        require(json.loads(text)==json.loads(target.read_text()),'Stokes receipt')
