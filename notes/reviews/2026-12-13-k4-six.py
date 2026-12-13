"""Review the twelve original B2 tetrahedral bare kernels before rank assembly."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations
from math import factorial, prod
from pathlib import Path
import json
import sys

from flint import fmpz_mat, fmpq_mat, fmpq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FOLDER = ROOT / 'explore/five-d-cs-costello/order-six/k4'
sys.path.insert(0, str(FOLDER))
sys.path.insert(0, str(ROOT / 'explore/circuit-general/cores'))
from base import build
from odd_three_point import tetrahedron

GRAPHS = json.loads((FOLDER.parent/'census/graphs_10.json').read_text())
P = ((1,0),(0,1),(1,1),(-2,-2))
SOURCES = (
    ((2,-1),(3,2),(1,-4),(-6,3)),
    ((1,2),(2,-3),(-2,5),(-1,-4)),
    ((2,5),(-3,1),(4,2),(-3,-8)),
    (P[0],P[2],P[1],P[3]),
)


def require(condition, *message):
    if not condition:
        raise ArithmeticError(message)


def census():
    """Two opposite series reduction orders on the full labelled 14-vertex graph."""
    def terminal(graph,choose):
        neighbors = {v:set() for v in range(14)}
        for path in graph['chains']:
            for i,j in zip(path,path[1:]):
                neighbors[i].add(j)
                neighbors[j].add(i)
        while len(neighbors)>2:
            require(all(len(row)>=2 for row in neighbors.values()), 'pendant edge')
            eligible = [v for v,row in neighbors.items() if len(row)==2]
            if not eligible:
                break
            v = choose(eligible)
            a,b = neighbors.pop(v)
            neighbors[a].remove(v)
            neighbors[b].remove(v)
            neighbors[a].add(b)
            neighbors[b].add(a)
        n = len(neighbors)
        require(all(len(row)==(1 if n==2 else 3) for row in neighbors.values()), 'noncubic core')
        return n

    low = [terminal(g,min) for g in GRAPHS]
    high = [terminal(g,max) for g in GRAPHS]
    require(low==high and len(low)==4420, 'terminal count')
    ids = [i for i,n in enumerate(low) if n==4]
    require(ids==list(range(3,11))+list(range(55,59)), 'tetrahedra')
    return dict(terminal_sizes=Counter(low), tetrahedra=ids)


def chart_graph(index):
    """Cotrees and their complementary incidence signs, in original edge order."""
    paths = GRAPHS[index]['chains']
    edges = [e for path in paths for e in zip(path, path[1:])]
    V = range(13)
    B = fmpz_mat([[int(i==v)-int(j==v) for v in V] for i,j in edges])
    Z,n = fmpz_mat(B.tolist()[::-1]).transpose().nullspace()
    C = fmpz_mat([[Z[18-e,k] for e in range(19)] for k in range(n)])
    require(n==6 and not C*B and (C*C.transpose()).det() == (B.transpose()*B).det(), 'cycles')
    rows,cols = B.tolist(), C.transpose().tolist()
    choices = []
    for S in combinations(range(19),6):
        if not fmpz_mat([cols[e] for e in S]).det():
            continue
        T = tuple(e for e in range(19) if e not in S)
        sign = int(fmpz_mat([rows[e] for e in T]).det())
        require(abs(sign)==1, 'incidence tree')
        choices.append((S,T,sign))
    require(len(choices) == (B.transpose()*B).det(), 'spanning tree count')
    return edges,B,C,choices


def original_density(data, tau, sources):
    """All original 19 differentials. Use the sum of times for the projective section."""
    edges,B,C,choices = data
    W = fmpq_mat(19,19)
    for i,t in enumerate(tau):
        W[i,i] = fmpq(t.denominator,t.numerator)
    L = B.transpose()*W*B
    U = Q(str(L.det()))*prod(tau)
    F = W*B*L.inv()
    K,den_k = (W-F*B.transpose()*W).numer_denom()
    Y,den_y = (F*fmpz_mat([[0,0]]*10+[list(s) for s in sources[:3]])).numer_denom()
    psi = [[1]+[C[j,e]*Y[e,a] for a in range(2) for j in range(6)] for e in range(19)]

    @cache
    def match(S):
        if not S:
            return 1
        return sum(K[S[0],x]*match(S[1:i]+S[i+1:]) for i,x in enumerate(S) if i)

    total = 0
    nonzero = 0
    for S,T,sign in choices:
        det = fmpz_mat([psi[e] for e in T]).det()
        if det:
            nonzero += 1
            total += sign*det*match(S)
    value = Q(-int(total),8*int(den_y)**12*int(den_k)**3)/(sum(tau)*U**2)
    return value,U,nonzero


class Tangent:
    """Rational value with all nineteen derivatives for the inverse chart."""
    def __init__(self, value, deriv):
        self.x,self.dx = value,deriv

    def __add__(self, other):
        return Tangent(self.x+other.x,[a+b for a,b in zip(self.dx,other.dx)])

    def __mul__(self, other):
        return Tangent(self.x*other.x,[a*other.x+b*self.x for a,b in zip(self.dx,other.dx)])

    def __truediv__(self, other):
        q = self.x/other.x
        return Tangent(q,[(a-b*q)/other.x for a,b in zip(self.dx,other.dx)])


def inverse_chart(index, edges, tau):
    """Start with original resistances and solve for the reduction parameters."""
    spans = {}
    tails = {}
    for j,e in enumerate(edges):
        spans[frozenset(e)] = Tangent(tau[j], [Q(k==j) for k in range(19)])
    paths = {}
    for path in GRAPHS[index]['chains']:
        lengths = [spans[frozenset(e)] for e in zip(path,path[1:])]
        total = sum(lengths[1:],lengths[0])
        for i,v in enumerate(path[1:-1],1):
            tails[v] = sum(lengths[i+1:],lengths[i])/total
        paths.setdefault(frozenset((path[0],path[-1])), []).append(total)
    def single(a,b):
        r, = paths.pop(frozenset((a,b)))
        return r

    def arm(layers):
        triples = []
        for i,(a,b,c,d) in enumerate(layers):
            left,right = single(a,b),single(c,d)
            if i:
                direct = single(b,c)
            else:
                direct,nested = paths.pop(frozenset((b,c)))
            u = nested/(direct+nested)
            middle = direct*u
            nested = left+middle+right
            triples.insert(0,(middle/nested,right/nested,u))
        paths[frozenset((a,d))] = [nested]
        return sum(triples,())

    layers = [(8,0,9,1),(2,8,1,7)]
    if index<55:
        triples = arm(layers+[(6,2,7,3)])
        vertices = (3,4,5,6)
    else:
        triples = arm(layers)+arm([(6,3,4,5)])
        vertices = (2,5,6,7)
    output = tuple(single(i,j) for i,j in combinations(vertices,2))+triples+tuple(tails[v] for v in range(10,14))
    require(not paths and len(output)==19 and output[5].x==1, 'inverse chart')
    jac = fmpq_mat([[fmpq(t.numerator,t.denominator) for t in var.dx] for var in output]).det()
    return tuple(var.x for var in output), Q(str(jac))


def frame(sources):
    p,b,j,k = sources
    require(tuple(map(sum,zip(p,b,j,k))) == (0,0), 'unbalanced')
    def cross(a,b):
        return a[0]*b[1]-a[1]*b[0]
    det = cross(p,b)
    c = cross(j,(p[0]+b[0],p[1]+b[1]))
    d = cross(p,j)
    return det,c,d


def layout(index):
    chains = GRAPHS[index]['chains']
    return tuple(not any(a in h and b in h for h in chains) for a,b in [(10,11),(12,13)])


def terms(index):
    top,D,U,degree = build(index)
    require(len(D)==1 and D.coeffs()[0]==1 and len(U)==16, 'frame')
    divisor, = D.monoms()
    return [(tuple(int(a)-int(b) for a,b in zip(m,divisor)),int(n)) for m,n in top.terms()],Q(2*degree+1,2)


def core(data, index, seed):
    edges = data[0]
    pair = (5,6) if index<55 else (6,7)
    tree, = [h for h in GRAPHS[index]['chains'] if (h[0],h[-1])==pair]
    lengths = [((19*seed+17)*j+11*seed+3)%31+1 for j in range(19)]
    # Probe both tail orderings whenever the two tails are on distinct paths.
    for a,b in ((10,11),(12,13)):
        if any(a in path and b in path for path in GRAPHS[index]['chains']):
            continue
        for v in (a,b):
            j = next(j for j,e in enumerate(edges) if e[1]==v)
            if lengths[j]==lengths[j+1]:
                lengths[j+1]+=1
            if (lengths[j]<lengths[j+1]) != ((v+(seed >> ((a-10)//2)))%2==0):
                lengths[j],lengths[j+1] = lengths[j+1],lengths[j]
    den = sum(lengths[edges.index(e)] for e in zip(tree,tree[1:]))
    tau = tuple(Q(l,den) for l in lengths)
    variables,jac = inverse_chart(index,edges,tau)
    return tau,variables,jac


def chart_value(index, variables, sources, rows, q):
    T = variables[:6]
    det,w,j = frame(sources)
    c,d = Q(w,det),Q(j,det)
    scale = Q(det**6,8)
    metric = 1
    offsets = []
    arms = [(0,3)] if index<55 else [(0,2),(2,1)]
    for n,(first,k) in enumerate(arms):
        m,b = variables[15+2*n:17+2*n]
        head = 1 if not n else c
        tail = b if not n else d*(m-b)-b
        A = head*(m-b)
        scale *= A**k*head
        xprod = lead = 1
        S = 0
        for i in range(k):
            h = 6+3*(first+i)
            x,s,u = variables[h:h+3]
            S += s*xprod
            xprod *= x
            metric *= T[n+2]*xprod/(lead*u*(1-u))
            scale *= T[n+2]*x**k*u/(1-u)
            lead *= 1-u
        if layout(index)[n]:
            scale *= -(1-u)/u
        offsets.extend((A*xprod,tail*xprod+(-S if n else S)))
    if index<55:
        offsets.extend(variables[-2:])
    tt = T+tuple(offsets)+(c,d)
    U = sum(prod(T[j] for j in range(6) if j not in tree)
            for tree in combinations(range(6),3)
            if len({v for j in tree for v in tuple(combinations(range(4),2))[j]})==4)
    @cache
    def power(i,a):
        return tt[i]**a
    numer = sum(a*prod(power(i,e) for i,e in enumerate(m) if e) for m,a in rows)
    return scale*numer/U**int(q-Q(1,2)), U*metric


def charts(index,rows,q):
    data = chart_graph(index)
    records = []
    for seed,sources in enumerate(SOURCES):
        tau,variables,jac = core(data,index,seed)
        # The radial column moves from the sixth slot to the first.
        positive_chart = index in (5,7,8,10,55,58)
        require((jac<0)==positive_chart, 'orientation',index,seed)
        require(all(a!=b for a,b in (variables[15:17],variables[17:19])), 'equal tails')
        original,U,n = original_density(data,tau,sources)
        c,det = chart_value(index,variables,sources,rows,q)
        require(original != 0 and U==det and original==abs(jac)*c, 'density',index,seed,original,abs(jac)*c,U,det)
        records.append(dict(
            edge_times=list(map(str,tau)), signed_inverse_jacobian=str(jac), nonzero_minors=n,
            ordered_tails=[variables[15]>variables[16],variables[17]>variables[18]],
            raw_numerator=str(original), chart_numerator=str(c), determinant=str(U)))
    for n,square in enumerate(layout(index)):
        require({t['ordered_tails'][n] for t in records}==({True,False} if square else {True}), 'tail order')
    zeros = []
    for label in ('0123','2301'):
        value,U,_ = original_density(data,tau,tuple(P[int(j)] for j in label))
        require(value==0 and U==det, 'expected zero', index, label)
        zeros.append(label)
    return dict(trees=len(data[-1]), samples=records, vanishing_at_last_chart=zeros)


def gamma(t):
    """Return rational coefficient and power of sqrt(pi)."""
    t = Q(t)
    require(t.denominator<=2 and t>0, 'gamma', t)
    if t.denominator==1:
        return Q(factorial(t.numerator-1)),0
    n = int(t)
    return Q(factorial(2*n),4**n*factorial(n)),1


def simplex(*args):
    """Dirichlet integral in rational coefficient, sqrt(pi) exponent form."""
    factors = list(map(gamma,args))
    den,h = gamma(sum(args))
    return prod(a for a,b in factors)/den,sum(b for a,b in factors)-h


def compositions(n,k):
    if k==1:
        yield (n,)
    else:
        for i in range(n+1):
            for rest in compositions(n-i,k-1):
                yield (i,*rest)


def tails(a,b,square):
    """Integral of (m−n)^a n^b by the two signs of m−n, including a=0."""
    require(a>=0 and b>=0, 'tail convergence')
    ordered = simplex(a+1,b+1,1)[0]
    if square:
        ordered += Q((-1)**a,(a+1)*(a+b+2))
    return ordered


@cache
def integrate_arm(k,p,h,square):
    """Multinomial expansion in all k leads and the one or two tail terms at once."""
    scale = Q(1)
    radical = 0
    for i in range(k):
        swap = int(square and i==k-1)
        weight,z = simplex(Q(5,2)-swap,Q(k-i,2)+swap)
        radical += z
        scale *= (-1)**swap*weight
    out = Counter()
    for powers in compositions(h,k+1+int(k==1)):
        s = powers[:k]
        n = powers[k]
        extra = powers[-1] if k==1 else 0
        coef = factorial(h)//prod(map(factorial,powers))
        weight = scale*coef*tails(k+p+extra,n,square)
        if k==1:
            weight *= (-1)**(s[0]+n)
        for i,b in enumerate(s):
            degree = p+sum(powers[i+1:])+Q(k+i,2)
            x,r = simplex(degree+1,b+1,1)
            require(r==0, 'lead gamma')
            weight *= x
        out[extra]+=weight
    return tuple(out.items()),radical


@cache
def position(a,q):
    require(sum(a)==3*q and min(a)>0 and max(a)<q, 'core edges', a,q)
    edges = tuple(combinations(range(4),2))
    require(all(sum(a[i] for i,e in enumerate(edges) if j not in e)>q for j in range(4)),
            'triangle convergence', a)
    return tetrahedron(a[:3],(a[3],a[5],a[4]),q)


def integrate_kernel(index,rows,q):
    double = index>=55
    k = 2 if double else 3
    square,other = layout(index)
    grouped = Counter()
    vectors = set()
    for indices,value in rows:
        t = tuple(m+1+(Q(k,2) if j==2 else Q(3-k,2) if j==3 else 0) for j,m in enumerate(indices[:6]))
        p,h,b,f,u,v = indices[6:]
        ((_,lead),),radical = integrate_arm(k,p,h,square)
        if double:
            # The second charge bracket is −c. Its minus sign cancels the reversed local orientation.
            u += 2+b
            second,deg = integrate_arm(1,b,f,other)
            radical += deg
        else:
            second = ((0,Q(1,(f+1)*((b+1) if other else (b+f+2)))),)
        require(radical==4, 'expected pi squared')
        vectors.add(t)
        for j,weight in second:
            require(0<=u and 0<=v+j and u+v+j<=6, 'polynomial extension')
            grouped[t,u,v+j]+=value*lead*weight/8

    # Evaluate every vector once, even when all its simplex weights cancel.
    periods = {t:position(t,q) for t in vectors}
    polynomial = {}
    for (t,u,v),c in sorted(grouped.items()):
        for j,z in enumerate(periods[t]):
            polynomial.setdefault((u,v),[Q(0),Q(0)])[j]+=z*c
    polynomial = {p:tuple(a) for p,a in polynomial.items() if any(a)}
    return polynomial,len(vectors)


def sign(a,b):
    # Machin formula with the alternating remainder after 20 terms.
    def interval(t):
        v = sum(Q((-1)**j,(2*j+1)*t**(2*j+1)) for j in range(20))
        return v,v+Q(1,41*t**41)
    s,t = interval(5)
    u,v = interval(239)
    lo,hi = (16*s-4*v)**2,(16*t-4*u)**2
    if not a and not b:
        return 0
    require((a+b*lo)*(a+b*hi)>0, 'pi interval')
    return 1 if a+b*lo>0 else -1


def check(index,rows,q,expected):
    raw = charts(index,rows,q)
    poly,n = integrate_kernel(index,rows,q)
    require(all(u+v<=4 for u,v in poly), 'degenerate frame')
    coefficients = [[u,v,str(a),str(b)] for (u,v),(a,b) in sorted(poly.items())]
    require(expected['polynomial']==coefficients, 'position result',index,coefficients)
    require((str(q),len(rows),n)==(expected['pole'],expected['terms'],expected['tetrahedral_powers']),
            'scalar counts',index)
    signs = {-1:[],0:[],1:[]}
    for perm in permutations(range(4)):
        det,c,d = frame(tuple(P[i] for i in perm))
        label = ''.join(map(str,perm))
        value = tuple(sum(det**(6-u-v)*c**u*d**v*pair[j] for (u,v),pair in poly.items()) for j in range(2))
        require(list(map(str,value))==expected['values'][label], 'assignment',index,label)
        signs[sign(*value)].append(label)
    require(len(signs[0])==8, 'assignment count')
    return dict(pole=str(q), terms=len(rows), tetrahedral_powers=n, polynomial=coefficients,
                positive=signs[1], negative=signs[-1], zero=signs[0], **raw)


def run():
    expected = json.loads((FOLDER/'kernels.json').read_text())
    values = {}
    for index in (3,4,5,6,55):
        rows,q = terms(index)
        for i in ([index,index+4] if index<55 else [55,56,57,58]):
            values[str(i)] = check(i,rows,q,expected[str(i)])
            print(i,q,len(rows),values[str(i)]['tetrahedral_powers'],flush=True)
    require(set(expected)==set(values), 'graphs')
    return dict(census=census(), sources=SOURCES, determining_inputs=P, graphs=values,
                distinct_position_integrals=position.cache_info().currsize)


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    target = Path(__file__).with_suffix('.json')
    text = json.dumps(run(),sort_keys=True,indent=2)+'\n'
    if args.write:
        target.write_text(text)
    else:
        require(json.loads(text)==json.loads(target.read_text()), 'review receipt')
