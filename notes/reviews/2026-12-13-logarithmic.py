"""Check the complete central logarithmic sample with integer Laplacian minors."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from math import comb, gcd, isqrt, prod
from pathlib import Path
import argparse
import importlib
import json
import sys

from flint import fmpz, fmpz_mat as Mat

pfaffian = importlib.import_module('2026-12-13-towers').pfaffian
BASE = Path(__file__).resolve().parents[2]/'explore/five-d-cs-costello/order-six'
graphs = json.loads((BASE/'census/graphs_10.json').read_text())
reference = json.loads((BASE/'logarithmic/sample.json').read_text())
MOMENTA = ((1,0),(0,1),(1,1),(-2,-2))
RANKS = (0,2,4,6)


def integers(i):
    edges = [(u,v) for p in graphs[i]['chains'] for u,v in zip(p,p[1:])]
    B = Mat([[int(v==u)-int(v==w) for u,w in edges] for v in range(13)])
    Z,r = B.nullspace()
    assert r==6
    C = Mat([[Z[k,j] for k in range(19)] for j in range(6)])
    M,L = C*C.transpose(),B*B.transpose()
    U = int(L.det())
    D = Mat(B.tolist()+C.tolist()).det()
    assert not B*C.transpose() and 0<U==M.det()==abs(D)
    if D<0:
        for e in range(19):
            C[0,e]=-C[0,e]
    M = C*C.transpose()
    K = (U*M.inv()).numer_denom()
    assert K[1]==1
    # Full grounded transfer times the spanning-tree count.
    Y,s = (U*B.transpose()*L.inv()).numer_denom()
    assert s==1 and not C*Y and B*Y==L*L.inv()*U
    Y = [[int(x) for x in row[-3:]] for row in Y.tolist()]
    # Take the slice t_0=1. This differs from the last-coordinate slice
    # by an even number of column moves.
    basis = Mat([r[1:] for r in C.tolist()])
    co = basis.tolist()

    def evaluate(order):
        assert sorted(order)==[0,1,2,3]
        x,y,z = (MOMENTA[a] for a in order[:3])
        currents = [[p*a+q*b+r*c for p,q,r in Y[1:]] for a,b,c in zip(x,y,z)]
        H = Mat([[v*w for v,w in zip(c,h)] for h in currents for c in co])
        R,b,rank = H.rref()
        if rank<12:
            return Q(0)
        vectors = R.tolist()
        pivots = [next(j for j,v in enumerate(row) if v) for row in vectors]
        assert all(vectors[j][i]==b for j,i in enumerate(pivots))
        free = [j for j in range(18) if j not in pivots]
        scale = 1
        T = []
        for j in free:
            col = [int(row[j]) for row in vectors]
            d = gcd(int(b),*col)
            t = [0]*18
            t[j] = int(b)//d
            for pivot,value in zip(pivots,col):
                t[pivot]=-value//d
            scale*=t[j]
            T.append(t)
        assert not H*Mat(T).transpose()
        volume = int(Mat([[row[j] for j in pivots] for row in H.tolist()]).det())
        if sum(pivots)%2:
            volume=-volume
        wedge = pfaffian(basis,K[0],T)
        assert (volume*wedge)%scale==0
        return Q(-(volume*wedge//scale),8*U**17)
    return U,evaluate


def placements(stream):
    data = stream.read_bytes()
    assert sha256(data).hexdigest()==reference['source_sha256']
    inputs = defaultdict(dict)
    for line in data.splitlines():
        i,p,items = json.loads(line)
        assert tuple(p) not in inputs[i]
        inputs[i][tuple(p)]=dict((j,Q(v)) for j,v in items)
    sys.path.insert(0,str(BASE/'six-core'))
    from assembly import representatives
    extra = [(i,p,row) for (i,p),row in representatives()[0].items() if i>=55]
    assert len(extra)==8 and set(i for i,p,row in extra)=={59,286,383}
    assert not {59,286,383}.intersection(inputs)
    for i,p,row in extra:
        inputs[i][p]=row
    return inputs


@cache
def split(U):
    factors = fmpz(U).factor()
    a = int(prod(p**(e//2) for p,e in factors))
    d = int(prod(p for p,e in factors if e%2))
    assert a*a*d==U
    return a,d


def central(stream):
    digest = sha256()
    counts,weights = Counter(),Counter()
    totals = defaultdict(Counter)
    trees = Counter()
    inputs = placements(stream)
    for position,i in enumerate(sorted(inputs)):
        U,solve = integers(i)
        trees[U]+=1
        scale,d = split(U)
        for p,row in inputs[i].items():
            value = solve(p)
            label = str(i)+'-'+''.join(map(str,p))
            digest.update(f'{label} {U} {value}\n'.encode())
            counts['placements']+=1
            counts['nonzero']+=bool(value)
            for k,w in row.items():
                counts['coefficients']+=1
                weights[k]+=abs(w)
                totals[d][k]+=w*value/scale
        if position%500==0:
            print(position,counts['placements'],file=sys.stderr,flush=True)
    radicals = [[d,*map(str,(row[k] for k in RANKS))] for d,row in sorted(totals.items()) if any(row.values())]
    assert digest.hexdigest()==reference['raw_sha256']
    assert radicals==reference['radicals'] and counts==reference['counts']
    assert [str(weights[k]) for k in RANKS]==reference['mass']
    assert len(inputs)==reference['graphs']==4024
    return dict(graphs=len(inputs),counts=counts,raw_sha256=digest.hexdigest(),
                distinct_tree_counts=len(trees),tree_range=[min(trees),max(trees)],
                radicals=len(radicals),mass=reference['mass'])

def tail(n,mass):
    # Sum the second finite difference of j^19 with ordinary power moments.
    # Let G_l = sum m^l q^m, q=n/(n+1).
    moments = [n+1]
    for k in range(1,18):
        moments.append(n*sum(comb(k,a)*v for a,v in enumerate(moments)))
    start = 2*n*n-1
    g = sum(2*comb(19,k)*sum(comb(k,a)*start**(k-a)*moments[a]
                           for a in range(k+1)) for k in range(1,18,2))
    q = Q(1,4**n)
    chamber_mass = Q(prod(range(1,20))*2**18,prod((1,2,3)*6))
    real = Q(15*comb(12,6)*2**12,8)
    alias = real*Q(8,7)**90*chamber_mass*((1+q)**18-(1-q)**18)/(1-q)**18
    omitted = real*Q(2,n)**18*2*q*g
    return (alias+omitted)*mass/(64*27)


def geometric(series):
    # Independent interval sums. Every interval argument is increasing.
    def atan(b):
        v = sum(Q((-1)**k,(2*k+1)*b**(2*k+1)) for k in range(series))
        return v,v+Q(1,(2*series+1)*b**(2*series+1))
    def atanh(b):
        v = sum(Q(1,(2*k+1)*b**(2*k+1)) for k in range(series))
        return v,v+Q(1,(2*series+1)*b**(2*series+1))/(1-Q(1,b*b))
    assert not series%2
    pi = tuple(4*(a+b) for a,b in zip(atan(2),atan(3)))
    h = tuple(4*(a+b) for a,b in zip(atanh(5),atanh(7)))
    return pi,h


@cache
def interval_radical(j):
    # Sum x*sqrt(d)/d. Round inwards on neither side.
    scale = 2**240
    lo=hi=0
    for d,*terms in reference['radicals']:
        x = Q(terms[j])
        m = isqrt(d*scale**2)
        a,b = sorted((m*x/d,(m+1)*x/d))
        lo += a//1
        hi -= (-b)//1
    return Q(lo,scale),Q(hi,scale)


def intervals():
    meta = json.loads((BASE/'links/repeated.json').read_text())
    target = json.loads((BASE/'logarithmic/grid.json').read_text())
    assert reference['source_sha256']==meta['remaining_sha256']
    pi,h = geometric(110)
    mass = list(map(Q,reference['mass']))
    power = target['scaled_by']
    def bounds(a,b):
        return [a*power//1,-((-b)*power//1)]
    rows = {}
    for j,k in enumerate(RANKS):
        coeff = list(map(Q,meta['finite_channels'][str(k)]))
        finite = [sum(fn(c*x**(2*i) for x in pi) for i,c in enumerate(coeff))
                  for fn in (min,max)]
        sample = [fn(v*y**18/(64*x**3) for x in pi for y in h for v in interval_radical(j))
                  for fn in (min,max)]
        # Both analytic endpoints strictly exceed the geometric bound in magnitude.
        assert tail(1,mass[j])*Q(27,64)>mass[j]+max(map(abs,sample))
        row = dict(finite=bounds(*finite),sampled_residual=bounds(*sample),
                   full=bounds(finite[0]-mass[j],finite[1]+mass[j]))
        assert row==target['unit_sample'][str(k)],(row,k)
        rows[str(k)]=row
    found = {}
    n = 1
    for bit in (0,16,64,128):
        while tail(n,max(mass))*2**bit>1:
            n+=1
        size = 2*n*n-1
        row = dict(n=n,nodes=size**19-(size-1)**19,radius=size-1)
        assert row==target['analytic_errors_below_inverse_powers_of_two'][str(bit)]
        found[str(bit)] = row
    return dict(scale=power,unit_sample=rows,thresholds=found)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stream',type=Path)
    args = parser.parse_args()
    print(json.dumps(dict(central=central(args.stream),bounds=intervals()),sort_keys=True,indent=2))
