"""Four-loop original graph period check, independent of all lifting maps."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import product
from math import comb,prod,factorial
from pathlib import Path
import gzip
import json
import sys
from flint import fmpz_mat, fmpz_mpoly_ctx

ROOT = Path(__file__).resolve().parents[2]
GENERAL = ROOT/'explore/circuit-general'
AREA = GENERAL/'high-four'
sys.path[:0] = [str(ROOT/'code'),str(AREA/'census'),str(GENERAL/'assembly')]
from htk.graph import Graph
from enumerate_four import census,require
from masks import masks
from periods import period


def systems(g,waves):
    D = len(waves[0])
    G = Graph(4*D-2,g['edges'])
    C = G.cycle_matrix()
    B = list(zip(*G.incidence()))
    extra = [[int(i==j) for i in range(G.ne)] for j in G.cotree()]
    A = fmpz_mat(B+extra)
    require(abs(A.det())==1 and fmpz_mat(B+C).det()>0,'Orientation')
    src = [(0,)*D]*(G.nv-len(waves))+waves
    require(not any(map(sum,zip(*src))),'Balance')
    rhs = fmpz_mat(src[:-1]+[(0,)*D]*4)
    flow = (A.inv()*rhs).numer_denom()
    require(flow[1]==1,'Integral flow')
    return G,C,flow[0].tolist(),rhs


def independent_minor(G,C,flow,chains):
    # The first N columns are constant. Augment them to a square basis.
    D = len(flow[0])
    cols = [tuple(int(a*b) for a in tuple(y)+c for b in c) for y,c in zip(flow,zip(*C))]
    z = fmpz_mat(cols)
    _,_,r = z.rref()
    require(r==G.ne,'Constant rank')
    for j in range(4*(D+4)-1,-1,-1):
        v = tuple(int(i==j) for i in range(4*(D+4)))
        if fmpz_mat(cols+[v]).rank()>len(cols):
            cols.append(v)
    J = fmpz_mat(cols).transpose()
    sign = -int(J.det())
    inverse,den = J.inv().numer_denom()
    rows = [[int(v) for v in row] for row in inverse.tolist()[G.ne:]]
    # suffix variables within each oriented chain
    ctx = fmpz_mpoly_ctx.get(tuple('u%d'%i for i in range(G.ne)))
    ts = list(ctx.gens())
    for chain in chains:
        for x,y in zip(chain,chain[1:]):
            ts[x] -= ts[y]
    cy = list(zip(*C))
    first = [list(y)+list(c) for y,c in zip(flow,cy)]
    ramp = [[sum(int(c[j]*w[a])*t for c,w,t in zip(cy,first,ts))
             for a in range(D+4)] for j in range(4)]
    matrix = []
    for row in rows:
        matrix.append([sum(row[a*4+i]*ramp[j][a] for a in range(D+4))
                       for i,j in list(product(range(4),repeat=2))[:-1]])
    return ctx,matrix,sign,int(den)**15


def chains_for(g):
    positions = {edge:i for i,edge in enumerate(g['edges'])}
    return [[positions[tuple(sorted((a,b)))] for a,b in zip(chain,chain[1:])] for chain in g['chains']]


def subset(ctx,matrix):
    # Build successive exterior products by rows, taking sparse rows first.
    rows = list(matrix)
    wedge = {0:ctx.constant(1)}
    sign = 1
    while rows:
        weights = [sum(len(v) for m,v in wedge.items() if (1<<i)&m==0) for i in range(15)]
        j = min(range(len(rows)),key=lambda j:sum(w*len(x) for w,x in zip(weights,rows[j])))
        if j%2: sign = -sign
        row = rows.pop(j)
        out = {}
        for i,x in enumerate(row):
            if not x:continue
            for m,p in wedge.items():
                if (1<<i)&m:continue
                dest = m | (1<<i)
                term = p*x
                if (m>>(i+1)).bit_count()%2:term = -term
                out[dest] = out.get(dest,0)+term
        wedge = {m:p for m,p in out.items() if p}
    return sign*wedge[(1<<15)-1]



def check_derivative(G,C,rhs,p,chains,seed):
    D=rhs.ncols()
    t=[1+(i*i+seed*i+7*seed)%31 for i in range(G.ne)]
    W=[[a*b for a,b in zip(row,t)] for row in C]
    K=fmpz_mat(list(zip(*G.incidence()))+W)
    U=(fmpz_mat(W)*fmpz_mat(C).transpose()).det()
    inv,den=K.inv().numer_denom()
    y=(inv*rhs).tolist()
    d=(inv*fmpz_mat([[0]*G.ne]*(G.nv-1)+C)).tolist()
    J=fmpz_mat([[-d[e][j]*y[j][i] for j in range(1,G.ne)] for i in range(D) for e in G.cotree()])
    exact=G.sigma()**D*J.det()*U**(D+4)
    z=t[:]
    for chain in chains:
        for j,e in enumerate(chain):
            z[e]=sum(t[b] for b in chain[j:])
    require(exact==p(*z)*t[0]*den**(8*D)!=0,'Original Jacobian')
    return str(p(*z))


@cache
def multinomial(exponents):
    # Expand the suffix powers back into monomials of the original edge times.
    n=len(exponents)
    result=0
    for indices in product(*(range(i,n) for i,b in enumerate(exponents) for _ in range(b))):
        result+=prod(factorial(indices.count(i)) for i in range(n))
    return len(exponents)+sum(exponents),result


def push(p,chains):
    acc=Counter()
    for b,c in p.terms():
        total=[]
        n=int(c)
        for chain in chains:
            a,w=multinomial(tuple(int(b[e]) for e in chain))
            total.append(a)
            n*=w
        acc[tuple(total)] += n
    return {a:Q(n,prod(factorial(x-1) for x in a)) for a,n in acc.items() if n}


@cache
def lookup(edges,a,q):
    require(sum(a)==4*q and max(a)<q,'Period powers')
    return period(edges,a,q)


def integrate(D,g,waves,d):
    G,C,flow,rhs=systems(g,waves)
    chains=chains_for(g)
    ctx,matrix,sign,den=independent_minor(G,C,flow,chains)
    # A column expansion keeps the tetrahedron intermediates smaller.
    if g['core']=='K4':
        matrix=list(zip(*matrix))
    top=sign*subset(ctx,matrix)
    p=top//den
    require(p*den==top and p.total_degree()==15,'Homogeneity')
    points=[check_derivative(G,C,rhs,p,chains,t) for t in (4,13)]
    weights=push(p,chains)
    edges=tuple((path[0],path[-1]) for path in g['chains'])
    total=Counter()
    for a,w in weights.items():
        for k,v in lookup(edges,a,D+4).items():
            total[k] += w*v
    require(set(total)<=set(('1','z3','z5')),'Label')
    val=[str(total[x]) for x in ('1','z3','z5')]
    print(D,g['index'],g['core'],d,val,flush=True)
    return dict(D=D,index=g['index'],seed_dimension=d,terminal=g['core'],terms=len(p),
                Jacobian=points,nweights=len(weights),value=val)



@cache
def interval(s,cut=64,rank=24):
    """Enclose the series tail by a rational finite difference with a bounded residual."""
    residual=Counter({s+j:comb(rank,j) for j in range(rank+1)})
    center = sum(Q(1,n**s) for n in range(1,cut))
    for j in range(s-1,rank+1):
        a=Q(residual[j+1],j)
        center += a/cut**j
        for k in range(1,rank+1):
            residual[j+k] -= a*(comb(rank,k)-comb(rank-j,k))
    require(all(not residual[i] for i in range(rank+2)),'Tail matching')
    radius=sum(abs(Q(x,cut**i)) for i,x in residual.items())*(1+Q(cut,rank+1))
    return center-radius,center+radius


def bounds(vals):
    a,b,c=map(Q,vals)
    lo=hi=a
    for s,x in [(3,b),(5,c)]:
        low,high=interval(s)
        lo+=min(x*low,x*high)
        hi+=max(x*low,x*high)
    if lo==hi==0:
        return 0,Q()
    require(lo>0 or hi<0,'Sign test')
    return (1 if lo>0 else -1),min(abs(lo),abs(hi))


def source_transfer(D,graphs,values):
    stats=Counter()
    margin=Q(1)
    for g in census(D):
        i=g['index']
        sk,waves,d=graphs[D,i]
        require(g['sk']==sk and len(waves)==len(g['bivalent']),'Graph assignment')
        require(all(len(x)==D and any(x) and min(x)*max(x)>=0 for x in waves),'Bivalent labels')
        require(not any(map(sum,zip(*waves))),'Source balance')
        A=sum(max(map(abs,row)) for row in waves)+8*(4*D-2-len(waves))
        require(A<=64,'Uniform source bound')
        sign,lower=bounds(values[D,i])
        stats[{0:'zero',1:'positive',-1:'negative'}[sign]]+=1
        if sign:
            margin=min(margin,lower)
            stats['covered_supports']+=sum(1 for _ in masks(g))
            for row in g['roots']:
                stats['degree_'+str(row['degree'])]+=1
                stats['covered_roots']+=1
    e=next(e for e in range(1,256) if margin>Q(1,2**e))
    require(e<=100 and margin>Q(62*128**20,2**256),'Perturbation')
    stats['strict_lower_power']=e
    return dict(sorted(stats.items()))


def archive(name):
    raw=gzip.decompress((AREA/'lifts'/name).read_bytes())
    return tuple(map(json.loads,raw.splitlines())),sha256(raw).hexdigest()


samples={4:(56,136,390,483,505,527,539,998,1106,1450),
         5:(137,553,728,2828,3289,3348,3600,3794,4077,4767,6857)}


def replay():
    frames,hf=archive('frames.jsonl.gz')
    results,hv=archive('values.jsonl.gz')
    graphs={(D,i):(sk,waves,sum(base)//4) for D,i,sk,base,_,_,_,waves in frames}
    values={(D,i):v for D,i,*v in results}
    require(len(frames)==len(graphs)==len(values)==len(results)==12403 and
            set(graphs)==set(values),'Coverage')
    coverage={str(D):source_transfer(D,graphs,values) for D in (4,5)}
    print(coverage,flush=True)
    rows=[]
    for D,indices in samples.items():
        from periods import _tables
        _tables.clear()
        for g in census(D):
            k=g['index']
            if k in indices:
                sk,waves,d=graphs[D,k]
                r=integrate(D,g,waves,d)
                require(r['value']==values[D,k],'Original integral')
                rows.append(r)
                if k==max(indices): break
                if k==3348: _tables.clear()
    require(len(rows)==sum(map(len,samples.values())),'Sample coverage')
    return dict(frames=hf,integrals=hv,coverage=coverage,
                checked_integrals=len(rows),checked_terms=sum(r['terms'] for r in rows),
                checked_weights=sum(r['nweights'] for r in rows),examples=rows)


if __name__=='__main__':
    data=json.dumps(replay(),indent=2)+'\n'
    path=Path(__file__).with_suffix('.json')
    if sys.argv[1:]==['--write']:
        path.write_text(data)
    else:
        require(data==path.read_text(),'Period receipt')
