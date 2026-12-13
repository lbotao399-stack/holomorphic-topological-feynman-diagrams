"""Two depth-one arms, in the original order of the sixth-order detector."""
from collections import Counter,defaultdict
from functools import cache
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod
from pathlib import Path
import json

from single_base import GRAPHS,Graph,build,require
from original import density,EXAMPLES

HERE = Path(__file__).resolve().parent
BASES = (59,286,383)
TERMINALS = (1,2,3,6,7,8)


def layers(index):
    first = (8,0,9,1)
    second = ((6,4,5,3) if index<100 else
              (7,4,5,6) if index<300 else (7,4,5,2))
    return first,second


@cache
def geometry(index):
    chains = GRAPHS[index]['chains']
    ordinary = sorted((p[0],p[-1]) for p in chains if len(p)==2
                      and p[0] in TERMINALS and p[-1] in TERMINALS)
    edges = [(a,d) for a,b,c,d in layers(index)]+ordinary
    graph = Graph(6,[(TERMINALS.index(a),TERMINALS.index(b)) for a,b in edges])
    tree = [i+2 for i in Graph(6,graph.edges[2:]).spanning_tree()]
    cycles = tuple(zip(*graph.fundamental_cycles(tree)))
    require(cycles[:2]==((1,0,0,0),(0,1,0,0)) and len(cycles)==9,'Anchored tree')
    flow = [0]*9
    start,end = edges[0][1],edges[1][1]
    stack = [(start,[])]
    while stack:
        u,path = stack.pop()
        if u==end:
            for i,s in path:
                flow[i] = s
            break
        for i in tree:
            a,b = edges[i]
            if u in (a,b) and not any(j==i for j,_ in path):
                stack.append((a+b-u,path+[(i,1 if a==u else -1)]))
    for v in TERMINALS:
        require(sum((int(a==v)-int(b==v))*x for (a,b),x in zip(edges,flow))==
                int(v==start)-int(v==end),'Particular solution')
    return tuple(edges),tuple(graph.cotree(tree)),cycles,tuple(flow)


def chart(index,t,arms,tails):
    chains = GRAPHS[index]['chains']
    edges,_,C,_ = geometry(index)
    ts = {}
    vol,metric,scale = Q(1),Q(1),Q(1)
    for edge,r in zip(edges[2:],t[2:],strict=True):
        ts[frozenset(edge)] = r
    for (a,b,c,d),R,(x,h,u) in zip(layers(index),t[:2],arms,strict=True):
        ts[frozenset((a,b))] = R*(1-x-h)
        ts[frozenset((c,d))] = R*h
        vol *= x*R**3/(u*(1-u))**2
        metric *= x*R/(u*(1-u))
        scale *= x*R*u/(1-u)
        first,second = [row for row in chains if (row[0],row[-1])==(b,c)]
        if len(first)==3:
            scale *= -(1-u)/u
        for path,length in ((first,x*R/u),(second,x*R/(1-u))):
            grid = [1]+[tails[v-10] for v in path[1:-1]]+[0]
            vol *= length**(len(path)-2)
            for i,j,f,g in zip(path[:-1],path[1:],grid[:-1],grid[1:],strict=True):
                ts[frozenset((i,j))] = length*(f-g)
    segments = [(a,b) for path in chains for a,b in zip(path,path[1:])]
    times = [ts[frozenset(k)] for k in segments]
    require(len(segments)==len(ts)==19 and min(times)>0,'Original edges')
    return segments,times,vol,metric,scale


def cross(p,q):
    return p[0]*q[1]-p[1]*q[0]


def test(index,formula,sample):
    U,q,polys = formula
    t,arms,tails,sources = sample
    edges,times,volume,metric,scale = chart(index,t,arms,tails)
    actual,root = density(edges,times,sources)
    require(actual and (actual,root)==density(edges,times,sources,0),'Chart covariance')
    uk = int(U(*t))
    require(root==metric*uk,'Metric split')
    p0,p1,p2,p3 = sources
    b = cross(p0,p1)
    c,d = Q(cross(p3,p2),b),Q(cross(p0,p2),b)
    m,n,v,w = tails
    (x,h,u),(X,H,V) = arms
    z,y = x*(m-n),h+x*n
    r,s = X*c*(v-w),-H+X*(d*(v-w)-w)
    value = sum(int(f(*t))*z**i*r**j*(z*s-y*r)**k for (i,j,k),f in polys.items())
    raw = -scale*b**6*c**2*(m-n)*(v-w)*t[0]*t[1]*value/(8*r*uk**q)
    signed = actual*volume
    sign = signed/raw
    require(sign in (-1,1),('Sign or factor',index,str(sign)))
    return dict(sign=int(sign),density=str(signed),radicand=str(root))


def samples():
    for i,(_,params,tails,sources) in enumerate(EXAMPLES):
        t = (1,2,3,5,7,11,13,17,19) if i==0 else (1,5,4,8,3,7,9,6,2)
        yield t,params[:2],tails,sources
    yield ((1,3,6,4,2,9,5,2,8),EXAMPLES[1][1][1:],EXAMPLES[0][2],
           ((2,-1),(3,1),(-2,-4),(-3,4)))


@cache
def moment(power,degree,split):
    """One depth-one arm after dividing by pi and sqrt(T)."""
    m = power+1
    require(min(m,degree)>=0,'Tail powers')
    total = Q(0)
    for j in range(degree+1):
        # y^degree = (h+xn)^degree. Integrate the two triangles separately.
        tail = Q(factorial(m)*factorial(j),factorial(m+j+1))
        if split:
            tail += Q((-1)**m,m+1)
        lead = factorial(degree-j)/prod(Q(3,2)+power+j+r for r in range(degree-j+2))
        total += comb(degree,j)*lead*tail/(m+j+2)
    return total*(Q(-1,8) if split else Q(3,8))


def offsets(i,j,k,first,second):
    total = Counter()
    for ell in range(k+1):
        for a in range(ell+1):
            p = j-1+k-ell
            w = comb(k,ell)*comb(ell,a)*(-1)**(k-a)
            total[p+2,a] += (w*moment(i+ell,k-ell,first)
                             *moment(p+a,ell-a,second))
    return {key:v for key,v in total.items() if v}


@cache
def automorphisms(index):
    import networkx as nx
    edges = geometry(index)[0]
    graph = nx.Graph(edges)
    lookup = {frozenset(e):k for k,e in enumerate(edges)}
    return [tuple(lookup[frozenset((p[a],p[b]))] for a,b in edges)
            for p in nx.algorithms.isomorphism.GraphMatcher(graph,graph).isomorphisms_iter()
            if {frozenset((p[a],p[b])) for a,b in edges[:2]}==set(map(frozenset,edges[:2]))]


def collect(index,polys,sign):
    base = max(x for x in BASES if x<=index)
    first,second = index==base+2,index>base
    rows = defaultdict(Counter)
    for key,f in polys.items():
        m = offsets(*key,first,second)
        for p,v in f.terms():
            alpha = tuple(2*int(x)+(5 if i<2 else 2) for i,x in enumerate(p))
            orbit = min(tuple(alpha[i] for i in perm) for perm in automorphisms(base))
            for power,factor in m.items():
                rows[orbit][power] -= sign*int(v)*factor/8
    out = {key:{h:x for h,x in row.items() if x} for key,row in rows.items() if any(row.values())}
    require(all(sum(e)==52 and max(e)<13 for e in out),'Homogeneity and edge faces')
    return out



def orientations(index):
    from single_base import parity,det
    from original import net_and_cycles
    core,chords,_,_ = geometry(index)
    chains = GRAPHS[index]['chains']
    order = []
    slots = []
    def path(p,slot):
        order.append(slot)
        order.extend(v+5 for v in p[1:-1])
        slots.extend(zip(p,p[1:]))
    for i,(a,b,c,d) in enumerate(layers(index)):
        path((a,b),i)
        path((c,d),9+3*i)
        one,two = [p for p in chains if (p[0],p[-1])==(b,c)]
        path(one,10+3*i)
        path(two,11+3*i)
    for i,e in enumerate(core[2:],2):
        path(e,i)
    edges = tuple((a,b) for p in chains for a,b in zip(p,p[1:]))
    shuffled = [list(map(frozenset,slots)).index(frozenset(e)) for e in edges]
    require(sorted(order)==sorted(shuffled)==list(range(19)),'Length order')
    chart_sign = parity(order)*parity(shuffled)
    chosen = [slots[2],slots[8]]
    for j in chords:
        if j<2:
            chosen.append(slots[6*j])
        else:
            chosen.append(core[j])
    _,cycles = net_and_cycles(edges,14)
    basis = det([[row[edges.index(e)] if e in edges else -row[edges.index(e[::-1])]
                  for e in chosen] for row in cycles])
    require(abs(basis)==1,'Cycle basis')
    return chart_sign,int(basis)


def faces_by_size(edges):
    """For each subset compute its cycle rank by growing connected components."""
    order = [0]*512
    for mask in range(1,512):
        parent = {i:i for i in TERMINALS}
        for j,(a,b) in enumerate(edges):
            if mask>>j&1:
                i,k = parent[a],parent[b]
                if i==k:
                    order[mask]+=1
                else:
                    for h in parent:
                        if parent[h]==i:
                            parent[h]=k
    return order


def min_margin(powers,ranks):
    induced = [tuple(i for i in range(9) if m>>i&1) for m in range(1,511)]
    return min(sum(a[i] for i in sub)-13*ranks[m] for m,sub in enumerate(induced,1)
               for a in powers)


def package(i):
    from original import P,color_weights
    from integrate import frame
    from flint import fmpq_mat
    from itertools import permutations
    formula = build(i,chart=geometry)
    U,q,polys = formula
    require(q==6 and all(j>=1 for h,j,k in polys),'Pole and cancelled divisor')
    edges = geometry(i)[0]
    ranks = faces_by_size(edges)
    powers_before = {tuple(2*int(x)+(5 if j<2 else 2) for j,x in enumerate(t))
                     for f in polys.values() for t in f.monoms()}
    require(all(sum(e)==52 for e in powers_before),'Term degrees')
    before = min_margin(powers_before,ranks)
    require(before>0,'Face before collecting')
    ground,coeffs = {},{}
    original = set()
    weights = {}
    for j in range(i,i+3):
        ground[j] = [test(j,formula,v) for v in samples()]
        signs = {ex['sign'] for ex in ground[j]}
        require(len(signs)==1 and geometry(j)==geometry(i),'Consistent base')
        sign = signs.pop()
        require(sign==-prod(orientations(j)),'Chart orientation')
        coeffs[j] = collect(j,polys,sign)
        original.update(coeffs[j])
        weights[j] = color_weights(j)

    labels = [(2,0),(2,1),(2,2),(3,0),(3,1),(4,0)]
    require(all(set(row)<=set(labels) for data in coeffs.values() for row in data.values()),
            'Polynomial support')
    def substitute(v,perm):
        det,c,d = frame([P[k] for k in perm])
        return det**6*sum(f*c**a*d**b for (a,b),f in v.items())
    results = []
    for powers in sorted(original):
        rows = [coeffs[j].get(powers,{}) for j in range(i,i+3)]
        rank = Counter()
        for perm in permutations(range(4)):
            vals = [substitute(v,perm) for v in rows]
            for k in (0,1):
                at = 2*(1-k)
                flip = perm[:at]+perm[at:at+2][::-1]+perm[at+2:]
                require(vals[k]-substitute(rows[k],flip)==-3*vals[k+1],'Split exchange')
            for j,val in enumerate(vals,i):
                for a,w in weights[j][perm].items():
                    rank[a] += val*w
        require(set(rank)<={0,2,4,6},'Gauge degrees')
        row = [rank[k] for k in (0,2,4,6)]
        require(any(row),'Retained scalar power')
        results.append([list(powers),*[[str(r.get(k,0)) for k in labels] for r in rows],list(map(str,row))])
    matrix = fmpq_mat([r[-1] for r in results])
    require(matrix.rank()==2,'Degree rank')
    check = min_margin(original,ranks)
    require(check>=before,'Relabelling')
    return dict(edges=edges,corner_tests=ground,twice_min_margin=check,trees=len(U),
                orientations=[orientations(j) for j in range(i,i+3)],
                raw_powers=len(powers_before),raw_twice_min_margin=before,
                monomials=sum(map(len,polys.values())),basis=labels,rank=matrix.rank(),
                powers_per_graph=[len(r) for r in coeffs.values()],rows=results)


if __name__=='__main__':
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    path = HERE/'two.json'
    data = {str(i):package(i) for i in BASES}
    text = json.dumps(data,separators=(',',':'))+'\n'
    if parser.parse_args().write:
        path.write_text(text)
    else:
        require(text==path.read_text(),'Odd arm powers')
    for i,row in data.items():
        print(i,row['monomials'],row['powers_per_graph'],len(row['rows']),row['twice_min_margin'])
