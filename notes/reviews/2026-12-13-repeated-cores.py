"""Independent replay of the remaining 32 labelled four-and-six simple cuts."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations
from math import prod
from pathlib import Path
from random import Random
import argparse
import importlib
import json
import sys

from flint import fmpz_mat
import networkx as nx

old = importlib.import_module('2026-12-13-linked-cores')
FOLDER, G, prev = old.FOLDER, old.GRAPHS, old.PREV
sys.path.insert(0,str(FOLDER))
import local

# Use the independently reconstructed edge order, with sockets labelled 0 and 1.
source = json.loads((FOLDER/'local.json').read_text())
edges = old.get_shapes(source)


@cache
def second_moment():
    # In the triangle 0<s<r<1, the moment of (r-s)^2 equals 1/12.
    rows = ((5,3,1,1,3),(5,2,2,2,2),(5,1,3,3,1))
    a,b,c = [prev['position'](row) for row in rows]
    assert a==c
    return tuple((x-y)/(6*old.beta(2,Q(7,2))) for x,y in zip(a,b))


@cache
def weights(marks):
    if marks!=(0,0):
        return old.weights(marks)
    B,F,n,w,q,L = prev['side'](marks)
    m,a,b,c,d,r,t,x,y = prev['LOCAL'].gens()
    assert q==-n==m*(a*d-b*c)*(r-t) and L==x
    u,z,p,g,h,A,C,J,c0,d0,R,T = old.RING.gens()
    reduced = old.normalized(marks).compose(u,z,u,g,h,A,C,J,c0,d0,R,T)
    alpha = A*u-c0*C*g
    beta = c0*(J-A*z-C*h)-A*d0*u
    right = sum(alpha**j*beta**k*c0**(3-j-k)*R**j*T**k for j in range(3) for k in range(3-j))
    assert reduced==-3*A*u*(right*c0*C*g+c0**3*R**3*C*(2*A*u+3*c0*C*g))
    out = Counter()
    moments = {(1,0):0,(2,0):1,(3,0):0,(1,1):Q(1,2),(1,2):-Q(1,2),(2,1):-Q(1,2)}
    for powers,v in reduced.terms():
        x,y,z,r,s,a,b,j,c,d,f,g = map(int,powers)
        assert not z
        out[r,s,f,g,c,d]+=int(v)*old.simplex(a,b,j)*moments[x,y]/8
    return {k:tuple(v*a for a in second_moment()) for k,v in out.items() if v}


def integral(m,profiles):
    coeffs = defaultdict(lambda:[Q(0)]*3)
    for key,(x,y) in weights(m).items():
        a,b = profiles.get(key[:4],(0,0))
        out = coeffs[key[4:]]
        out[0]+=a*x
        out[1]+=b*x+a*y
        out[2]+=b*y
    return {k:v for k,v in sorted(coeffs.items()) if any(v)}


def verify_coefficients():
    mu = second_moment()
    assert mu==(Q(187,1350),Q(-1,72))
    assert mu==tuple(Q(21,16)*v for v in (Q(1496,14175),-Q(2,189)))
    constant = {(0,0,3,0):-44,(1,0,1,0):-22,(1,0,1,1):-8,
                (1,1,1,1):6,(2,0,2,0):12}
    skew = {(1,0,0,1):11,(1,0,0,2):8,(1,1,0,2):-6,(2,0,1,1):-3}
    expected = {}
    for block,suffix,scale in ((constant,(3,0),1),(skew,(4,0),1),(skew,(3,1),2)):
        for key,x in block.items():
            expected[key+suffix]=tuple(scale*x*v/3465 for v in mu)
    assert expected==weights((0,0))


@cache
def partitions(core):
    if len(set(core))!=15:
        return ()
    # Five internal edges on four vertices means there are exactly
    # 3*4-2*5 cross edges. Both sides are connected by degree counts.
    return tuple(frozenset(A) for A in combinations(range(10),4)
                 if sum(i in A and j in A for i,j in core)==5)


def geometry(i):
    paths = G[i]['chains']
    lookup = {(p[0],p[-1]):tuple(p) for p in paths}
    lookup.update({(j,k):p[::-1] for (k,j),p in list(lookup.items())})
    def flags(side):
        pairs = [(k,v-10) for k,e in enumerate(side) for v in lookup[e][1:-1]]
        assert len(pairs)==2
        return tuple(zip(*pairs))
    core = tuple(sorted((p[0],p[-1]) for p in paths))
    choices = []
    for block in partitions(core):
        outside = sorted(set(range(10))-block)
        sockets = [(x,y) for x in block for y in outside if (x,y) in lookup]
        assert len(sockets)==2
        for (d,D),(c,C) in permutations(sockets):
            for kind,shape in edges.items():
                for rest in permutations(sorted(set(outside)-{D,C})):
                    p = (D,C)+rest
                    right = tuple((p[x],p[y]) for x,y in shape)
                    if not all(e in lookup for e in right):
                        continue
                    m,rid = flags(right)
                    for a,b in permutations(sorted(block-{c,d})):
                        left = ((a,b),(a,c),(a,d),(b,c),(b,d))
                        l,lid = flags(left)
                        choices.append((((kind,)+m,right),(l,left),lid+rid,((d,D),(c,C))))
    (k,R),(m,L),order,links = min(choices)
    assert sorted(order)==list(range(4)) and (m[0]==m[1] or k[1]==k[2])
    return m,k,L,R,order,links


def census():
    simple = set()
    for i,g in enumerate(G):
        core = tuple(sorted((p[0],p[-1]) for p in g['chains']))
        if partitions(core):
            simple.add(i)
    earlier = json.loads((FOLDER/'cuts.json').read_text())
    prior = set(earlier['original_graphs'])|set(range(4313,4324))
    assert len(simple)==112 and len(prior)==80 and prior<=simple
    return {i:geometry(i) for i in sorted(simple-prior)}


def get_forms(tag):
    if tag in source['forms']:
        return source['forms'][tag]
    return list(map(local.encode,local.forms((tag[0],*map(int,tag[1:])))))


def transformed(tag,rows):
    # The old rectangle engine already supplies one resistance power per
    # occupied edge. For duplicate marks add the second and use s=v,
    # r=v+(1-v)u. The positive Jacobian 1-v occurs exactly once.
    if tag[1]!=tag[2]:
        return rows
    times = local.CTX.gens()
    r,s = times[8:10]
    variables = (*times[:8],s+(1-s)*r,s,*times[10:])
    result = []
    for j,p in enumerate(map(local.decode,rows)):
        q = p.compose(*variables)
        if j in (4,5):
            q *= times[int(tag[1])]*(1-s)
        result.append(local.encode(q))
    assert old.shape_data(rows)[0]==old.shape_data(result)[0]
    return result


def profiles(tag,rows,records):
    keys = {k[:4] for m in records.values() for k in weights(m)}
    code = tag[0],int(tag[1]),int(tag[2])
    checks = transformed(tag,rows)
    counts,values = old.right_profiles(code,edges[tag[0]],checks,keys)
    polynomials = {str(i):[[a,b,*map(str,v)] for (a,b),v in integral(m,values).items()]
                   for i,m in records.items()}
    return dict(counts=counts,keys=len(keys),polynomials=polynomials)


def segments(i,layout):
    _,_,left,right,_,links = layout
    original = []
    routes = {}
    for p in G[i]['chains']:
        fragment = []
        for e in zip(p,p[1:]):
            fragment.append((len(original),1))
            original.append(e)
        routes[p[0],p[-1]]=fragment
        routes[p[-1],p[0]]=[(j,-1) for j,_ in reversed(fragment)]
    order = []
    for half in (left,right,links):
        order.extend(routes[e][0][0] for e in half)
        order.extend(j for e in half for j,_ in routes[e][1:])
    assert sorted(order)==list(range(19))
    def cycle(chain):
        line = [0]*19
        for u,v in zip(chain,chain[1:]):
            for j,w in routes[u,v]:
                line[j]+=w
        return line
    a,b = left[0]
    (d,D),(c,C) = links
    loops = [cycle([a,b,c,a]),cycle([a,d,b,a])]
    forest = nx.Graph()
    for u,v in right:
        if u in forest and v in forest and nx.has_path(forest,u,v):
            loops.append(cycle([u]+nx.shortest_path(forest,v,u)))
        else:
            forest.add_edge(u,v)
    loops.append(cycle([d,a,c]+nx.shortest_path(forest,C,D)+[d]))
    rows = [[int(v==x)-int(v==y) for x,y in original] for v in range(13)]
    B,R = fmpz_mat(rows),fmpz_mat(loops)
    assert not B*R.transpose()
    determinant = fmpz_mat(rows+loops).det()
    assert abs(determinant)==(B*B.transpose()).det()==(R*R.transpose()).det()
    return original,routes,-prev['sign'](order)*(1 if determinant>0 else -1)


def grounded(i,layout,rows):
    original,routes,sign = segments(i,layout)
    marks,key,left,right,ids,links = layout
    rng = Random(58_300+i)
    def halves(e):
        groups = [[t[j] for j,_ in routes[p]] for p in e]
        # Downstream fractions remain in path order, including r > s.
        return [sum(v) for v in groups]+[sum(v[j:])/sum(v) for v in groups for j in range(1,len(v))]
    charts = []
    for c,d in ((-3,4),(5,-2)):
        t = list(map(Q,rng.sample(range(2,71),19)))
        l,r = halves(left),halves(right)
        e,f = halves(links)
        b0,f0,v,w,q0,_ = prev['side'](marks)
        A,F,u,z,P = (prev['evaluate'](p,l) for p in (b0,f0,-v,-w,q0))
        B,G,g,h,Q1 = (old.evaluate(rows[j],r+[0,0]) for j in (0,1,2,3,5))
        H = F/A+G/B+e+f
        args = [u/F,z/F,P/F,g/G,h/G,F/(A*H),G/(B*H),f/H,c,d]
        moments = Counter()
        for n,*powers in rows[4]:
            moments[tuple(powers[-2:])]+=n*prod(x**j for x,j in zip(r,powers[:10]))
        p = old.shape_data(rows)[0]
        rhs = Q(0)
        for powers,n in old.normalized(marks).terms():
            x,y = map(int,powers[10:])
            scale = Q1/G**2 if x==3 else moments[x,y]*B**(2-p)/G
            rhs += int(n)*scale*prod(v**int(j) for v,j in zip(args,powers[:10]) if j)
        frame = [(1,0),(-1,1),(c,d),(-c,-1-d)]
        value,U,_ = prev['direct'](original,t,[frame[ids.index(k)] for k in range(4)])
        assert U==A*B*H
        assert value and value==sign*G*rhs/(8*A*B**2*U**2),(i,value,sign)
        charts.append(str(value))
    return dict(sign=sign,values=charts)


def absolute(layouts,forms):
    result = {}
    for tag,rows in forms.items():
        _,_,V,W,L,Q0 = rows
        p = old.shape_data(rows)[0]
        marks = tuple(map(int,tag[1:]))
        lifts = {tuple(t[1:9])+(0,) for t in V+W}
        base = set()
        for index,r,poly in ((2+p,Q(1,2),L),(4,Q(3,2),Q0)):
            for t in poly:
                row = tuple(1+t[j+1]+marks.count(j) for j in range(8))+(index,)
                assert sum(row)==4*(r+index)
                base.add((r+index,row))
        result[tag]=[len(base),old.cert(edges[tag[0]]+((0,1),),base,lifts)]
    for marks in sorted(set(layout[0] for layout in layouts.values())):
        _,_,v,w,q,_ = prev['side'](marks)
        lifts = {tuple(map(int,t[:5]))+(0,) for p in (v,w) for t in p.monoms()}
        base = set()
        for p in (v,w,q):
            for t in p.monoms():
                row = tuple(1+int(t[j])+marks.count(j) for j in range(5))+(Q(7,2),)
                assert sum(row)==Q(27,2)
                base.add((Q(9,2),row))
        result['left'+local.tag(marks)]=[len(base),old.cert(tuple(combinations(range(4),2)),base,lifts)]
    return result


def odd_stabilizer(i):
    ordered = [(x,y) for p in G[i]['chains'] for x,y in zip(p,p[1:])]
    graph = nx.Graph(ordered)
    for v in nx.algorithms.isomorphism.GraphMatcher(graph,graph).isomorphisms_iter():
        if any(v[j]!=j for j in range(10,14)):
            continue
        order = [v[j] for j in range(14)]
        reversed_edges = sum((v[y],v[x]) in ordered for x,y in ordered)
        if prev['sign'](order)*(-1)**reversed_edges==-1:
            return order
    return None


def compare(i,layout,chart,data,reference):
    code = str(i)
    m,k,_,_,ids,_ = layout
    row = reference['details'][code]
    assert [list(m),list(k)]==row['marks'] and list(ids)==row['source_order']
    sign = chart['sign']
    assert sign==row['orientation']
    table = {(a,b):tuple(sign*Q(x) for x in v) for a,b,*v in data}
    assert table=={(a,b):tuple(map(Q,v)) for a,b,*v in row['polynomial']}
    if m==(0,0):
        assert set(table)<={(3,0),(3,1),(4,0)}
    assert bool(table)==(i!=2254)
    supplies = ((1,0),(0,1),(1,1),(-2,-2))
    out = Counter()
    traces = old.trace_weights(i)
    assert any(any(w.values()) for _,w in traces)==(i not in (447,2254))
    for perm,wt in traces:
        values = prev['polynomial_value'](table,[supplies[perm[t]] for t in ids])
        key=''.join(map(str,perm))
        assert list(map(str,values))==reference['original_geometric'][code][key]
        for k,c in wt.items():
            for j,v in enumerate(values):
                out[k,j]+=c*v
    return out


def groups(layouts):
    result = defaultdict(dict)
    for i,(m,k,*_) in layouts.items():
        result[local.tag(k)][i]=m
    return result


def report(layouts,forms,charts,tables,stream):
    verify_coefficients()
    expected = json.loads((FOLDER/'repeated.json').read_text())
    assert sorted(layouts)==sorted(expected['original_graphs']) and expected['assignments']==768
    assert set(forms)==set(tables)==set(groups(layouts))
    assert expected['zero_colour']==[447,2254]
    signs = {str(i):p for i in layouts if (p:=odd_stabilizer(i))}
    assert list(signs)==['2254']
    totals = Counter()
    degrees = Counter()
    for i,layout in layouts.items():
        tag = local.tag(layout[1])
        poly = tables[tag]['polynomials'][str(i)]
        totals.update(compare(i,layout,charts[str(i)],poly,expected))
        degrees.update((a,b) for a,b,*_ in poly)
    for divisor,field in ((1,'before_64'),(64,'after_64')):
        rows = {str(k):[str(totals[k,j]/divisor) for j in range(3)] for k in (0,2,4,6)}
        assert rows==expected[field]
    earlier = json.loads((FOLDER/'cuts.json').read_text())
    for key,row in rows.items():
        combined = [str(Q(x)+Q(y)) for x,y in zip(row,earlier['finite_channels'][key])]
        assert combined==expected['finite_channels'][key]
    if stream:
        old.compare_sparse(stream,expected,totals)
    bounds = old.bounds(rows)
    assert [x>0 and y>0 for x,y in bounds.values()]==[False,True,True,False]
    assert bounds['0'][1]<0 and bounds['6'][1]<0
    for n,sgn in ((1,-1),(2,1),(16,1),(17,-1)):
        assert sgn*sum(v[int(sgn<0)]*n**int(k) for k,v in bounds.items())>0
    cumulative = old.bounds(expected['finite_channels'])
    assert all(hi<0 for lo,hi in cumulative.values())
    return dict(repeated_left=sum(v[0]==(0,0) for v in layouts.values()),
                repeated_right=sum(v[1][1]==v[1][2] for v in layouts.values()),
                second_moment=list(map(str,second_moment())),
                base_tests=absolute(layouts,forms),grounded=charts,odd_stabilizer=signs,
                orbit_counts={tag:row['counts'] for tag,row in tables.items()},
                source_monomials=sum(degrees.values()),
                per_degree=[[a,b,n] for (a,b),n in sorted(degrees.items())],
                original_charts=2*len(charts),assignments=24*len(charts),
                orientation_choices=2**14*len(charts),
                normalized=rows,bounds_times_ten_to_23=bounds,
                all_finite_through_repeated_times_ten_to_23=cumulative)


def verify(stream=None):
    layouts = census()
    records = groups(layouts)
    forms = {tag:get_forms(tag) for tag in records}
    charts = {str(i):grounded(i,layout,forms[local.tag(layout[1])]) for i,layout in layouts.items()}
    tables = {}
    for tag in sorted(records,key=lambda k:(k in source['forms'],k)):
        tables[tag] = profiles(tag,forms[tag],records[tag])
        print(tag,tables[tag]['counts'],file=sys.stderr,flush=True)
    return report(layouts,forms,charts,tables,stream)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stream',type=Path)
    print(json.dumps(verify(parser.parse_args().stream),sort_keys=True,indent=2))
