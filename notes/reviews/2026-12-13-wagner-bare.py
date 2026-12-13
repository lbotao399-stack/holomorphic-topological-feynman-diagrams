"""Original fibre and real Euler cross-checks for the four-anchor evaluation."""
import argparse
import importlib
import json
import sys
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
from math import factorial as fac, prod
from pathlib import Path

from flint import fmpq as Q, fmpq_mat as Matrix
import networkx as nx

import verify_20261213_bulk3_angular as first
from verify_20261213_bulk3_angular import check, digest

path = importlib.import_module('2026-12-13-path-bare')
WAGNER = first.BULK/'wagner'
sys.path.insert(0,str(WAGNER))
import terminal

PAIRS = tuple(combinations(range(4),2))
TIMES = ((6,1,3,8,9,11,2,4,5,10,7,13),(5,6,2,9,11,3,1,4,17,13,8,7))


def g(a):
    return fac(a-1)


def coefficients(t):
    """Rational triangle by completing the square and integrating Gaussian moments."""
    x,y,w,f = t
    check(min(t)<=0 and max(t)<=7 and sum(t)==16,t)
    i,j,k = sorted(range(3),key=lambda r:t[r],reverse=True)
    if f<=0:
        # Invert around z. The three distances are 1/(AB), 1/A, 1/B.
        i,j,k = 0,1,2
        order = ((-1,-1),(-1,0),(0,-1))
        base = (-x,-y)
        m = -f
    else:
        edges = {(0,1):(0,0),(0,2):(1,0),(1,2):(0,1)}
        order = tuple(edges[tuple(sorted((r,s)))] for r,s in [(i,j),(i,k),(j,k)])
        base = (0,0)
        m = -t[k]
    x,y = t[i],t[j]
    result = Counter()
    for u in range(m+1):
        for v in range(m+1-u):
            for l in range(m+1-u-v):
                j = m-u-v-l
                a = x+y-8-u
                q = 8-x+u+j+l
                b = 8-y+u+v+l
                c = Q((-1)**l*fac(m)*g(8+m)*g(a)*g(q)*g(b),
                      fac(u)*fac(v)*fac(j)*fac(l)*g(8+m-u)*g(x)*g(y)*g(q+b))
                tag = tuple(-(base[d]+(l-a)*order[0][d]+v*order[1][d]+j*order[2][d])
                            for d in [0,1])
                result[tag] += c
    return {k:v for k,v in result.items() if v}


def check_triangles():
    records = {}
    for x,y,w in product(range(-5,8),repeat=3):
        t = (x,y,w,16-x-y-w)
        if max(t)>7 or min(t)>0:
            continue
        other = Counter()
        for p,a,b,c in terminal.pure(t):
            check(not any(p),t)
            other[a,b] += c
        raw = coefficients(t)
        check(raw==other,(t,raw,other))
        records[str(t)] = sorted([a,b,str(c)] for (a,b),c in raw.items())
    check(len(records)==224,'Gaussian count')
    return dict(cases=len(records),terms=sum(map(len,records.values())),digest=digest(records))


def scalar(i,row,rec):
    """Test two original resistance charts without using the source polynomial."""
    route = row['route']
    edges = list(map(tuple,route['edges']))
    check(row['index']==i and rec['core_edges']==route['edges'] and rec['q']==8,i)
    check(row['scalar_sha256']==digest(rec) and row['scalar_terms']==len(rec['terms']),i)
    check(route['target_slot']==list(range(len(edges))),i)
    faces = first.convergence(edges,8,rec['terms'])
    solve = first.original(i)
    for sample in row['density_checks']:
        t = list(map(Q,sample['resistances']))
        check(solve(t)[0]*Q(sample['U'])**8==prod(t)*Q(sample['complete_numerator']),i)
    check(len(row['density_checks'])==2,i)
    paths = first.chart(i)[0]
    h = nx.Graph(paths.keys())
    v,w = route['centers']
    check(not h.has_edge(v,w) and all(len(paths[e])==2 for e in paths if {v,w}.intersection(e)),i)
    direct = [e for e in paths if {v,w}.isdisjoint(e)]
    sides = {r:list(combinations(sorted(h[r]),2)) for r in (v,w)}
    mult = Counter(direct+sides[v]+sides[w])
    check(sorted(mult)==edges and max(mult.values())<=2 and len(edges) in (11,12),i)
    twice = [e for e,m in mult.items() if m==2]
    inc = Matrix(first.incidence(edges,sorted(set(sum(edges,())))))
    original = list(map(tuple,first.DATA[i]['edges']))
    rules = [path.rule(len(p)-2) if len(p)>2 else [((Q(1),),Q(1))] for p in paths.values()]
    checks = []
    calls = 0
    for times in TIMES:
        t = dict(zip(edges,map(Q,times)))
        gram = inc.transpose()*Matrix([[v/t[e] for v in r] for e,r in zip(edges,inc.tolist())])
        U = gram.det()*prod(t.values())
        powers = [[u**k for k in range(8)] for u in t.values()]
        value = sum(int(c)*prod(b[a] for b,a in zip(powers,alpha))
                    for alpha,c in rec['terms'])/(U**8*rec['denominator'])
        observed = Q(0)
        for shares in product(path.rule(0),repeat=len(twice)):
            copies = {e:[a] for e,a in t.items()}
            factor = Q(1)
            for (u,mass),e in zip(shares,twice):
                copies[e] = [t[e]/(1-u),t[e]/u]
                factor *= mass/(u*(1-u))
            lengths = {e:copies[e].pop() for e in direct}
            for r,es in sides.items():
                pieces = first.inverse_star(*(copies[e].pop() for e in es))
                for a,x in zip(sorted(h[r]),pieces,strict=True):
                    lengths[tuple(sorted((a,r)))] = x
            check(not any(copies.values()) and set(lengths)==set(paths),i)
            for shares2 in product(*rules):
                z = {}
                wt = factor
                for (edge,p),(pieces,mass) in zip(paths.items(),shares2):
                    wt *= mass/prod(pieces)
                    for a,b,u in zip(p,p[1:],pieces):
                        z[tuple(sorted((a,b)))] = u*lengths[edge]
                observed += wt*solve([z[e] for e in original])[0]
                calls += 1
        check(value==observed,(i,value,observed))
        checks.append(str(value))
    return dict(calls=calls,values=checks,minimum=faces['minimum'],
                terms=row['scalar_terms'],digest=row['scalar_sha256'])



def full_condition(a,b,c,d,h):
    """Reconstruct all 21 completed edges, check balances and every small cut."""
    x,y,z,u,v,w = d
    M = ((0,x,y,z,a[0],b[0],c[0]),(x,0,u,v,a[1],b[1],c[1]),
         (y,u,0,w,a[2],b[2],c[2]),(z,v,w,0,a[3],b[3],c[3]),
         (*a,0,h,0),(*b,h,0,0),(*c,0,0,0))
    check(all(max(r)<8 and sum(r)==16 for r in M),M)
    return 16-max(M[i][j]+M[i][k]+M[j][k] for i,j,k in TRIPLES)


TRIPLES = tuple(combinations(range(7),3))
POINTS = tuple(tuple(map(Q,t)) for t in ((3,2,5,4,-2),(-1,-3,-2,7,4)))


@cache
def leaf(t):
    """A unit marker for a moving triangle, else Gaussian monomials."""
    if min(t)>0:
        return [(t[:3],0,0,Q(1))]
    return [((0,0,0),i,j,v) for (i,j),v in coefficients(t).items()]


@cache
def triangle(t,point):
    x,y,L,V,F = point
    if not any(t):
        return Q(1)
    if min(t)>0:
        u,v,w,_ = t
        return path.vertex(v,u,w,1-x,1-y,V,L,-F)
    return sum(r*monomial(i,j,point) for _,i,j,r in leaf(t))


@cache
def monomial(i,j,point):
    x,y = point[:2]
    return (x*y)**(-i)*((1-x)*(1-y))**(-j)


def push_pair(a,b,c,d,h,value,pairs,points):
    if 0 not in a:
        a,b = b,a
    v = a.index(0)
    i,j,k = tuple(u for u in range(4) if u!=v)
    lead = b[v]
    check(lead>0,(a,b))
    p = d[PAIRS.index(tuple(sorted((v,i))))]
    q = d[PAIRS.index(tuple(sorted((v,j))))]
    left = leaf((a[i],a[j],h,a[k]))
    right = leaf((c[i],c[j],c[v],c[k]))
    for l,m,n,f in left:
        for r,s,t,g1 in right:
            cost = value*f*g1
            if any(r):
                pairs[lead,(*l,b[i]+m,b[j]+n),(*r,p+s,q+t)] += cost
                continue
            # After contracting the spectator, integrate the other endpoint first.
            powers = (p+s,q+t,16-lead-p-s-q-t)
            pos = [u for u in range(3) if powers[u]>0]
            first_slot,second_slot = pos[:2]
            x1,x2 = powers[first_slot],powers[second_slot]
            endpoint = (x1,x2,lead,16-x1-x2-lead)
            l0,l1,l2 = l
            hubs = (b[i]+m,b[j]+n,16-lead-l2-b[i]-m-b[j]-n)
            if l2:
                sources = (l0,l1,16-l0-l1-l2)
                u,w = sources[first_slot],sources[second_slot]
                other = (u,w,l2,16-u-w-l2)
            else:
                other = (0,0,0,0)
            for point in POINTS:
                points[point] += (cost*monomial(hubs[first_slot],hubs[second_slot],point)
                                  *triangle(endpoint,point)*triangle(other,point))


def scan(filename,denominator,expected):
    evidence = sha256()
    pairs = Counter()
    points = Counter()
    cut = []
    kinds = Counter()
    margin = 16
    with filename.open('rb') as stream:
        for line in stream:
            evidence.update(line)
            A,B,C,D,h,w = json.loads(line)
            a,b,c,d = tuple(A),tuple(B),tuple(C),tuple(D)
            margin = min(margin,full_condition(a,b,c,d,h))
            value = Q(w)
            if h==0:
                kinds['prod'] += 1
                for point in POINTS:
                    points[point] += (value*monomial(d[1],d[3],point)
                                      *triangle(a,point)*triangle(b,point)*triangle(c,point))
                continue
            empty = [r for r in range(4) if a[r]==b[r]==0]
            if empty:
                kinds['2pt'] += 1
                v = empty[0]
                slots = [r for r in range(4) if r!=v]
                def take(t):
                    return tuple(t[r] for r in slots)
                right = tuple(d[PAIRS.index(tuple(sorted((r,v))))] for r in slots)
                cut.append(((take(a),take(b),h),(take(c),right,c[v]),value))
            else:
                kinds['path'] += 1
                push_pair(a,b,c,d,h,value,pairs,points)
    check(margin>0 and kinds==expected['sectors'],(kinds,margin))
    check(evidence.hexdigest()==expected['terminal_sha256'],'Terminal digest')
    check(sum(kinds.values())==expected['terminal_terms'],'Terminal count')
    return cut,points,pairs,margin


def angular(points,plane,denominator):
    values = []
    for pt in POINTS:
        x,y,L,V,F = pt
        val = sum(Q(c)*x**a*y**b*(x-1)**j*(y-1)**d/(x-y)**r*F**n*L**s*V**t
                  for a,j,b,d,r,n,s,t,f,c in plane if not f)
        check(all(not z[-2] for z in plane),'Product words')
        scale = Q(-(x-y)**14)/(fac(14)*denominator)
        check(scale*points[pt]==val,(pt,scale*points[pt],val))
        values.append(str(val))
    return values


def inspect(i,directory,proof):
    denominator = proof['denominator']
    cut,points,pairs,margin = scan(directory/f'{i}.terms.jsonl',denominator,proof)
    targets = json.loads((directory/f'{i}.path.json').read_text())
    check(len(targets)==proof['endpoint_terms'] and digest(targets)==proof['endpoint_sha256'],i)
    for h,a,b,w in targets:
        check(pairs.pop((h,tuple(a),tuple(b)))==Q(w)*denominator,(h,a,b,w))
    check(not any(pairs.values()),'Incomplete terms')
    plane = json.loads((directory/f'{i}.products.json').read_text())
    check(digest(sorted(plane))==proof['products_sha256'],i)
    return cut,plane,dict(terms=proof['terminal_terms'],triple_margin=margin,
                          counts=proof['sectors'],pairs=len(targets),
                          products=angular(points,plane,denominator))



def integrate(rows,calibration,tag):
    """Real Euler reduction and exact reconstruction in the unreduced rows."""
    from ladder_regulator_check import equations,strings
    from regulator import add_multiple

    bank,src = calibration
    proofs = {}
    finite = None
    for order,row in equations(rows).items():
        rest,proof = bank.clear(row)
        check(not rest,(tag,order,'Euler span'))
        raw = {}
        for k,v in proof.items():
            add_multiple(raw,src[k],v)
        check(raw==row,(tag,order,'recombination'))
        value = bank.evaluate(proof)
        if order==0:
            finite = value
        else:
            check(order<0 and not value,(tag,order,'pole'))
        proofs[str(order)] = strings(proof)
    check(finite is not None,(tag,'finite coefficient'))
    return dict(rows=len(rows),digest=digest(sorted(rows)),witness=digest(proofs),
                orders=sorted(map(int,proofs)),weights=sum(map(len,proofs.values())),
                channels=strings(finite))


def canonical(a,b,h):
    # Put a positive triple at the integrated star and permute the fixed anchors.
    check(sum(a)+h==sum(b)+h==16 and 0<h<=7,(a,b,h))
    check(max(a+b)<=7 and max(x+y+h for x,y in zip(a,b))<=15,(a,b,h))
    choices = []
    for x,y in ((a,b),(b,a)):
        if min(y)>0:
            for p in permutations(range(3)):
                r,s = tuple(x[i] for i in p),tuple(y[i] for i in p)
                choices.append((-s[-1],s,r))
    check(choices,('No positive triple',a,b,h))
    _,u,v = min(choices)
    return v,u,h


def sunsets(cut,calibration,den):
    table = sorted({p for x,y,v in cut for p in (x,y)})
    archive = {}
    for x,y,h in sorted({canonical(*t) for t in table}):
        poly,a,b,d = terminal.ep.star.star(8,y[0],y[1],h)
        plane = []
        for powers,c in poly.terms():
            i,j,l,v,m = map(int,powers)
            s = i-a-x[0]
            t = j-b-x[1]
            plane.append([s,t,s,t,2*d+m-14,m,l,v,'',str(-c*Q(fac(7),fac(14)))])
        check(plane,(x,y,h))
        r = integrate(plane,calibration,(x,y,h))
        check(set(r['channels'])<={'1','z3'},(x,y,h))
        archive[x,y,h] = r
    out = Counter()
    for x,y,v in cut:
        for a,c in archive[canonical(*x)]['channels'].items():
            for b,d in archive[canonical(*y)]['channels'].items():
                key = '*'.join(s for s in (a,b) if s!='1') or '1'
                out[key] += v*Q(c)*Q(d)/(fac(7)*den)
    return dict(rows=len(cut),distinct=len(table),canonical=len(archive),
                witness=digest({str(k):v for k,v in archive.items()}),
                channels={k:str(v) for k,v in out.items() if v})


def audit(i,directory,calibration):
    def get(kind):
        return json.loads((directory/f'{i}.{kind}.json').read_text())
    row,rec = get('scalar')
    chart = scalar(i,row,rec)
    proof = get('wagner')
    check(proof['index']==i and proof['scalar_sha256']==chart['digest'],i)
    check(proof['denominator']==rec['denominator'] and proof['scalar_terms']==chart['terms'],i)
    cut,products,test = inspect(i,directory,proof)
    print(i,'terminal terms',test['terms'],file=sys.stderr,flush=True)
    direct = sunsets(cut,calibration,rec['denominator'])
    check(direct['channels']==proof['two_point'],i)
    rows = get('plane')
    check(rows[:len(products)]==products and digest(sorted(rows))==proof['plane_sha256'],i)
    left = integrate(products,calibration,(i,'products'))
    right = integrate(rows[len(products):],calibration,(i,'endpoints'))
    check(right['digest']==proof['endpoint_plane_sha256'],i)
    answer = {}
    for r in (left,right,direct):
        for k,v in r['channels'].items():
            answer[k] = answer.get(k,0)+Q(v)
    channels = {k:str(v) for k,v in answer.items() if v}
    check(channels==proof['channels'],(i,channels))
    check(set(channels)<=set(path.COLUMNS),i)
    return dict(index=i,original=chart,terminals=test,products=left,endpoints=right,
                two_point=direct,channels=channels)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('indices',nargs='*',type=int,default=[320])
    args = parser.parse_args()
    triangles = check_triangles()
    calibration = first.calibrate()
    rows = [audit(i,args.archive,calibration) for i in args.indices]
    bounds = path.distances(rows)
    print(json.dumps(dict(triangles=triangles,rows=rows,bounds=bounds),sort_keys=True,indent=1))


if __name__=='__main__':
    main()
