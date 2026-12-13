"""Inverse resistance charts for the bare V8_1 path family."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import prod, factorial, comb
from pathlib import Path
import argparse
import json
import sys

from flint import fmpq as Q, fmpq_mat as Matrix, fmpq_series as Series
import networkx as nx

import verify_20261213_bulk3_angular as prior

DATA = prior.DATA
check = prior.check
path = prior.CG/'fiveloop/skel5.json'
CORES = {s['name']:list(map(tuple,s['edges'])) for s in json.loads(path.read_text())}
CORES['V8_1'] = list(map(tuple,prior.ROUTES['catalog']['V8_1']['target_edges']))
CORES['paired_unit'] = CORES['V7_2']+[(0,5)]
POINTS = ((2,3,5,7,11,13,17,19,23,29,31,37),(5,11,7,1,8,4,3,2,6,10,9,12))


@cache
def rule(n):
    """Rational moments, interior nodes. n=0 for the parallel share."""
    if n==0:
        rows = [(Q(1,6),Q(3,7)),(Q(3,4),Q(4,7))]
        for a in range(3):
            check(sum(u**a*w for u,w in rows)==Q(1,a+1),'Parallel')
        return rows
    if n==1:
        reps = [(1,1),(1,2),(1,3)]
        mon = [(a,0) for a in range(0,5,2)]
    else:
        check(n==2,n)
        reps = [(1,1,1),(1,1,2),(1,1,3),(1,1,4)]
        mon = [(0,0),(2,0),(3,0),(4,0)]
    orbits = [sorted(set(permutations([Q(v,sum(t)) for v in t]))) for t in reps]
    def rhs(a,b):
        return Q(1,a+1) if n==1 else Q(1,(b+1)*(a+b+2))
    def power(node,a,b):
        return node[0]**a if n==1 else (1-node[0])**a*node[2]**b
    mat = Matrix([[sum(power(v,a,b) for v in orbit) for orbit in orbits] for a,b in mon])
    weights = mat.inv()*Matrix([[rhs(a,b)] for a,b in mon])
    result = [(node,weights[i,0]) for i,orb in enumerate(orbits) for node in orb]
    for b in range(5 if n==2 else 1):
        for a in range(5-b):
            check(sum(power(node,a,b)*w for node,w in result)==rhs(a,b),('Series',n,a,b))
    return result


def chart(index,route):
    paths = prior.chart(index)[0]
    graph = nx.Graph(paths.keys())
    removed = set(route['centers'])
    check(len(removed) in (1,2) or index==163 and not removed,'Centers')
    sides = {}
    for v in sorted(removed):
        adj = sorted(graph[v])
        check(len(adj)==3 and set(adj).isdisjoint(removed),'Independent trivalent')
        check(all(len(paths[tuple(sorted((v,w)))])==2 for w in adj),'Marked center')
        sides[v] = list(combinations(adj,2))
    direct = [e for e in paths if removed.isdisjoint(e)]
    mult = Counter(direct)
    for es in sides.values():
        mult.update(es)
    check(sorted(mult)==list(map(tuple,route['edges'])),'Edge list')
    expected = 12 if route['core']=='paired_unit' else 12-len(removed)
    check(max(mult.values())<=2 and len(mult)==expected,'Parallel multiplicity')
    return paths,direct,sides,mult


def inverse(index,route,times):
    solve = prior.original(index)
    paths,direct,sides,mult = chart(index,route)
    original = list(map(tuple,DATA[index]['edges']))
    pairs = sorted(e for e in mult if mult[e]==2)
    totals = dict(zip(sorted(mult),map(Q,times),strict=True))
    chains = [k for k,p in paths.items() if len(p)>2]
    series = []
    for nodes in product(*(rule(len(paths[e])-2) for e in chains)):
        frac = {j:Q(1) for j in original}
        for e,(fractions,w) in zip(chains,nodes):
            for a,b,x in zip(paths[e],paths[e][1:],fractions):
                frac[tuple(sorted((a,b)))] = x
        series.append(([frac[e] for e in original],prod(w for _,w in nodes)/prod(frac.values())))
    value = Q(0)
    calls = 0
    for assigned in product(rule(0),repeat=len(pairs)):
        supply = {e:[r] for e,r in totals.items()}
        weight = Q(1)
        for e,(u,a) in zip(pairs,assigned):
            r = totals[e]
            supply[e] = [r/u,r/(1-u)]
            weight *= a/(u*(1-u))
        parent = {e:supply[e].pop() for e in direct}
        for v,es in sides.items():
            r = prior.inverse_star(*(supply[e].pop() for e in es))
            for w,x in zip(sorted(set(sum(es,()))),r,strict=True):
                parent[tuple(sorted((v,w)))] = x
        check(not any(supply.values()),'Unused side')
        res = {}
        for e,p in paths.items():
            for a,b in zip(p,p[1:]):
                res[tuple(sorted((a,b)))] = parent[e]
        lengths = [res[e] for e in original]
        for f,w in series:
            t = [a*b for a,b in zip(lengths,f)]
            value += weight*w*solve(t)[0]
            calls += 1
    return value,calls


def compare(row,rec,times):
    index = row['index']
    route = row['route']
    target = [None]*len(times)
    for k,t in zip(route['target_slot'],times,strict=True):
        target[k] = Q(1,t) if route['core'] in ('paired_unit','V8_1') else t
    edges = CORES[route['core']]
    check(edges==list(map(tuple,rec['core_edges'])) and rec['q']==8,'Skeleton')
    inc = Matrix(prior.incidence(edges,sorted(set(sum(edges,())))))
    scaled = Matrix([[v/Q(t) for v in col] for col,t in zip(inc.tolist(),target)])
    det = (inc.transpose()*scaled).det()*prod(target)
    powers = [[t**a for a in range(8)] for t in target]
    numerator = sum(int(c)*prod(p[a] for p,a in zip(powers,alpha)) for alpha,c in rec['terms'])
    scalar = numerator/(Q(rec['denominator'])*det**8)
    original, calls = inverse(index,route,times)
    check(original==scalar,(index,original,scalar))
    return str(scalar),calls


# One path, or two paths. Each tuple starts with the three path edges,
# then the two radial edges. The scalar and plane orders are held fixed.
LAYOUT = {
    'Z5': ((4,7,9,1,3,2,5,8,6,0),False),
    'V7_0': ((6,4,5,1,0,3,9,7,8,10,2),True),
    'V7_2': ((5,4,6,0,1,8,7,9,2,3,10),False),
    'paired_unit': ((5,4,6,0,1,8,7,9,2,3,10,11),False)
}
SETTINGS = ((2,3,1,2,3,4,5,6,7),(-2,-3,3,-2,4,1,-1,6,-3))


@cache
def ladder(x,y,L,V,F,G,K):
    # The Gegenbauer derivative is the sixth coefficient in B -> B-t.
    # Remove the positive-order antiholomorphic polylogarithms at t=0,
    # assigning the entire single-valued values to the holomorphic half.
    t = Series([0,1],prec=7)
    rad = (x+y+t)**2-4*x*y
    W = (x-y)*(rad/(x-y)**2).sqrt()
    z,b = (x+y+t+W)/2,(x+y+t-W)/2
    vals = [None,-V,(F-L*V)/2]
    vals.append((G+L*vals[2])/2)
    vals.append((K+3*L*vals[3]-L**2*vals[2]/2)/6)
    vals.append(Q(7))
    def polylogs(z,hol):
        p = [z/(1-z)]
        for j in range(1,6):
            p.append((p[-1]*z.derivative()/z).integral()+(vals[j] if hol else 0))
        return p
    left,right = polylogs(z,True),polylogs(b,False)

    @cache
    def moment(m,n):
        def term(z,li):
            power = z**m if m>=0 else 1/z**(-m)
            return power*(li[n-1]+m*li[n])
        value = (term(z,left)-term(b,right))/W
        check(value.prec==7,'Series order')
        return value[6]*factorial(6)

    @cache
    def evaluate(a,b,c,d,e):
        # Work backwards from the z endpoint. The final pole ends at zero.
        poles = []
        end = 0
        for h,radial in ((c,e),(b,d),(a,0)):
            poles.extend(range(end+h-7,end+1))
            end += h+radial-8
        check(max(poles)-min(poles)<7,'Common strip')
        coeffs = {}
        for p,i in Counter(poles).items():
            v = Series([1],prec=3)
            for k in poles:
                if k!=p:
                    v /= Series([p-k,1],prec=3)
            for r in range(i):
                if v[r]:
                    coeffs[p,i-r] = v[r]
        out = Q(0)
        for (p,i),cp in coeffs.items():
            for (r,j),cr in coeffs.items():
                for s in range(i):
                    n = i+j-1-s
                    out += (cp*cr*(-1)**(len(poles)+j)*(x*y)**(-p)*(-L)**s
                            *comb(n-1,j-1)*moment(p-r,n)/factorial(s))
        return out
    return evaluate


@cache
def vertex(u,v,w,x,y,L,V,F):
    if str(prior.CG/'three-stars') not in sys.path:
        sys.path.insert(0,str(prior.CG/'three-stars'))
    import star
    p,a,b,d = star.star(8,u,v,w)
    A,B,W = x*y,(1-x)*(1-y),x-y
    return p(A,B,L,V,F/W)/(A**a*B**b*W**(2*d))


def angular(rec,rows,setting):
    x,y,L,V,F,G,K,g,k = map(Q,setting)
    core = rec['target']
    order,reflected = LAYOUT[core]
    first = ladder(x,y,L,V,F,G,K)
    other = ladder(1-x,1-y,V,L,-F,g,k) if reflected else first
    z5 = core=='Z5'
    norm = Q(-(x-y)**14,factorial(14)*rec['denominator'])
    val = Q(0)
    fac = [factorial(j) for j in range(8)]
    distance = x*y if reflected else (1-x)*(1-y)
    gammas = (0,1,2) if z5 else (0,1,2,5,6,7)
    for a,c in rec['terms']:
        p = tuple(8-a[j] for j in order)
        gamma = prod(fac[7-u] if j in gammas else fac[u-1] for j,u in enumerate(p))
        v = first(*p[:5])
        if z5:
            v *= vertex(*p[5:8],x,y,L,V,F)/distance**p[8]
        else:
            v *= other(*p[5:10])/distance**p[10]
        val += v*gamma*int(c)
    letters = dict(G=G,K=K,g=g,k=k)
    actual = sum(Q(c)*x**i*(x-1)**j*y**a*(y-1)**d/(x-y)**r*F**n*L**s*V**t
                 *prod(letters[l] for l in f) for i,j,a,d,r,n,s,t,f,c in rows)
    check(val*norm==actual, (setting,val*norm,actual))
    return str(actual)

CONTROL = (69,70,71,76,82,77,190,73,97)
COLUMNS = ('1','z3','z5','z3*z3','z7')


def euler(bank,rows,data):
    """Reproduce each moment as a linear combination of the original calibration rows."""
    from ladder_regulator_check import equations,strings
    from regulator import add_multiple
    reduced,source = bank
    witnesses = {}
    powers = equations(rows)
    for k,row in powers.items():
        residual,proof = reduced.clear(row)
        check(not residual,(data['index'],k,'Uncalibrated'))
        recovered = {}
        for key,value in proof.items():
            add_multiple(recovered,source[key],value)
        check(recovered==row,'Row identity')
        answer = strings(reduced.evaluate(proof))
        check(answer==({} if k<0 else data['channels']),(data['index'],k,answer))
        witnesses[str(k)] = strings(proof)
    check(0 in powers and max(powers)==0,'Missing finite coefficient')
    return dict(orders=sorted(powers),coefficients=sum(map(len,witnesses.values())),
                witness_digest=prior.digest(witnesses),channels=data['channels'])


def controls(directory):
    bank = prior.calibrate()
    result = {}
    for i in CONTROL:
        row = json.loads((directory/f'{i}.json').read_text())
        plane = json.loads((directory/f'{i}.plane.json').read_text())
        check(prior.digest(sorted(plane))==row['plane_sha256'],i)
        result[i] = euler(bank,plane,row)
        print('Euler',i,result[i]['orders'],file=sys.stderr,flush=True)
    m = Matrix([[Q(result[i]['channels'].get(k,0)) for k in COLUMNS] for i in CONTROL[:5]])
    check(m.det()!=0,'Zigzag rank')
    return dict(controls=result,rank_columns=COLUMNS,rank_rows=CONTROL[:5],determinant=str(m.det()),
                fixed_support=support(result))


def support(result):
    indices = (69,71,73,76,97)
    edges = [[7,11],[10,11]]
    for i in indices:
        check(DATA[i]['edges'][14:]==edges and DATA[i]['S0']==[8,9,10,11],'Support')
    matrix = Matrix([[Q(result[i]['channels'].get(k,0)) for k in COLUMNS] for i in indices])
    check(matrix.det()!=0,'Fixed support rank')
    return dict(indices=indices,slots=[14,15],edges=edges,determinant=str(matrix.det()))


def catalog():
    available = {}
    for key,old in prior.ROUTES['routes'].items():
        if old['core']!='V8_1':
            continue
        i = int(key)
        paths = prior.chart(i)[0]
        graph = nx.Graph(paths.keys())
        safe = [u for u in range(8) if all(len(path)==2 for edge,path in paths.items() if u in edge)]
        if not old['bare_gap']:
            continue
        for core in LAYOUT:
            if core=='paired_unit':
                if i not in available:
                    for v in safe:
                        reduced = graph.copy()
                        reduced.remove_node(v)
                        reduced.add_edges_from(combinations(graph[v],2))
                        if len(reduced.edges)==12:
                            available.setdefault(i,set()).add((core,(v,)))
                continue
            count = 2 if core=='Z5' else 1
            for removed in combinations(safe,count):
                if any(graph.has_edge(u,v) for u,v in combinations(removed,2)):
                    continue
                reduced = graph.copy()
                for v in removed:
                    reduced.add_edges_from(combinations(list(reduced[v]),2))
                    reduced.remove_node(v)
                if nx.is_isomorphic(nx.Graph(CORES[core]),reduced):
                    check(old['bare_gap'],i)
                    available.setdefault(i,set()).add((core,removed))
    check(len(available)==116 and 163 not in available,len(available))
    check(sum(any(c=='paired_unit' for c,_ in v) for v in available.values())==12,'Complement count')
    check(prior.ROUTES['routes']['163']['bare_gap'],'Unmarked core')
    available[163] = {('V8_1',())}
    return available


@cache
def edge_match(core,edges,slots):
    target = CORES[core]
    check(sorted(slots)==list(range(len(target))),'Permutation')
    if core in ('paired_unit','V8_1'):
        # Compare all maximal minors in complementary order.
        src = prior.incidence(edges,sorted(set(sum(edges,()))))
        dst = prior.incidence(target,sorted(set(sum(target,()))))
        for t in combinations(range(12),len(src[0])):
            left = Matrix([src[j] for j in t]).det()
            right = Matrix([dst[slots[j]] for j in range(12) if j not in t]).det()
            check(left**2==right**2,'Complementary minor')
        return True
    mapping = {}
    for v in set(sum(edges,())):
        choices = [set(target[j]) for edge,j in zip(edges,slots) if v in edge]
        w, = set.intersection(*choices)
        mapping[v] = w
    check(len(set(mapping.values()))==len(mapping),'Vertex map')
    for j,(u,v) in zip(slots,edges):
        check(set(target[j])=={mapping[u],mapping[v]},'Label map')
    return True


def angular_path(rec,rows):
    """Evaluate the exact endpoint substitutions before angular expansion."""
    sys.path.insert(0,str(prior.BULK/'path-end'))
    import endpoint
    weights = endpoint.transform(endpoint.group(rec),[],False)
    result = []
    for setting in SETTINGS:
        x,y,L,V,F,G,K,g,k = map(Q,setting)
        path = ladder(x,y,L,V,F,G,K)
        A,B = x*y,(1-x)*(1-y)
        norm = Q(-(x-y)**14,factorial(14)*rec['denominator'])
        value = Q(0)
        for (h,left,right),c in weights.items():
            u,v,w,a,b = left
            t = vertex(*right[:3],x,y,L,V,F)/(A**right[3]*B**right[4])
            if w:
                check(not b,'Expected one hub factor')
                t *= path(v,w,h,u,a)
                for j in (v,w,h):
                    t *= Q(factorial(7-j),factorial(j-1))
            else:
                t *= vertex(a,b,h,x,y,L,V,F)
            value += c*t
        letters = dict(G=G,K=K,g=g,k=k)
        expected = sum(Q(c)*x**i*(x-1)**j*y**a*(y-1)**d/(x-y)**r*F**n*L**s*V**t
                       *prod(letters[l] for l in f) for i,j,a,d,r,n,s,t,f,c in rows)
        check(value*norm==expected,'Endpoint summation')
        result.append(str(expected))
    return result


def verify(i,choices,directory):
    row = json.loads((directory/f'{i}.json').read_text())
    metadata,rec = json.loads((directory/f'{i}.scalar.json').read_text())
    plane = json.loads((directory/f'{i}.plane.json').read_text())
    check(i==row['index'] and all(row[k]==v for k,v in metadata.items()),'Input')
    route = row['route']
    check((route['core'],tuple(route['centers'])) in choices,'Tried unlisted route')
    edge_match(route['core'],tuple(map(tuple,route['edges'])),tuple(route['target_slot']))
    check(rec['terms']==sorted(rec['terms']),'Scalar ordering')
    target = 'dual_path' if i==163 else route['core']
    check(row['scalar_sha256']==prior.digest(rec) and rec['target']==target,'Scalar checksum')
    check(row['scalar_terms']==len(rec['terms']) and rec['denominator']>0,'Scalar support')
    check(row['plane_sha256']==prior.digest(sorted(plane)) and row['plane_rows']==len(plane),'Plane')
    check(row['diagonal_terms']==0 and set(row['channels'])<=set(COLUMNS),'Output')
    solve = prior.original(i)
    for point in row['density_checks']:
        t = list(map(Q,point['resistances']))
        check(solve(t)[0]*Q(point['U'])**8==prod(t)*Q(point['complete_numerator']),'Original')
    checks = prior.convergence(rec['core_edges'],rec['q'],rec['terms'])
    density = [compare(row,rec,x[:len(rec['core_edges'])]) for x in POINTS]
    formal = angular_path(rec,plane) if i==163 else [angular(rec,plane,s) for s in SETTINGS]
    check(any(Q(v) for v,_ in density) or not rec['terms'],'Vacuous test')
    return dict(index=i,core=route['core'],scalar_terms=len(rec['terms']),plane_terms=len(plane),
                convergence_margin=checks['minimum'],determinants=sum(v for _,v in density),
                chart_values=[x for x,_ in density],plane_values=formal,channels=row['channels'],
                scalar_sha256=row['scalar_sha256'],plane_sha256=row['plane_sha256'])


@cache
def bounds():
    # Geometric series at x=1/2 for 1/(1+x), with a nonnegative even remainder.
    precision = 150
    ends = {'1':(Q(1),Q(1))}
    for s in (3,5,7):
        scale = Q(2**(s-1),2**(s-1)-1)
        part = sum(Q(2*(-2)**j*comb(m,j),3**(m+1)*(j+1)**s)
                   for m in range(precision) for j in range(m+1))
        ends['z'+str(s)] = scale*part,scale*(part+Q(1,3**precision))
    ends['z3*z3'] = tuple(x*x for x in ends['z3'])
    return ends


def distances(table):
    unit = 2**180
    groups = {}
    for row in table:
        terms = row['channels']
        vec = tuple(Q(terms.get(k,0)) for k in COLUMNS)
        low = high = Q(0)
        for k,x in zip(COLUMNS,vec):
            ends = [a*x for a in bounds()[k]]
            low += min(ends)
            high += max(ends)
        if high<0:
            low,high = -high,-low
            sign = -1
        else:
            sign = int(low>0)
        check(sign or low==high==0,'Indecisive sign')
        a = int(low*unit)
        check(0<=a<=low*unit<=high*unit<=a+1,'Insufficient precision')
        key = tuple(sign*x for x in vec)
        groups.setdefault(key, (a,[]))[1].append([row['index'],sign])
    ordered = sorted(groups.values())
    gaps = [(b-a-1,g[0][0],h[0][0]) for (a,g),(b,h) in zip(ordered,ordered[1:])]
    check(all(d>0 for d,_,_ in gaps),'Unresolved absolute distance')
    return dict(denominator=str(unit),distinct_magnitudes=len(ordered),
                minimum_gap=min(gaps,default=None),cells=ordered)



def frame_support(table):
    indices = (97,98,100,102,109)
    slots = (8,10,12,13,14,15)
    rows = {r['index']:r['channels'] for r in table}
    if not set(indices)<=rows.keys():
        return None
    for i in indices:
        edges = DATA[i]['edges']
        check(DATA[i]['S0']==[8,9,10,11],'Source labels')
        check(all(j in slots for j,e in enumerate(edges) if max(e)>=9),'Universal support')
    matrix = Matrix([[Q(rows[i].get(k,0)) for k in COLUMNS] for i in indices])
    check(matrix.det()!=0,'Frame rank')
    return dict(indices=indices,slots=slots,determinant=str(matrix.det()))


def report(table,summary):
    table = sorted(table,key=lambda item:item['index'])
    check(len(table)==len({r['index'] for r in table}),'Duplicate')
    ctr = Counter(t['core'] for t in table)
    for i,item in summary['controls'].items():
        observed, = [r['channels'] for r in table if r['index']==int(i)]
        check(observed==item['channels'],'Finite part')
    counts = {key:sum(t[key] for t in table) for key in ('scalar_terms','plane_terms','determinants')}
    records = []
    for row in table:
        records.append([row['index'],row['core'],row['scalar_terms'],row['plane_terms'],
                        row['determinants'],prior.digest(row)])
    return dict(cases=len(table),cores=ctr,counts=counts,
                minimum_convergence_margin=min(t['convergence_margin'] for t in table),
                chart_points=POINTS,formal_settings=SETTINGS,
                checked_columns='index, core, scalar terms, plane terms, determinants, SHA-256 of replay',
                checked=records,intervals=distances(table),periods=summary,frame_support=frame_support(table),
                channels={str(r["index"]):r["channels"] for r in table})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path,help='Directory populated by path_bare.py')
    parser.add_argument('--indices',nargs='+',type=int,help='Partial batch including all nine controls')
    args = parser.parse_args()
    choices = catalog()
    records = []
    for i in sorted(args.indices or choices):
        print(i,file=sys.stderr,flush=True)
        records.append(verify(i,choices[i],args.directory))
    print(json.dumps(report(records,controls(args.directory)),sort_keys=True,indent=1))


if __name__=='__main__':
    main()
