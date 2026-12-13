"""Rational inverse-chart checks for the bulk3-angular proof and physical ranks."""
from collections import Counter
from itertools import combinations,product
from math import prod
from pathlib import Path
from hashlib import sha256
from argparse import ArgumentParser
import json
import sys

from flint import fmpq as Q, fmpq_mat as Matrix
import networkx as nx

ROOT = Path(__file__).resolve().parents[2]
CG = ROOT/'explore/circuit-general'
BULK = CG/'bulk3-angular'
DATA = json.loads((CG/'fiveloop/enum_d3.json').read_text())['bulk3']
ROUTES = json.loads((BULK/'routes.json').read_text())


def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def digest(data):
    return sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def incidence(edges, vertices):
    return [[int(v==a)-int(v==b) for v in vertices[:-1]] for a,b in edges]


def original(index):
    """Solve the original currents and signed density using a reverse-order tree."""
    edges = tuple(map(tuple, DATA[index]['edges']))
    inc = incidence(edges, list(range(12)))
    selection = []
    for j in reversed(range(16)):
        if Matrix([inc[k] for k in selection+[j]]).rank()>len(selection):
            selection.append(j)
    chords = [e for e in range(16) if e not in selection]
    inv = Matrix([inc[e] for e in selection]).inv()
    coefficients = -Matrix([inc[e] for e in chords])*inv
    cycles = [[int(c==e) if e in chords else int(coefficients[r,selection.index(e)])
               for e in range(16)] for r,c in enumerate(chords)]
    if Matrix(Matrix(inc).transpose().tolist()+cycles).det()<0:
        cycles[0] = [-x for x in cycles[0]]
    C = Matrix(cycles)
    check(C*Matrix(inc)==Matrix(5,11), 'Cycle orientation')
    initial = Matrix([[inv[8+a,selection.index(j)] if j in selection else 0
                       for a in range(3)] for j in range(16)])

    def evaluate(t):
        metric = Matrix([[x*t[j] for j,x in enumerate(row)] for row in cycles])
        U = metric*C.transpose()
        current = initial-C.transpose()*(U.inv()*(metric*initial))
        one = Matrix([[row[j]*current[j,a] for j in range(15)]
                      for a in range(3) for row in cycles])
        return -one.det()*prod(t[:-1])/U.det()**3,current
    return evaluate


def rules():
    powers = [(i,j) for i in range(6) for j in range(6-i)]
    points = [(Q(7-i,8),Q(j+1,8)) for i,j in powers]
    V = Matrix([[m**a*n**b for m,n in points] for a,b in powers])
    rhs = Matrix([[Q(1,(b+1)*(a+b+2))] for a,b in powers])
    weights = V.inv()*rhs
    check(V*weights==rhs, 'Triangle moments')
    triangle = [(m,n,weights[i,0]) for i,(m,n) in enumerate(points)]
    shares = [(Q(i,5),Q(w,24)) for i,w in zip(range(1,5),(11,1,1,11))]
    for i in range(4):
        check(sum(w*u**i for u,w in shares)==Q(1,i+1), 'Interval moments')
    return triangle,shares


def inverse_star(x,y,z):
    P = x+y+z
    return x*y/P, x*z/P, y*z/P


def chart(index):
    """Suppress each full series chain at once. Retain labelled triangle sides."""
    row = DATA[index]
    center = ROUTES['routes'].get(str(index), {}).get('centers', [])
    G = nx.Graph(row['edges'])
    paths = {}
    for u in range(8):
        for v in G[u]:
            p = [u,v]
            while p[-1]>=8:
                (w,) = set(G[p[-1]])-{p[-2]}
                p.append(w)
            if p[-1]>u:
                paths[u,p[-1]] = tuple(p)
    check(len(paths)==12 and sum(len(p)-1 for p in paths.values())==16, index)
    fresh = Counter(paths.keys())
    sides = {}
    remaining = set(range(8))
    for v in center:
        remaining.remove(v)
        check(all(w<8 and w not in center for w in G[v]), 'Sourced or adjacent star')
        outside = nx.Graph([e for e in fresh if v not in e])
        check(set(outside)==remaining and nx.is_connected(outside),'Exterior')
        neighbors = sorted(G[v])
        for w in neighbors:
            del fresh[tuple(sorted((v,w)))]
        sides[v] = list(combinations(neighbors,2))
        fresh.update(sides[v])
    return paths, sides, fresh


def fibre(index,times,slots):
    """Inverse two triangle chains and one parallel pair in original coordinates."""
    solve = original(index)
    paths,sides,fresh = chart(index)
    check(sorted(fresh.values())==[1]*10+[2], 'Wrong parallel pair')
    times = dict(zip(sorted(fresh),map(Q,times),strict=True))
    chains = [p for p in paths.values() if len(p)>2]
    check(list(map(len,chains))==[4,4], index)
    original_edges = list(map(tuple,DATA[index]['edges']))
    triangle, interval = rules()
    total = [Q(0)]*(1+len(slots))
    for u,weight in interval:
        def split(e):
            if fresh[e]==2:
                fresh[e] -= 1
                old = times[e]
                times[e] = old/(1-u)
                return old/u
            return times[e]
        saved = times.copy(),fresh.copy()
        direct = {e:split(e) for e in paths if set(e).isdisjoint(sides)}
        for v,triplet in sides.items():
            xs = inverse_star(*(split(e) for e in triplet))
            for w,x in zip(sorted(set(sum(triplet,()))),xs,strict=True):
                direct[tuple(sorted((v,w)))] = x
        times,fresh = saved
        for (m,n,first),(r,s,second) in product(triangle,repeat=2):
            expanded = direct.copy()
            for path,fracs in zip(chains,((1-m,m-n,n),(1-r,r-s,s))):
                for a,b,f in zip(path,path[1:],fracs):
                    expanded[tuple(sorted((a,b)))] = direct[path[0],path[-1]]*f
            jac = u*(1-u)*(1-m)*(m-n)*n*(1-r)*(r-s)*s
            value,flow = solve([expanded[e] for e in original_edges])
            value *= weight*first*second/jac
            total[0] += value
            for j,k in enumerate(slots):
                total[j+1] += value*flow[divmod(k,3)]
    return total


def scalar(index,rec,times):
    route = ROUTES['routes'][str(index)]
    complement = ROUTES['catalog'][route['core']]['complement']
    order = route['target_slot']
    inc = Matrix(incidence(route['edges'],sorted(set(sum(route['edges'],[])))))
    weighted = Matrix([[v/Q(t) for v in row] for t,row in zip(times,inc.tolist())])
    U = (inc.transpose()*weighted).det()*prod(times)
    q = rec['q']
    value = sum(c*prod(t**(q-alpha[i] if complement else alpha[i])
                       for t,i in zip(times,order)) for alpha,c in rec['terms'])
    return value/(Q(rec['denominator'])*U**q)


def sharp():
    from math import factorial
    from fractions import Fraction
    import os
    os.environ.setdefault('SV_WMAX','7')
    sys.path.insert(0,str(CG/'graphical'))
    import seq
    r = next(r for r in ROUTES['routes'].values() if r['core']=='V8_1')
    target = ROUTES['catalog']['V8_1']['target_edges']
    table = json.loads((CG/'fiveloop/tables/V8_1_q3.json').read_text())
    matcher = nx.algorithms.isomorphism.GraphMatcher(nx.Graph(table['edges']),nx.Graph(r['edges']))
    iso = next(matcher.isomorphisms_iter())
    dual = [target[r['target_slot'][r['edges'].index(sorted((iso[u],iso[v])))]] for u,v in table['edges']]
    rows = []
    slots = (0,1,2,3,13)
    columns = ('1','z3','z5','z3*z3','z7')
    for j in slots:
        alpha, expected = table['values'][j]
        weights = seq.merge([(*e,a) for e,a in zip(dual,alpha)])
        plan = seq.plan(weights,3,2,3,(0,1,4,5))
        prefactor = Fraction(prod(factorial(a-1) for a in alpha),2)
        got = {'*'.join(m) or '1':str(c*prefactor) for m,c in seq.run(plan).items() if c}
        check(got==expected and set(got)<=set(columns), (j,got,expected))
        rows.append([Q(got.get(k,0)) for k in columns])
    det = Matrix(rows).det()
    check(det==Q(-245,1024), 'Unexpected determinant')
    faces = convergence(table['edges'],3,[table['values'][i] for i in slots])
    return dict(indices=slots,columns=columns,determinant=str(det),convergence=faces)


def ordered_routes():
    """Test every selected terminal by incidence minors after tracing entire chains."""
    catalog = ROUTES['catalog']
    bare = set(ROUTES['bare_included'])|set(ROUTES['bare_outside'])
    current = set(ROUTES['first_current_included'])|set(ROUTES['first_current_outside'])
    check(len(bare)==299 and len(current)==319 and bare<=current, 'Baseline counts')
    skels = {s['name']:nx.Graph(s['edges']) for s in json.loads((CG/'fiveloop/skel5.json').read_text())}
    seen = set()
    maps = []
    for i in sorted(current):
        row = DATA[i]
        paths,_,fresh = chart(i)
        check(row['index']==i and nx.is_isomorphic(nx.Graph(list(paths)),skels[row['core']]),i)
        if str(i) not in ROUTES['routes']:
            check(i in ROUTES['first_current_outside'],i)
            continue
        r = ROUTES['routes'][str(i)]
        edges = sorted(fresh)
        check(sorted(r['target_slot'])==list(range(len(edges))),i)
        check(edges==list(map(tuple,r['edges'])) and (i in bare)==r['bare_gap'],i)
        key = row['core'],tuple(edges),tuple(r['target_slot'])
        if key in seen:
            continue
        seen.add(key)
        target = catalog[row['core']]
        reciprocal = target['complement']
        other = [target['target_edges'][slot] for slot in r['target_slot']]
        A = incidence(edges,sorted(set(sum(edges,()))))
        B = incidence(other,sorted(set(sum(other,[]))))
        universe = set(range(len(edges)))
        trees,checks = 0,0
        for selected in combinations(universe,len(A[0])):
            image = sorted(universe-set(selected)) if reciprocal else selected
            left = Matrix([A[j] for j in selected]).det()**2
            right = Matrix([B[j] for j in image]).det()**2
            check(left==right,(i,selected))
            trees += int(left)
            checks += 1
        check(trees==r['trees'],i)
        maps.append(dict(index=i,trees=trees,checks=checks))
    check(len(maps)==6,'Number of distinct terminal charts')
    return dict(bare=len(bare),current=len(current),maps=maps)


def convergence(edges,q,terms):
    """Test all vertices' proper induced subgraphs with cycles, and each edge."""
    vs = sorted(set(sum(map(list,edges),[])))
    cuts = []
    for k in range(3,len(vs)):
        for subset in combinations(vs,k):
            js = [j for j,(x,y) in enumerate(edges) if x in subset and y in subset]
            graph = nx.Graph([edges[j] for j in js])
            if len(js)>=k and len(graph)==k and nx.is_connected(graph):
                cuts.append((js,(len(js)-k+1)*q))
    low = q
    for alpha,c in terms:
        check(len(alpha)==len(edges) and c and sum(alpha)==(len(edges)-len(vs)+1)*q, alpha)
        low = min(low,min(alpha),q-max(alpha),min(sum(alpha[j] for j in js)-n for js,n in cuts))
    check(low>0,'Nonconvergent monomial')
    return dict(tuples=len(terms),minimum=low,induced_faces=len(cuts))


def tensor(d):
    """Check incidence and symmetries in the basis of differences to the last source."""
    edges = list(map(tuple,d['original']['edges']))
    vector = [x for rows in d['first_current_coefficients'] for x in rows]+[d['bare_coefficient']]
    columns = sorted(set().union(*vector))
    coefficients = Matrix([[Q(entry.get(k,0)) for k in columns] for entry in vector])
    # Transport dipoles by sending both endpoints, including the sink.
    rows = []
    for a in range(3):
        for v in range(12):
            row = [0]*49
            for e,(x,y) in enumerate(edges):
                row[3*e+a] = int(x==v)-int(y==v)
            row[-1] = int(v==11)-int(v==8+a)
            rows.append(row)
    G = nx.Graph(edges)
    count = 0
    for p in nx.algorithms.isomorphism.GraphMatcher(G,G).isomorphisms_iter():
        count += 1
        reversal = prod(1 if p[x]<p[y] else -1 for x,y in edges)
        sign = reversal*(-1)**sum(p[i]>p[j] for i,j in combinations(range(8),2))
        check(sign==1 or not d['bare_coefficient'], 'Bare symmetry')
        for e,(x,y) in enumerate(edges):
            image = edges.index(tuple(sorted((p[x],p[y]))))
            for a in range(3):
                row = [0]*49
                if p[8+a]!=11:
                    row[3*image+p[8+a]-8] += 1
                if p[11]!=11:
                    row[3*image+p[11]-8] -= 1
                row[3*e+a] -= sign*(1 if p[x]<p[y] else -1)
                rows.append(row)
    constraints = Matrix(rows)
    check((constraints*coefficients)==Matrix(len(rows),len(columns)), 'Failed current identity')
    check(count==d['automorphisms'] and constraints.rank()==d['rank'],'Rank')
    check(coefficients.rank()==d['exact_checks']['row_rank'],'Period rank')
    for k in list(d['independent_slots'])+[48]:
        rows.append([int(j==k) for j in range(49)])
    check(Matrix(rows).rank()==49,'Missing current coefficient')
    check(all(8*coefficients[47,j]==3*coefficients[48,j] for j in range(len(columns))),
          'Dipole factor')
    return dict(automorphisms=count,equations=constraints.nrows(),rank=constraints.rank(),
                channels=columns,row_rank=coefficients.rank())


def replay(index,cache=None,*,label=None):
    """Reconstruct or authenticate the target Schwinger records."""
    sys.path.insert(0,str(BULK))
    import direct
    doc = label or ('direct' if index==307 else 'bare')
    d = json.loads((BULK/f'{doc}_{index}.json').read_text())
    check(d['index']==index and d['original']==DATA[index], 'Original record')
    route = direct.build()['routes'][index]
    entries = d['integrations']
    chain = None
    for entry in entries:
        k = entry['slot']
        name = f'v8bare{index}' if k is None else f'v8first{index}_{k}'
        path = cache/(name+'.json') if cache else None
        if path and path.is_file():
            rec = json.loads(path.read_text())
        else:
            if chain is None:
                obj = direct.SparseEngine(DATA[index],tree=tuple(d['cycle_tree']))
                chain = direct.ChainCurrentPeriods(obj)
                chain.prepare()
            p = chain.base if k is None else chain.numerator(*divmod(k,3))
            rec = direct.scalar(obj,route,p,8+int(k is not None))[0]
        check(digest(dict(rec,terms=sorted(rec['terms'])))==entry['scalar_sha256'],name)
        yield name,entry,rec


def calibrate():
    import contextlib
    sys.path.insert(0,str(CG/'zigzag-angular'))
    from ladder_regulator_check import calibrate
    with contextlib.redirect_stdout(sys.stderr):
        bank,rows,tables = calibrate()
    return bank,rows


def euler(name,entry,rec,calibration,cache=None):
    """Recombine every Laurent coefficient in the original free row space."""
    from ladder_regulator_check import backend,strings,equations
    from regulator import add_multiple
    bank,originals = calibration
    path = cache/(name+'rows.json') if cache else None
    if path and path.is_file():
        rows = json.loads(path.read_text())
    else:
        rows = backend(rec['target']).from_record(rec)
    check(digest(sorted(rows))==entry['plane_sha256'], name+' plane')
    witnesses = {}
    for power,row in equations(rows).items():
        remainder,proof = bank.clear(row)
        check(not remainder,(name,power,remainder))
        raw = {}
        for label,c in proof.items():
            add_multiple(raw,originals[label],c)
        check(raw==row,(name,power,'Witness'))
        channels = strings(bank.evaluate(proof))
        expected = {} if power<0 else entry['channels']
        check(channels==expected,(name,power,channels,expected))
        if power==0:
            print(name,channels,file=sys.stderr,flush=True)
        witnesses[str(power)] = strings(proof)
    check('0' in witnesses,(name,'Missing finite coefficient'))
    return dict(powers=sorted(map(int,witnesses)),witness_sha256=digest(witnesses))



def controls():
    """Physical ranks with all orientations and the first edge choice fixed."""
    doc = json.loads((BULK/'direct_rank.json').read_text())
    bare = []
    for i in (236,286,288,307):
        label = 'direct' if i==307 else 'bare'
        d = json.loads((BULK/f'{label}_{i}.json').read_text())
        bare.append([Q(d['bare_coefficient'].get(k,0)) for k in doc['columns']])
        for v in (8,9,10):
            signed = [[e,1 if x==v else -1] for e,(x,y) in enumerate(DATA[i]['edges'])
                      if v in (x,y)]
            check(signed==doc['cuts'][str(i)][v-8],i)
    check(DATA[307]['edges'][1]==[0,2],'Wrong fifth row')
    out = []
    for a in range(3):
        extra = [Q(d['first_current_coefficients'][1][a].get(k,0)) for k in doc['columns']]
        det = Matrix(bare+[extra]).det()
        check(det and str(det)==doc['checks'][a]['determinant'],a)
        out.append(str(det))
    return out


def signs(d):
    """Euler-Maclaurin with a remainder bounded by the final correction."""
    from math import comb,factorial
    N = 64
    B = [Q(1)]
    for m in range(1,25):
        B.append(-sum(c*comb(m+1,j) for j,c in enumerate(B))/(m+1))
    limits = {'1':(Q(1),Q(1))}
    for s in (3,5,7):
        center = (sum(Q(1,n**s) for n in range(1,N))+
                  Q(1,(s-1)*N**(s-1))+Q(1,2*N**s))
        for m in range(2,25,2):
            correction = B[m]*prod(range(s,s+m-1))/(factorial(m)*N**(s+m-1))
            center += correction
        limits[f'z{s}'] = (center-abs(correction),center+abs(correction))
    limits['z3*z3'] = tuple(x*x for x in limits['z3'])
    rows = [d['bare_coefficient']]+[v for row in d.get('first_current_coefficients',[]) for v in row]
    out = []
    for row in rows:
        intervals = [sorted(Q(c)*v for v in limits[k]) for k,c in row.items()]
        if not intervals:
            out.append(0)
        else:
            lo,hi = map(sum,zip(*intervals))
            check(hi<0 or lo>0,'Unresolved sign')
            out.append(1 if lo>0 else -1)
    check(out==d['exact_checks']['signs'],'Incorrect sign')
    return dict(minus=out.count(-1),zero=out.count(0),plus=out.count(1))


def inspect(index,cache,calibration,*,label=None):
    label = label or ('direct' if index==307 else 'bare')
    d = json.loads((BULK/f'{label}_{index}.json').read_text())
    slots = [v['slot'] for v in d['integrations'] if v['slot'] is not None]
    points = [(2,3,5,7,11,13,17,19,23,29,31),(7,2,9,3,5,8,11,13,6,4,1)]
    expected = [fibre(index,t,slots) for t in points]
    checks = []
    for j,(name,entry,rec) in enumerate(replay(index,cache,label=label)):
        print(name,file=sys.stderr,flush=True)
        output = [scalar(index,rec,t) for t in points]
        check(output==[row[j] for row in expected],name+' density')
        k = entry['slot']
        channel = (d['bare_coefficient'] if k is None else
                   d['first_current_coefficients'][k//3][k%3])
        check(channel==entry['channels'],name+' channels')
        faces = convergence(rec['core_edges'],rec['q'],rec['terms'])
        row = dict(slot=k,convergence=faces,densities=list(map(str,output)))
        if calibration:
            row['euler'] = euler(name,entry,rec,calibration,cache)
        checks.append(row)
    result = dict(index=index,signs=signs(d),integrals=checks)
    if 'first_current_coefficients' in d:
        result['tensor'] = tensor(d)
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path,help='Optional scalar and plane archives checked by SHA-256')
    parser.add_argument('--quick',action='store_true',help='Skip the last real Euler integral')
    args = parser.parse_args()
    result = dict(routes=ordered_routes(),V8_1=sharp(),physical=controls())
    calibration = None if args.quick else calibrate()
    result['cases'] = [inspect(i,args.cache,calibration) for i in (236,286,288,307)]
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
