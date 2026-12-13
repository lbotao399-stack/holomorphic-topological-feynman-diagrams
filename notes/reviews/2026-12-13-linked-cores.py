"""Independent grounded checks on the linked-core integrations."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product,permutations
from math import prod
from pathlib import Path
from random import Random
from runpy import run_path
import json
import sys

from flint import fmpz_mat, fmpq_mat, fmpq
import networkx as nx

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]/'explore/five-d-cs-costello/order-six'
FOLDER = BASE/'links'
GRAPHS = json.loads((BASE/'census/graphs_10.json').read_text())


def get_shapes(archive):
    result = {}
    for idx,(m,edges,slots,terminals) in archive['geometry'].items():
        s,i,j = m
        assert len(edges)==8
        paths = GRAPHS[int(idx)]['chains']
        lengths = {frozenset((p[0],p[-1])):p[1:-1] for p in paths}
        assert len(lengths)==15
        assert [k for k,p in enumerate(edges) if lengths[frozenset(p)]]==[i,j]
        assert [lengths[frozenset(edges[k])][0]-10 for k in (i,j)]==slots
        nodes = {v for e in edges for v in e}
        outside = [p for p in lengths if len(p&nodes)==1]
        assert len(outside)==2 and {next(iter(p&nodes)) for p in outside}==set(terminals)
        labels = {v:i for i,v in enumerate(terminals)}
        for e in edges:
            for v in e:
                labels.setdefault(v,len(labels))
        assert len(labels)==6
        pairs = tuple(tuple(labels[v] for v in e) for e in edges)
        assert result.setdefault(s,pairs)==pairs
    return result


def evaluate(row,args):
    return sum(term[0]*prod(x**i for x,i in zip(args,term[1:]) if i) for term in row)


def local_chart(edges,marks,forms,seed):
    rng = Random(seed)
    vertices = nx.Graph()
    columns = []
    labels = []
    chord_slots = []
    for e,(a,b) in enumerate(edges):
        path = (a,6+marks.index(e),b) if e in marks else (a,b)
        start = len(columns)
        labels.append(start)
        if a in vertices and b in vertices and nx.has_path(vertices,a,b):
            chord_slots.append(start)
        vertices.add_edge(a,b)
        columns.extend(zip(path,path[1:]))
    assert len(chord_slots)==3
    # Label 1 is the grounded socket. The two added vertices are
    # explicit bivalent source vertices on the subdivided graph.
    keep = [0,2,3,4,5,6,7]
    B = fmpz_mat([[int(a==v)-int(b==v) for a,b in columns] for v in keep])
    Z,rank = B.nullspace()
    assert rank==3
    C = fmpz_mat([[Z[i,j] for i in range(10)] for j in range(3)])
    orient = fmpz_mat([[C[j,i] for i in chord_slots] for j in range(3)]).det()
    assert abs(orient)==1
    if orient<0:
        for j in range(10):
            C[0,j] = -C[0,j]
    t = rng.sample(range(1,47),10)
    x,y = rng.sample(range(-8,8),2)
    R = fmpz_mat([[w*int(i==j) for j in range(10)] for i,w in enumerate(t)])
    M = C*R*C.transpose()
    U = int(M.det())
    source = fmpz_mat([[x,y,1]]+[[0,0,0]]*4+[[1,0,0],[-1,-1,0]])
    weights = fmpq_mat(R).inv()
    V = (B*weights*B.transpose()).inv()*source
    I = weights*B.transpose()*V
    assert B*I==source and not C*R*I
    determinant = int((B*weights*B.transpose()).det()*prod(t))
    assert U==determinant
    pol = [U,U*V[0,2],U*(V[0,0]-x*V[0,2]),U*(V[0,1]-y*V[0,2])]
    # Use d(sum t), six holomorphic rows and three exterior rows.
    leading = [[1]*10]+[[C[i,j]*I[j,a] for j in range(10)] for a in range(2) for i in range(3)]
    beta = [[C[i,j]*I[j,2] for j in range(10)] for i in range(3)]
    metric = [[[C[i,e]*C[j,e] for e in range(10)] for j in range(3)] for i in range(3)]
    inverse = fmpq_mat(M).inv()
    q = fmpq_mat(leading+beta).det()
    l = fmpq(0)
    for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
        for a,b in product(range(3),repeat=2):
            l += inverse[a,b]*fmpq_mat(leading+[metric[i][a],metric[b][j],beta[k]]).det()
    sign = (-1)**sum(7-e for e in marks)
    power = (sum(forms[4][0][1:9])+2)//3 if forms[4] else 2
    pol.extend([sign*l*U**power/sum(t),sign*q*U**3/sum(t)])
    totals = [sum(t[k:k+1+int(e in marks)]) for e,k in enumerate(labels)]
    shares = [Q(t[labels[j]+1],totals[j]) for j in marks]
    expected = [evaluate(row,totals+shares+[x,y]) for row in forms]
    assert expected==list(map(lambda a:Q(str(a)),pol)), (marks,expected,list(map(str,pol)))
    return [str(p) for p in pol]


from flint import fmpz_mpoly_ctx
from math import factorial
sys.path.insert(0,str(BASE.parents[1]/'circuit-general/cores'))
import odd_three_point, cores
PREV = run_path(str(HERE/'2026-12-13-parallel-links.py'))
RING = fmpz_mpoly_ctx.get(tuple('uzpghabjcdrt'))
EIGHT = fmpz_mpoly_ctx.get(tuple('ABCDEFGHrs'))


def parse(index,data):
    m,edges,slots,sockets = data['geometry'][str(index)]
    paths = GRAPHS[index]['chains']
    labels = {frozenset((p[0],p[-1])):p[1]-10 for p in paths if len(p)==3}
    right = tuple(map(tuple,edges))
    unknown = set(range(10))-{v for e in edges for v in e}
    all_edges = nx.Graph((p[0],p[-1]) for p in paths)
    d,c = (next(k for k in all_edges[t] if k in unknown) for t in sockets)
    choices=[]
    for a,b in permutations(unknown-{c,d}):
        left = ((a,b),(a,c),(a,d),(b,c),(b,d))
        marked = tuple(i for i,e in enumerate(left) if frozenset(e) in labels)
        ids = tuple(labels[frozenset(left[j])] for j in marked)
        choices.append((marked,left,ids+tuple(slots)))
    marks,left,ids = min(choices)
    return marks,tuple(m),left,right,ids,((d,sockets[0]),(c,sockets[1]))


@cache
def normalized(m):
    _,_,_,_,_,left = PREV['side'](m)
    u,z,p,g,h,a,b,j,c,d,r,t = RING.gens()
    x,y = c*b*g-a*u,j-a*z-b*(d*g+h)
    X,Y = -x,c*(j-a*z-b*h)-a*d*u
    L = sum(int(k)*x**int(w[7])*y**int(w[8]) for w,k in left.terms())
    # r,t mark which coefficient of the right local L is used
    # (total degree three is reserved for Q).
    right = sum(X**i*Y**k*c**(3-i-k)*r**i*t**k for i in range(3) for k in range(3-i))
    return -a*(right*(u*L+(a*u+2*c*b*g)*p)+c**3*r**3*b*(3*u*L+(9*a*u+6*c*b*g)*p))


@cache
def simplex(a,b,j):
    assert a>0
    return Q(factorial(a-1)*factorial(j))/prod(Q(1,2)+i for i in range(b,b+a+j+2))


def beta(n,r):
    return Q(factorial(n-1))/prod(r+j for j in range(n))


@cache
def on_left(m,x,y,z):
    _,_,n,w,q,_ = PREV['side'](m)
    N = x+y+z
    assert N>0
    poly = (-n)**x*(-w)**y*q**z
    indices = Counter()
    for mon,c in poly.terms():
        row = tuple(1+int(a)+int(e in m) for e,a in enumerate(mon[:5]))
        r,t = map(int,mon[5:7])
        indices[row]+=Q(int(c),(r+1)*(t+1))
    out = [Q(0),Q(0)]
    for row,c in indices.items():
        if c:
            for k,v in enumerate(PREV['position'](row)):
                out[k]+=c*v/beta(N,Q(7,2))
    return tuple(out)


@cache
def weights(m):
    group = {}
    for powers,w in normalized(m).terms():
        x,y,z,r,s,a,b,j,c,d,u,v = map(int,powers)
        coeff = int(w)*simplex(a,b,j)/8
        key = (r,s,u,v,c,d)
        row = group.setdefault(key,[Q(0),Q(0)])
        for k,p in enumerate(on_left(m,x,y,z)):
            row[k]+=p*coeff
    return {k:v for k,v in group.items() if any(v)}


def coeffs(rows):
    return EIGHT.from_dict({tuple(w[:10]):n for n,*w in rows})


def shape_data(entries):
    B,F,V,W,L,Q0 = entries
    p = (sum(L[0][1:9])+2)//3 if L else 2
    grouped = {(x,y):coeffs([r for r in L if tuple(r[-2:])==(x,y)])
               for x in range(3) for y in range(3-x)}
    grouped[3,0] = coeffs(Q0)
    return p,coeffs(V),coeffs(W),grouped


from operator import itemgetter

@cache
def alignment(edges):
    slots = {frozenset(e):i for i,e in enumerate(edges)}
    for name,target in cores.FAMILIES.items():
        maps = tuple(sorted(tuple(slots[frozenset((p[i],p[j]))] for i,j in target) for p in
                         nx.isomorphism.GraphMatcher(nx.Graph(target),nx.Graph(edges)).isomorphisms_iter()))
        if maps:
            return name,tuple(itemgetter(*v) for v in maps)
    raise ValueError(edges)


def simplex_coeffs(shape,edges,rows,keys):
    tag,i,j = shape
    name,maps = alignment(edges+((0,1),))
    p,V,W,fields = shape_data(rows)
    orbits = {}
    reduced = {}
    for key in sorted(keys):
        x,y,u,v = key
        block = fields[u,v]
        if not block:
            continue
        f = 4 if u==3 else 2+p
        r = x+y+Q(3 if u==3 else 1,2)
        scale = Q(1)/beta(f,r)
        poly = V**x*W**y*block
        for k in (8,9):
            d,poly = poly.integral(k)
            poly=poly.subs({k:1})
            scale/=int(d)
        terms = Counter()
        for e,val in poly.terms():
            powers = tuple(int(w)+1+int(k in (i,j)) for k,w in enumerate(e[:8]))+(f,)
            assert sum(powers)==4*(r+f)
            if powers not in orbits:
                orbits[powers] = min(row(powers) for row in maps)
            terms[orbits[powers]]+=int(val)
        for powers,n in terms.items():
            if n:
                reduced.setdefault((name,powers),{})[key]=scale*n
    return reduced


from flint import fmpq_mpoly_ctx
from functools import lru_cache
from halfq import gamma

TRI = fmpq_mpoly_ctx.get(('u','v','w'))


def rat(x):
    return fmpq(x.numerator,x.denominator)


@lru_cache(maxsize=2048)
def star(row,q):
    poly = odd_three_point._unit_star(row,q)
    return TRI.from_dict({tuple(int(v)+64 for v in e):rat(x) for e,x in poly.items()})


@lru_cache(maxsize=1024)
def pair(rows,q):
    return star(rows[0],q)*star(rows[1],q)


@lru_cache(maxsize=32768)
def measure(a,b,c,q):
    return tuple(map(rat,odd_three_point._with_measure(a,b,c,q)))


@lru_cache(maxsize=175000)
def period(name,powers):
    q = Q(sum(powers),4)
    if name=='K33':
        stores = tuple(sorted((tuple(q-v for v in row)
            for row in zip(powers[:3],powers[3:6],powers[6:])),reverse=True))
        poly = pair(stores[:2],q)*star(stores[2],q)
        shift = (192,192,192)
        coeff = fmpq(1)
    else:
        poly = pair((powers[:3],powers[3:6]),q)
        shift = (128+2*powers[7],128+2*powers[8],128)
        coeff = rat(prod(gamma(v)[0] for v in powers[6:]))
    ans = [fmpq(0),fmpq(0)]
    for (a,b,c),v in poly.terms():
        x,y = measure(int(a)-shift[0],int(b)-shift[1],int(c)-shift[2],q)
        ans[0]+=v*x
        ans[1]+=v*y
    return tuple(x*coeff for x in ans)


def right_profiles(shape,edges,rows,keys):
    table = simplex_coeffs(shape,edges,rows,keys)
    totals = {}
    counts = Counter()
    for (name,powers),coeffs in sorted(table.items(),key=lambda e:sum(e[0][1])):
        level = Q(sum(powers),4)
        counts[str(level)]+=1
        a,b=period(name,powers)
        if counts[str(level)]==1:
            assert (a,b)==tuple(map(rat,odd_three_point.integrate(name,powers,level)))
        for key,x in coeffs.items():
            dest = totals.setdefault(key,[fmpq(0),fmpq(0)])
            dest[0]+=rat(x)*a
            dest[1]+=rat(x)*b
    return counts,{k:tuple(Q(str(v)) for v in vals) for k,vals in totals.items()}


def integral(m,profiles):
    coefficients = {}
    for key,(x,y) in weights(m).items():
        a,b = profiles.get(key[:4],(0,0))
        out = coefficients.setdefault(key[4:],[Q(0)]*3)
        out[0]+=a*x
        out[1]+=b*x+a*y
        out[2]+=b*y
    return {k:v for k,v in sorted(coefficients.items()) if any(v)}


def orientation(left,right,links,original):
    slots = {}
    for e,(a,b) in enumerate(original):
        slots[a,b] = (e,1)
        slots[b,a] = (e,-1)
    paths = {}
    for a,b in (*left,*right,*links):
        if (a,b) in slots:
            paths[a,b] = [slots[a,b]]
        else:
            x, = [k for k in range(10,14) if (a,k) in slots and (k,b) in slots]
            paths[a,b] = [slots[a,x],slots[x,b]]
    perm = [i for p in paths.values() for i,sgn in p]
    assert sorted(perm)==list(range(19))
    tails = sum(len(e)-1-j for e in (left,right) for j,p in enumerate(e) if len(paths[p])==2)
    def directed(path):
        row = [0]*19
        for a,b in zip(path,path[1:]):
            if (a,b) in paths:
                for e,w in paths[a,b]:
                    row[e]+=w
            else:
                for e,w in paths[b,a]:
                    row[e]-=w
        return row
    a,b = left[0]
    c,d = left[1][1],left[2][1]
    C = [directed((a,b,c,a)),directed((a,d,b,a))]
    tree = nx.Graph()
    for x,y in right:
        if x in tree and y in tree and nx.has_path(tree,x,y):
            C.append(directed([x]+nx.shortest_path(tree,y,x)))
        else:
            tree.add_edge(x,y)
    source,target = (v for k,v in links)
    C.append(directed([d,a,c]+nx.shortest_path(tree,target,source)+[d]))
    incidence = [[int(v==x)-int(v==y) for x,y in original] for v in range(13)]
    assert not fmpz_mat(incidence)*fmpz_mat(C).transpose()
    det = fmpz_mat(incidence+C).det()
    assert abs(det)==(fmpz_mat(C)*fmpz_mat(C).transpose()).det()
    return -PREV['sign'](perm)*(-1)**tails*(1 if det>0 else -1),paths


def ground(i,archive,c,d,rng):
    marks,key,left,right,ids,links = parse(i,archive)
    edges = [(x,y) for path in GRAPHS[i]['chains'] for x,y in zip(path,path[1:])]
    t = [Q(w) for w in rng.sample(range(3,58),19)]
    sgn,segments = orientation(left,right,links,edges)

    def coordinates(side):
        lengths = [[t[e] for e,w in segments[p]] for p in side]
        return [sum(z) for z in lengths]+[y/(x+y) for z in lengths if len(z)==2 for x,y in [z]]
    L,R = coordinates(left),coordinates(right)
    e,f = coordinates(links)
    A,F,v,w,qa,la = PREV['side'](marks)
    A,F,u,z,q0 = [PREV['evaluate'](p,L) for p in (A,F,-v,-w,qa)]
    forms = archive['forms'][''.join(map(str,key))]
    B,G,g,h,q1 = [evaluate(forms[j],R+[0,0]) for j in (0,1,2,3,5)]
    p = (sum(forms[4][0][1:9])+2)//3 if forms[4] else 2
    a,b = F/A,G/B
    H = a+b+e+f
    U = A*B*H
    a,b = a/H,b/H
    flat = [u/F,z/F,q0/F,g/G,h/G,a,b,f/H,c,d]
    moments = {}
    for n,*powers in forms[4]:
        ix = tuple(powers[-2:])
        moments[ix] = moments.get(ix,0)+n*prod(x**j for x,j in zip(R,powers[:10]))
    factor = Q(0)
    for powers,n in normalized(marks).terms():
        u,v = tuple(map(int,powers[10:]))
        value = q1/G**2 if u==3 else moments.get((u,v),0)*B**(2-p)/G
        factor += int(n)*value*prod(x**int(j) for x,j in zip(flat,powers[:10]) if j)
    density = G*factor/(8*A*B**2*U**2)
    frame = [(1,0),(-1,1),(c,d),(-c,-1-d)]
    source = [frame[ids.index(j)] for j in range(4)]
    exact,det,_ = PREV['direct'](edges,t,source)
    assert det==U
    assert exact==sgn*density
    return sgn,exact,density


def graph_polynomials(tag,archive,edges):
    records = {}
    for code,info in archive['geometry'].items():
        if ''.join(map(str,info[0]))==tag:
            records[code] = parse(int(code),archive)[0]
    keys = {k[:4] for m in records.values() for k in weights(m)}
    counts,values = right_profiles((tag[0],*map(int,tag[1:])),edges[tag[0]],archive['forms'][tag],keys)
    return dict(counts=counts,graphs={
        code:[[a,b,*map(str,v)] for (a,b),v in integral(m,values).items()] for code,m in records.items()})


def trace_weights(i):
    g = nx.Graph([(x,y) for p in GRAPHS[i]['chains'] for x,y in zip(p,p[1:])])
    aut = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(g,g).isomorphisms_iter())
    assert aut==GRAPHS[i]['aut']
    colors = PREV['color'](i)
    out = []
    for p in permutations(range(4)):
        weight = Counter()
        for (word,rank),n in colors.items():
            if n and all((p[x]+1)%4==p[y] for x,y in zip(word,word[1:]+word[:1])):
                weight[rank]+=Q(PREV['sign'](p)*n,aut)
        out.append((p,weight))
    return out


def local_checks(archive,edges):
    out = {}
    for j,(tag,forms) in enumerate(sorted(archive['forms'].items())):
        marks = tuple(map(int,tag[1:]))
        checks = [local_chart(edges[tag[0]],marks,forms,926+j+13*k) for k in range(4)]
        out[tag]=checks[0]
    assert len(out)==19
    return out


def signs(archive):
    samples = {}
    for code in sorted(archive['geometry']):
        i = int(code)
        rng = Random(42600+i)
        checks = [ground(i,archive,c,d,rng) for c,d in ((2,3),(-3,1))]
        a,b = checks
        assert a[0]==b[0] and a[1] and b[1]
        samples[code]=dict(orientation=a[0],chart_values=[str(a[1]),str(b[1])])
    assert len(samples)==69
    return samples


def placements(code,archive,expected,ref,orientation,trace):
    p = parse(int(code),archive)
    ids = p[4]
    table = {(a,b):tuple(orientation*Q(x) for x in v) for a,b,*v in ref}
    assert all(i+j<=6 for i,j in table)
    info = expected['details'][code]
    assert orientation==info['orientation'] and list(ids)==info['source_order']
    assert table=={(a,b):tuple(map(Q,v)) for a,b,*v in info['polynomial']}
    supplies = ((1,0),(0,1),(1,1),(-2,-2))
    out = Counter()
    for perm,weights in trace:
        values = PREV['polynomial_value'](table,[supplies[perm[t]] for t in ids])
        key=''.join(map(str,perm))
        assert list(map(str,values))==expected['original_geometric'][code][key]
        for k,c in weights.items():
            for j,v in enumerate(values):
                out[k,j]+=c*v
    return out


def compare_sparse(stream,expected,totals):
    from hashlib import sha256
    assert sha256(stream.read_bytes()).hexdigest()==expected['sparse_sha256']
    copied = sha256()
    counters = Counter()
    recomputed = Counter()
    for line in stream.read_bytes().splitlines(keepends=True):
        index,perm,weights = json.loads(line)
        code = str(index)
        if code not in expected['original_geometric']:
            copied.update(line)
            continue
        counters['representatives']+=1
        counters['coefficients']+=len(weights)
        row = expected['original_geometric'][code][''.join(map(str,perm))]
        for k,v in weights:
            for j,x in enumerate(row):
                recomputed[k,j]+=Q(v)*Q(x)
    assert totals==recomputed
    assert counters==expected['removed_sparse']
    assert copied.hexdigest()==expected['remaining_sha256']



@cache
def ranks(edges):
    rows = []
    for mask in range(1,2**len(edges)-1):
        selected = tuple(i for i in range(len(edges)) if mask>>i&1)
        g = nx.Graph(edges[i] for i in selected)
        number = g.number_of_edges()-len(g)+nx.number_connected_components(g)
        if number:
            rows.append((selected,number))
    return tuple(rows)


def cert(edges,base,lifts):
    variables = len(edges)
    minimum = 100
    for subset,cycles in ranks(edges):
        for powers in lifts:
            assert sum(powers[i] for i in subset)>=cycles
        margin = min(2*sum(powers[i] for i in subset)-
                     2*q*cycles for q,powers in base)
        assert margin>0,(margin,subset,cycles)
        minimum = min(margin,minimum)
    return int(minimum)


def absolute(archive,edges):
    out = {}
    for tag,(B,F,V,W,L,Q0) in archive['forms'].items():
        a = (sum(L[0][1:9])+2)//3 if L else 2
        m = tuple(map(int,tag[1:]))
        g = edges[tag[0]]+((0,1),)
        lifts = {tuple(t[1:9])+(0,) for t in V+W}
        base = set()
        for close,r,p in ((2+a,Q(1,2),L),(4,Q(3,2),Q0)):
            for t in p:
                row = tuple(1+t[i+1]+int(i in m) for i in range(8))+(close,)
                assert sum(row)==4*(r+close)
                base.add((r+close,row))
        out[tag] = [len(base),cert(g,base,lifts)]
    g = ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
    for m in sorted({parse(int(idx),archive)[0] for idx in archive['geometry']}):
        _,_,v,w,q,_ = PREV['side'](m)
        lifts = {tuple(map(int,t[:5]))+(0,) for p in (v,w) for t in p.monoms()}
        base = set()
        for p in (v,w,q):
            for t in p.monoms():
                row = tuple(1+int(t[i])+int(i in m) for i in range(5))+(Q(7,2),)
                assert sum(row)==Q(27,2)
                base.add((Q(9,2),row))
        out['left'+''.join(map(str,m))] = [len(base),cert(g,base,lifts)]
    return out

def bounds(rows):
    def atan(n):
        row = [Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(35)]
        return sum(row[:-1]),sum(row)
    a,b = atan(5)
    c,d = atan(239)
    lo,hi = 16*a-4*d,16*b-4*c
    result = {}
    for key,v in rows.items():
        terms = [[Q(x)*p**(2*j) for p in (lo,hi)] for j,x in enumerate(v)]
        x,y = sum(map(min,terms)),sum(map(max,terms))
        result[key]=[(x*10**23)//1,-((-y*10**23)//1)]
    return result


def replay(expected,archive,local,charts,tables,traces,stream):
    assert set(tables)==set(archive['forms'])
    total = Counter()
    counts = {}
    settings = 0
    seen = set()
    for tag,entries in tables.items():
        counts[tag]=dict(sorted(entries['counts'].items()))
        for code,ref in entries['graphs'].items():
            assert ''.join(map(str,archive['geometry'][code][0]))==tag
            assert code not in seen
            seen.add(code)
            settings+=len(ref)
            total.update(placements(code,archive,expected,ref,charts[code]['orientation'],traces[code]))
    assert seen==set(archive['geometry'])==set(expected['details'])
    assert len(seen)*24==expected['assignments']
    for divisor,field in ((1,'before_64'),(64,'after_64')):
        rows = {str(k):[str(total[k,j]/divisor) for j in range(3)] for k in (0,2,4,6)}
        assert rows==expected[field],rows
    prior = json.loads((FOLDER/'parallel.json').read_text())
    for key,row in rows.items():
        combined = [str(Q(x)+Q(y)) for x,y in zip(row,prior['finite_channels'][key])]
        assert combined==expected['finite_channels'][key]
    if stream:
        compare_sparse(stream,expected,total)
    test = bounds(rows)
    assert test["0"][1]<0 and test["2"][0]>0 and test["4"][0]>0 and test["6"][1]<0
    for n,sgn in ((0,-1),(1,1),(19,1),(20,-1)):
        assert sgn*sum(v[int(sgn<0)]*n**int(k) for k,v in test.items())>0
    accumulated = bounds(expected["finite_channels"])
    assert all(hi<0 for lo,hi in accumulated.values())
    return dict(base_margin_tests=absolute(archive,get_shapes(archive)),local_profiles=local,grounded=charts,orbit_counts=dict(sorted(counts.items())),
                local_charts=4*len(local),original_charts=2*len(charts),
                source_monomials=settings,assignments=24*len(charts),orientation_choices=2**14*len(charts),
                normalized=rows,bounds_times_ten_to_23=test,
                all_finite_through_cuts_times_ten_to_23=accumulated)


def verify(stream=None):
    expected = json.loads((FOLDER/'cuts.json').read_text())
    archive = json.loads((FOLDER/'local.json').read_text())
    edges = get_shapes(archive)
    local = local_checks(archive,edges)
    charts = signs(archive)
    traces = {code:trace_weights(int(code)) for code in charts}
    tags = sorted(archive['forms'],key=lambda t:({'k':0,'v':1,'h':2}[t[0]],t[1:]))
    tables = {}
    for tag in tags:
        tables[tag] = graph_polynomials(tag,archive,edges)
        print(tag,tables[tag]['counts'],file=sys.stderr,flush=True)
    return replay(expected,archive,local,charts,tables,traces,stream)


if __name__=='__main__':
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--stream',type=Path)
    print(json.dumps(verify(parser.parse_args().stream),indent=2))
