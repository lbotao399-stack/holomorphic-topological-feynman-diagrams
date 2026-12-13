"""Three internal cycles at the right of the two-link cut."""
from functools import cache
from itertools import combinations
from collections import Counter
from pathlib import Path
from math import prod
import json
import networkx as nx
from flint import fmpz_mpoly_ctx


HERE = Path(__file__).resolve().parent
CTX = fmpz_mpoly_ctx.get(tuple('t'+str(i) for i in range(8))+('r','s','x','y'))
EDGES = dict(
    h=((0,2),(0,3),(1,2),(1,4),(2,5),(3,4),(3,5),(4,5)),
    v=((0,2),(0,3),(1,4),(1,5),(2,3),(2,4),(3,5),(4,5)),
    k=((0,4),(0,5),(1,2),(1,3),(2,4),(2,5),(3,4),(3,5)))
GRAPHS = json.loads((HERE.parent/'census'/'graphs_10.json').read_text())


@cache
def geometry(index):
    chains = GRAPHS[index]['chains']
    if any(len(c)>3 for c in chains):
        return
    G = nx.Graph([(c[0],c[-1]) for c in chains])
    if G.number_of_edges()!=15 or nx.edge_connectivity(G)!=2:
        return
    labels = {frozenset((a,b)):v-10 for a,v,b in (c for c in chains if len(c)==3)}
    choices = []
    for cut in combinations(G.edges(),2):
        H = G.copy()
        H.remove_edges_from(cut)
        parts = sorted(nx.connected_components(H),key=len)
        if list(map(len,parts)) != [4,6]:
            continue
        if any(sum(p<=side for p in labels)!=2 for side in parts):
            continue
        for shape,template in EDGES.items():
            for mapping in nx.isomorphism.GraphMatcher(nx.Graph(template),H.subgraph(parts[1])).isomorphisms_iter():
                edges = tuple((mapping[a],mapping[b]) for a,b in template)
                marked = tuple(i for i,e in enumerate(edges) if frozenset(e) in labels)
                slots = tuple(labels[frozenset(edges[i])] for i in marked)
                sockets = (mapping[0],mapping[1])
                choices.append(((shape,)+marked,edges,slots,sockets))
    if choices:
        return min(choices)


@cache
def basis(shape):
    """Rows for each edge, followed by crossing and socket-rooted tree paths."""
    edges = EDGES[shape]
    tree = nx.Graph()
    tree.add_nodes_from(range(6))
    chords = []
    for i,(a,b) in enumerate(edges):
        if nx.has_path(tree,a,b):
            chords.append(i)
        else:
            tree.add_edge(a,b,index=i)
    def path(a,b):
        p = nx.shortest_path(tree,a,b)
        flow = [0]*8
        for u,v in zip(p,p[1:]):
            flow[tree[u][v]['index']] = 1 if u<v else -1
        return tuple(flow)
    cycles = []
    for i in chords:
        a,b = edges[i]
        c = list(path(b,a))
        c[i] = 1
        cycles.append(c)
    assert len(cycles)==3
    return tuple(zip(*cycles)),path(0,1),tuple(path(i,1) for i in range(6))


def det(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))


@cache
def data(shape):
    t = CTX.gens()[:8]
    rows,g,paths = basis(shape)
    C = [[sum(w[i]*w[j]*l for w,l in zip(rows,t)) for j in range(3)] for i in range(3)]
    B = det(*C)
    adj = [[C[i-2][j-2]*C[i-1][j-1]-C[i-2][j-1]*C[i-1][j-2]
            for j in range(3)] for i in range(3)]
    M = [[sum(u[i]*adj[i][j]*v[j] for i in range(3) for j in range(3))
          for v in rows] for u in rows]
    H = [B*g[i]-sum(m*t[j]*g[j] for j,m in enumerate(row)) for i,row in enumerate(M)]
    F = sum(z*v*w for z,v,w in zip(H,g,t))
    return B,M,H,F


def hol(rows,indices,currents):
    """Six-column determinant in the order of the two blocks of three rows."""
    out = CTX.constant(0)
    for js in combinations((0,1,2,3,5),2):
        left = tuple(sorted(js+(4,)))
        right = tuple(i for i in range(6) if i not in left)
        weight = (-1)**(sum(left)-3)*det(*(rows[indices[i]] for i in left))*det(*(rows[indices[i]] for i in right))
        if weight:
            out += weight * prod(p[int(i in right)] for i,p in enumerate(currents))
    return out


def raw(marks):
    shape,i,j = marks
    rows,g,paths = basis(shape)
    B,M,H,F = data(shape)
    t = CTX.gens()[:8]
    r,s,x,y = CTX.gens()[8:]
    f,h = (1,0),(-1,-1)
    k = [[CTX.constant(0) for _ in range(8)] for _ in range(2)]
    for edge,tail,p in ((i,r,f),(j,s,h)):
        for z in range(2):
            k[z][edge] += p[z]*tail
            for l,v in enumerate(paths[EDGES[shape][edge][1]]):
                k[z][l] += p[z]*v
    V,W = (sum(t[l]*H[l]*u[l] for l in range(8)) for u in k)
    D = [tuple(H[l]*v+B*u[l]-sum(M[l][n]*t[n]*u[n] for n in range(8))
               for v,u in zip((x,y),k)) for l in range(8)]
    L = Q = CTX.constant(0)
    for abc in combinations(range(1,8),3):
        coeff = det(*(rows[l] for l in abc))
        if not coeff:
            continue
        keep = tuple(l for l in range(1,8) if l not in abc)
        E = coeff*(-1)**(sum(abc)-6)*hol(rows,keep+(i,j),[D[l] for l in keep]+[f,h])
        a,b,c = abc
        L = L+E*(M[a][b]*H[c]+M[a][c]*H[b]+M[b][c]*H[a])
        Q = Q+E*H[a]*H[b]*H[c]
    return B,F,V,W,L,Q


def lpower(marks):
    return 2 if marks[0]=='v' or tuple(marks)==('k',0,2) else 3


def build(marks):
    B,F,V,W,L,Q = raw(marks)
    # The internal four-column determinant supplies B^-4 before cancellation.
    # The remaining two- or three-form contributes B^-2 or B^-3.
    divisor = CTX.gens()[0]
    ans = []
    for p,n in ((L,6-lpower(marks)),(Q,4)):
        for factor in (divisor,)+(B,)*n:
            p,rem = divmod(p,factor)
            assert not rem
        ans.append(p)
    L,Q = ans
    assert all(sum(w[:8])==3*lpower(marks)-2 and sum(w[10:])<=2 for w in L.monoms())
    assert all(sum(w[:8])==8 and not any(w[10:]) for w in Q.monoms())
    return B,F,V,W,L,Q


def tag(marks):
    return ''.join(map(str,marks))


def encode(p):
    return [[int(c),*map(int,w)] for w,c in p.terms()]


def decode(rows):
    return CTX.from_dict({tuple(w): c for c,*w in rows})


@cache
def forms(marks):
    """Return B,F,V,W,L,Q. Radial forms have coefficients L/B^lpower(marks) and Q/B³."""
    for path in (HERE/'local.json',HERE/'local.partial'):
        if path.exists():
            rows = json.loads(path.read_text())['forms'].get(tag(marks))
            if rows is not None:
                return tuple(map(decode,rows))
    return build(marks)


def point(marks, polynomials, sample):
    """Independent ten-segment computation, using a grounded Laplacian."""
    from flint import fmpq as Rat, fmpq_mat as Mat
    from random import Random
    shape,i,j = marks
    rng = Random(1000*sample+100*i+10*j+ord(shape))
    lengths = [Rat(rng.randrange(1,40)) for _ in range(10)]
    x,y = Rat(3-2*sample,7),Rat(-2+sample,5)
    edges, c, params, tails = [],[],[],[]
    rows = basis(shape)[0]
    for n,(u,v) in enumerate(EDGES[shape]):
        first = lengths[len(edges)]
        if n in (i,j):
            second = lengths[len(edges)+1]
            w = 6+len(tails)
            tails.append(second/(first+second))
            edges.extend([(u,w),(w,v)])
            c.extend([rows[n]]*2)
            params.append(first+second)
        else:
            edges.append((u,v))
            c.append(rows[n])
            params.append(first)
    args = params+tails+[x,y]
    def evaluate(p):
        return sum(int(v)*prod(a**int(n) for a,n in zip(args,w) if n)
                   for w,v in p.terms())
    B,F,V,W,L,Q = map(evaluate,polynomials)
    vertices = [0,2,3,4,5,6,7]  # socket one is grounded
    incidence = Mat([[int(u==a)-int(v==a) for a in vertices] for u,v in edges])
    weighted = Mat([[u/t for u in row] for t,row in zip(lengths,incidence.tolist())])
    sources = Mat([[x,y,1]]+[[0,0,0]]*4+[[1,0,0],[-1,-1,0]])
    pot = (incidence.transpose()*weighted).inv()*sources
    flow = weighted*pot
    assert incidence.transpose()*flow == sources
    C = Mat(c)
    metric = C.transpose()*Mat([[t*w for w in row] for row,t in zip(c,lengths)])
    assert metric.det()==B and B*pot[0,2]==F
    assert (B*pot[0,0], B*pot[0,1]) == (F*x+V, F*y+W)
    inv = metric.inv()
    H = [[row[u]*flow[e,v] for e,row in enumerate(c)] for v in range(2) for u in range(3)]
    b = [[row[u]*flow[e,2] for e,row in enumerate(c)] for u in range(3)]
    d = [[[row[u]*row[v] for row in c] for v in range(3)] for u in range(3)]
    omit = (sample*3+i+2*j)%10
    def coefficient(last):
        matrix = Mat([row[:omit]+row[omit+1:] for row in H+last])
        return (-1)**(omit+i+j)*matrix.det()/lengths[omit]
    lvalue = sum(inv[p,q]*coefficient([d[a][p],d[q][b1],b[b2]])
                 for a,b1,b2 in ((0,1,2),(1,2,0),(2,0,1))
                 for p in range(3) for q in range(3))
    qvalue = coefficient(b)
    assert (lvalue*B**lpower(marks),qvalue*B**3)==(L,Q), (marks,sample,L,Q,lvalue,qvalue)
    return [omit,str(lvalue),str(qvalue)]


def homogeneous(poly):
    """Coefficients after homogenizing in the last two variables, constant first."""
    pieces = {ij:{} for ij in ((0,0),(1,0),(0,1),(2,0),(1,1),(0,2))}
    for w,c in poly.terms():
        pieces[tuple(w[-2:])][tuple(w[:-2])+(0,0)] = c
    return tuple(map(CTX.from_dict,pieces.values()))


def finish(marks,polys):
    B,F,V,W,L,Q = polys
    a,d,e,x,y,z = homogeneous(B**(3-lpower(marks))*L)
    def divide(p,factor):
        q,rem = divmod(p,factor)
        assert not rem
        return q
    r0 = divide(2*F*a-V*d-W*e,B)
    r1 = divide(F*d-2*V*x-W*y,B)
    r2 = divide(F*e-V*y-2*W*z,B)
    # Twice the value at (F,-V,-W) is the contraction with the gradient.
    k = divide(F*(r0+6*Q)-V*r1-W*r2,2*B)
    assert all(sum(w[:8])==8 for p in (r0,r1,r2) for w in p.monoms())
    assert all(sum(w[:8])==9 for w in k.monoms())
    return r0,r1,r2,k


@cache
def completed(marks):
    return finish(marks,forms(marks))


@cache
def closure(shape):
    """All pullbacks from the standard nine edges to the eight paths plus socket pair."""
    from itertools import product
    name = 'K33' if shape=='k' else 'prism'
    standard = (tuple(product(range(3),range(3,6))) if shape=='k' else
                ((0,1),(0,2),(1,2),(3,4),(3,5),(4,5),(0,3),(1,4),(2,5)))
    expanded = EDGES[shape]+((0,1),)
    slots = {frozenset(e):j for j,e in enumerate(expanded)}
    matcher = nx.isomorphism.GraphMatcher(nx.Graph(standard),nx.Graph(expanded))
    maps = tuple(sorted(tuple(slots[frozenset((p[i],p[j]))] for i,j in standard)
                        for p in matcher.isomorphisms_iter()))
    assert len(maps)==(72 if shape=='k' else 12)
    return name,maps


def validate(marks,polys):
    B,F,V,W,L,Q = polys
    assert (B,F)==(data(marks[0])[0],data(marks[0])[3])
    assert B.gcd(F)==1 and L%B and Q%B
    assert all(B.gcd(t)==1 for t in CTX.gens()[:8])
    r0,r1,r2,k = finish(marks,polys)
    points = [point(marks,polys,j) for j in (0,1,3)]
    assert any(a!='0' and b!='0' for _,a,b in points)
    return dict(L_power=lpower(marks),Q_power=3,
                interleaved_to_chart_sign=(-1)**sum(marks[1:]),
                completed_terms=list(map(len,(r0,r1,r2,k))),
                segment_checks=points)


def calculate(stream,mode):
    from hashlib import sha256
    digest = sha256(stream.read_bytes()).hexdigest()
    assert digest==json.loads((HERE.parent/'diamonds'/'assembly.json').read_text())['remaining_sha256']
    targets = sorted({json.loads(line)[0] for line in stream.read_text().splitlines()})
    layouts = {i:geometry(i) for i in targets if geometry(i)}
    assert len(layouts)==69
    count = Counter(g[0] for g in layouts.values())
    assert len(count)==19
    path = HERE/'local.partial'
    if mode=='resume':
        tables = json.loads(path.read_text())['forms']
    elif mode=='controls':
        tables = json.loads((HERE/'local.json').read_text())['forms']
    else:
        tables = {}
    checks = {}
    for marks in sorted(count):
        key = tag(marks)
        if key not in tables:
            assert mode!='controls'
            result = build(marks)
            tables[key] = list(map(encode,result))
            assert result==tuple(map(decode,tables[key]))
            if mode in ('write','resume'):
                tmp = path.with_suffix('.temp')
                tmp.write_text(json.dumps(dict(forms=tables)))
                tmp.replace(path)
        checks[key] = validate(marks,tuple(map(decode,tables[key])))
        print(key,count[marks],list(map(len,tables[key])),checks[key]['completed_terms'],flush=True)
    assert set(tables)==set(checks)
    return dict(variables=CTX.names(),stream_sha256=digest,
                template_edges=EDGES,closure={k:closure(k) for k in EDGES},
                geometry=layouts,checks=checks,forms=tables)


def serialize(report):
    # Keep all powers and coefficients, with bounded line widths.
    header = {k:v for k,v in report.items() if k!='forms'}
    text = json.dumps(header,indent=1,sort_keys=True)[:-2]+',\n "forms": {\n'
    entries = []
    for key,polys in sorted(report['forms'].items()):
        lines = []
        for rows in polys:
            chunks = [json.dumps(rows[j:j+6],separators=(',',':'))[1:-1]
                      for j in range(0,len(rows),6)]
            lines.append('   [\n    '+',\n    '.join(chunks)+'\n   ]')
        entries.append('  "'+key+'": [\n'+',\n'.join(lines)+'\n  ]')
    return text+',\n'.join(entries)+'\n }\n}\n'


if __name__=='__main__':
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('stream',type=Path)
    group = parser.add_mutually_exclusive_group()
    for mode in ('write','resume','controls'):
        group.add_argument('--'+mode,dest='mode',action='store_const',const=mode)
    args = parser.parse_args()
    report = calculate(args.stream,args.mode)
    result = serialize(report)
    assert json.loads(result)==json.loads(json.dumps(report))
    dest = HERE/'local.json'
    if args.mode in ('write','resume'):
        tmp = dest.with_suffix('.temp')
        tmp.write_text(result)
        tmp.replace(dest)
        (HERE/'local.partial').unlink(missing_ok=True)
    else:
        assert dest.read_text()==result
