"""Direct original-time and SO(8) tensor calculations for closed exchanges on C^3."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import factorial, prod
from pathlib import Path
import json

import networkx as nx
import numpy as np
from flint import fmpz_mat, fmpq_mat, fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
FOLDER = HERE.parents[1]/'explore/physics/anomalies'
P = ((1,0,0),(0,1,0),(0,0,1),(-1,-1,-1))
P2 = ((3,-1,1),(1,-1,3),(0,1,2),(-4,1,-6))
TREE = ((0,1),)
CYCLE = ((0,1),(1,2),(2,3),(3,0))
THETA = (
    ((0,5),(0,1),(1,2),(2,5),(0,3),(3,4),(4,5)),
    ((0,1),(1,5),(0,2),(2,5),(0,3),(3,4),(4,5))
)


def require(flag,*info):
    if not flag:
        raise ArithmeticError(info)


def determinant(rows):
    """Laplace recurrence on column subsets, including signed polynomial rows."""
    @cache
    def expand(cols):
        if not cols:
            return 1
        i = len(rows)-len(cols)
        return sum((-1)**j*rows[i][c]*expand(cols[:j]+cols[j+1:])
                   for j,c in enumerate(cols) if rows[i][c])
    value = expand(tuple(range(len(rows))))
    expand.cache_clear()
    return value


def incidence(edges):
    v = max(max(e) for e in edges)+1
    B = [[int(a==j)-int(b==j) for a,b in edges] for j in range(v-1)]
    A = fmpz_mat(B)
    Z,L = A.nullspace()
    C = [[int(Z[i,j]) for i in range(len(edges))] for j in range(L)]
    if not L:
        require(abs(int(A.det()))==1,'oriented tree')
        return B,C
    if fmpz_mat(B+C).det()<0:
        C[0] = [-a for a in C[0]]
    require(fmpz_mat(B+C).det()==(A*A.transpose()).det(), 'positive lattice')
    return B,C


def words(edges,legs,closed):
    """Open inputs in index order, followed at a disk by the closed half-edge."""
    result = []
    for vertex in range(max(max(e) for e in edges)+1):
        labels = [j for j,a in enumerate(legs) if a==vertex]
        for j,e in enumerate(edges):
            if vertex in e and j not in closed:
                labels.append(4+2*j+e.index(vertex))
        for j in closed:
            if vertex in edges[j]:
                labels.append(4+2*j+edges[j].index(vertex))
        require(len(labels)==3,'cubic vertex')
        result.append(labels)
    return result


def wick(triples,m):
    """Berezin contraction in decreasing edge order, then remove the external waves."""
    word = sum(triples,[])
    result = 1
    for i in reversed(range(m)):
        for x in (4+2*i,5+2*i):
            j = word.index(x)
            word.pop(j)
            result *= (-1)**j
    for x in range(4):
        j = word.index(x)
        word.pop(j)
        result *= (-1)**j
    require(not word, 'Wick slots')
    return result


def current_data(edges,legs,momenta):
    B,C = incidence(edges)
    L,m = len(C),len(edges)
    ctx = fmpz_mpoly_ctx.get(tuple('t'+str(i) for i in range(m)))
    t = ctx.gens()
    # Start with a tree chosen in reverse edge order.
    for tree in combinations(reversed(range(m)),len(B)):
        D = fmpz_mat([[row[j] for j in tree] for row in B])
        if D.det():
            break
    source = [[sum(momenta[i][a] for i,v in enumerate(legs) if v==j) for a in range(3)]
              for j in range(len(B))]
    particular = D.solve(fmpz_mat(source))
    y0 = [[0,0,0] for _ in edges]
    for j,e in enumerate(tree):
        y0[e] = [int(particular[j,a]) for a in range(3)]
    G = [[sum(t[e]*u*v for e,(u,v) in enumerate(zip(A,B1))) for B1 in C] for A in C]
    U = ctx.constant(1)*determinant(G)
    adj = [[G[1][1],-G[0][1]],[-G[1][0],G[0][0]]] if L==2 else [[1]] if L else []
    current = [[U*x for x in row] for row in y0]
    for a in range(3):
        drop = [sum(u*t[e]*y0[e][a] for e,u in enumerate(row)) for row in C]
        solution = [sum(u*v for u,v in zip(row,drop)) for row in adj]
        for e in range(m):
            current[e][a]-=sum(C[j][e]*solution[j] for j in range(L))
        require(all(sum(u*t[e]*current[e][a] for e,u in enumerate(row))==0 for row in C), 'voltage')
        require(all(sum(u*current[e][a] for e,u in enumerate(row))==U*source[j][a]
                    for j,row in enumerate(B)), 'conservation')
    psi = [[C[j][e]*current[e][a] for e in range(m)] for a in range(3) for j in range(L)]
    top = ctx.constant(1)*determinant([[1]*m]+psi)
    if not L:
        return t,C,U,current,top*int(fmpz_mat(B).det())
    require(not top%sum(t),'projective density')
    return t,C,U,current,top//sum(t)


def geometry(edges,legs,closed,momenta):
    t,C,U,Y,top = current_data(edges,legs,momenta)
    L = len(C)
    triples = words(edges,legs,closed)
    def incoming(i):
        if i<4:
            return [U*a for a in momenta[i]]
        return [(-1)**(i+1)*a for a in Y[(i-4)//2]]
    for j in closed:
        first = []
        for x in edges[j]:
            a,b,u = map(incoming,triples[x])
            require(not any(i+r+s for i,r,s in zip(a,b,u)), 'disk balance')
            first.append(a)
        top *= 4*determinant(first+[Y[j]])
    if not L or not top:
        return Q(int(top.leading_coefficient()) if top else 0),0,[[list(map(int,p)),int(v)] for p,v in top.terms()]
    power = 3+3*L+3*len(closed)
    while power and not top%U:
        top//=U
        power-=1
    if L==1:
        require(U==sum(t),'one-loop polynomial')
    else:
        groups = {}
        for e,column in enumerate(zip(*C)):
            key = min(column,tuple(-a for a in column))
            groups.setdefault(key,[]).append(e)
        paths = tuple(groups.values())
        require(len(paths)==3 and U==sum(sum(t[j] for j in p)*sum(t[j] for j in r)
                                        for p,r in combinations(paths,2)), 'theta polynomial')
    result = Q()
    for exps,value in top.terms():
        a = tuple(int(x)+1 for x in exps)
        require(sum(a)==power*L, 'scale')
        weight = Q(int(value)*prod(factorial(x-1) for x in a),factorial(power-1))
        if L==2:
            b = [sum(a[j] for j in p) for p in paths]
            require(max(b)<power, 'strict theta domain',a)
            weight *= Q(prod(factorial(power-x-1) for x in b),prod(factorial(x-1) for x in b))
        result += weight
    return result,power,[[list(map(int,p)),int(v)] for p,v in sorted(top.terms())]


def assignments():
    yield TREE,(0,0,1,1),(0,)
    for j in range(2):
        yield CYCLE,(0,1,2,3),(j,j+2)
    for edges in THETA:
        for j in range(7):
            yield edges,(1,2,3,4),(j,)


# SO(8) in the defining representation with metric tr(XY).
CARTAN = ((1,0,0,0),(1,1,0,0),(1,2,-1,2))


@cache
def tensors():
    pairs = list(combinations(range(8),2))
    generators = np.zeros((28,8,8),dtype=np.int64)
    for A,(i,j) in enumerate(pairs):
        generators[A,i,j],generators[A,j,i] = 1,-1
    g = np.einsum('aij,bji->ab',generators,generators)
    require(np.array_equal(g,-2*np.eye(28,dtype=int)), 'metric')
    triple = np.einsum('aij,bjk,cki->abc',generators,generators,generators,optimize=True)
    f = triple-triple.transpose((0,2,1))
    require(np.array_equal(f,2*triple) and np.count_nonzero(f)==336, 'bracket')
    return pairs,g,f


def color(edges,legs,closed):
    """Compute the raw vertex tensors without the global Berezin sign."""
    pairs,g,f = tensors()
    vertices = words(edges,legs,closed)
    probes = []
    for values in CARTAN:
        coords = np.zeros(28,dtype=np.int64)
        for i,value in enumerate(values):
            coords[pairs.index((2*i,2*i+1))] = value
        factors = []
        for row in vertices:
            disk = row[-1]>=4 and (row[-1]-4)//2 in closed
            tensor = g if disk else f
            links = []
            for slot in row[:len(row)-int(disk)]:
                if slot<4:
                    tensor = np.tensordot(coords,tensor,axes=(0,0))
                else:
                    links.append((slot-4)//2)
            factors.append((tuple(links),{indices:int(x) for indices,x in np.ndenumerate(tensor) if x}))
        m = len(edges)-len(closed)
        total = sparse_join(factors)
        probes.append(Q(total,(-2)**m))
    double = (probes[1]-2*probes[0])/8
    single = (probes[0]-4*double)/2
    for point,value in zip(CARTAN,probes):
        require(2*sum(x**4 for x in point)*single+4*sum(x*x for x in point)**2*double==value,
                'Cartan polynomial')
    return single,double


def sparse_join(factors):
    """Join matching edge labels, summing each internal SO(8) basis label once."""
    while len(factors)>1:
        def size(ij):
            (a,f),(b,g) = [factors[i] for i in ij]
            return Q(len(f)*len(g),28**len(set(a)&set(b)))
        i,j = min(combinations(range(len(factors)),2),key=size)
        b,g = factors.pop(j)
        a,f = factors.pop(i)
        common = sorted(set(a)&set(b))
        remaining = tuple(x for x in a+b if x not in common)
        bucket = {}
        for t,z in g.items():
            indices = dict(zip(b,t))
            key = tuple(indices[x] for x in common)
            bucket.setdefault(key,[]).append((indices,z))
        values = Counter()
        for t,v in f.items():
            indices = dict(zip(a,t))
            key = tuple(indices[x] for x in common)
            for partner,z in bucket.get(key,()):
                merged = indices|partner
                values[tuple(merged[x] for x in remaining)] += v*z
        factors.append((remaining,{key:x for key,x in values.items() if x}))
    require(not factors[0][0], 'unpaired color')
    return factors[0][1].get((),0)


def symmetry(edges,legs):
    graph = nx.Graph(edges)
    graph.add_edges_from((v,100+i) for i,v in enumerate(legs))
    return sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(graph,graph).isomorphisms_iter())



def heat(edges,legs):
    """Direct volume determinant, with one current column per unmarked edge."""
    B,C = incidence(edges)
    m,L = len(edges),len(C)
    t = (2,3,5,7,11,13,17,19,23,29)[:m]
    W = fmpq_mat(m,m)
    for e,h in enumerate(t):
        W[e,e] = str(Q(1,h))
    sources = fmpz_mat([[sum(P2[i][a] for i,v in enumerate(legs) if v==j) for a in range(3)]
                        for j in range(len(B))])
    A = fmpz_mat(B)
    Y = W*A.transpose()*(A*W*A.transpose()).inv()*sources
    psi = [[C[j][e]*Y[e,a] for e in range(m)] for a in range(3) for j in range(L)]
    density = fmpq_mat([[1]*m]+psi).det()/sum(t)
    sign = (-1)**(L*(L-1)//2)
    for j in range(m):
        rows = []
        for i in range(m):
            for a in range(3):
                rows.append([Y[i,a] if i==e else 0 for e in range(m) if e!=j]+
                            [B[v][i]*int(a==b) for v in range(len(B)) for b in range(3)])
        amplitude = (-1)**(m-1-j)*fmpq_mat(rows).det()
        require(amplitude==sign*t[j]*density,'direct heat',edges,j)
    return dict(marks=m,nonzero=bool(density),sign=sign)


def open_cases():
    archive = json.loads((FOLDER/'kernels_n3.json').read_text())
    out = []
    total = Counter()
    for record in archive:
        edges = tuple(map(tuple,record['edges']))
        legs = (*record['legs'],record['root'])
        aut = symmetry(edges,legs)
        sign = wick(words(edges,legs,()),len(edges))
        pair = color(edges,legs,())
        for weight,k in record['bare'].items():
            for j,value in enumerate(pair):
                total[weight,j] += Q(-24*sign,aut)*Q(k)*value
        out.append(dict(index=record['idx'],automorphisms=aut,wick=sign,raw=list(map(str,pair)),heat=heat(edges,legs)))
    require({k:v for k,v in total.items() if v}=={('1',1):Q(1,960)}, 'pure order three',total)
    return out


def reroute(edges,legs,closed,kernel,sign0,raw_pair):
    """Change vertex order, reverse selected edges, rotate slots and change momentum volume."""
    m = len(edges)
    v = max(max(e) for e in edges)+1
    new = []
    slot_map = {i:i for i in range(4)}
    closed_new = []
    for k in range(m):
        i = (k+1)%m
        # For the tree vertex reversal alone flips the grounding sign.
        flip = int(i%2==0 and m>1)
        e = tuple(v-1-a for a in edges[i])
        new.append(e[::-1] if flip else e)
        for j in range(2):
            slot_map[4+2*i+j] = 4+2*k+(j^flip)
        if i in closed:
            closed_new.append(k)
    new = tuple(new)
    ext = tuple(v-1-j for j in legs)
    old_rows = words(edges,legs,closed)
    new_rows = words(new,ext,closed_new)
    relative = 1
    for j,row in enumerate(old_rows):
        if row[-1]>=4 and (row[-1]-4)//2 in closed:
            continue
        order = [new_rows[v-1-j].index(slot_map[x]) for x in row]
        relative *= (-1)**sum(i>j for i,j in combinations(order,2))
    expected = tuple(relative*x for x in raw_pair)
    require(color(new,ext,closed_new)==expected, 'colour rerouting')
    value,_,_ = geometry(new,ext,closed_new,P2)
    volume = determinant(P2[:3])
    require(value*wick(new_rows,m)==relative*kernel*sign0*volume**(m-v+1+len(closed)),
            'oriented determinant covariance',edges,closed)


def mixed_cases():
    reference = json.loads((FOLDER/'ks-exchange/exchange.json').read_text())
    names = {TREE:'tree',CYCLE:'box',THETA[0]:'133',THETA[1]:'223'}
    legs_box = tuple(range(4))
    bare,_,_ = geometry(CYCLE,legs_box,(),P)
    pure = bare*wick(words(CYCLE,legs_box,()),4)*color(CYCLE,legs_box,())[1]*Q(24,symmetry(CYCLE,legs_box))
    require(pure==Q(3,2), 'pure box')
    graphs = []
    sums = Counter()
    marks = {}
    for edges,legs,closed in assignments():
        name = names[edges]
        ref = reference['graphs'][name]
        if name not in marks:
            marks[name] = heat(edges,legs)
        require(ref['edges']==list(map(list,edges)) and ref['external_vertices']==list(legs), 'reference order')
        expected, = [row for row in ref['markings'] if row['closed_edges']==list(closed)]
        aut = symmetry(edges,legs)
        orientation = wick(words(edges,legs,closed),len(edges))
        value,q,terms = geometry(edges,legs,closed,P)
        raw_pair = color(edges,legs,closed)
        reroute(edges,legs,closed,value,orientation,raw_pair)
        require((aut,orientation,value)==(ref['divisor'],expected['orientation'],Q(expected['kernel'])),
                'geometry',name,closed)
        coeff = 3 if edges in THETA else 1
        require(raw_pair==(0,coeff*expected['tensor']), 'SO8 colour',raw_pair)
        polarized = value*orientation*raw_pair[1]*Q(24,aut)
        require(polarized==coeff*Q(expected['polarized']),'polarization')
        sums[name]+=polarized
        graphs.append(dict(graph=name,closed=closed,divisor=aut,wick=orientation,
            numerator=terms,pole=q,integral=str(value),raw_colour=str(raw_pair[1]),polarized=str(polarized)))

    g = -pure/sums['tree']
    order3 = [Q(1,960),-g*(sums['133']+sums['223']),g*g*sums['box']]
    require(g==Q(reference['effective_so8']) and list(map(str,order3))==reference['so8_open_theta_box']
            and not sum(order3),'cancellation')
    return dict(open_box=str(pure),mixed=graphs,heat=marks,raw_sums={k:str(v) for k,v in sums.items()},
                effective_pair=str(g),order_three=list(map(str,order3)))


def run():
    result = mixed_cases()
    result['ordinary_open']=open_cases()
    return result


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    target = Path(__file__).with_suffix('.json')
    text = json.dumps(run(),indent=2,sort_keys=True)+'\n'
    if args.write:
        target.write_text(text)
    else:
        require(json.loads(text)==json.loads(target.read_text()),'review receipt')
