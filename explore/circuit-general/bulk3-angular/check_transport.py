"""Replay all routed bulk3 graphs. Print a deterministic JSON check receipt."""
from functools import cache
from itertools import combinations
import json
from math import prod
import sys

from flint import fmpq as Q, fmpq_mat as Mat
import networkx as nx
from routes import HERE, ROWS, build, trees
sys.path.insert(0, str(HERE.parents[2] / 'code'))
from htk.graph import Graph


class Jet:
    """Exact value and fifteen derivatives in original log ratios."""
    def __init__(self, val, differential=None):
        self.v = Q(val)
        self.d = Mat(1,15) if differential is None else differential

    def __add__(self, other):
        return Jet(self.v+other.v, self.d+other.d)

    def __sub__(self, other):
        return Jet(self.v-other.v, self.d-other.d)

    def __mul__(self, other):
        return Jet(self.v*other.v, self.v*other.d + self.d*other.v)

    def __truediv__(self, other):
        return Jet(self.v/other.v, (self.d-other.d*(self.v/other.v))/other.v)

    def __neg__(self):
        return Jet(-self.v, -self.d)


ONE = Jet(1)
ZERO = Jet(0)


def add(u,v):
    return tuple(a+b for a,b in zip(u,v,strict=True))


def minus(u):
    return tuple(-a for a in u)


def scale(f,u):
    return tuple(f*a for a in u)


def parity(indices):
    return (-1)**sum(i>j for i,j in combinations(indices,2))


@cache
def cuts(edges):
    vertices = tuple(sorted({v for e in edges for v in e}))
    # Matrix with one column per tree, each row being an edge/vertex pair.
    rows, complements = [], []
    for tree in sorted(map(sorted,trees(edges))):
        graph = nx.Graph([edges[e] for e in tree])
        row = [0]*(len(edges)*len(vertices))
        for i in tree:
            a,b = edges[i]
            graph.remove_edge(a,b)
            for v in nx.node_connected_component(graph,a):
                row[i*len(vertices)+vertices.index(v)] = 1
            graph.add_edge(a,b)
        rows.append(row)
        complements.append(tuple(j for j in range(len(edges)) if j not in tree))
    return vertices,Mat(rows).transpose(),complements


def tree_currents(edges, times, sources):
    vertices, matrix, complements = cuts(edges)
    weights = [prod((times[j] for j in js),start=ONE) for js in complements]
    total = sum(weights,ZERO)
    moments = matrix*Mat([[x.v]+x.d.entries() for x in weights])
    result = []
    for i in range(len(edges)):
        value = (ZERO,)*3
        for j,v in enumerate(vertices):
            row = i*len(vertices)+j
            response = Jet(moments[row,0],Mat([[moments[row,k] for k in range(1,16)]]))/total
            value = add(value,scale(response,sources[v]))
        result.append(value)
    return result


def replay(graph,route,times,sources):
    edges = graph.edges.copy()
    times = [Jet(t,Mat([[t*int(i==j) for j in range(15)]])) for i,t in enumerate(times)]
    sources = {i:tuple(map(Jet,row)) for i,row in enumerate(sources)}
    shares, steps, sign = [], [], 1

    def replace(kind, slots, new_edges, new_times, u=None, lam=None, outgoing=None):
        nonlocal edges, times, sign
        others = [i for i in range(len(edges)) if i not in slots]
        sign *= parity(others+slots)*(-1 if kind in ('series','star') else 1)
        steps.append((kind,others,slots,u,lam,outgoing))
        if u is not None:
            shares.insert(0,u)
        edges = [edges[i] for i in others]+new_edges
        times = [times[i] for i in others]+new_times

    for v in (*ROWS[route['index']]['S0'],*route['centers']):
        neighbours = sorted(a+b-v for a,b in edges if v in (a,b))
        slots = [edges.index(tuple(sorted((v,a)))) for a in neighbours]
        outgoing = [edges[i][0]==v for i in slots]
        lam = sources.pop(v)
        new_edges = list(combinations(neighbours,2))
        if v>=8:
            a,b = neighbours
            x,y = [times[i] for i in slots]
            u = x/(x+y)
            sources[a] = add(sources[a],scale(ONE-u,lam))
            sources[b] = add(sources[b],scale(u,lam))
            replace('series',slots,new_edges,[x+y],u,lam,outgoing)
        else:
            assert all(not x.v and not any(x.d.entries()) for x in lam)
            exterior = nx.Graph(e for e in edges if v not in e)
            assert set(exterior)==set(sources) and nx.is_connected(exterior)
            x,y,z = [times[i] for i in slots]
            delta = [x+y+x*y/z,x+z+x*z/y,y+z+y*z/x]
            replace('star',slots,new_edges,delta,outgoing=outgoing)
    while len(set(edges))<len(edges):
        i,j = next((i,j) for i,j in combinations(range(len(edges)),2) if edges[i]==edges[j])
        x,y = times[i],times[j]
        replace('parallel',[i,j],[edges[i]],[x*y/(x+y)],y/(x+y))
    order = sorted(range(len(edges)),key=edges.__getitem__)
    sign *= parity(order)*(-1)**len(shares)
    edges = tuple(edges[i] for i in order)
    times = [times[i] for i in order]
    assert edges==route['edges'] and len(edges)+len(shares)==16
    chart = Mat([(t.d/t.v-times[-1].d/times[-1].v).entries() for t in times[:-1]]
                +[u.d.entries() for u in shares])
    assert sign*chart.det()>0
    currents = tree_currents(edges,times,sources)
    currents = [currents[order.index(i)] for i in range(len(order))]
    for kind,others,slots,u,lam,outgoing in reversed(steps):
        original = [None]*(len(others)+len(slots))
        for i,c in zip(others,currents):
            original[i] = c
        if kind=='parallel':
            rest = [scale(u,currents[-1]),scale(ONE-u,currents[-1])]
        else:
            if kind=='series':
                y = currents[-1]
                rest = [add(scale(ONE-u,lam),minus(y)),add(scale(u,lam),y)]
            else:
                x,y,z = currents[-3:]
                rest = [minus(add(x,y)),add(x,minus(z)),add(y,z)]
            rest = [y if is_out else minus(y) for y,is_out in zip(rest,outgoing,strict=True)]
        for i,c in zip(slots,rest,strict=True):
            original[i] = c
        currents = original
    return currents,chart,sign


def diagonal(values):
    return Mat([[x*int(i==j) for j in range(len(values))] for i,x in enumerate(values)])


def check(index,route,seed):
    graph = Graph(12,ROWS[index]['edges'])
    assert all(a<b for a,b in graph.edges)
    t = [Q(2+((index+7)*(j+1)+(5+seed)*j*j+13*seed)%(37+seed*6)) for j in range(16)]
    sources = [[int(i==8+j)-int(i==11) for j in range(3)] for i in range(12)]
    currents,chart,sign = replay(graph,dict(route,index=index),t,sources)
    B = Mat(graph.incidence())
    conductance = diagonal([1/x for x in t])
    response = conductance*B*(B.transpose()*conductance*B).inv()
    y = response*Mat(sources[:-1])
    change = response*B.transpose()-diagonal([1]*16)
    for j in range(3):
        dy = change*diagonal([y[i,j] for i in range(16)])
        for i in range(16):
            assert y[i,j]==currents[i][j].v
            assert currents[i][j].d.entries()==[dy[i,k] for k in range(15)]
    chord = Mat([currents[e][j].d.entries() for e in graph.cotree() for j in range(3)])
    chart_density = (chord*chart.inv()).det()
    # Original component-major minor in htk.brute.density_T0_det.
    C = Mat(graph.cycle_matrix())
    U = (C*diagonal(t)*C.transpose()).det()
    psi = Mat([[C[r,e]*y[e,j] for e in range(15)] for j in range(3) for r in range(5)])
    density = -psi.det()*prod(t[:-1])/U**3
    assert density == graph.sigma()*sign*chart_density*abs(chart.det())
    return sign,graph.sigma(),int(density!=0)


def main():
    result = build()
    assert json.loads(json.dumps(result)) == json.loads((HERE/'routes.json').read_text())
    signs, nonzero, nt = {}, 0, 0
    for i,r in result['routes'].items():
        a,b = [check(i,r,seed) for seed in (0,1)]
        assert a[:2]==b[:2]
        signs[i] = dict(chart=a[0],sigma=a[1],total=a[0]*a[1])
        nt += 2*r['trees']
        nonzero += a[2]+b[2]
    n = 2*len(signs)
    print(json.dumps(dict(points=n,tree_flows=nt,original_currents=n*48,derivatives=n*48*15,
                          densities=n,nonzero=nonzero,signs=signs),indent=2))


if __name__=='__main__':
    main()
