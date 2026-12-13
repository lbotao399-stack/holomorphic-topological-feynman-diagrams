"""Nested six-loop ladders in the original orientation."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations
from math import prod
from pathlib import Path
import json
import sys
import sympy as sp
import euler

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0,str(ROOT/'explore/ht-families/verify'))
import vcore
GRAPHS = HERE.parent/'census/graphs_10.json'
COLORS = HERE.parent/'census/six_loop_colors.json'
PROBE = ((1,0),(0,1),(1,1),(-2,-2))
POINTS = [
    ([(1,4),(1,5),(1,7),(1,4),(2,5),(1,8),(2,9),(1,3),(3,4),(1,4),
      (2,7),(1,7),(3,8),(1,6),(3,7),(2,5),(4,5),(2,7)],
     ((1,0),(1,1),(0,1),(-2,-2))),
    ([(2,7),(1,3),(2,5),(1,5),(1,2),(1,3),(3,8),(5,8),(2,3),(1,7),
      (1,5),(1,4),(4,7),(1,8),(3,5),(2,3),(3,4),(1,2)],
     ((2,1),(1,-1),(-1,3),(-2,-3)))
]


def cross(p,q):
    return p[0]*q[1]-p[1]*q[0]


def parity(seq):
    return (-1)**sum(i>j for i,j in combinations(seq,2))


def chart(chains,at):
    a,b = at[:2]
    t = {frozenset([2,7]):1/(1-a-b)}
    shapes = []
    for r,(z,path) in enumerate(((a,[2,8,0,9,1,7]),(b,[2,6,4,5,3,7]))):
        x,s,y,h,v,u,m,n = at[2+8*r:10+8*r]
        inner = [ch for ch in chains if (ch[0],ch[-1]) == tuple(path[2:4])]
        shape = tuple(len(ch)-1 for ch in inner)
        shapes.append(shape)
        t[frozenset(path[:2])] = (1-y-h)/z
        t[frozenset(path[-2:])] = h/z
        t[frozenset((path[1],path[-2]))] = y/(z*v)
        scale = y/(z*(1-v))
        t[frozenset(path[1:3])] = (1-x-s)*scale
        t[frozenset(path[3:5])] = s*scale
        assert shape in ((1,3),(2,2))
        splits = ((1,),(1-m,m-n,n)) if shape==(1,3) else ((1-m,m),(1-n,n))
        for ch,fractions,share in zip(inner,splits,(u,1-u)):
            for edge,f in zip(zip(ch,ch[1:]),fractions):
                t[frozenset(edge)] = f*x*scale/share
    edges = [e for ch in chains for e in zip(ch,ch[1:])]
    assert len(t)==len(edges)==19
    return edges,[t[frozenset(e)] for e in edges],shapes


def original(edges,t,p):
    net = vcore.Net(14,edges)
    C = net.cycle_basis()
    current = net.currents(t,[(0,0)]*10+list(p[:3]))
    # On the dt18=0 chart, triangularize the twelve original holomorphic forms.
    psi = sp.Matrix([[C[i][e]*current[e][j] for e in range(18)]
                     for j in range(2) for i in range(6)])
    piv = psi.rref()[1]
    assert len(piv)==12
    free = tuple(k for k in range(18) if k not in piv)
    block = psi[:,piv]
    remaining = -block.inv()*psi[:,free]
    change = sp.zeros(18,6)
    for i,k in enumerate(piv):
        change[k,:] = remaining[i,:]
    for i,k in enumerate(free):
        change[k,i] = 1
    assert psi*change==sp.zeros(12,6)
    dts = [vcore.oneform([F(x) for x in row]) for row in change.tolist()]+[{}]
    pf,U,_ = vcore.rho_forms(C,t,dts)
    return parity(piv+free)*F(block.det())*pf[63]/(t[-1]*U**2),U


def check(chains):
    sym = sp.symbols('t:18')
    edges,times,shapes = chart(chains,sym)
    col = sp.Matrix(times)
    jac = col.row_join(col.jacobian(sym))
    signs = []
    for coords,p in POINTS:
        at = [F(i,j) for i,j in coords]
        _,times,_ = chart(chains,at)
        assert min(times)>0
        coef,U = original(edges,times,p)
        volume = abs(F(jac.subs(dict(zip(sym,at))).det(method='domain-ge')))
        a,b = at[:2]
        c = 1-a-b
        amp = F(15,8)*c
        rad = a*b*c
        for i,shape in enumerate(shapes):
            x,s,y,h,v,u,m,n = at[2+8*i:10+8*i]
            inner = u*u if shape==(1,3) else -u*(1-u)
            amp *= x*y*v*inner*(m-n)**2*cross(*p[2*i:2*i+2])**3
            rad *= x*v/(u*(1-u))
        assert (volume*coef)**2 == U*amp**2*rad, (volume*coef)**2/(U*amp**2*rad)
        signs.append(1 if amp*coef>0 else -1)
    assert signs[0]==signs[1]
    return signs[0], shapes


def integrate_arm(shape):
    # Exact simplex and interval moments with pi removed at each endpoint.
    x,y,v,u,m,n = sp.symbols('x y v u m n',positive=True)
    result = prod(sp.integrate(t**power*(1-t)**other,(t,0,1))
                  for t,power,other in ((x,sp.Rational(3,2),1),
                                        (y,1,1),(v,sp.Rational(3,2),0)))
    tail = sp.integrate(sp.integrate((m-n)**2,(n,0,m if shape==(1,3) else 1)),(m,0,1))
    endpoint = (sp.gamma(sp.Rational(5,2))*sp.gamma(sp.Rational(1,2))
                if shape==(1,3) else -sp.gamma(sp.Rational(3,2))**2)/(2*sp.pi)
    value = F(result*tail*endpoint)
    assert value == (F(1,4200) if shape==(1,3) else F(-1,6300))
    return value


def alternating(tensor):
    p = PROBE
    coeff = {}
    for perm in permutations(range(4)):
        det = cross(p[perm[0]],p[perm[1]])**3*cross(p[perm[2]],p[perm[3]])**3
        for row in tensor:
            if len(row['trace']) != 1:
                continue
            word = [perm[j] for j in row['trace'][0]]
            if not all((b-a)%4==1 for a,b in zip(word,word[1:])):
                continue
            for rank,value in row['rank_coefficients']:
                coeff[rank] = coeff.get(rank,0)+parity(perm)*det*value
    return {k:v for k,v in coeff.items() if v}


def reduced_size(graph):
    edges = [(ch[0],ch[-1]) for ch in graph['chains']]
    while True:
        edges = sorted(set(tuple(sorted(e)) for e in edges))
        degree = Counter(i for pair in edges for i in pair)
        vertex = next((i for i,n in degree.items() if n==2),None)
        if vertex is None:
            return len(degree)
        ends = tuple(j for pair in edges if vertex in pair for j in pair if j!=vertex)
        assert len(ends)==2 and ends[0]!=ends[1]
        edges = [e for e in edges if vertex not in e]+[ends]


def compute():
    num,den = euler.coefficient()
    a,b,x,y,v,X,Y,V,K,J = euler.R.gens()
    assert den==1 and num == -15*x*y*X*Y*K**2*J**2
    census = json.loads(GRAPHS.read_text())
    sizes = list(map(reduced_size,census))
    assert [i for i,n in enumerate(sizes) if n==2] == [0,1,2]
    graphs = census[:3]
    colors = json.loads(COLORS.read_text())[:3]
    radial = F(sp.gamma(sp.Rational(3,2))**2*sp.gamma(sp.Rational(5,2))
               /sp.gamma(sp.Rational(11,2))/sp.pi)
    assert radial == F(2,315)
    records = []
    total = {}
    for i,graph in enumerate(graphs):
        assert colors[i]['graph']==i
        sign,shapes = check(graph['chains'])
        kernel = sign*F(15,8)*radial*prod(map(integrate_arm,shapes))
        raw = alternating(colors[i]['bare'])
        value = {k:kernel*w/graph['aut'] for k,w in raw.items()}
        for k,w in value.items():
            total[k] = total.get(k,F(0))+w
        records.append(dict(graph=i,automorphism_order=graph['aut'],shapes=shapes,
                            original_orientation=sign,geometric_multiplier=str(kernel),
                            alternating_rank_weights=raw,
                            normalized_detector={k:str(w) for k,w in value.items()}))
    assert (-1)**(3*19*18//2) == (-1)**(6*5//2) == -1
    assert 8**6==64**3
    return dict(graphs=records,reduced_vertex_counts=dict(Counter(sizes)),
                original_density_comparisons=len(records)*len(POINTS),
                geometric_factor='pi^3 [p0 p1]^3 [p2 p3]^3',
                detector_divided_by_epsilon_pi_nu_cubed={k:str(v) for k,v in total.items() if v},
                input_sha256={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest()
                              for p in (Path(__file__),HERE/'euler.py',GRAPHS,COLORS,
                                        ROOT/'explore/ht-families/verify/vcore.py')})


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    output = json.dumps(compute(),indent=2,sort_keys=True)+'\n'
    target = HERE/'values.json'
    if args.write:
        target.write_text(output)
    else:
        assert target.read_text()==output
    print(output,end='')
