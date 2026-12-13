"""Original-label and independent position-space replay for graphs 418 and 422."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
from math import prod
from pathlib import Path
from random import Random
from runpy import run_path
import json

import networkx as nx
from flint import fmpz_mat
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ORDER = ROOT/'explore/five-d-cs-costello/order-six'
AUDIT = run_path(str(HERE/'2026-12-13-k4-six.py'))
P = AUDIT['P']
LEVEL = Q(11,2)


def bracket(p,q):
    return p[0]*q[1]-p[1]*q[0]


def delta(sources):
    a,b,c,d = sources
    return (bracket(a,b)*bracket(c,d))**3


def diamond(a,b,c,d,m):
    tree = (a+c)*(b+d)+m*(a+b+c+d)
    two_forest = a*b*(c+d)+c*d*(a+b)+m*(a+b)*(c+d)
    return tree, two_forest/tree, a*d-b*c


def raw(i, t, sources):
    if i==418:
        p,q = t[1], sum(t[2:5])
        middle = p*t[3]
    else:
        p,q = t[1]+t[2], t[3]+t[4]
        middle = t[2]*t[3]-t[1]*t[4]
    a = t[0]+t[7]+p*q/(p+q)
    b = t[12]+t[13]+t[14]
    upper,r,c = diamond(t[9],t[11],t[5],t[6],a)
    lower,s,d = diamond(t[16],t[15],t[18],t[17],b)
    u = (p+q)*upper*lower*(r+s+t[8]+t[10])
    sign = 1 if i==418 else -1
    return Q(sign*15,8)*delta(sources)*(middle*t[13]*c*d)**2/u**5, u


def charts(i):
    data = AUDIT['chart_graph'](i)
    rng = Random(1009*i)
    counter = Counter()
    digest = sha256()
    for j,p in enumerate((P, *AUDIT['SOURCES'], *AUDIT['SOURCES'], P)):
        # A pair of collinear sources, a balanced diamond, mirrored tail
        # placements and unrelated positive rational lengths.
        t = [Q(x,rng.randint(2,7)) for x in rng.sample(range(1,50),19)]
        if j==5:
            t[9] = t[5]*t[11]/t[6]
        if j==6:
            t[15] = t[16]*t[17]/t[18]
        if i==422 and j in (2,3):
            t[1:5] = [Q(1),Q(3),Q(2),Q(1)] if j==2 else [Q(4),Q(1),Q(1),Q(3)]
        value,u,count = AUDIT['original_density'](data,t,p)
        assert (value,u)==raw(i,t,p)
        counter['positive' if value>0 else 'negative' if value<0 else 'zero'] += 1
        digest.update(f"{value} {u} {count}\n".encode())
    assert counter['zero']==4 and min(counter['positive'],counter['negative'])>0
    return dict(cotrees=len(data[-1]), sign_counts=dict(counter), sha256=digest.hexdigest())



def symbolic():
    # Compute the outer block, complete it by the voltage equations, then
    # take the seven signed maximal minors with both pairs of roots formal.
    f,z,alpha,beta = sp.symbols('f z alpha beta')
    cycle = sp.Matrix([[0,1,0],[-1,-1,0],[0,-1,1],[1,1,-1]])
    lengths = sp.diag((1-f)*(1-z),f*(1-z),(1-f)*z,f*z)
    gram = (cycle.T*lengths*cycle).applyfunc(sp.expand)
    image = sp.Matrix([alpha,z*beta-f*alpha,beta])
    drop = (gram*image).applyfunc(sp.factor)
    correction = sp.diag(-drop[0]/alpha,0,-drop[2]/beta)
    v = sp.Matrix([f,1,-z])
    assert (gram+correction-v*v.T).applyfunc(sp.factor)==sp.zeros(3)

    a,b,k,u,w,P,Q0,R,S = sp.symbols('a b k u w P Q R S')
    columns = sp.Matrix([
        [1,1,0,0,0,0,0],
        [-1,-k,0,u+beta*P/a,u+beta*Q0/a,0,0],
        [0,0,0,1,1,0,0],
        [0,0,1,0,0,w+beta*R/b,w+beta*S/b],
        [0,0,0,0,0,1,1],
        [0,0,0,-P,-Q0,R,S]])
    minors = [sp.factor((-1)**j*columns[:,[i for i in range(7) if i!=j]].det())
              for j in range(7)]
    assert (columns*sp.Matrix(minors)).applyfunc(sp.cancel)==sp.zeros(6,1)
    gaps = (Q0-P)*(S-R)
    delta,epsilon,product = sp.symbols('delta epsilon product')
    # product denotes the signed product of three marked lengths and
    # the two outer determinants. The chart sign is tested separately.
    jac = a**2*b*beta*delta*epsilon/((1-k)*gaps)
    x = delta*epsilon*product/(beta**2*(1-k)**2*gaps**2)
    assert sp.cancel((jac*x**2*prod(minors))**2-(delta*epsilon)**6*product**4)==0
    return dict(outer_rank=1,signed_minors=len(minors),determinant_cancellation=True)

def fractions():
    # Integrate the original two tail fractions directly, including the
    # split case without applying the integrated -2/3 bubble identity.
    x,y = sp.symbols('x y')
    tri = sp.integrate((x-y)**2, (y,0,x),(x,0,1))
    square = sp.integrate((x-y)**2, (y,0,1),(x,0,1))
    # Share w=sin(theta)^2. The two resulting angular polynomials are
    # 2 cos(theta)^4 and 2 sin(theta)^2 cos(theta)^2.
    a = 2*sp.integrate(sp.cos(x)**4,(x,0,sp.pi/2))/sp.pi
    b = 2*sp.integrate((sp.sin(x)*sp.cos(x))**2,(x,0,sp.pi/2))/sp.pi
    leads = sp.integrate(x**sp.Rational(3,2)*(1-x),(x,0,1))
    upper = sp.Rational(15,8)*tri*leads
    return {418:Q(upper*tri*a), 422:Q(-upper*square*b)}


def beta(a,b):
    # Only positive integral first arguments are used.
    assert a==int(a) and a>0 and b>0
    return sum((-1)**k*sp.binomial(int(a)-1,k)*Q(1,b+k) for k in range(int(a)))


def integrate(control):
    common = fractions()
    assert common=={418:Q(1,1792), 422:-Q(1,2688)}
    # Integrate the two links first, then the B/A scale with R_A=1.
    links = Q(1,(LEVEL-1)*(LEVEL-2))
    radial = Q(beta(2,Q(3,2)))
    factors = []
    pieces = {}
    for m in (Q(9,2),Q(5)):
        f = 3*LEVEL-m-8
        # m=5 uses the inverted scale, so the beta function has an
        # integral first argument.
        radius = next(v for v in (f,LEVEL-f) if v.denominator==1)
        factor = Q(beta(radius,LEVEL-radius))
        row = [Q(0),Q(0)]
        side = []
        for a,b,c,d,sign in ((3,1,1,3,1),(1,3,3,1,1),(2,2,2,2,-2)):
            # The position formula orders the rim edges 12,23,13.
            pair = AUDIT['tetrahedron']((m,a,b),(c,f,d),LEVEL)
            side.append([[a,b,c,d],*map(str,pair)])
            row = [x+sign*y for x,y in zip(row,pair)]
        assert side==control['completed_sides'][str(m)]
        factors.append(factor)
        pieces[str(m)] = row
    scale = links*radial/prod(factors)
    assert scale==Q(21,8)
    (a,b),(c,d) = pieces.values()
    result = {i:[x*scale*z for z in (a*c,b*c+a*d,b*d)] for i,x in common.items()}
    assert list(map(str,result[418]))==control['geometric_pi_3_5_7']
    return dict(tail_parallel_leads={i:str(y) for i,y in common.items()},
                integrated_links=str(links), scale_beta=str(radial),
                completion_betas=list(map(str,factors)),
                completed_squares={m:list(map(str,v)) for m,v in pieces.items()}),result


def colors(control,result):
    records = json.loads((ORDER/'census/six_loop_colors.json').read_text())
    totals = {k:[Q(0)]*3 for k in (0,2,4,6)}
    aut = {}
    for i in (418,422):
        graph = AUDIT['GRAPHS'][i]
        edges = [(a,b) for h in graph['chains'] for a,b in zip(h,h[1:])]
        g = nx.Graph(edges)
        aut[i] = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(g,g).isomorphisms_iter())
        assert aut[i]==graph['aut']
        units = [fmpz_mat([[int(a==j and b==(j+1)%4) for b in range(4)]
                           for a in range(4)]) for j in range(4)]
        for p in permutations(range(4)):
            scalar = [delta([P[j] for j in p])*v for v in result[i]]
            assert list(map(str,scalar))==control['original_geometric'][str(i)][''.join(map(str,p))]
            sign = int(fmpz_mat([[int(j==k) for k in range(4)] for j in p]).det())
            for word in records[i]['bare']:
                weight = Q(sign,aut[i])
                for cycle in word['trace']:
                    mat = prod((units[p[k]] for k in cycle), start=fmpz_mat([[int(r==s)
                               for s in range(4)] for r in range(4)]))
                    weight *= int(sum(mat[k,k] for k in range(4)))
                if not weight:
                    continue
                for key,c in word['rank_coefficients']:
                    totals[key] = [z+weight*c*x for z,x in zip(totals[key],scalar)]
    for channel, div in (('before_64',1),('after_64',64)):
        assert {str(k):[str(z/div) for z in v] for k,v in totals.items()}==control[channel]
    return dict(automorphisms=aut,original_placements=48,normalized=control['after_64'])


if __name__ == '__main__':
    control = json.loads((ORDER/'diamonds/scalar.json').read_text())
    factors,result = integrate(control)
    output = dict(symbolic=symbolic(),position_factors=factors, assembly=colors(control,result),
                  charts={i:charts(i) for i in (418,422)})
    print(json.dumps(output,indent=2))
