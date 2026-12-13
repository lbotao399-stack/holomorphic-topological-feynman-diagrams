"""Independent determinant, split-square and position-space controls for 419-421 and 423-425."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import comb, factorial, prod
from pathlib import Path
from random import Random
from runpy import run_path
import json

import networkx as nx
from flint import fmpz_mat, fmpz_mpoly_ctx, fmpq

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE/'2026-12-13-k4-six.py'))
BASE = OLD['FOLDER'].parent
RING = fmpz_mpoly_ctx.get(tuple('mabcdMABCDuvzyrshkXY'))
T = RING.gens()
ZERO = RING.constant(0)
ONE = RING.constant(1)
POLE = Q(13,2)
P = OLD['P']


def det(rows):
    if len(rows)==1:
        return rows[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in rows[1:]])
               for j,x in enumerate(rows[0]) if x)


def layout(i):
    return tuple(j for j,ch in enumerate(OLD['GRAPHS'][i]['chains'][-5:]) if len(ch)==3)


def sides(t):
    m,a,b,c,d = t
    u = m*(a+b+c+d)+(a+c)*(b+d)
    v = m*(a+b)*(c+d)+a*b*(c+d)+c*d*(a+b)
    return u,v


def right(i):
    # The two triangles 456 and 475 are the internal cycles. The path
    # from 7 through 4 to 6 gives the through-current representative.
    X,Y = T[18:]
    r,s,h,k = T[14:18]
    edges = [(4,5),(4,6),(4,7),(5,6),(5,7)]
    a,b = layout(i)
    t = T[5:10]
    cycles = ((1,-1,0,1,0),(-1,0,1,0,-1))
    through = (0,1,-1,0,0)
    charges = ((h,k),(-h,-1-k))
    graph = nx.Graph(edges)
    offset = [[ZERO,ZERO] for _ in edges]
    for slot,tail,p in zip((a,b),(r,s),charges):
        path = nx.shortest_path(graph,edges[slot][1],6)
        for index,(x,y) in enumerate(edges):
            w = int(index==slot)*tail
            for j,l in zip(path,path[1:]):
                w += int((j,l)==(x,y))-int((l,j)==(x,y))
            for d in range(2):
                offset[index][d] += w*p[d]

    def inner(u,v):
        return sum(x*y*z for x,y,z in zip(t,u,v))
    c = [[inner(u,v) for v in cycles] for u in cycles]
    adj = [[c[1][1],-c[0][1]],[-c[1][0],c[0][0]]]
    U = det(c)
    assert U==sides(t)[0]
    def cleared(v):
        proj = [inner(w,v) for w in cycles]
        coeff = [sum(x*y for x,y in zip(row,proj)) for row in adj]
        return [U*v[j]-sum(x*u[j] for x,u in zip(coeff,cycles)) for j in range(5)]
    unit = cleared(through)
    voltage = [inner(unit,v) for v in zip(*offset)]
    currents = [cleared([x*y+v for x,v in zip(through,vec)])
                for y,vec in zip((X,Y),zip(*offset))]
    # Four free length columns, omitting the last path, and two downstream fractions.
    H = [[cycle[j]*currents[d][j] for j in range(4)]
         + [cycle[a]*charges[0][d],cycle[b]*charges[1][d]]
         for d in range(2) for cycle in cycles]
    def linear(u,v):
        return [x*y for x,y in zip(u[:4],v[:4])]+[0,0]
    D,E,F = linear(cycles[0],cycles[0]),linear(*cycles),linear(cycles[1],cycles[1])
    q = det(H+[linear(u,unit) for u in cycles])
    l = c[1][1]*det(H+[D,E])-c[0][1]*det(H+[D,F])+c[0][0]*det(H+[E,F])
    q,rem = divmod(q,t[4]*U**2)
    assert not rem
    l,rem = divmod(l,t[4]*U**2)
    assert not rem
    assert all(not any(m[-2:]) for m in q.monoms())
    assert all(not any(m[:16]) for m in l.monoms())
    return q,l,voltage


def numerator(i):
    # Keep both normalized source coordinates h,k as formal variables.
    a,f = sides(T[:5])
    b,g = sides(T[5:10])
    m,j,l,o,p = T[:5]
    u,v,z,y = T[10:14]
    q,w,(ex,ey) = right(i)
    net = (u+v)*a*b+f*b+g*a
    first = m*(j*p-l*o)
    n = first*z
    s = first*y-p*(m*(j+l)+j*l+l*o)
    x0,x1 = -n*b-ex*a, -s*b-ey*a+v*a*b
    tail = sum(int(c)*T[16]**int(e[16])*T[17]**int(e[17])
               *x0**int(e[18])*x1**int(e[19])*net**(2-int(e[18]+e[19]))
               for e,c in w.terms())
    quotient,remainder = divmod((ex*a-4*n*b)*q*net+ex*tail,b)
    assert not remainder
    return n*ex*quotient



@cache
def beta(a,b):
    # Positive integer first index. All scalar beta factors have such
    # an index after using symmetry when necessary.
    assert int(a)==a and a>0 and b>0
    return factorial(int(a)-1)/prod(b+i for i in range(int(a)))


@cache
def position(powers):
    # Complete one of the two diamond networks to K4. The independent
    # position formula uses the rim order (12,23,13).
    m,a,b,c,d = powers
    f = 3*POLE-sum(powers)
    assert 0<f<POLE
    v = OLD['tetrahedron']((m,a,b),(c,f,d),POLE)
    return tuple(fmpq(z.numerator,z.denominator) for z in v)


@cache
def scale(left,right,a,b):
    x = left - 2*POLE
    y = right - 2*POLE
    assert x+y+a+b==POLE and x>0 and y>0
    # Gauge R_left=1. Integrate the links, then R_right and divide out
    # the beta factors for the two completed edges.
    value = beta(a,POLE-a)*beta(b,POLE-a-b)*beta(y,x)/(beta(POLE-x,x)*beta(y,POLE-y))
    return fmpq(value.numerator,value.denominator)


def scalar(powers, marks):
    a = (powers[0]+Q(5,2),)+tuple(1+x for x in powers[1:5])
    b = tuple(x+1+int(j in marks) for j,x in enumerate(powers[5:10]))
    u,v = position(a)
    w,z = position(b)
    c = scale(sum(a),sum(b),powers[10]+1,powers[11]+1)
    return c*u*w,c*(u*z+v*w),c*v*z


@cache
def moments(ordinal):
    a,b,i,j = ordinal
    # Integrate the gap (m-n) and n first. Split-square moments use
    # ordinary binomial expansion in both independent variables.
    triangle = square = Q(0)
    for l in range(b+1):
        arm = sum((-1)**t*comb(b-l+1,t)/(Q(1,2)+a+l+t)
                  for t in range(b-l+2))/(b-l+1)
        triangle += comb(b,l)*arm*Q(factorial(a)*factorial(l),factorial(a+l+2))
        square += comb(b,l)*arm*sum(Q((-1)**j*comb(a,j),(a-j+1)*(j+l+1))
                                    for j in range(a+1))
    coeff = Q(3,64*(i+1)*(j+1))
    return tuple(fmpq(x.numerator,x.denominator) for x in (3*coeff*triangle,-coeff*square))


def integrated(i, poly):
    marked = layout(i)
    grouped = {}
    sums = [dict(),dict()]
    sectors = Counter()
    for powers,n in poly.terms():
        p = tuple(map(int,powers[:18]))
        channel = p[16:]
        sectors[channel] += 1
        key = p[:12],channel
        pair = grouped.setdefault(key,[fmpq(0),fmpq(0)])
        for j,x in enumerate(moments(p[12:16])):
            pair[j] += x*n
    table = {}
    for (powers,channel),weights in grouped.items():
        if powers not in table:
            table[powers] = scalar(powers,marked)
        row = table[powers]
        for w,out in zip(weights,sums):
            total = out.setdefault(channel,[fmpq(0)]*3)
            for j,z in enumerate(row):
                total[j] += w*z
    assert set(sectors)=={(4,0),(3,1),(3,0),(2,1),(2,2)}
    assert all(r[2,1]==r[2,2] for r in sums)
    return dict(terms=len(poly), distinct_time_powers=len(table)),sums


def formatted(row):
    return [list(map(str,row[slot])) for slot in ((4,0),(3,0),(3,1),(2,2))]



def evaluate(poly,times):
    return sum(int(c)*prod(t**int(e) for t,e in zip(times,a) if e) for a,c in poly.terms())


def chart(i,t,h,k,local):
    first = i<423
    a,b = (t[1],sum(t[2:5])) if first else (t[1]+t[2], t[3]+t[4])
    width = a+b
    m = t[0]+t[7]+a*b/width
    x = a*b/(m*width)
    gap = t[3]/b if first else t[2]/a-t[4]/b
    z = x*gap
    y = t[7]/m+x*t[4]/b
    paths = OLD['GRAPHS'][i]['chains'][-5:]
    entry = 12
    lengths,tails = [],[]
    for chain in paths:
        d = len(chain)-1
        lengths.append(sum(t[entry:entry+d]))
        if d==2:
            tails.append(t[entry+1]/lengths[-1])
        entry += d
    assert entry==19 and len(tails)==2
    left = (m,t[9],t[11],t[5],t[6])
    a,f = sides(left)
    b,g = sides(lengths)
    net = (t[8]+t[10])*a*b+f*b+g*a
    transfer = m*(t[9]*t[6]-t[11]*t[5])
    n = z*transfer
    w = y*transfer - t[6]*(m*(t[9]+t[11])+t[9]*t[11]+t[11]*t[5])
    values = [*left,*lengths,t[8],t[10],z,y,*tails,h,k,0,0]
    rawq,rawl,voltage = local
    q = evaluate(rawq,values)
    v,u = (evaluate(pol,values) for pol in voltage)
    values[-2:] = [-(n*b+v*a)/net, (t[10]*a*b-w*b-u*a)/net]
    l = evaluate(rawl,values)
    reduced = n*v*((v*a-4*n*b)*q+v*net*l)/b
    return Q(3 if first else -3,8)*reduced/(net**5*width**3),net*width


def direct(index,local):
    data = OLD['chart_graph'](index)
    rng = Random(419000+index)
    log = Counter()
    examples = []
    for n,(h,k) in enumerate([(1,2),(-3,0),(2,-3),(-2,4),(0,1)]):
        t = [Q(v, rng.randint(1,6)) for v in rng.sample(range(2,51),19)]
        if index>=423 and n<2:
            t[1:5] = list(map(Q,[2,7,5,3] if n==0 else [8,1,9,4]))
        sources = [(1,0),(-1,1),(h,k),(-h,-1-k)]
        actual,det,_ = OLD['original_density'](data,t,sources)
        assert (actual,det)==chart(index,t,h,k,local)
        log['positive' if actual>0 else 'negative' if actual<0 else 'zero'] += 1
        examples.append(str(actual))
    assert log['zero']==1 and log['positive'] and log['negative']
    return dict(sign_counts=dict(log), density_without_square_root=examples)


def determinant(p,q):
    return p[0]*q[1]-p[1]*q[0]


def full(poly,perm):
    a,b,c,d = [P[k] for k in perm]
    x,y,z = determinant(a,b),determinant(d,c),determinant(a,c)
    return [sum(x**(6-h-k)*y**h*z**k*row[j] for (h,k),row in poly.items()) for j in range(3)]


def colored(output, control):
    # Explicit matrix-unit products followed by the alternating sum.
    records = json.loads((BASE/'census/six_loop_colors.json').read_text())
    result = {k:[fmpq(0)]*3 for k in (0,2,4,6)}
    units = [fmpz_mat([[int(r==j and s==(j+1)%4) for s in range(4)]
              for r in range(4)]) for j in range(4)]
    identity = fmpz_mat([[int(r==s) for s in range(4)] for r in range(4)])
    for i,coeffs in output.items():
        g = nx.Graph([(a,b) for ch in OLD['GRAPHS'][i]['chains'] for a,b in zip(ch,ch[1:])])
        count = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(g,g).isomorphisms_iter())
        assert count==OLD['GRAPHS'][i]['aut']
        for perm in permutations(range(4)):
            values = full(coeffs,perm)
            assert list(map(str,values))==control['original_geometric'][str(i)][''.join(map(str,perm))]
            parity = fmpz_mat([[int(k==r) for k in range(4)] for r in perm]).det()
            for row in records[i]['bare']:
                weight = fmpq(parity,count)
                for cycle in row['trace']:
                    product = prod((units[perm[k]] for k in cycle),start=identity)
                    weight *= sum(product[k,k] for k in range(4))
                if weight:
                    for rank,c in row['rank_coefficients']:
                        for j,v in enumerate(values):
                            result[rank][j] += weight*c*v
    for key,scale in (('before_64',1),('after_64',64)):
        strings = {str(k):[str(v/scale) for v in row] for k,row in result.items()}
        assert strings==control[key]
    return strings


def joint_signs(values):
    # Bound pi by two consecutive terms of both alternating series in
    # Machin's identity. Use separate interval bounds on each power.
    def atan(n):
        row = [Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(25)]
        return sum(row[:-1]),sum(row)
    a,b = atan(5)
    c,d = atan(239)
    x,y = 16*a-4*d,16*b-4*c
    assert 3<x<y<4
    other = json.loads((HERE/'2026-12-13-diamonds.json').read_text())['assembly']['normalized']
    target = json.loads((BASE/'diamonds/assembly.json').read_text())['diamond_after_64']
    result = {}
    for key,v in target.items():
        row = [Q(u)+Q(w) for u,w in zip(other[key],values[key],strict=True)]
        assert list(map(str,row))==v
        if key=='6':
            assert row==[0,0,0]
            result[key] = [0,0]
            continue
        terms = [[r*x**(2*j),r*y**(2*j)] for j,r in enumerate(row)]
        lo = sum(map(min,terms))*10**20
        hi = sum(map(max,terms))*10**20
        assert lo<hi<0
        result[key] = [lo.numerator//lo.denominator,-(-hi.numerator//hi.denominator)]
    return result

if __name__ == '__main__':
    control = json.loads((BASE/'diamonds/right.json').read_text())
    report = {}
    output = {}
    for i in (419,420,421):
        pol = numerator(i)
        info,(first,second) = integrated(i,pol)
        assert formatted(first)==control['details'][str(i)]['polynomial']
        assert all(2*x+3*y==0 for slot,row in first.items() for x,y in zip(row,second[slot]))
        output[i],output[i+4]=first,second
        local = right(i)
        report[i] = dict(**info,polynomial=formatted(first),**direct(i,local))
        report[i+4] = dict(polynomial=formatted(second),**direct(i+4,local))
    values = colored(output,control)
    print(json.dumps(dict(graphs=report,placements=24*len(output),
                          completed_side_settings=position.cache_info().currsize,
                          divided_by_64=values,all_eight_times_10_to_20=joint_signs(values)),indent=2))
