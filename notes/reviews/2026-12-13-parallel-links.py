"""Core 63. Full-label signs, two normalized link shares and position-space moments."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import comb, factorial, prod
from pathlib import Path
from random import Random
from runpy import run_path
import json
import sys

from flint import fmpz_mat, fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = ROOT/'explore/five-d-cs-costello/order-six'
sys.path.insert(0,str(ROOT/'explore/circuit-general/cores'))
from odd_three_point import tetrahedron
direct = run_path(str(HERE/'2026-12-13-towers.py'))['direct']
GRAPHS = json.loads((BASE/'census/graphs_10.json').read_text())
IDS = [i for i,g in enumerate(GRAPHS) if g['core']==63]
assert IDS==list(range(4313,4324))
LOCAL = fmpz_mpoly_ctx.get(tuple('mabcdrsxy'))
GLOBAL = fmpz_mpoly_ctx.get(tuple('xyzuvwABcd'))
PAIRS = ((3,4,2,8),(5,6,1,7))


def det(rows):
    if len(rows)==1:
        return rows[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in rows[1:]])
               for j,x in enumerate(rows[0]) if x)


def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]


def geometry(i,t):
    edges = {}
    rev,offset = 0,0
    for path in GRAPHS[i]['chains']:
        v,w = path[0],path[-1]
        labels = tuple(x-10 for x in path[1:-1])
        times = t[offset:offset+len(path)-1]
        offset+=len(times)
        edges[v,w] = labels,times
        edges[w,v] = labels[::-1],times[::-1]
    assert offset==19
    data = []
    perm = []
    for a,b,x,y in PAIRS:
        order = ((a,b),(a,x),(a,y),(b,x),(b,y),(0,y),(9,x))
        marks,tails,lengths = [],[],[]
        for j,e in enumerate(order):
            labels,times = edges[e]
            rev += len(times)*int(e[0]>e[1])
            perm.extend(labels)
            lengths.append(sum(times))
            for k in range(len(labels)):
                marks.append(j)
                tails.append(sum(times[k+1:])/lengths[-1])
        assert len(tails)==2
        data.append((tuple(marks),tuple(lengths),tuple(tails)))
    sign = int(fmpz_mat([[int(j==k) for j in range(4)] for k in perm]).det())*(-1)**rev
    return tuple(data),tuple(perm),edges[0,9][1][0],sign


@cache
def side(marks):
    # Two triangles as cycles. The uncorrected through-flow enters via 02,03.
    m,a,b,c,d,r,s,x,y = LOCAL.gens()
    times = m,a,b,c,d
    zero = LOCAL.constant(0)
    cycles = ((1,-1,0,1,0),(-1,0,1,0,-1))
    through = (0,1,-1,0,0)
    charges = ((1,0),(-1,-1))
    # From each directed head to the lower terminal 2.
    routes = ((0,0,0,1,0),(0,)*5,(0,1,-1,0,0),(0,)*5,(0,0,0,1,-1))
    base = [[zero,zero] for _ in range(5)]
    for edge,tail,p in zip(marks,(r,s),charges):
        for j in range(5):
            for k in range(2):
                base[j][k] += (routes[edge][j]+int(j==edge)*tail)*p[k]

    def inner(u,v):
        return sum(i*j*l for i,j,l in zip(u,v,times))
    gram = [[inner(i,j) for j in cycles] for i in cycles]
    B = det(gram)
    adj = ((gram[1][1],-gram[0][1]),(-gram[1][0],gram[0][0]))
    def flow(z):
        vec = [inner(z,i) for i in cycles]
        coeff = [sum(a*b for a,b in zip(row,vec)) for row in adj]
        return [B*z[j]-sum(h*i[j] for h,i in zip(coeff,cycles)) for j in range(5)]
    unit = flow(through)
    F = inner(unit,through)
    assert B==m*(a+b+c+d)+(a+c)*(b+d)
    assert F==m*(a+b)*(c+d)+a*b*(c+d)+c*d*(a+b)
    voltage = tuple(inner(unit,z) for z in zip(*base))
    currents = [flow([i*w+j for i,j in zip(through,z)])
                for w,z in zip((x,y),zip(*base))]
    H = [[i[j]*currents[k][j] for j in range(4)] +
         [i[e]*p[k] for e,p in zip(marks,charges)] for k in range(2) for i in cycles]
    def col(i,j):
        return [a*b for a,b in zip(i[:4],j[:4])]+[0,0]
    D,E,G = col(cycles[0],cycles[0]),col(*cycles),col(cycles[1],cycles[1])
    q = det(H+[col(i,unit) for i in cycles])
    ell = gram[1][1]*det(H+[D,E])-gram[0][1]*det(H+[D,G])+gram[0][0]*det(H+[E,G])
    q,rem = divmod(q,d*B**2)
    assert not rem
    ell,rem = divmod(ell,d*B**2)
    assert not rem
    assert all(not any(w[7:]) for w in q.monoms())
    assert all(not any(w[:7]) and sum(w)<=2 for w in ell.monoms())
    return B,F,-voltage[0],-voltage[1],q,ell


@cache
def normalized(l,r):
    n,w,q,N,W,Q0,a,b,c,d = GLOBAL.gens()
    anchors = ((1,0),(c,d))
    totals = ((0,-1),(0,1))
    delta = tuple(cross(p,t) for p,t in zip(anchors,totals))
    v = [(x*p[0]+y*t[0],x*p[1]+y*t[1]) for x,y,p,t in zip((n,N),(w,W),anchors,totals)]
    def part(i,marks,alpha,x,z,u):
        Y = tuple(y-alpha*(y+k) for y,k in zip(v[i],v[1-i]))
        A,D = cross(Y,totals[i]),cross(anchors[i],Y)
        h = delta[i]
        polynomial = sum(int(k)*A**int(m[7])*D**int(m[8])*h**(2-int(sum(m)))
                         for m,k in side(marks)[5].terms())
        return h*(x*polynomial+z*h*((1-alpha)*h*x-2*alpha*delta[1-i]*u))
    return (part(0,l,a,n,q,N)*part(1,r,b,N,Q0,n)+
            6*(delta[0]*delta[1])**3*a*b*n*N*q*Q0)


def evaluate(poly,args):
    return sum(int(v)*prod(x**int(k) for x,k in zip(args,w) if k) for w,v in poly.terms())


def signed_chart(i,t,p):
    data,perm,a,sgn = geometry(i,t)
    x,y,z,w = [p[j] for j in perm]
    base = cross(x,y)
    c,d = cross(w,z)/Q(base),cross(x,z)/Q(base)
    terms,ratios,full = [],[],Q(1)
    scale = sgn*base**6
    for m,lengths,tails in data:
        e,f = lengths[-2:]
        B,F,n,u,q = [evaluate(poly,lengths[:5]+tails) for poly in side(m)[:5]]
        H = F+B*(e+f)
        ratios.append(a*B/H)
        full *= H
        terms.extend([n/H,(f*B+u)/H,q/H])
        scale *= H/B
    U = full*(1+sum(ratios))
    args = terms+[v/(1+sum(ratios)) for v in ratios]+[c,d]
    return scale*evaluate(normalized(data[0][0],data[1][0]),args)/(8*U**3),U


def test(i):
    edges = [(x,y) for path in GRAPHS[i]['chains'] for x,y in zip(path,path[1:])]
    rng = Random(9725*i)
    out=[]
    for a,b,c in [((2,3),(5,-2),(-1,4)),((-1,-2),(4,1),(3,-3)),((1,0),(-1,1),(2,3))]:
        p = (a,b,c,tuple(-i-j-k for i,j,k in zip(a,b,c)))
        t = [Q(x,rng.randint(1,4)) for x in rng.sample(range(2,43),19)]
        actual,U,_ = direct(edges,t,p)
        pred,u = signed_chart(i,t,p)
        assert U==u
        assert pred==actual and actual, (i,actual,pred)
        out.append(str(actual))
    return out


@cache
def position(row):
    m,a,b,c,d = row
    f = Q(7,2)
    r = (sum(row)-7)//3
    assert sum(row)==3*r+7 and r>0
    return tetrahedron((m,a,b),(c,f,d),r+f)


@cache
def shape(marks,i,j,k):
    # Change both lead variables to their shares in H, then integrate
    # in the two share coordinates before expanding in the five lengths.
    _,_,n,u,q,ell = side(marks)
    assert i+k>=1
    coeffs = Counter()
    for b in range(j+1):
        r = i+j+k-b
        factor = Q(comb(j,b)*factorial(b)*factorial(r-1),factorial(i+j+k+1))
        factor *= prod(Q(7,2)+a for a in range(r))/factorial(r-1)
        poly = n**i*u**(j-b)*q**k
        for w,value in poly.terms():
            row = tuple(1+int(z)+marks.count(e) for e,z in enumerate(w[:5]))
            x,y = map(int,w[5:7])
            if marks[0]==marks[1]:
                # Integrate first over r from s to 1, then s from 0 to 1.
                tail = (Q(1,y+1)-Q(1,x+y+2))/(x+1)
            else:
                tail = Q(1,(x+1)*(y+1))
            coeffs[row] += int(value)*factor*tail
    out = [Q(0),Q(0)]
    for row,w in coeffs.items():
        if w:
            for j,z in enumerate(position(row)):
                out[j]+=w*z
    return tuple(out)


@cache
def central(a,b):
    # Dirichlet moment on the two shares and their remainder.
    return Q(1,20)*prod(Q(1,2)+i for i in range(a))*prod(Q(1,2)+i for i in range(b))/prod(
        Q(7,2)+i for i in range(a+b))


def integral(l,r):
    poly = normalized(l,r)
    out = {}
    for w,v in poly.terms():
        x = tuple(map(int,w))
        a,b = shape(l,*x[:3])
        d,e = shape(r,*x[3:6])
        scale = central(*x[6:8])*int(v)
        dest = out.setdefault(x[8:],[Q(0)]*3)
        for j,c in enumerate((a*d,a*e+b*d,b*e)):
            dest[j]+=scale*c
    return {powers:tuple(v) for powers,v in sorted(out.items()) if any(v)}


def sign(perm):
    return int(fmpz_mat([[int(i==j) for j in range(len(perm))] for i in perm]).det())


def cut(word,z):
    at = word.index(z)
    return word[at+1:]+word[:at]


def color(index):
    """Contract defining traces by joining or splitting trace strings one edge at a time."""
    edges = [(x,y) for path in GRAPHS[index]['chains'] for x,y in zip(path,path[1:])]
    slots = [[] for _ in range(10)]+[[i] for i in range(4)]
    for e,(x,y) in enumerate(edges):
        slots[x].append(4+2*e)
        slots[y].append(5+2*e)
    orientation = sign(sum(slots,[]))
    # First contract a spanning tree. A new commutator inserts two
    # letters in either order in the single trace already obtained.
    known = {0}
    used = set()
    words = {tuple(slots[0]):orientation,tuple(slots[0][::-1]):-orientation}
    while len(known)<14:
        edge = next(e for e,(x,y) in enumerate(edges) if (x in known)!=(y in known))
        x,y = edges[edge]
        letter = 4+2*edge+int(y in known)
        u,v = cut(slots[y if x in known else x],letter^1)
        nxt = {}
        for word,c in words.items():
            tail = cut(word,letter)
            nxt[(u,v)+tail] = c
            nxt[(v,u)+tail] = -c
        words=nxt
        used.add(edge)
        known.update((x,y))
    assert len(words)==2**14 and len(used)==13
    # Close the six remaining contractions. A trace without letters
    # gives the matrix size. Only one nonempty trace can pair with
    # the chosen four consecutive matrix units.
    chords = [4+2*e for e in range(19) if e not in used]
    totals = Counter()
    for word,c in words.items():
        faces = [word]
        for x in chords:
            y = x+1
            u = faces.pop(next(i for i,t in enumerate(faces) if x in t))
            tail = cut(u,x)
            if y in tail:
                j = tail.index(y)
                faces.extend((tail[:j],tail[j+1:]))
            else:
                v = faces.pop(next(i for i,t in enumerate(faces) if y in t))
                faces.append(tail+cut(v,y))
        nonempty = [t for t in faces if t]
        if len(nonempty)==1:
            totals[(0,)+cut(nonempty[0],0),len(faces)-1]+=c
    return totals


def polynomial_value(table,charges):
    a,b,c,d = charges
    x,y,z = cross(a,b),cross(d,c),cross(a,c)
    assert all(i+j<=6 for i,j in table)
    return [sum(row[k]*x**(6-i-j)*y**i*z**j for (i,j),row in table.items()) for k in range(3)]


def assemble():
    import networkx as nx
    archive = json.loads((BASE/'links/parallel.json').read_text())
    supplies = ((1,0),(0,1),(1,1),(-2,-2))
    report = {}
    ranks = (0,2,4,6)
    result = {k:[Q(0)]*3 for k in ranks}
    for i in IDS:
        data,labels,_,orientation = geometry(i,[Q(1)]*19)
        x,y = (r[0] for r in data)
        table = {z:tuple(v*orientation for v in row) for z,row in integral(x,y).items()}
        info = archive['details'][str(i)]
        assert orientation==info['orientation'] and list(labels)==info['source_order']
        assert {tuple(row[:2]):tuple(map(Q,row[2:])) for row in info['polynomial']}==table
        record = test(i)
        g = nx.Graph([(x,y) for p in GRAPHS[i]['chains'] for x,y in zip(p,p[1:])])
        aut = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(g,g).isomorphisms_iter())
        assert aut==GRAPHS[i]['aut']
        colors = color(i)
        for p in permutations(range(4)):
            values = polynomial_value(table,[supplies[p[t]] for t in labels])
            assert list(map(str,values))==archive['original_geometric'][str(i)][''.join(map(str,p))]
            for (word,rank),n in colors.items():
                if n and all((p[x]+1)%4==p[y] for x,y in zip(word,word[1:]+word[:1])):
                    weight = Q(sign(p)*n,aut)
                    for k,v in enumerate(values):
                        result[rank][k]+=weight*v
        report[i] = dict(orientation=orientation,labels=labels,aut=aut,source_terms=len(table),
                         normalized_terms=len(normalized(x,y)),chart_values=record)
    for name,divisor in (('before_64',1),('after_64',64)):
        rows = {str(rank):[str(x/divisor) for x in v] for rank,v in result.items()}
        assert rows==archive[name],(name,rows)
    return report,rows


def sign_certificate(rows):
    """Outward bounds on each normalized coefficient times 10^23."""
    def atan(n):
        row = [Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(35)]
        return sum(row[:-1]),sum(row)
    a,b = atan(5)
    c,d = atan(239)
    lo,hi = 16*a-4*d,16*b-4*c
    assert 3<lo<hi<4
    bounds = {}
    for key,v in rows.items():
        terms = [[Q(w)*p**(2*j) for p in (lo,hi)] for j,w in enumerate(v)]
        x,y = sum(map(min,terms)),sum(map(max,terms))
        bounds[int(key)] = ((x*10**23)//1,-((-y*10**23)//1))
    assert max(bounds[k][1] for k in (0,2,6))<0<bounds[4][0]
    assert bounds[4][1]**2<4*bounds[2][1]*bounds[6][1]
    return bounds


if __name__=='__main__':
    report,rows = assemble()
    out = dict(graphs=report,assignments=24*len(report),trace_choices=2**14*len(report),
               source_terms=sum(r['source_terms'] for r in report.values()),
               position_settings=position.cache_info().currsize,after_64=rows,
               bounds_times_ten_to_23=sign_certificate(rows))
    print(json.dumps(out,indent=2))
