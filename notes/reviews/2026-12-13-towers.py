"""Direct restricted exterior forms for original eight- and ten-loop tetrahedral towers."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import lcm,prod
from pathlib import Path
import json
import sys

from flint import fmpq,fmpq_mat,fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FOLDER = ROOT/'explore/five-d-cs-costello/order-six/k4/towers'
sys.path.insert(0,str(FOLDER))
import classification as labelled
from core import form,pencils
from base import CTX,T,c,z
from runpy import run_path


def require(condition,*info):
    if not condition:
        raise ArithmeticError(info)


def ff(x):
    return fmpq(x.numerator,x.denominator)


def restriction(psi):
    """A rational basis for the tangent vectors killed by all holomorphic forms and d(sum t)."""
    d,n = psi.nrows(),psi.ncols()
    R,rank = fmpq_mat(psi).rref()
    require(rank==d,'defective section')
    pivots = [next(j for j in range(n) if R[i,j]) for i in range(d)]
    free = [j for j in range(n) if j not in pivots]
    tangents,scale = [],1
    for j in free:
        z = lcm(*(int(R[i,j].denominator) for i in range(d)))
        v = [0]*n
        v[j] = z
        for i,h in enumerate(pivots):
            v[h] = -int(z*R[i,j])
        scale *= z
        tangents.append(v)
    D = fmpz_mat(psi.tolist()+[[int(e==j) for e in range(n)] for j in free]).det()
    require(D and not psi*fmpz_mat(tangents).transpose(), 'restricted determinant')
    return tangents, Q(int(D),scale)


@cache
def sign(a,b):
    return (-1)**sum((a>>(j+1)).bit_count() for j in range(b.bit_length()) if b>>j&1)


def pfaffian(C,Minv,tangents):
    """Pfaffian of dM M^{-1} dM in the restricted L-dimensional tangent space."""
    L = C.nrows()
    dM = [fmpz_mat([[a*x for a,x in zip(row,v)] for row in C.tolist()])*C.transpose() for v in tangents]
    F = {(i,j):[] for i,j in combinations(range(L),2)}
    for i,j in combinations(range(L),2):
        V = dM[i]*Minv*dM[j]
        for a,b in F:
            z = int(V[a,b]-V[b,a])
            if z:
                F[a,b].append(((1<<i)|(1<<j),z))

    @cache
    def entry(rows):
        if not rows:
            return {0:1}
        out = Counter()
        for j in range(1,len(rows)):
            terms = F[rows[0],rows[j]]
            if not terms:
                continue
            for v,x in entry(rows[1:j]+rows[j+1:]).items():
                for u,y in terms:
                    if not u&v:
                        out[u|v]+=(-1)**(j+1)*sign(u,v)*x*y
        return {u:v for u,v in out.items() if v}

    result = entry(tuple(range(L))).get((1<<L)-1,0)
    entry.cache_clear()
    return result


def direct(edges,t,sources):
    n = len(t)
    L = (n-1)//3
    B = fmpz_mat([[int(i==v)-int(j==v) for i,j in edges] for v in range(n-L)])
    Z,d = B.nullspace()
    C = fmpz_mat([[Z[i,j] for i in range(n)] for j in range(L)])
    require(d==L and (C*C.transpose()).det()==(B*B.transpose()).det(), 'cycle lattice')
    if fmpz_mat(B.tolist()+C.tolist()).det()<0:
        for i in range(n):
            C[0,i] = -C[0,i]
    D = fmpq_mat(n,n)
    W = fmpq_mat(n,n)
    for i,r in enumerate(t):
        D[i,i] = ff(r)
        W[i,i] = 1/D[i,i]
    Y = W*B.transpose()*(B*W*B.transpose()).inv()*fmpz_mat([[0,0]]*(n-L-3)+list(map(list,sources[:3])))
    Y,dy = Y.numer_denom()
    M = C*D*C.transpose()
    U = Q(str(M.det()))
    Minv,dm = M.inv().numer_denom()
    section = fmpz_mat([[1]*n]+[[C[a,i]*Y[i,j] for i in range(n)] for j in range(2) for a in range(L)])
    tangents,coefficient = restriction(section)
    value = coefficient*pfaffian(C,Minv,tangents)
    value /= sum(t)*U**2*int(dy)**(2*L)*(-2*int(dm))**(L//2)
    entering = None
    if (3,4) in edges:
        entering = Q(int(Y[edges.index((3,4)),0]),int(dy))
    return value,U,entering


def point(k,n):
    times = tuple(map(Q,(5,3,7,2,11,1)))
    triples = tuple((Q(2,7),Q(1,5),Q(1+j%3,5)) for j in range(k+n))
    tails = (Q(5,7),Q(2,5),Q(4,9),Q(1,6))
    return times,triples,tails


def sources(c,d):
    return ((1,0),(-1,1),(c,d),(-c,-d-1))


def prefactor(args,coords,c,d):
    index,k,n,first,second = args
    times,triples,tails = coords
    scale = Q((-1 if n else 1)*prod(range(1,k+n+1,2)),2**((k+n+3)//2))
    offsets = []
    for j,h in enumerate((k,n)):
        x,y = tails[2*j:2*j+2]
        if h:
            head = (-c if j else 1)
            scale *= head**(h+1)*(x-y)**h
            z = (c if j else 1)*(x-y)
            b = d*(x-y)-y if j else y
            for a,s,u in reversed(triples[k*j:k*j+h]):
                z,b = a*z,a*b+(-s if j else s)
                scale *= times[2+j]*a**h*u/(1-u)
            u = triples[k*j+h-1][-1]
            if (first,second)[j]:
                scale *= -(1-u)/u
            offsets.extend((z,b))
        else:
            offsets.extend((x,y))
    return scale,tuple(offsets)


def core_det(times):
    edges = tuple(combinations(range(4),2))
    return sum(prod(times[j] for j in range(6) if j not in tree)
               for tree in combinations(range(6),3)
               if len({v for j in tree for v in edges[j]})==4)


def opposite(index,k,n,times,offsets,c):
    h = (k+n-1)//2
    R,S = times[2:4]
    z,y,r,s = offsets
    if index==6:
        r = c*(r-s)
    delta = times[0]*times[5]-times[1]*times[4]
    return ((2*h+3)*(-1)**n*R**(2-h+n)*S**(3+h-n)*z**(n-h)*r**(h+1-n)
            *delta**(h+1)*(c if index==6 else 1)/core_det(times)**(h+4))


@cache
def top_form(index,k,n):
    return form(index,k,n)


@cache
def reduced(args,coords,c,d):
    index,k,n,first,second = args
    times = coords[0]
    factor,offsets = prefactor(args,coords,c,d)
    if index in (6,55):
        return factor*opposite(index,k,n,times,offsets,c)
    top,D,q = top_form(index,k,n)
    values = times+offsets+(Q(c),Q(d))
    den, = D.monoms()
    @cache
    def power(i,p):
        return values[i]**p
    total = sum(int(a)*prod(power(i,int(x)-int(y)) for i,(x,y) in enumerate(zip(exps,den)) if x!=y)
                for exps,a in top.terms())
    return factor*total/core_det(times)**q


def test(args,c=2,d=3):
    i,k,n,_,_ = args
    times,triples,tails = point(k,n)
    if c<0:
        m,b,r,s = tails
        tails = ((b,m) if args[3] else (m,b))+((s,r) if args[4] else (r,s))
        times = tuple(map(Q,(13,3,5,7,2,1)))
    coords = times,triples,tails
    edges,t,_,jac,metric = labelled.chart(*args,*coords)
    original,U,entering = direct(edges,t,sources(c,d))
    if i in (3,4,5):
        _,_,delta,N,Z,_,_ = pencils(i)
        current = N-Z*delta.derivative('t2')
        offsets = prefactor(args,coords,c,d)[1]
        pt = coords[0]+offsets+(Q(c),Q(d))
        numerator = sum(int(v)*prod(x**int(j) for x,j in zip(pt,b)) for b,v in current.terms())
        require(entering==numerator/core_det(coords[0]), 'through current',args,c,d)
    require(U==core_det(coords[0])*metric, 'radicand',args)
    actual = original*jac
    expected = reduced(args,coords,c,d)
    require(actual and actual==expected,'density',args,actual,expected)
    return dict(case=args,c=c,d=d,chart_coefficient=str(actual),radicand=str(U))

def position_checks():
    """Fresh multinomial lead integrals and distance triangles, using the earlier review."""
    previous = run_path(str(HERE/'2026-12-13-k4-six.py'))
    arm = previous['integrate_arm']
    position = previous['position']
    given = json.loads((FOLDER/'values.json').read_text())
    archive = {}
    for L in (8,10):
        graphs = []
        rows = given[str(L)]
        require(len(rows)==2*L and {tuple(r['case']) for r in rows}==set(labelled.cases(L)), 'tower list')
        for record in rows:
            index,k,n,first,second = record['case']
            sign0 = Q((-1 if n else 1)*prod(range(1,k+n+1,2)),2**(L//2))
            top,D,q = top_form(index,k,n)
            require(record['monomials']==len(top) and Q(record['pole'])==q+Q(1,2), 'pole and terms')
            den, = D.monoms()
            vectors = set()
            values = Counter()
            for exps,a in top.terms():
                row = tuple(int(v)-int(w) for v,w in zip(exps,den))
                t = tuple(row[j]+1+(Q(k,2) if j==2 else Q(n,2) if j==3 else 0) for j in range(6))
                vectors.add(t)
                p,h,b,g,i,j = row[6:]
                ((_,weight),),radical = arm(k,p,h,first)
                if n:
                    require(g==0,'second longitudinal power')
                    ((_,other),),degree = arm(n,b,0,second)
                    radical += degree
                    weight *= (-1)**(n+1)*other
                    i += n+1+b
                else:
                    weight /= (g+1)*(b+g+2 if index==6 else b+1)
                require(radical==L-2, 'share normalization')
                values[t,i,j]+=int(a)*weight
            periods = {t:position(t,Q(2*q+1,2)) for t in vectors}
            coefficients = {}
            for (t,i,j),weight in values.items():
                entry = coefficients.setdefault((i,j),[Q(),Q()])
                for channel,x in enumerate(periods[t]):
                    entry[channel]+=sign0*weight*x
            polynomial = [[i,j,str(a),str(b)] for (i,j),(a,b) in sorted(coefficients.items()) if a or b]
            require(polynomial==record['polynomial'] and record['powers']==len(vectors),
                    'alternate integration',record['case'],polynomial)
            graphs.append(dict(case=record['case'],positions=len(vectors),terms=len(top),polynomial=polynomial))
        archive[L] = graphs
        print('position check',L,len(graphs),position.cache_info().currsize,flush=True)
    return dict(distinct_vectors=position.cache_info().currsize,graphs=archive)



def witness_checks():
    previous = run_path(str(HERE/'2026-12-13-k4-six.py'))
    position = previous['position']
    simplex = previous['simplex']
    tails = previous['tails']
    bound = previous['sign']
    records = json.loads((FOLDER/'opposite.json').read_text())
    expected_cases = {(L,*args) for L in range(4,23,2) for args in labelled.cases(L)
                      if args[0] in (6,55)}
    require(len(expected_cases)==len(records)==200, 'opposite archive size')
    verified = []
    for row in records:
        L = row['loops']
        index,k,n,f,g = row['case']
        expected_cases.remove((L,index,k,n,f,g))
        h = (L-4)//2
        keys = ['bare']
        if h%2==0:
            keys.append('terminal_longitudinal_times_Y2x' if f and g else 'Y3x' if f else 'Y2x')
        require(set(keys)==set(row['values']), 'witnesses')
        for key in keys:
            dz = int(key=='Y3x')
            dr = int(key not in ('bare','Y3x'))
            both = int(key=='terminal_longitudinal_times_Y2x')
            # Arms, with the second tail Jacobian and the label sign kept separate.
            transverse = (n-h+dz,h+1-n+dr)
            coefficient = Q((2*h+3)*prod(range(1,k+n+1,2)),2**(L//2))*(-1)**n
            if n:
                coefficient *= -(-1)**(n+1)
            if both:
                coefficient *= Q(-1,2)
            radical = 0
            for depth,power,split,extra in zip((k,n),transverse,(f,g),(both,0)):
                coefficient *= tails(depth+power+extra,0,split)
                for i in range(depth):
                    cross = int(split and i+1==depth)
                    u,a = simplex(Q(5,2)-cross,Q(depth-i,2)+cross)
                    v,b = simplex(Q(depth+i,2)+power+1,1,1)
                    coefficient *= (-1)**cross*u*v
                    radical += a+b
            require(radical==L-2, 'normalization')

            # The factors Delta multiply without a choice of projective chart.
            time_powers = Counter({(Q(1),Q(1),Q(k,2)+3+transverse[0],
                                    Q(n,2)+3+transverse[1],Q(1),Q(1)):1})
            for _ in range(h+1+dz+dr):
                poly = Counter()
                for powers,v in time_powers.items():
                    for edges,s in (((0,5),1),((1,4),-1)):
                        poly[tuple(x+(i in edges) for i,x in enumerate(powers))]+=s*v
                time_powers = poly
            result = [Q(),Q()]
            for powers,v in time_powers.items():
                pair = position(powers,Q(2*h+9,2)+dz+dr)
                for j,z in enumerate(pair):
                    result[j]+=v*z
            # Before the signed arm coefficients, Delta has even degree on all
            # surviving witnesses. Test this independently by rational pi bounds.
            require(bound(*result)==int((h+1+dz+dr)%2==0), 'signed scalar',L,key)
            values = [str(coefficient*r) for r in result]
            require(values==row['values'][key], 'opposite integral',L,key,values)
            verified.append(dict(loops=L,case=row['case'],word=key,coefficients=values))
    require(not expected_cases, 'opposite coverage')
    return dict(distinct_vectors=position.cache_info().currsize,results=verified)



def separated_checks():
    previous = run_path(str(HERE/'2026-12-13-k4-six.py'))
    position = previous['position']
    arm = previous['integrate_arm']
    bound = previous['sign']
    archive = json.loads((FOLDER/'separated.json').read_text())
    result = []

    def top_square(poly):
        # Half the centered second difference at d=0 on a quadratic.
        require(poly.degrees()[-1]<=2, 'longitudinal degree')
        def evaluate(value):
            terms = Counter()
            for exps,a in poly.terms():
                terms[exps[:-1]+(0,)]+=int(a)*value**exps[-1]
            return CTX.from_dict(dict(terms))
        return (evaluate(1)-2*evaluate(0)+evaluate(-1))//2

    for index,marks,parity in ((3,(3,5),1),(4,(1,5),-1),(5,(1,4),1)):
        reference, = (row for row in archive if row['case']==index)
        A,B,U,N,Z,_,q = pencils(index)
        der = U.derivative('t2')
        require(not B.degrees()[-1] and not N%c, 'transverse factors')
        require(top_square(A)==parity*T[2]**4*z**2*prod(T[j] for j in marks)*der*N,
                'separated square factor')
        corners = Counter()
        for exps,a in (N//c).terms():
            require(sum(exps[6:])==exps[8]+exps[9]<=1,'affine ordinary tails')
            corners[exps[:6]]+=int(a)*sum(u**exps[8]*v**exps[9] for u in (0,1) for v in (0,1))
        corners = [v for v in corners.values() if v]
        require(corners and max(corners)<0,'ordinary tail mean')

        for h in range(4):
            k = 2*h+1
            top,D,level = top_form(index,k,0)
            shifts, = D.monoms()
            for split in (False,True):
                insert = bool(split and h%2)
                collector = Counter()
                # Retain the full entering current, including the shift N.
                numer = top_square(top)*(N-Z*der if insert else CTX.constant(1))
                for powers,mult in numer.terms():
                    t = tuple(int(x)-int(y) for x,y in zip(powers,shifts))
                    pt = tuple(r+1+(Q(k,2) if i==2 else 0) for i,r in enumerate(t[:6]))
                    p,longitudinal,a,b,u,v = t[6:]
                    require(not longitudinal and not v, 'offset power')
                    ((_,weight),),degree = arm(k,p,0,split)
                    require(degree==k+1, 'share powers')
                    weight *= Q(int(mult)*prod(range(1,k+1,2)),2**((k+3)//2)*(a+1)*(b+1))
                    collector[u,pt]+=weight
                channels = {}
                for (u,pt),weight in collector.items():
                    values = channels.setdefault(u,[Q(),Q()])
                    for j,x in enumerate(position(pt,Q(2*level+1,2)+insert)):
                        values[j]+=weight*x
                require(set(channels)==({h+1,h+2} if insert else {h+1}), 'source powers')
                if insert:
                    require(not any(channels[h+2]),'shift cancellation')
                expected_sign = parity*(-1)**(h+1+int(split)+int(insert))
                require(bound(*channels[h+1])==expected_sign, 'longitudinal sign')
                values = list(map(str,channels[h+1]))
                expected = reference['samples'][str(k+3)+'_'+str(int(split))]
                require(expected==dict(insert_Y2x=insert,coefficient=values),'separated integral',index,h,split)
                result.append(dict(index=index,loops=k+3,split=split,entering_current=insert,values=values))
    return dict(distinct_vectors=position.cache_info().currsize,results=result)


def run():
    samples = []
    for L in (8,10):
        for args in labelled.cases(L):
            for c,d in ((2,3),(-3,1)):
                samples.append(test(args,c,d))
        print('raw chart',L,len(samples),flush=True)
    return dict(samples=samples,position=position_checks(),opposite=witness_checks(),separated=separated_checks())


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    target = Path(__file__).with_suffix('.json')
    text = json.dumps(run(),indent=2,sort_keys=True)+'\n'
    if args.write:
        target.write_text(text)
    else:
        require(json.loads(text)==json.loads(target.read_text()), 'review receipt')
