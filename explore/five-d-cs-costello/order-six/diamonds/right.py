"""Two-terminal evaluation of order-six graphs 419 through 421 and their split preimages."""
from functools import cache
from itertools import combinations, permutations
from math import comb,prod
from random import Random
from flint import fmpz_mpoly_ctx, fmpq_mat
from scalar import (HERE, ORDER, Q, ArgumentParser, Counter, Path, RANKS,
                    cross, json, original, ratio, reduce, scalar, sha256, sys)
sys.path.insert(0,str(ORDER/'color-spans'))
import flags

MARKS = {419:(0,4),420:(3,4),421:(2,3)}
FRAMES = ((-1,0),(1,0),(-1,1),(1,1))
SMALL = fmpz_mpoly_ctx.get(('m','a','b','c','d','r','s','x','y'))
FULL = fmpz_mpoly_ctx.get(('M','A','B','C','D','m','a','b','c','d','E','F','z','w','r','s'))
CYCLE = ((1,0),(-1,-1),(0,1),(1,1),(0,-1))
THROUGH = (0,0,0,1,-1)


def local(t):
    """Metric determinant, numerator for the harmonic crossing, and two-forest polynomial."""
    m,a,b,c,d = t
    u = m*(a+b+c+d)+(a+c)*(b+d)
    h = (a*d-b*c, m*(c+d)+c*(b+d), -m*(c+d)-d*(a+c),
         m*(a+b)+a*(b+d), -m*(a+b)-b*(a+c))
    return u,h,c*h[3]-d*h[4]


def det4(rows):
    return sum(original.parity(p)*prod(row[j] for j,row in zip(p,rows))
               for p in permutations(range(4)))


def sources(c,d):
    return [(1,0),(-1,1),(c,d),(-c,-1-d)]


def local_forms(index,c,d):
    """Compute Q,L,V,W using only the five right lengths and two tails."""
    m,a,b,h,k,r,s,x,y = SMALL.gens()
    t = (m,a,b,h,k)
    u,harmonic,_ = local(t)
    adj = (a+b+h+k,-a-h,m+a+h)
    def coupling(i,j):
        v,w = CYCLE[i],CYCLE[j]
        return v[0]*(adj[0]*w[0]+adj[1]*w[1])+v[1]*(adj[1]*w[0]+adj[2]*w[1])
    assert all(harmonic[i]==u*THROUGH[i]-sum(coupling(i,j)*t[j]*THROUGH[j] for j in range(5))
               for i in range(5))
    i,j = MARKS[index]
    f,g = sources(c,d)[2:]
    fixed = [[0]*5 for _ in range(2)]
    for edge,p,tail in ((i,f,r),(j,g,s)):
        for z in range(2):
            if edge==0:
                fixed[z][3] += p[z]
            if edge in (2,4):
                fixed[z][4] -= p[z]
                fixed[z][3] += p[z]
            fixed[z][edge] += p[z]*tail
    current = [tuple(harmonic[l]*v+u*fixed[z][l]-
                     sum(coupling(l,e)*t[e]*fixed[z][e] for e in range(5))
                     for z,v in enumerate((x,y))) for l in range(5)]
    voltage = [sum(t[e]*harmonic[e]*fixed[z][e] for e in range(5)) for z in range(2)]
    def column(l,p):
        return [v*w for v in p for w in CYCLE[l]]
    beta = omega = 0
    for l,n in combinations(range(1,5),2):
        a1,a2 = [e for e in range(1,5) if e not in (l,n)]
        coefficient = original.parity((l,n,a1,a2))*cross(CYCLE[l],CYCLE[n])
        coefficient *= det4((column(a1,current[a1]),column(a2,current[a2]),
                             column(i,f),column(j,g)))
        beta += coefficient*harmonic[l]*harmonic[n]
        omega += coefficient*coupling(l,n)
    assert not beta%(m*u**2) and not omega%(m*u**2)
    q,l = beta//(m*u**2),omega//(m*u**2)
    assert all(not any(w[7:]) for w in q.monoms())
    assert all(not any(w[:7]) and sum(w)<=2 for w in l.monoms())
    return q,l,*voltage


def substitute(poly,args):
    return sum(int(c)*prod(x**int(j) for x,j in zip(args,w) if j) for w,c in poly.terms())


def numerator(index,c,d):
    """Common denominator G^(13/2) after the bubble, leads and both tail changes."""
    t = FULL.gens()
    left,right = t[:5],t[5:10]
    e,f,z,w,r,s = t[10:]
    a,h,fa = local(left)
    b,_,fb = local(right)
    G = a*b*(e+f)+fa*b+fb*a
    N = left[0]*h[0]*z
    W = left[0]*h[0]*w+left[4]*h[4]
    q,l,v,u = local_forms(index,c,d)
    q,v,u = [substitute(poly,right+(r,s)) for poly in (q,v,u)]
    X = -(N*b+v*a)
    Y = -(W*b+u*a-f*a*b)
    L = sum(int(coeff)*X**int(k[-2])*Y**int(k[-1])*G**(2-int(k[-2]+k[-1]))
            for k,coeff in l.terms())
    result,rem = divmod((v*a-4*N*b)*q*G+v*L,b)
    assert not rem
    return N*v*result


def compare(index,c,d,seed):
    """Direct grounded density times sqrt(U) at an exact point of the original 19 times."""
    rng = Random(seed)
    t = [Q(rng.randrange(1,14)) for _ in range(19)]
    q,l,v,u = local_forms(index,c,d)
    width = sum(t[1:5])
    m = t[0]+t[7]+t[1]*sum(t[2:5])/width
    a,h,fa = local([m,t[9],t[11],t[5],t[6]])
    n = h[0]*t[1]*t[3]/width
    w = h[0]*(t[7]+t[1]*t[4]/width)+t[6]*h[4]
    times,tails = [],[]
    slots = iter(t[12:])
    for j in range(5):
        first = next(slots)
        if j in MARKS[index]:
            second = next(slots)
            first += second
            tails.append(second/first)
        times.append(first)
    assert not list(slots)
    b,_,fb = local(times)
    G = a*b*(t[8]+t[10])+fa*b+fb*a
    args = times+tails
    q,v,u = [substitute(poly,args) for poly in (q,v,u)]
    x = -(n*b+v*a)/G
    y = -(w*b+u*a-t[10]*a*b)/G
    l = substitute(l,args+[x,y])
    value = Q(3,8)*n*v*((v*a-4*n*b)*q+v*G*l)/(b*G**5*width**3)
    edges = [(i,j) for ch in reduce.graphs[index]['chains'] for i,j in zip(ch,ch[1:])]
    actual,det = original.density(edges,t,sources(c,d),omit=seed%19)
    assert value==actual and det==G*width
    return dict(seed=seed,frame=(c,d),value=str(value),U=str(det))


@cache
def moment(a,b,c,d):
    return sum(comb(b,j)*ratio((a+j+Q(1,2),b-j+1),(a+b+Q(5,2),))*
               ratio((a+1,j+1),(a+j+3,)) for j in range(b+1))/((c+1)*(d+1))


@cache
def integral(marks,powers):
    assert sum(powers)==17
    a = (powers[0]+Q(5,2),)+tuple(j+1 for j in powers[1:5])
    b = tuple(j+1+int(p in marks) for p,j in enumerate(powers[5:10]))
    return scalar(a,b,tuple(j+1 for j in powers[10:]),Q(13,2))


def solve(index,c,d):
    poly = numerator(index,c,d)
    grouped = Counter()
    digest = sha256()
    for mon,coeff in poly.terms():
        powers = tuple(map(int,mon))
        digest.update((str((powers,int(coeff)))+'\n').encode())
        grouped[powers[:12]] += int(coeff)*moment(*powers[12:])
    result = [Q(0)]*3
    for powers,coeff in grouped.items():
        for j,x in enumerate(integral(MARKS[index],powers)):
            result[j] += Q(9,64)*x*coeff
    return result,dict(frame=(c,d),terms=len(poly),powers=len(grouped),sha256=digest.hexdigest(),
                       geometric=list(map(str,result)))


def basis(c,d):
    return (c**4,c**3,c**3*d,c**2*d*(d+1))


def values(index):
    geometry = flags.generic(index)
    orders = [flags.order(geometry,k)[0] for k in ([0,1],[2,3],[0],[1],[2],[3])]
    assert orders==[2,2,2,2,3,3]
    checks = [compare(index,c,d,100*index+j) for j,(c,d) in enumerate((*FRAMES,(2,-3),(3,1)))]
    results,steps = zip(*(solve(index,c,d) for c,d in FRAMES))
    matrix = fmpq_mat([list(basis(c,d)) for c,d in FRAMES])
    coefficients = matrix.inv()*fmpq_mat([[str(v) for v in row] for row in results])
    coefficients = [[Q(str(x)) for x in row] for row in coefficients.tolist()]
    def evaluate(p):
        a,b,c,d = [original.P[j] for j in p]
        x = cross(a,b)
        if x==0:
            return (Q(0),)*3
        terms = basis(Q(cross(d,c),x),Q(cross(a,c),x))
        return tuple(x**6*sum(t*r[j] for t,r in zip(terms,coefficients)) for j in range(3))
    info = dict(orders=orders,grounded=checks,frames=steps,
                polynomial=[list(map(str,row)) for row in coefficients])
    return evaluate,info


def assembly():
    assert [i for i in range(len(reduce.graphs)) if reduce.moves(i)[0] in MARKS]==list(range(419,422))+list(range(423,426))
    original_values,details = {},{}
    totals = Counter()
    for i in MARKS:
        evaluate,details[i] = values(i)
        for j in (i,i+4):
            target,moves = reduce.moves(j)
            assert target==i
            source = {}
            for p,weights in original.color_weights(j).items():
                row = tuple(sum(c*evaluate(t)[h] for t,c in reduce.expand(p,moves)) for h in range(3))
                source[''.join(map(str,p))] = list(map(str,row))
                for action,sign in reduce.actions(j):
                    alt = tuple(p[action.index(k)] for k in range(4))
                    assert all(value==sign*sum(c*evaluate(t)[h] for t,c in reduce.expand(alt,moves))
                               for h,value in enumerate(row))
                for k,c in weights.items():
                    for h,w in enumerate(row):
                        totals[k,h] += w*c
            original_values[j] = source
    return dict(details=details,original_geometric=original_values,
                before_64={k:[str(totals[k,h]) for h in range(3)] for k in RANKS},
                after_64={k:[str(Q(totals[k,h])/64) for h in range(3)] for k in RANKS})


def check_stream(stream,data):
    expected = json.loads((ORDER/'color-spans/flags.json').read_text())['output_sha256']
    assert sha256(stream.read_bytes()).hexdigest()==expected
    rows = [row for row in map(json.loads,stream.read_text().splitlines()) if row[0] in MARKS]
    assert len(rows)==6
    totals = Counter()
    for i,p,terms in rows:
        seq = data['original_geometric'][i][''.join(map(str,p))]
        for k,c in terms:
            for h,v in enumerate(seq):
                totals[k,h] += Q(c)*Q(v)
    assert all(data['before_64'][k]==[str(totals[k,h]) for h in range(3)] for k in RANKS)


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--stream',type=Path)
    args = parser.parse_args()
    result = assembly()
    if args.stream:
        check_stream(args.stream,result)
    text = json.dumps(result,indent=2,sort_keys=True)+'\n'
    path = HERE/'right.json'
    if args.write:
        path.write_text(text)
    else:
        assert path.read_text()==text
    print(json.dumps(result['after_64'],indent=2))
