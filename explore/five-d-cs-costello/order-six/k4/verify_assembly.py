"""Independent local moments, source assignments, and physical detector for the K4 contacts."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import permutations
from math import comb, factorial, prod
import json

from base import build
from original import (HERE, GRAPHS, IDS, P, require, color_weights, reduced_weights,
                      verify_colors)
from period import period
from currents import currents, word_numerator


@cache
def gamma(twice):
    """Gamma(twice/2), omitting sqrt(pi) when the argument is half integral."""
    require(twice>=1,'Divergent face')
    n = twice//2
    return F(factorial(2*n),4**n*factorial(n)) if twice%2 else F(factorial(n-1))


@cache
def simplex(*args):
    return prod(map(gamma,args))/gamma(sum(args))


@cache
def difference(a,b,c,square):
    """Integral of (m-n)^a m^b n^c. Use n=m*t and swap m,n on the second triangle."""
    require(min(a,b,c)>=0,'Negative tail power')
    def triangle(i):
        return simplex(2*i+2,2*a+2)/(a+b+c+2)
    return triangle(c)+((-1)**a*triangle(b) if square else 0)


def choices(total,slots):
    if slots==1:
        yield (total,)
    else:
        for i in range(total+1):
            for rest in choices(total-i,slots-1):
                yield (i,*rest)


@cache
def local(k,p,h,square,extra):
    """Expand the full lead sum by one multinomial, with optional insertion powers."""
    result = Counter()
    require(len(extra)==3*k+2 and h>=0,'Local powers')
    m,n = extra[-2:]
    for powers in choices(h,k+1):
        weight = F(factorial(h),prod(map(factorial,powers)))
        for i in range(k):
            x,s,u = extra[3*i:3*i+3]
            # Two simplex parameters from the near and far lead and one from x.
            twice = k+i+2*(p+x+sum(powers[i+1:])+1)
            weight *= simplex(twice,2*(s+powers[i]+1),2)
            if square and i==k-1:
                weight *= -simplex(3+2*u,3)
            else:
                weight *= simplex(5+2*u,k-i)
        end = powers[-1]
        for j in range(end+1 if k==1 else 1):
            sign = (-1)**(h-j) if k==1 else 1
            result[j] += weight*comb(end,j)*sign*difference(k+p+j,m,n+end-j,square)
    return tuple(result.items())


@cache
def geometry(index):
    """Read the unsummed rational wedge, before all beta integrals and all scalar periods."""
    top,D,_,q = build(index)
    depth = (0,0,3,0,0,0) if index<55 else (0,0,2,1,0,0)
    rows = []
    divisor, = D.monoms()
    for key,value in top.terms():
        powers = tuple(int(i)-int(j) for i,j in zip(key,divisor))
        alpha = tuple(F(2*i+2+j,2) for i,j in zip(powers,depth))
        rows.append((alpha,powers[6:],int(value)))
    return F(2*q+1,2),rows


@cache
def raised(alpha,q,increment):
    require(sum(increment)%3==0,'Tree complement degree')
    power = tuple(a+i for a,i in zip(alpha,increment))
    return period(power,q+sum(increment)//3)


@cache
def profile(index,increment):
    """First contract all tetrahedral periods against the unsummed rational wedge."""
    q,rows = geometry(index)
    out = defaultdict(lambda:[F(),F()])
    for alpha,powers,value in rows:
        entry = out[powers]
        for j,factor in enumerate(raised(alpha,q,increment)):
            entry[j] += value*factor
    return tuple((k,v) for k,v in out.items() if any(v))


@cache
def local_weights(i,p,h,b,f,extra):
    k = 3 if i<55 else 2
    arm = extra[:3*k]+extra[9:11]
    ((zero,multiplier),) = local(k,p,h,i in (7,8,9,10,57,58),arm)
    require(zero==0,'First arm')
    if k==2:
        second = local(1,b,f,i in (56,58),extra[6:9]+extra[11:13])
        return tuple((b+2,j,multiplier*v/8) for j,v in second)
    tail = difference(0,b+extra[11],f+extra[12],i not in (6,10))
    return ((0,0,multiplier*tail/8),)


@cache
def polynomial(i,increment=(0,)*6,extra=(0,)*13):
    target = (i if i<7 else i-4) if i<55 else 55
    out = defaultdict(lambda:[F(),F()])
    for (p,h,b,f,a,g),values in profile(target,increment):
        for da,dg,w in local_weights(i,p,h,b,f,extra):
            pair = out[a+da,g+dg]
            for j in (0,1):
                pair[j] += w*values[j]
    result = {key:v for key,v in out.items() if any(v)}
    require(all(min(a,b,6-a-b)>=0 for a,b in result),'Nonpolynomial source dependence')
    return result


def bracket(p,q):
    return p[0]*q[1]-q[0]*p[1]


def value(poly,sources):
    p,q,r,s = sources
    require(not any(map(sum,zip(*sources))),'Source balance')
    A,B,C = bracket(p,q),bracket(s,r),bracket(p,r)
    return tuple(sum((A**(6-a-b)*B**a*C**b*v[j] for (a,b),v in poly.items()),F())
                 for j in (0,1))


def moment(index,sources,word=()):
    """Exact pi^3, pi^5 coefficients. The empty word is the bare contact."""
    sources = tuple(tuple(map(F,v)) for v in sources)
    if not word:
        return value(polynomial(index),sources)
    answer = [F(),F()]
    for exponent,p in word_numerator(index,sources,word).items():
        for local_exp,n in p.terms():
            extra = tuple(map(int,local_exp))
            require(extra[13:]==(0,0,0),'Unassigned source')
            pair = value(polynomial(index,exponent,extra[:13]),sources)
            for j in (0,1):
                answer[j] += F(str(n))*pair[j]
    return tuple(answer)


def rank_one_first(i):
    """Coefficients for arbitrary first insertions on the exceptional six graphs."""
    target = polynomial(i)
    require(set(target)=={(3,0)},'One bare minor')
    table = defaultdict(lambda:[F(),F()])
    for increment,edges in currents(i).items():
        for edge,poly in enumerate(edges):
            for powers,coef in poly.terms():
                t = tuple(map(int,powers))
                require(sum(t[-3:])==1,'First current must be linear')
                source = t[-3:].index(1)
                for key,pair in polynomial(i,increment,t[:13]).items():
                    for j in (0,1):
                        table[edge,source,key][j] += F(str(coef))*pair[j]
    require({k[-1] for k,v in table.items() if any(v)}=={(3,0)},'First minor support')
    base = target[3,0]
    require(all(bracket(base,v)==0 for v in table.values()),'First integral rank')
    ratios = [[table[e,j,(3,0)][0]/base[0] for j in range(3)] for e in range(19)]
    edges = [(a,b) for path in GRAPHS[i]['chains'] for a,b in zip(path,path[1:])]
    for v in range(14):
        for j in range(3):
            divergence = sum((int(a==v)-int(b==v))*r[j] for (a,b),r in zip(edges,ratios))
            require(divergence==int(v==10+j)-int(v==13),'Integrated conservation')
    return [list(map(str,row)) for row in ratios]


def witnesses(i,sources):
    bare = moment(i,sources)
    first = i in (3,4,5,7,8,9)
    result = dict(bare=list(map(str,bare)),edge=15,words={})
    if not first:
        result['first_ratios'] = rank_one_first(i)
    for directions in ('0','1') if first else ('00','01','11'):
        word = tuple((15,int(j)) for j in directions)
        marked = moment(i,sources,word)
        det = bracket(bare,marked)
        require(det,'Independent period pair')
        result['words'][directions] = dict(value=list(map(str,marked)),determinant=str(det))
    return result


def assignments():
    data = json.loads((HERE/'kernels.json').read_text())
    require(set(map(int,data))==set(IDS),'Kernel indices')
    values = {}
    for i in IDS:
        record = data[str(i)]
        terms = [[a,b,*map(str,v)] for (a,b),v in sorted(polynomial(i).items())]
        require(terms==record['polynomial'],'Independent local moments')
        for perm in permutations(range(4)):
            pair = moment(i,[P[j] for j in perm])
            require(list(map(str,pair))==record['values'][''.join(map(str,perm))],'Minor evaluation')
            values[i,perm] = pair
    for i,j,a in [(3,7,0),(4,8,0),(5,9,0),(6,10,0),(55,56,2),(55,57,0),(56,58,0),(57,58,2)]:
        for p in permutations(range(4)):
            q = p[:a]+p[a:a+2][::-1]+p[a+2:]
            require(all(values[i,p][k]-values[i,q][k]==-3*values[j,p][k] for k in (0,1)),
                    'Exchange across completed kernels')
    return values


def detector(values,weights):
    result = defaultdict(lambda:[F(),F()])
    for key,terms in weights.items():
        for rank,w in terms.items():
            for j,v in enumerate(values[key]):
                result[rank][j] += w*v
    return {str(k):list(map(str,v)) for k,v in sorted(result.items()) if any(v)}


def checkpoint(total):
    import sympy as sp
    N,pi2 = sp.symbols('N pi2')
    def load(name):
        return json.loads((HERE/name).read_text())
    def expression(s):
        return sp.sympify(s,locals=dict(N=N,pi2=pi2))
    def poly(data):
        return sum(N**int(i)*pi2**j*sp.Rational(v)
                   for i,pair in data.items() for j,v in enumerate(pair))
    old = load('../quadratic/assembly.json')
    key = 'known_detector_divided_by_64_epsilon_pi_nu_cubed'
    current = sp.expand(poly(old[key])+poly(total)/64)
    lower = load('../degree_4.json')
    fifth = load('../../order-five/assembly.json')
    tree = expression(lower['normalized_known_tree_detector'])-sp.Rational(17,2)*N**2*expression(
        fifth['i5_divided_by_a_epsilon_pi_nu_squared'])
    theta = expression(lower['normalized_known_theta_detector'])
    four = 0
    for i in range(50):
        for row in load(f'../quadratic/graph{i:02}.json')['sectors']:
            multiplier = {'square':-(3*N**2+10)/20,'pair':-N**2/4}[row['kind']]
            four += multiplier*poly({row['rank']:row['normalized']})
    ladder = sum(poly({k:[v] for k,v in g['normalized_detector'].items()})
                 for g in load('../ladders/values.json')['graphs'])
    require(sp.expand(four)==poly(old['four_loop_divided_by_epsilon_pi_nu_cubed']),'Four-loop sum')
    require(sp.expand((tree+theta+four+ladder+poly(total))/64)==current,'Physical checkpoint')
    result = {str(i):[str(current.coeff(N,i).coeff(pi2,j)) for j in (0,1)] for i in (0,2,4,6)}
    require(poly(result)==current,'Physical channels')
    counts = load('../bubbles/reduction.json')
    return {key:result,'remaining_after_exchange':dict(graphs=counts['target_graphs']-5,
            representatives=counts['target_representatives']-24),'full_i6_computed':False}


def verify():
    from original import EXAMPLES
    values = assignments()
    for i in IDS:
        if i in (3,4,5,7):
            require(bracket(values[i,(0,2,1,3)],values[i,(0,2,3,1)]),'Bare rank two')
        else:
            require(set(polynomial(i))=={(3,0)},'One bare minor')
    determinant = bracket(values[3,(0,2,1,3)],values[3,(0,2,3,1)])
    require(determinant==F(-134492933,60365548189900800000000),'Two assignments')
    verify_colors()
    reduced = reduced_weights()
    import reduce
    checks = 0
    for (i,p),pair in values.items():
        q = tuple(1-j if j<2 else j for j in p)
        require(values[i,q]==pair,'Coordinate exchange')
        for mapping,sign in reduce.actions(i):
            r = tuple(p[mapping.index(j)] for j in range(4))
            require(values[i,r]==tuple(sign*x for x in pair),'Signed graph symmetry')
            checks += 1
    combined = detector(values,reduced)
    direct = {(i,p):row for i in IDS for p,row in color_weights(i).items()}
    require(combined==detector(values,direct)==json.loads((HERE/'assembly.json').read_text()),
            'Detector discrepancy')
    return dict(channels=['1','pi^2'],assignments=len(values),signed_automorphisms=checks,
                exchanges=8*24,after_exchange=len(reduced),tetrahedral_before_divisor=combined,
                checkpoint=checkpoint(combined),word_channels=['pi^3','pi^5'],
                graph_3_determinant_0213_0231=str(determinant),sources=EXAMPLES[1][-1],
                witnesses={str(i):witnesses(i,EXAMPLES[1][-1]) for i in IDS})


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = verify()
    text = json.dumps(result,indent=2)+'\n'
    target = HERE/'verified.json'
    if args.write:
        target.write_text(text)
    else:
        require(text==target.read_text(),'Archive mismatch')
    print(json.dumps(result['checkpoint'],indent=2))
