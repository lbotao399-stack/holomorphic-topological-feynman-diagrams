"""Odd-arm scalar reduction. Exact angular primitives on the last four variables."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations,product
from math import comb,factorial,prod
from pathlib import Path
import json
import sys

from flint import fmpq as Q,fmpq_poly as Poly

HERE = Path(__file__).resolve().parent
Y = Poly([0,1])
ONE = Poly([1])


def require(test,reason):
    if not test:
        raise ArithmeticError(reason)


def gamma(n):
    """Rational part of Gamma(n/2) for positive n."""
    require(n>0,'Gamma argument')
    j = n//2
    return F(factorial(2*j),4**j*factorial(j)) if n%2 else F(factorial(j-1))


def partitions(n):
    for i in range(n+1):
        for j in range(n-i+1):
            yield i,j,n-i-j


@cache
def star(beta,q):
    """Doubled indices and dimension. Emit coefficient, sqrt(pi) power, side powers,
    denominator degree and integral Bessel orders with their opposite side slots."""
    require(q%2 and 0<min(beta)<=max(beta)<q and sum(beta)>q,'Star strip')
    b = 2*q-sum(beta)
    shift = max(0,(1-b)//2)
    b += 2*shift
    out = []
    for powers in partitions(shift):
        a = F(factorial(shift),prod(factorial(e) for e in powers))
        nu = tuple(sum(beta)-x-q-2*k for x,k in zip(beta,powers))
        if not b:
            out.append((a*prod(map(gamma,nu)),sum(j%2 for j in nu),
                        tuple(-v for v in nu),0,()))
            continue
        integer = tuple((i,abs(v)//2) for i,v in enumerate(nu) if not v%2)
        m = tuple((abs(v)-1)//2 if v%2 else 0 for v in nu)
        r = 3-len(integer)
        require(r in (1,3),'Bessel parity')
        for ks in product(*(range(v+1) for v in m)):
            d = (q-r)//2+shift-sum(ks)
            require(d>sum(v for i,v in integer),'Bessel boundary')
            sides = tuple(-((v+1)//2)-k for v,k in zip(nu,ks))
            factor = a*F(2)**(1-2*sum(ks))*factorial(d-1)/gamma(b)
            factor *= prod(factorial(v+k)//(factorial(k)*factorial(v-k))
                           for v,k in zip(m,ks))
            out.append((factor,r-b%2,sides,d,integer))
    return tuple(out)


def layout(index,edges):
    """The side opposite slot i joins terminals different from i."""
    def eid(a,b):
        return next(j for j,pair in enumerate(edges) if {a,b}==set(pair))
    if index==59:
        return tuple(tuple(eid(v,t) for t in (6,7,8)) for v in (1,2,3)),()
    tri = ((1,3,8),(7,6,2))
    arms = tuple(tuple(eid(t[(j+1)%3],t[(j+2)%3]) for j in range(3)) for t in tri)
    direct = tuple(eid(a,b) for a,b in zip(*tri))
    return arms,direct


def scalar(index,edges,alpha,q=13):
    """alpha is twice the Schwinger index tuple. q is the full odd dimension."""
    require(sum(alpha)==4*q and min(alpha)>0 and max(alpha)<q,'Scalar strip')
    groups,direct = layout(index,edges)
    beta = tuple(q-x if index==59 else x for x in alpha)
    rows = [star(tuple(beta[i] for i in slots),q) for slots in groups]
    p = (q-3)//2
    signs = Counter()
    initial = F(2**(2*p+2),factorial(p))/gamma(q)*prod(gamma(beta[i]) for i in direct)
    base = tuple(1-beta[j] for j in direct) if direct else (1,1,1)
    for choices in product(*rows):
        factor = initial*prod(term[0] for term in choices)
        half_pi = -2+sum(beta[i]%2 for i in direct)+sum(term[1] for term in choices)
        require(half_pi==(2 if index==59 else -2),'Common pi power')
        sides = tuple(x+sum(t[2][i] for t in choices) for i,x in enumerate(base))
        factors = []
        total = p
        for _,_,_,d,orders in choices:
            if orders:
                factors.append((d,orders))
            else:
                factor /= 4**d
                total -= d
        require(sum(sides)+3*p+total-sum(d for d,o in factors)==-3,'Angular degree')
        require(all(s+2*p+2>0 for s in sides),'Side boundary')
        key = (p,sides,total,tuple(factors))
        signs[key] += factor
    return signs


def forms(key,point):
    """Specialize the rational parameters and return homogeneous angular factors."""
    p,sides,total,denominators = key
    require(len(point)==2*len(denominators) and all(0<x<=1 for x in point),'Auxiliary coordinates')
    rows = [((int(i==0),int(i==1),int(i==2)),p) for i in range(3)]
    rows += [(tuple(int(i!=j) for j in range(3)),s) for i,s in enumerate(sides)]
    rows.append(((1,1,1),total))
    factor = F(1)
    for pos,(degree,orders) in enumerate(denominators):
        x,y = map(F,point[2*pos:2*pos+2])
        (i,m),(j,n) = orders
        v = [2*x*y]*3
        v[i],v[j] = (1+x*x)*y,(1+y*y)*x
        factor *= x**(degree-1-m)*y**(degree-1-n)*(1+x**(2*m))*(1+y**(2*n))
        rows.append((tuple(sum(v)-r for r in v),-degree))
    return factor,rows


def rational_parts(num,den):
    """Polynomial part and (pole,order,coefficient) on the rational line."""
    quotient,rem = divmod(num,den)
    terms = []
    if rem:
        for factor,power in den.factor()[1]:
            require(factor.degree()==1,'Rational linear pole')
            root = -factor[0]/factor[1]
            shift = Y+root
            numerator = rem(shift)
            divisor = (den//(Y-root)**power)(shift)
            series = []
            for j in range(power):
                value = (numerator[j]-sum(divisor[t]*series[j-t] for t in range(1,j+1)))/divisor[0]
                series.append(value)
                if value:
                    terms.append((root,power-j,value))
    return quotient,terms


def logterm(logs,weight=Q(1)):
    if all(abs(t)!=1 for t in logs) and weight:
        return {tuple(sorted(str(abs(t)) for t in logs)):weight}
    return {}


def append(out,terms,weight=Q(1)):
    for key,v in terms.items():
        out[key] += weight*v


def primitive(num,den,linear=None):
    """Integrate from 0 to 1, using common finite parts at coincident endpoints."""
    out = Counter()
    poly,parts = rational_parts(num,den)
    if linear is None:
        direct = poly.integral()
        out[()] += direct(1)-direct(0)
        for d,k,c in parts:
            for t,sign in ((0,-1),(1,1)):
                if t==d:
                    continue
                if k==1:
                    append(out,logterm([t-d]),sign*c)
                else:
                    out[()] += sign*c*(t-d)**(1-k)/(1-k)
        return out
    b,a = linear[0],linear[1]
    if not a:
        if b!=1:
            for key,v in primitive(num,den).items():
                out[tuple(sorted(key+(str(b),)))] += v
        return out
    # Integrate the polynomial and higher pole terms by parts.
    ant = poly.integral()
    for t,sign in ((0,-1),(1,1)):
        append(out,logterm([linear(t) or a]),sign*ant(t))
    if ant:
        append(out,primitive(ant*a,linear),-1)
    for d,k,c in parts:
        if k>1:
            for t,sign in ((0,-1),(1,1)):
                if d!=t:
                    append(out,logterm([linear(t) or a]),sign*c*(t-d)**(1-k)/(1-k))
                elif linear(t):
                    out[()] += sign*c*(-a/linear(t))**(k-1)/(k-1)**2
            append(out,primitive(ONE*a,(Y-d)**(k-1)*linear),c/(k-1))
            continue
        at_pole = linear(d)
        for t,sign in ((0,-1),(1,1)):
            v = linear(t)
            if not at_pole:
                append(out,logterm([v or a,v or a]),sign*c/2)
            elif v:
                u = v/at_pole
                append(out,logterm([v,(1-u) or a/at_pole]),sign*c)
                out['Li2',str(u)] += sign*c
    return out


def binomial(n,j):
    return comb(n,j) if n>=0 else (-1)**j*comb(j-n-1,j)


def wedge(rows):
    """Integral on x>0, 0<y<1, third projective variable fixed at one."""
    fixed_num,fixed_den = ONE,ONE
    linear = Counter()
    for (a,b,c),power in rows:
        a,b,c = map(lambda z:Q(str(z)),(a,b,c))
        if not power:
            continue
        value = Y*b+c
        if a:
            linear[b/a,c/a] += power
            value = ONE*a
        if power>0:
            fixed_num *= value**power
        else:
            fixed_den *= value**(-power)
    linear = {(b,c):(Y*b+c,n) for (b,c),n in linear.items() if n}
    require(sum(v[1] for v in linear.values())<=-2,'Infinity in the first variable')
    result = Counter()
    for slot,(pole,exponent) in linear.items():
        if exponent>=0:
            continue
        N,D,R = fixed_num,fixed_den,ONE
        offsets = [(v-pole,n) for other,(v,n) in linear.items() if slot!=other]
        for value,n in offsets:
            R *= value
            if n>0:
                N *= value**n
            else:
                D *= value**(-n)
        order = -exponent
        series = [ONE]+[Poly() for _ in range(order-1)]
        for value,n in offsets:
            terms = [binomial(n,j)*(R//value)**j for j in range(order)]
            series = [sum((terms[k]*series[j-k] for k in range(j+1)),Poly()) for j in range(order)]
        for j,coef in enumerate(series):
            if not coef:
                continue
            k = order-j
            top,bot = N*coef,D*R**j
            if k==1:
                append(result,primitive(top,bot,pole),-1)
            else:
                append(result,primitive(top,bot*pole**(k-1)),Q(1,k-1))
    return result


def angular(key,point):
    """Exact y,z chamber split. Li2 on the positive cut means its real part."""
    factor,rows = forms(key,point)
    answer = Counter()
    for chamber in (rows,[((a,c,b),d) for (a,b,c),d in rows]):
        append(answer,wedge(chamber),Q(str(factor)))
    return {k:v for k,v in answer.items() if v}


def angular_density(index,edges,alpha,point,q=13):
    """Return a formal primitive value for integration over the auxiliary cube.

    Multiply the cube integral by pi for K3,3 and divide it by pi for a prism.
    Entries of alpha are doubled. q is the odd position dimension.
    """
    result = Counter()
    for key,weight in scalar(index,edges,alpha,q).items():
        append(result,angular(key,point),Q(str(weight)))
    return {tag:v for tag,v in result.items() if v}


def check_center(sides,p,reference):
    # At all auxiliary coordinates equal to one the extra denominators
    # are multiples of the perimeter. Normalize their constant away.
    key = p,sides,-3-3*p-sum(sides),()
    answer = angular(key,())
    constant = F(str(answer.pop((),0)))
    table = {'-1':-F(1,12),'1':F(1,6),'2':F(1,4)}
    pi2 = F()
    for (kind,x),value in answer.items():
        require(kind=='Li2','Unexpected logarithm at the center')
        pi2 += table[x]*F(str(value))
    require((constant,pi2)==reference._triangle(sides,p),'Independent triangle moment')


def check_derivatives(key):
    # Integral of d(x*f)/dx on each chamber, before and after specializing a
    # collision. All terms share elementary arguments. Coefficients cancel exactly.
    equations = 0
    for sample in ((2,3,5,7),(2,2,2,2)):
        _,rows = forms(key,[F(1,z) for z in sample[:2*len(key[-1])]])
        for chamber in (rows,[((a,c,b),d) for (a,b,c),d in rows]):
            total = wedge(chamber)
            for i,((a,b,c),d) in enumerate(chamber):
                if a and d:
                    shifted = chamber.copy()
                    shifted[i] = ((a,b,c),d-1)
                    shifted.append(((1,0,0),1))
                    append(total,wedge(shifted),Q(str(a*d)))
            require(not any(total.values()),'Angular integration by parts')
            equations += 1
    return equations


def check_ordinary(reference):
    """All pure star strips at dimension 13, including negative Mellin powers."""
    count = 0
    for start in (1,2):
        for beta in product(range(start,13,2),repeat=3):
            if sum(beta)<=13:
                continue
            old = reference.star(tuple(F(x,2) for x in beta),F(13,2))
            new = star(beta,13)
            for lengths in ((1,1,1),(4,5,6)):
                target = sum(v*prod(F(a)**j for a,j in zip((*lengths,sum(lengths)),powers))
                             for powers,v in old.items())
                fresh = sum(f*prod(F(a)**j for a,j in zip(lengths,pows))/(2*sum(lengths))**degree
                            for f,power,pows,degree,orders in new)
                require(all(not orders and power==start+1 for f,power,pows,degree,orders in new),
                        'Pure star normalization')
                require(target==fresh,'Independent ordinary stars')
                count += 1
    return count


def singular_polynomials():
    """All projective three-row minors and collisions of the moving letters."""
    import sympy as sp
    x,y,u,v = sp.symbols('x y u v')
    fixed = [t for t in product((0,1),repeat=3) if any(t)]
    def moving(a,b):
        return ((a+b)*(1+a*b),a*(1+b)**2,b*(1+a)**2)
    factors = set()
    nonzero = 0
    for rows in combinations(fixed+[moving(x,y)],3):
        value = sp.Matrix(rows).det()
        if value:
            nonzero += 1
            c,terms = sp.factor_list(value)
            require(abs(c) in (1,2,4),'Dyadic constant')
            factors.update(f for f,k in terms)
    expected = {x,y,x-1,x+1,y-1,y+1,x**2+1,y**2+1,x-y,x+y,x*y-1,x*y+1}
    require(factors==expected,'Single mixed star factors')
    roots = [0,1,-1,sp.I,-sp.I]
    letters = roots+[y,-y,1/y,-1/y]
    for a,b in combinations(letters,2):
        difference = sp.cancel(y*(a-b))
        require(set(sp.roots(difference,y))<=set(roots),'Fourth-root closure')
    mixed = 0
    for shift in (0,1,2):
        second = moving(u,v)
        for row in fixed:
            determinant = sp.Matrix([row,moving(x,y),second[shift:]+second[:shift]]).det()
            require(sp.degree(determinant,x)<=2,'Quadratic singularities')
            mixed += 1
    return dict(nonzero_minors=nonzero,one_star_factors=sorted(map(str,factors)),
                letter_pairs=comb(len(letters),2),two_star_minors=mixed)


def verify():
    sys.path.insert(0,str(HERE.parents[2]/'circuit-general'/'cores'))
    import odd_three_point as reference
    data = json.loads((HERE/'two.json').read_text())
    result = {}
    side_checks = set()
    equations = 0
    for code,block in data.items():
        index = int(code)
        aux = Counter()
        weighted = Counter()
        examples = {}
        for twice,*_ in block['rows']:
            terms = scalar(index,block['edges'],twice)
            require(terms and min(terms.values())>0,'Positive star expansion')
            dimensions = {2*len(key[-1]) for key in terms}
            require(len(dimensions)==1,'Consistent auxiliary variables')
            dim, = dimensions
            aux[dim] += 1
            examples.setdefault(dim,next(iter(terms)))
            weighted.update(terms.keys())
        for p,sides,total,dens in weighted:
            side_checks.add((tuple(sorted(sides)),p))
        for key in examples.values():
            equations += check_derivatives(key)
        result[code] = dict(scalar_requests=sum(aux.values()),auxiliary_dimensions=dict(aux),
                            positive_terms=sum(weighted.values()),distinct_integrands=len(weighted))
    for sides,p in sorted(side_checks):
        check_center(sides,p,reference)
    return dict(graphs=result,independent_side_moments=len(side_checks),
                rational_primitive_derivatives=equations,ordinary_controls=check_ordinary(reference),
                singularities=singular_polynomials())


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    options = parser.parse_args()
    text = json.dumps(verify(),indent=2)+'\n'
    path = HERE/'mixed.json'
    if options.write:
        path.write_text(text)
    else:
        require(text==path.read_text(),'Mixed period checks')
    print(text,end='')
