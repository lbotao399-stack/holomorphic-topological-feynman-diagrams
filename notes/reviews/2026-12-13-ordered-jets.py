"""Independent Mellin moments and angular checks for the ordered two-vertex graph."""
from functools import cache
from itertools import combinations_with_replacement
from math import comb, factorial
from pathlib import Path
import json
import sys

from flint import arb, ctx
import sympy as s

AREA = Path(__file__).resolve().parents[2]/'explore/line-defects/4d-cs-crossing/chambers'
sys.path.insert(0,str(AREA))
import pair

Q = s.Rational
pi = s.pi
LOG = s.Symbol('log2')
N = 16


@cache
def integral(t,k):
    """Cutoff constant term and first exponent derivative, power t/2."""
    x = Q(t,2)
    if k==1:
        if t==-1:
            return 2*LOG,-pi**2/2
        if t==0:
            return s.S.Zero,-pi**2/6
        u,v = integral(t-2,k)
        return u-1/x,v+1/x**2
    boundary,derivative = s.S.One,s.S.Zero
    for i in range(k-1):
        h = (i-1-x)/(i+1)
        derivative,boundary = h*derivative-boundary/(i+1),h*boundary
    u,v = integral(t,k-1)
    return (boundary-(x-k+2)*u)/(k-1),(derivative-u-(x-k+2)*v)/(k-1)


@cache
def mellin(p,q,t):
    """Integrate Laurent pieces at the poles -1 and -r of the ratio integral."""
    value = 0
    for a in range(p+2):
        for b in range(p+2-a):
            j = p+2-a-b
            factor = (-1)**(p+q+1+a)*comb(p+1,a)*comb(q+1+b,b)
            u,v = integral(t+2*q,q+2+b)
            value += factor*(v if j==1 else u/(j-1))
        for b in range(q+1-a):
            j = q+2-a-b
            factor = (-1)**(p+1+a+b)*comb(p+1,a)*comb(p+1+b,b)
            value += factor*integral(t+2*(p+b),p+2+b)[0]/(j-1)
    value = s.expand(value)
    assert not value.has(LOG)
    return value


def binomial(q,k):
    return s.prod((q+i)/(i+1) for i in range(k))


@cache
def asin(k):
    return Q(comb(k-1,(k-1)//2),2**(k-1)*k) if k%2 else s.S.Zero


@cache
def g(k):
    result = int(k%2==0)
    for j in range((k+1)//2):
        a = k-2*j-1
        result += binomial(Q(3,2),j)*(pi/2 if a==0 else asin(a))
    return s.expand(result)


@cache
def kernel(p,q,k):
    if k==0:
        return mellin(p,q,2)-mellin(p,q,0)
    return s.expand(g(k)*(mellin(p,q,k-2)-2*mellin(p,q,k)+mellin(p,q,k+2)))


@cache
def two(kind,k):
    base = kernel(0,0,k)
    a = kernel(1,0,k)
    B = kernel(2,0,k)
    C = kernel(1,1,k)
    # Include the two first-line derivative signs.
    values = [base/3+(B-a)/6,base/6+(a-B)/6,
              -base/4-(a-C)/6,-base/4+(a-C)/6]
    return s.expand(values[kind])


@cache
def angle_power(q,k):
    if not q:
        return s.Integer(k==0)
    return s.expand(sum(angle_power(q-1,k-j)*(pi/2 if j==0 else -asin(j))
                        for j in range(k+1)))


@cache
def factor(q,j,k):
    return s.expand(sum(angle_power(q,k-2*i)*binomial(Q(-j,2),i)
                        for i in range(k//2+1)))


def expand_angle(expr):
    coeffs = [0]*(N+1)
    for term in s.Add.make_args(s.expand(expr)):
        powers = term.as_powers_dict()
        i,j,q = [int(powers[v]) for v in (pair.c,pair.y,pair.t)]
        assert i>=0 and q>=0
        val = term/pair.c**i/pair.y**j/pair.t**q
        for k in range(i,N+1):
            coeffs[k] += val*factor(q,j,k-i)
    return list(map(s.expand,coeffs))


@cache
def ball(x):
    from fractions import Fraction
    def rat(q):
        f = Fraction(q)
        return arb(f.numerator)/f.denominator
    return sum(rat(t.as_coeff_Mul()[0])*arb.pi()**int(t.as_powers_dict()[pi])
               for t in s.Add.make_args(s.expand(x)))


def certify(kind,same,expr):
    # Exact angle pi/3 with a uniform absolute tail.
    L = 102
    direct = sum(ball(two(kind,k))*(1 if same else (-1)**(k+1))/2**k
                 for k in range(L+1))*3/(2*arb.pi()**2)
    expected = pair.at(expr,pi/3)
    exact = 0
    for t in s.Add.make_args(s.expand(expected)):
        powers = t.as_powers_dict()
        u,v = int(powers[pi]),int(2*powers[s.Integer(3)])
        c = s.simplify(t/pi**u/s.sqrt(3)**v)
        assert c.is_Rational
        exact += ball(c)*arb.pi()**u*arb(3).sqrt()**v
    tail = arb(L+3)/(3*2**L)
    assert abs(exact-direct)<tail
    bounds = [((direct+sign*tail)*2**80).floor().unique_fmpz() for sign in (-1,1)]
    exact_cell = (exact*2**80).floor().unique_fmpz()
    assert exact_cell is not None and bounds==[exact_cell,exact_cell]
    return str(exact_cell)


def roots():
    size = 2**64
    L = 102
    tail = arb(L+3)/(3*2**L)
    values = []
    for kind in range(4):
        coeff = [ball(two(kind,k)) for k in range(L+1)]
        def sign(i):
            x = arb(i)/size
            value = arb(0)
            for z in reversed(coeff):
                value = x*value + z
            value *= (1 if kind<2 else -1)*3/(2*arb.pi()**2)
            assert abs(value)>tail
            return value>0
        lo,hi = 0,size//2
        assert not sign(lo) and sign(hi)
        while hi-lo>1:
            mid = (lo+hi)//2
            if sign(mid):
                hi = mid
            else:
                lo = mid
        values.append(lo)
    return values


def main():
    ctx.prec = 384
    count = 0
    for p in range(5):
        for q in range(5-p):
            for t in range(-1,2*N+1):
                m = mellin(p,q,t)
                assert s.expand(m-pair.moment(p,q,Q(t,2)))==0
                count += 1
    values = {}
    for i,j in combinations_with_replacement(range(4),2):
        kind = 0 if i==j else 1 if i//2==j//2 else 2 if i%2==j%2 else 3
        jets = tuple(int(i==k)+int(j==k) for k in range(4))
        for same in (True,False):
            key = ''.join(map(str,jets))+(' same' if same else ' opposite')
            expr = pair.value(jets,same)
            coefficients = expand_angle(expr*2*pi**2/3)
            assert all(s.expand(v-(1 if same else (-1)**(k+1))*two(kind,k))==0
                       for k,v in enumerate(coefficients))
            values[key] = dict(perpendicular=str(s.expand(pair.at(expr,pi/2))),
                               pi_over_three_floor_times_two_to_80=certify(kind,same,expr))
    out = dict(root_cosine_floors_times_two_to_64=roots(),mellin_checks=count,taylor_through=N,taylor_checks=len(values)*(N+1),
               right_and_oblique=values)
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
