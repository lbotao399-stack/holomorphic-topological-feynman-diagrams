"""Integrate ladder currents by consecutive one-variable beta integrals."""
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import factorial
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'explore/five-d-cs-costello/order-six/ladders'
sys.path.insert(0,str(BASE))
from insertions import currents


@cache
def gamma(twice):
    # Remove sqrt(pi) at a half integer. It cancels in each normalized ratio.
    n, odd = divmod(twice, 2)
    if odd:
        return F(factorial(2*n),4**n*factorial(n))
    return F(factorial(n-1))


@cache
def beta(p,q):
    return gamma(p)*gamma(q)/gamma(p+q)


@cache
def interval(p,q,i,j):
    return beta(p+2*i,q+2*j)/beta(p,q)


def triple(p,q,r,i,j):
    # Write the second coordinate as (1-first) times an independent fraction.
    return interval(p,q+r,i,j)*interval(q,r,j,0)


def tail(shape,i,j):
    if shape == (1,3):
        # Substitute n = m w and integrate w before m.
        return F(4,i+j+4)*interval(2,6,j,0)
    # Integrate m^i n^j times each of m^2, -2mn, n^2 on the square.
    return 6*(F(1,(i+3)*(j+1))-F(2,(i+2)*(j+2))+F(1,(i+1)*(j+3)))


@cache
def moment(shapes, powers):
    a,b = powers[:2]
    value = triple(3,3,5,a,b)
    for k,shape in enumerate(shapes):
        x,s,y,t,v,u,m,n = powers[2+8*k:10+8*k]
        value *= triple(5,2,2,x,s) * triple(4,2,2,y,t)
        value *= interval(5,2,v,0)
        value *= interval(5,1,u,0) if shape==(1,3) else interval(3,3,u,0)
        value *= tail(shape,m,n)
    return value


def audit():
    path = BASE/'insertions.json'
    records = json.loads(path.read_bytes())
    bare = json.loads((BASE/'values.json').read_bytes())
    graphs = json.loads((BASE.parent/'census/graphs_10.json').read_bytes())
    checked = first = 0
    for row in records:
        i = row['graph']
        field = currents(i,row['sources'])
        shapes = tuple(map(tuple,bare['graphs'][i]['shapes']))
        factor = F(row['bare'])
        if not factor:
            raise ArithmeticError('A nonzero bare witness is required.')

        def integrate(p):
            return factor*sum(F(int(v.numerator),int(v.denominator))*moment(shapes,tuple(map(int,k)))
                              for k,v in p.to_dict().items())

        for f,wanted in zip(field,row['first'],strict=True):
            if [str(integrate(p)) for p in f] != wanted:
                raise ArithmeticError('An original first word differs.')
            first += 2
        if integrate(field[0][0]**2*field[12][1]) != F(row['repeated_0_0_12']):
            raise ArithmeticError('A repeated cubic word differs.')
        edges = [e for chain in graphs[i]['chains'] for e in zip(chain,chain[1:])]
        # The nonzero-source divergence factors are the generators of the
        # fixed-length span proof, before integration at every order.
        for v in range(10,14):
            for coordinate in range(2):
                value = sum(((a==v)-(b==v))*p[coordinate] for (a,b),p in zip(edges,field,strict=True))
                if value != row['sources'][v-10][coordinate]:
                    raise ArithmeticError('Polynomial conservation failed.')
                checked += 1
    if first != 228 or len(records) != 6:
        raise ArithmeticError('Unexpected ladder coverage.')
    return {'first_words': first, 'cubic_words':len(records),
            'different_shape_and_monomial_moment_pairs':moment.cache_info().currsize,
            'external_polynomial_equations':checked,
            'insertions_sha256':sha256(path.read_bytes()).hexdigest()}


if __name__ == '__main__':
    print(json.dumps(audit(),indent=2,sort_keys=True))
