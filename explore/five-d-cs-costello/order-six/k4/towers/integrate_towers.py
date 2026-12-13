"""Original arbitrary-source tetrahedron terminal contacts at every even loop count."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from math import prod, factorial, comb
import json

from classification import HERE, cases, orientation, require
from core import form, check_factors
from period import period


@cache
def share(depth):
    """Beta(5/2,depth/2), divided by pi for odd depth."""
    if depth==1:
        return Q(3,8)
    if depth==2:
        return Q(2,5)
    return share(depth-2)*Q(depth-2,depth+3)


@cache
def lead(k,p,h,square):
    """Multiply a transverse Laurent power and a longitudinal moment by all arm factors."""
    require(k+p>=0 and h>=0, 'Net tail powers')
    values = {h:Q(1)}
    for i in range(k):
        updated = Counter()
        for a,v in values.items():
            for j in range(a+1):
                exponent = Q(k+i,2)+p+j
                require(exponent>-1, 'Lead integrability')
                updated[j] += v*comb(a,j)*factorial(a-j)/prod(exponent+l for l in range(1,a-j+3))
        values = updated
    total = Q(0)
    for a,v in values.items():
        # Integrate (m-n)^(k+p) n^a with n=m*t. Reflect the second triangle.
        power = k+p
        total += v*(Q(factorial(power)*factorial(a),factorial(power+a+1))+
                    (Q((-1)**power,power+1) if square else 0))/(power+a+2)
    return total*prod(share(j) for j in range(1,k+1))*(-Q(1,3) if square else 1)


@cache
def period_rows(index,k,n):
    top,bottom,q = form(index,k,n)
    den, = bottom.monoms()
    vectors = set()
    collected = defaultdict(lambda:[Q(0),Q(0)])
    for exps,coefficient in top.terms():
        t = tuple(int(a)-int(b) for a,b in zip(exps,den,strict=True))
        powers = tuple(v+1+(Q(k,2) if j==2 else Q(n,2) if j==3 else 0) for j,v in enumerate(t[:6]))
        vectors.add(powers)
        pair = period(powers,q+Q(1,2))
        entry = collected[t[6:]]
        for j in (0,1):
            entry[j] += int(coefficient)*pair[j]
    return len(top),len(vectors),q,tuple(collected.items())


def polynomial(index,k,n,first,second):
    sign = orientation(index,k,n,first,second)
    loops = k+n+3
    factor = sign*Q(prod(range(1,k+n+1,2)),2**(loops//2))
    out = defaultdict(lambda:[Q(),Q()])
    count,vectors,q,rows = period_rows(index,k,n)
    for (p,h,b,g,i,j),pair in rows:
        weight = factor*lead(k,p,h,first)
        if n:
            require(g==0,'Unexpected second longitudinal power')
            i += n+1+b
            weight *= (-1)**(n+1)*lead(n,b,0,second)
        else:
            require(min(b,g)>=0, 'Ordinary tails')
            weight /= (g+1)*(b+g+2 if index==6 else b+1)
        require(min(i,j,loops-i-j)>=0,'No momentum denominator')
        for t in (0,1):
            out[i,j][t] += weight*pair[t]
    return dict(case=[index,k,n,first,second],monomials=count,powers=vectors,pole=str(q+Q(1,2)),
                polynomial=[[i,j,*map(str,v)] for (i,j),v in sorted(out.items()) if any(v)])


def verify():
    old = json.loads((HERE.parent/'kernels.json').read_text())
    check_factors()
    result = {}
    for loops in (4,6,8,10):
        rows = []
        for case in cases(loops):
            index,k,n,first,second = case
            row = polynomial(*case)
            if loops==6:
                legacy = index+(2*first+second if n else 4*first)
                sign = orientation(*case)
                require(row['polynomial']==[[i,j,str(sign*Q(a)),str(sign*Q(b))]
                                           for i,j,a,b in old[str(legacy)]['polynomial']],
                        'Six-loop chart match '+str(legacy))
            if index in (6,55):
                h = (loops-4)//2
                require([p[:2] for p in row['polynomial']]==([[h+2,0]] if h%2 else []),
                        'Opposite-arm parity')
            rows.append(row)
        require(len(rows)==2*loops,'Terminal classification')
        print(loops,len(rows),sum(bool(r['polynomial']) for r in rows),
              sum(r['monomials'] for r in rows),flush=True)
        result[str(loops)] = rows
    return result


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    path = HERE/'values.json'
    data = verify()
    if parser.parse_args().write:
        path.write_text(json.dumps(data,indent=2)+'\n')
    else:
        require(data==json.loads(path.read_text()),'Bare contact archive')
