"""Integrate every K4 contact on arbitrary balanced momenta via five exact wedges."""
from collections import Counter, defaultdict
from functools import cache
from fractions import Fraction as Q
from itertools import permutations
from math import prod, factorial, comb
from pathlib import Path
from hashlib import sha256
import json

from flint import fmpq, fmpq_mpoly_ctx
from base import build, NAMES
from original import EXAMPLES, IDS, original, require, color_weights, P
from period import period

HERE = Path(__file__).resolve().parent
RAT = fmpq_mpoly_ctx.get(NAMES)
CLOCKS = {1:Q(3,8), 2:Q(2,5), 3:Q(1,16)}


def cross(p,q):
    return p[0]*q[1]-p[1]*q[0]


def frame(sources):
    p,b,j,k = sources
    det = cross(p,b)
    require(tuple(-x-y-w for x,y,w in zip(p,b,j))==tuple(k), 'Source balance')
    if not det:
        return 0,0,0
    return det, Q(cross(j,p)+cross(j,b),det), Q(cross(p,j),det)


def split(index):
    return index in (7,8,9,10,57,58),index in (56,58)


def point(index, example, formula):
    times,arms,tails,sources = example
    actual,Ufull = original(index,*example)
    times = tuple(map(Q,times))
    top,D,U,q = formula
    det,c,d = frame(sources)
    scale = Q(det**6,8)*(1 if index<55 else -1)
    groups = [(0,3,times[2])] if index<55 else [(0,2,times[2]),(2,1,times[3])]
    offsets = []
    for j,(start,k,resistance) in enumerate(groups):
        m,n = tails[2*j:2*j+2]
        z = (c if j else 1)*(m-n)
        y = d*(m-n)-n if j else n
        scale *= z**k*(-c if j else 1)
        b = 1
        levels = arms[start:start+k]
        for i,(x,s,u) in enumerate(levels):
            h = resistance*x/(u*(1-u))
            scale *= h*b*u**2*x**i
            b *= 1-u
            resistance = resistance*x/(1-u)
        if split(index)[j]:
            scale *= -(1-u)/u
        for x,s,u in reversed(levels):
            z,y = x*z,x*y+(-s if j else s)
        offsets.extend((z,y))
    if index<55:
        offsets.extend(tails[2:])
    val = [fmpq(t.numerator,t.denominator) for t in (*times,*offsets,c,d)]
    def evaluate(poly):
        return RAT.from_dict(poly.to_dict())(*val)
    pred = scale*Q(str(evaluate(top)/evaluate(D)/evaluate(U)**q))
    require(actual==pred and actual, ('Raw chart',index,str(actual),str(pred)))
    return [str(actual),str(Ufull)]


def tails(i,j,square):
    # Integral of m^i n^j on the square or the triangle n<m.
    return Q(1,(j+1)*((i+1) if square else (i+j+2)))


@cache
def shifted(power,j,square):
    require(power>=0 and j>=0,'Tail powers')
    return sum((-1)**a*comb(power,a)*tails(power-a,j+a,square) for a in range(power+1))


@cache
def arm(k,p,h,square):
    # p,h are the two Laurent exponents of the terminal offset.
    # Output is a polynomial in d for the second arm, otherwise d=0.
    values = Counter({h:Q(1)})
    for i in range(k):
        updated = Counter()
        for a,v in values.items():
            for j in range(a+1):
                rho = Q(k+i,2)+p+j
                require(rho>-1,'Lead integrability')
                updated[j] += v*comb(a,j)*factorial(a-j)/prod(rho+l for l in range(1,a-j+3))
        values = updated
    coeff = prod(CLOCKS[i] for i in range(1,k+1))*(-Q(1,3) if square else 1)
    if k>1:
        return [(0,coeff*sum(v*shifted(k+p,a,square) for a,v in values.items()))]
    out = Counter()
    for a,v in values.items():
        for j in range(a+1):
            out[j] += coeff*v*comb(a,j)*(-1)**(h-j)*shifted(k+p+j,a-j,square)
    return sorted(out.items())


@cache
def scalar(powers,q):
    return period(powers,q)


def integrate(index, formula):
    top,D,U,q = formula
    double = index>=55
    # For a second arm the frame contributes -c, the local sign is -1.
    k = 2 if double else 3
    square1,square2 = split(index)
    result = Counter()
    vectors = set()
    fingerprint = sha256()
    for monom,a in top.terms():
        exps = tuple(int(m)-int(n) for m,n in zip(monom,D.monoms()[0]))
        fingerprint.update((str(exps)+' '+str(a)+'\n').encode())
        powers = tuple(t+1+(Q(k,2) if j==2 else Q(int(double),2) if j==3 else 0)
                       for j,t in enumerate(exps[:6]))
        level = Q(2*q+1,2)
        require(sum(powers)==3*level, ('Degree',powers,level))
        periods = scalar(powers,level)
        vectors.add(powers)
        p,h,b,f,u,v = exps[6:]
        scale = Q(int(a),8)*arm(k,p,h,square1)[0][1]
        if double:
            u += b+2
            extra = arm(1,b,f,square2)
        else:
            extra = [(0,tails(b,f,index!=6 and index!=10))]
        for w,factor in extra:
            for l,value in enumerate(periods):
                result[u,v+w,l] += scale*value*factor
    polynomial = {}
    for (u,v,l),h in sorted(result.items()):
        if h:
            require(0<=u and 0<=v and u+v<=4, 'Invariant polynomiality')
            polynomial.setdefault((u,v),[Q(),Q()])[l] = h
    values = {}
    for perm in permutations(range(4)):
        det,c,d = frame([P[i] for i in perm])
        terms = [str(sum(det**6*c**a*d**b*pair[j] for (a,b),pair in polynomial.items()))
                 for j in range(2)]
        values[''.join(map(str,perm))] = terms
    return dict(index=index, pole=str(level), terms=len(top), terms_sha256=fingerprint.hexdigest(),
                tetrahedral_powers=len(vectors),
                polynomial=[[a,b,*map(str,cv)] for (a,b),cv in sorted(polynomial.items())],
                values=values)


def assembly(data):
    answer = defaultdict(lambda:[Q(),Q()])
    for i in IDS:
        for p,weights in color_weights(i).items():
            pair = data[str(i)]['values'][''.join(map(str,p))]
            for rank,weight in weights.items():
                for j,k in enumerate(pair):
                    answer[rank][j] += weight*Q(k)
    return {str(k):list(map(str,v)) for k,v in sorted(answer.items())}


def calculate():
    data = {}
    for i in (3,4,5,6,55):
        formula = build(i)
        for j in ([i,i+4] if i<55 else (55,56,57,58)):
            # The alternate placement changes only the innermost split.
            case = integrate(j,formula)
            case['grounded'] = [point(j,ex,formula) for ex in EXAMPLES]
            data[str(j)] = case
    return data


if __name__=='__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    data = calculate()
    for name,value in [('kernels',data),('assembly',assembly(data))]:
        f = HERE/f'{name}.json'
        if args.write:
            f.write_text(json.dumps(value,indent=2)+'\n')
        else:
            require(value==json.loads(f.read_text()),name)
    print(assembly(data))
