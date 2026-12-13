"""Factor and test the longitudinal-square coefficient and both independent integrability seeds."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import prod, comb
import json

from classification import HERE,require
from core import pencils
from base import CTX,T,z,c,d,r,s
from integrate_towers import lead
from period import period


def scalar_checks(poly,den,k,q):
    shifts, = den.monoms()
    powers = set()
    for exps in poly.monoms():
        t = tuple(int(u)-int(v) for u,v in zip(exps,shifts))
        alpha = tuple(v+1+(Q(k,2) if j==2 else 0) for j,v in enumerate(t[:6]))
        require(min(t[7:])>=0 and t[6]+k>=0 and t[6]+Q(k,2)>-1,'Lead or tail divergence')
        powers.add(alpha)
    for alpha in powers:
        period(alpha,q+Q(1,2))
    return dict(terms=len(poly),powers=len(powers))


def bernstein(a,M):
    # For type 4 at a split, after integrating the longitudinal variable at its mean.
    P = CTX.constant(0)
    for e,v in a.terms():
        if e[10:]==(2,0):
            require(e[6]==1 and e[7]<=1 and max(e[8:10])<=2,'Longitudinal degree')
            P += CTX.from_dict({e[:7]+(0,)+e[8:]:int(v)*2**(1-e[7])})
    P = P//(c**2*z)
    require(M.derivative('r') and all(v<0 for v in M.derivative('r').coeffs())
            and M==(r*M.derivative('r')+(s-1)*M.derivative('s'))
            and all(v>0 for v in M.derivative('s').coeffs()),'Strict voltage sign')
    result = []
    for i in range(3):
        for j in range(3):
            polynomial = CTX.constant(0)
            for e,v in P.terms():
                m,n=e[8:10]
                scale=4*comb(i,m)*comb(j,n)//(comb(2,m)*comb(2,n))
                polynomial+=CTX.from_dict({e[:8]+(0,)*4:int(v)*scale})
            require(polynomial and all(v>0 for v in polynomial.coeffs()),'Positive coefficient')
            result.append(len(polynomial))
    return result


def check(index,marked,sign,old):
    a,b,U,N,Z,R,q = pencils(index)
    derivative = U.derivative('t2')
    D = CTX.from_dict({p:v for p,v in a.terms() if p[-1]==2})
    require(a.degrees()[-1]==2 and not b.degrees()[-1] and
            D==sign*prod(T[i] for i in marked)*T[2]**4*z**2*d**2*derivative*N,
            'Longitudinal coefficient')
    require(not N%c,'Transverse power')
    M = N//c
    require(all(sum(p[6:])<=1 and not sum(p[6:8]+p[10:]) for p in M.monoms()),'Affine tails')
    center = 2*M+(1-2*r)*M.derivative('r')+(1-2*s)*M.derivative('s')
    require(center and all(v<0 for v in center.coeffs()),'Negative mean')
    seeds = [scalar_checks(a,Z,1,q),scalar_checks(b,Z**3,3,q+1)]
    samples = {}
    for h in range(4):
        k = 2*h+1
        loops = k+3
        for square in (False,True):
            insert = bool(square and h%2)
            top = D*M**h
            bottom = Z**(h+1)
            if insert:
                top *= -derivative*Z
            den, = bottom.monoms()
            values = [Q(),Q()]
            for exps,coefficient in top.terms():
                t = tuple(int(v)-int(w) for v,w in zip(exps,den))
                alpha = tuple(v+1+(Q(k,2) if j==2 else 0) for j,v in enumerate(t[:6]))
                pair = period(alpha,q+h+int(insert)+Q(1,2))
                weight = Q(int(coefficient)*prod(range(1,k+1,2)),2**(loops//2)*(t[8]+1)*(t[9]+1))
                weight *= lead(k,t[6],0,square)
                for j in (0,1):
                    values[j] += weight*pair[j]
            require(any(values),'Nonzero moment')
            source, = [row for row in old[str(loops)] if row['case']==[index,k,0,square,False]]
            matches = [rec[2:] for rec in source['polynomial'] if rec[:2]==[h+1,2]]
            require(matches==([] if insert else [list(map(str,values))]),'Bare coefficient')
            samples[f'{loops}_{int(square)}']=dict(insert_Y2x=insert,coefficient=list(map(str,values)))
    result = dict(case=index,sign=sign,twice_mean=str(center),seeds=seeds,samples=samples)
    if index==4:
        require(b==c**2*z**2*N*s*(1-r)*T[3]*U*T[1]**2*T[5]**2*T[2]**4,'Triple factor')
        result["bernstein_support"] = bernstein(a,M)
    return result


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    old = json.loads((HERE/'values.json').read_text())
    data = [check(i,marks,sign,old) for i,marks,sign in [(3,(3,5),1),(4,(1,5),-1),(5,(1,4),1)]]
    path = HERE/'separated.json'
    if parser.parse_args().write:
        path.write_text(json.dumps(data,indent=2)+'\n')
    else:
        require(data==json.loads(path.read_text()),'Coefficient archive')
    print([r['seeds'] for r in data])
