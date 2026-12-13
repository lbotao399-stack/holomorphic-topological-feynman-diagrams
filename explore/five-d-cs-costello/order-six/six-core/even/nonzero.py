"""Polynomial sign certificates for bare kernels and short current words."""
from itertools import product
from math import comb
import json
import sys

from exterior import common,distinct,subtract,require
from controls import sector_data


def coefficient(a,power):
    return {(g,h):v for (x,y,w,g,h),v in a.items() if (x,y,w)==power}


def signed(row,sign):
    require(row and all(sign*v>0 for v in row.coeffs()),'Nonzero coefficient sign')
    return len(row)


def bernstein(a,sign):
    require(a and all(0<=max(g,h)<=2 for g,h in a),'Square degree')
    lengths = []
    for i,j in product(range(3),repeat=2):
        polynomial = sum((2*comb(i,g)//comb(2,g))*(2*comb(j,h)//comb(2,h))*v
                         for (g,h),v in a.items())
        lengths.append(signed(polynomial,sign) if polynomial else 0)
    require(any(lengths),'Bernstein nonvanishing')
    return lengths


def certificate(i,source=sector_data):
    U,N,a,b,_ = source(i)
    same = i in common.BASES
    if same:
        n = N[0,0]
        v = a[0,0,2,0,0]
        require(not v%n,'Transfer divisor')
        output = dict(square_quotient=signed(v//n,-1))
        if i==41:
            C = 2*a[1,1,0,0,0]-a[1,0,1,0,0]
            S = a[0,0,2,0,0]-a[0,1,1,0,0]
            r = b[1,2,0,0,0]
            require(not r%n,'Correction divisor')
            output.update(negative_transfer=signed(n,-1),center=signed(C,1),
                          center_initial=signed(5*C+2*S,1),addition=signed(r//n,1))
        return output
    output = {}
    if i in (24,25,32):
        output['square'] = bernstein(coefficient(a,(0,1,2)),1 if i==25 else -1)
    if i in (25,35):
        sign = -1 if i==25 else 1
        C = subtract({k:2*v for k,v in coefficient(a,(1,2,0)).items()},coefficient(a,(1,1,1)))
        require(not coefficient(a,(2,1,0)),'Transverse coefficient')
        output.update(transfer=bernstein(N,1),center=bernstein(C,sign),
                      addition=bernstein(coefficient(b,(1,3,0)),sign))
    return output


CASES = (14,24,25,32,35,37,41)
if __name__=='__main__':
    print(json.dumps({str(i):certificate(i) for i in CASES},indent=2))
