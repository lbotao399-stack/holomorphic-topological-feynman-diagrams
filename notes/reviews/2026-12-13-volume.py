"""Independent torus count for the linear-density insertion test."""
from math import comb, prod
from pathlib import Path
import json
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'explore/sugra-11d-qme/collaboration/current_complex'))
from relative_dimensions import nodes, torus_data


def count(p):
    # Each product has dual excess 15 before the five translations.
    h,_,jets = torus_data(5,32,11,2,-3,p,3)
    z = pow(3,(p-1)//32,p)
    e = np.array([pow(z,i,p) for i in range(32)],dtype=np.int64)
    a = np.array([t for t,m in nodes(5,32)])
    def exterior(x,q):
        powers = [1]
        for d in range(1,q+1):
            t=0
            for i in range(1,d+1):
                t=(t+(-1)**(i-1)*powers[-i]*x(i))%p
            powers.append(t*pow(d,-1,p)%p)
        return powers
    dual = lambda i:e[(-i*a)%32].sum(axis=1)%p
    d=exterior(dual,4)
    wedge2=d[2]
    sym2=(wedge2*wedge2%p + exterior(lambda i:dual(2*i),2)[2])%p*pow(2,-1,p)%p
    first=(d[1]*wedge2-d[3])%p
    q=exterior(lambda i:jets[i][1],11)
    def integral(*factors):
        r=h
        for f in factors:
            r=r*f%p
        return int(r.sum()%p)
    return [integral(q[11],sym2),integral(q[11],d[4]),
            integral(q[9],jets[1][2],sym2),integral(q[10],first,wedge2)]


def main():
    primes = [998244353,469762049,167772161]
    dimensions = [comb(70,11)*55,comb(70,11)*5,comb(70,9)*160*55,comb(70,10)*40*10]
    assert prod(primes)>max(dimensions)
    residues = [count(p) for p in primes]
    assert residues==[[4023,637,21022,8533]]*3
    return dict(primes=primes,upper_bounds=dimensions,residues=residues)


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
