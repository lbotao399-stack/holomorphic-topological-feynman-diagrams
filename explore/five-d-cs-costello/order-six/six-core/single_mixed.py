"""Integrate both terminal pair placements for each of 19 two-chord tail patterns."""
from collections import Counter
from math import comb
import json
import sys

from single_mixed_base import BASES,SPLIT,geometry,build
from single_chart import examples,check_chart
from single import Q,scalar_sums,complete,arm


def calculate(bases=BASES):
    data = {}
    for base in bases:
        formula = build(base)
        print('Built',base,len(formula[2]),sum(map(len,formula[2].values())),file=sys.stderr,flush=True)
        sums,info = scalar_sums(base,*formula,geometry(base)[0],(1,1,1,0,0,0,0,0,0))
        for index in (base,SPLIT[base]):
            assert geometry(base)==geometry(index)
            checks = [check_chart(index,formula,v,True) for v in examples()]
            sign, = {c['sign'] for c in checks}
            result = Counter()
            for (a,b,m,r,s),values in sums.items():
                for j in range(m+1):
                    factor = Q(sign*(-1)**j*comb(m,j),8*(r+1)*(s+1))
                    factor *= arm(2,a+m-j-1,j,index!=base)[0][1]
                    for h,v in enumerate(values):
                        result[b+j,m-j,h] += factor*v
            data[str(index)] = complete(index,result,info,checks)
            print(index,info['scalar_orbits'],data[str(index)]['polynomial'],file=sys.stderr,flush=True)
    return data


if __name__=='__main__':
    print(json.dumps(calculate(tuple(map(int,sys.argv[1:])) or BASES),indent=2))
