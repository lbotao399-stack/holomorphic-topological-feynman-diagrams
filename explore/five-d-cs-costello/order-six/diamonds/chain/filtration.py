"""Local current shifts and the degree bound from the odd-depth end."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json

import chain


def first_shifts():
    g = ((0,2),(0,3),(1,2),(1,3))
    for a in (0,1):
        for omitted in product(range(2),repeat=4):
            groups = [0,1-a,2,3]
            for skip,(i,j) in zip(omitted,g):
                if skip:
                    continue
                if groups[i]==groups[j]:
                    break
                groups = [groups[i] if x==groups[j] else x for x in groups]
            else:
                if set(groups)==set(groups[2:]):
                    yield (a,int(groups[2]==groups[3]),*omitted)


def shifts(limit):
    one = tuple(first_shifts())
    data = [{(0,)*6}]
    for _ in range(limit):
        data.append({tuple(a+b for a,b in zip(x,y)) for x in data[-1] for y in one})
    return data


def verify(limit=10):
    families = shifts(3)
    counts = Counter()
    for order in range(1,limit+1):
        q = order+F(7,2)
        for k,data in enumerate(families):
            H = order-k
            for i in range(1,H+1):
                for a,d,*extra in sorted(data):
                    assert sum(extra)==2*k+a-d
                    assert min(extra[0]+extra[2],extra[1]+extra[3])>=a
                    c = H+2*k+3-2*i-a-d
                    if c>0:
                        continue
                    g,f = q-i-a,i+3+d
                    value = chain.square(q,H,g,f,tuple(extra))
                    assert value[1]==0,(H,i,k,a,d,extra,value)
                    counts[k,'all']+=1
                    counts[k,'nonzero_pi']+=int(bool(value[0]))
                    counts[k,'c_zero']+=int(c==0)
                    counts[k,'odd_H']+=H%2
    return dict(max_H_plus_k=limit,checks=[
        dict(k=k,shifts=len(data),**{name:counts[k,name]
            for name in ('all','nonzero_pi','c_zero','odd_H')})
        for k,data in enumerate(families)])


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
