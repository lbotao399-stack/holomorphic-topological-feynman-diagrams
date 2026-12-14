"""Minimal fivefold slot test with actual exterior signs."""
from itertools import combinations,product
from collections import Counter
import json

# Five odd polyvectors in tangent, normal order. The same order for
# the five Dolbeault generators follows. Indices start at zero.
marked=(2,3,4,5,6)
poly=tuple(range(5))


def contract(word,gen,m):
    ans=Counter()
    for j,i in enumerate(word):
        if i%10==gen:
            ans[word[:j]+word[j+1:]]+=(-1)**j
    return {w:v for w,v in ans.items() if v}


def test(m,n,dirs):
    bound=4+2*m-2*n
    counts=Counter()
    bylevel=Counter()
    for levels in product(range(bound//2+1),repeat=m):
        top=bound-2*sum(levels)
        for r in range(top+1):
            for word in combinations(range(10*m),r):
                room=[4-a for a in levels]
                for j in word:
                    if j%10<5:room[j//10]-=1
                if min(room)<0: continue
                eligible=[10*k+gen for gen in dirs for k in range(m)
                          if all(i%10!=gen for i in word) and (gen>=5 or room[k])]
                assert eligible
                insert=eligible[0]
                changed=tuple(sorted(word+(insert,)))
                expected=(-1)**changed.index(insert)
                assert contract(changed,insert%10,m)=={word:expected}
                counts['form' if insert%10>=5 else 'polyvector']+=1
                bylevel[sum(levels)]+=1
    return {'flags':m,'order':n,'insertions':dict(counts),
            'levels':dict(bylevel),'tested':sum(counts.values())}


def constrained_example():
    # Opposite momenta (+e_1,-e_1) give the same rank-four subspace.
    # A top wedge coefficient survives on that space, while every
    # simultaneous contraction is annihilated by it.
    def pair(word):
        x=[i%10 for i in word]
        if sorted(x)!=[1,2,3,4]: return 0
        return (-1)**sum(i>j for p,i in enumerate(x) for j in x[p+1:])
    w=tuple(range(1,5))+tuple(range(11,15))
    assert pair((1,2,13,14))==1
    count=0
    for u in combinations(w,5):
        for i in poly:
            assert sum(pair(a)*v for a,v in contract(u,i,2).items())==0
            count+=1
    return count


if __name__=='__main__':
    cases=[(m,n) for m in range(1,6) for n in range(m,m+3)]
    out={'normal_and_tangent':[test(m,n,marked) for m,n in cases],
         'zero_flux':[test(m,n,poly) for m,n in cases if n%2==0],
         'constrained':constrained_example()}
    print(json.dumps(out,indent=2,sort_keys=True))
