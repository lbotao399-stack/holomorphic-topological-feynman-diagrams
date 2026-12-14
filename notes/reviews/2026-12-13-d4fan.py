"""Independent fan currents and fully labelled U(1) order-four signs."""
from fractions import Fraction as F
from math import factorial,comb,prod
from itertools import combinations, permutations
from collections import Counter
import json


def gamma(k):
    # Gamma(k/2), omitting sqrt(pi) for odd k.
    if k%2==0:
        return F(factorial(k//2-1)),0
    h=k//2
    return F(factorial(2*h),4**h*factorial(h)),1


def fan(n):
    value=F(prod(range(1,n,2)),2**(n//2))
    exponent=0
    for i in range(1,n):
        value*=F(2,n+1-i)
        for k,power in [(3,1),(i,1),(i+3,-1)]:
            a,b=gamma(k)
            value*=a**power
            exponent+=b*power
    for k,power in [(1,1),(n,1),(n+3,-1)]:
        a,b=gamma(k)
        value*=a**power
        exponent+=b*power
    assert value==F(2**n,(n+1)*factorial(n)**2) and exponent==n
    # Absorption probabilities from a source at the last vertex.
    left=F(n,n+3)
    result=[1-left]
    for i in reversed(range(1,n)):
        stay=F(3,i+3)
        result.append(left*stay)
        left*=1-stay
    result.append(left)
    result.reverse()
    assert sum(result)==1
    assert result==[F(comb(i+2,2),comb(n+3,3)) for i in range(n+1)]
    jet=value*(result[-1]-result[0])*factorial(n-1)
    assert jet==F(3*2**n,factorial(n)*(n+1)**2*(n+2))
    return value,result,jet


def inverse(A):
    n=len(A)
    rows=[r+[F(i==j) for j in range(n)] for i,r in enumerate(A)]
    for i in range(n):
        rows[i]=[e/rows[i][i] for e in rows[i]]
        for j in range(n):
            if i!=j:
                x=rows[j][i]
                rows[j]=[a-x*b for a,b in zip(rows[j],rows[i])]
    return [r[n:] for r in rows]


def node_check(n,seed):
    a=[F(3+(seed+5*i)**2) for i in range(n)]
    b=[F(7+(seed+3*i)**3) for i in range(n+1)]
    L=[[F(i==j)/b[i] for j in range(n+1)] for i in range(n+1)]
    for i in range(n):
        L[i][i]+=1/a[i]
        L[i+1][i+1]+=1/a[i]
        L[i][i+1]=L[i+1][i]=-1/a[i]
    G=inverse(L)
    S=b[0]
    green=F(1)
    V=[]
    for i in range(n-1):
        T=S+a[i]
        green*=S/T
        V.append(T/(T+b[i+1]))
        S=T*(1-V[-1])
    green*=S*b[-1]/(S+a[-1]+b[-1])
    assert green==G[0][-1]
    flow=b[-1]/(S+a[-1]+b[-1])
    assert 1-flow==G[-1][-1]/b[-1]
    for i in range(n-1,0,-1):
        assert flow*V[i-1]==G[i][-1]/b[i]
        flow*=1-V[i-1]
    assert flow==G[0][-1]/b[0]
    for x,y in [(2,5),(-3,7),(1,0),(0,1)]:
        phi=[x*r[0]+y*r[-1] for r in G]
        for i,j in combinations(range(n),2):
            c=sum((-1)**(s+t)*phi[i+1-s]*phi[j+1-t]*G[i+s][j+t]
                  for s in range(2) for t in range(2))
            assert c==-x*y*green*a[i]*a[j]
    return 4*comb(n,2)


def graphs():
    vertices=range(6)
    masks=[frozenset(s) for k in range(2,6) for s in combinations(vertices,k)]
    result={}
    for graph in combinations(combinations(vertices,2),9):
        adj=[set() for _ in vertices]
        for i,j in graph:
            adj[i].add(j)
            adj[j].add(i)
        if not all(2<=len(S)<=3 and len(S-{5})<=2 for S in adj[:5]):
            continue
        if any(sum(len(adj[i]&s) for i in s)>2*(2*len(s)-3) for s in masks):
            continue
        shape={4:'cycle',5:'fan'}[len(adj[-1])]
        result[graph]=shape
    expected={}
    for order in permutations(range(5)):
        path=list(zip(order,order[1:]))
        for close in [False,True]:
            spokes=[(i,5) for i in range(5) if not close or i!=order[0]]
            edges=path+spokes+([(order[-1],order[0])] if close else [])
            expected[tuple(sorted(tuple(sorted(e)) for e in edges))]='cycle' if close else 'fan'
    assert result==expected
    return dict(Counter(result.values()))


def signs():
    # Every path occurs once by requiring increasing endpoint labels.
    # Display order at each vertex is psi,c,phi. Root order is BBB phi psi c_1.
    value,right,jet=fan(4)
    left=right[::-1]
    letters='scf'*5+'BBBfsc'
    compat={'s':'f','f':'s','c':'B'}
    odd=[i for i,c in enumerate(letters) if c in 'sc']
    totals={i:F(0) for i in range(15,20)}
    counts=Counter()
    paths=0
    for path in permutations(range(5)):
        if path[0]>path[-1]:
            continue
        paths+=1
        edges=[]
        for i,v in enumerate(path):
            if i<4:
                edges.append((v,path[i+1]))
            edges.append((v,5))
        slots=[list(range(3*i,3*i+3)) for i in range(5)]+[list(range(15,21))]
        def visit(edge,used,sign,root):
            if edge==9:
                yield used,sign,root
                return
            v,w=edges[edge]
            for a in slots[v]:
                for b in slots[w]:
                    if a in used or b in used or compat[letters[a]]!=letters[b]:
                        continue
                    # Pull each adjacent pair out by moving its odd flag past
                    # the preceding remaining odd flags.
                    oddflag=a if a in odd else b
                    n=sum(i<oddflag and i not in used for i in odd)
                    yield from visit(edge+1,used|{a,b},sign*(-1)**n,
                                     root|({b:edge//2} if w==5 else {}))
        for used,eps,root in visit(0,set(),1,{}):
            rem=[i for i in range(21) if i not in used]
            if any(letters[i]!='c' for i in rem):
                continue
            assert rem==[3*path[0]+1,3*path[-1]+1,20]
            assert sorted(root)==list(totals)
            counts[root[18],eps]+=1
            for label,i in root.items():
                for orders,weight in [([3,2,1],left[i]),([2,3,1],right[i])]:
                    parity=sum(x>y for x,y in combinations(orders,2))
                    totals[label]+=eps*(-1)**parity*value*weight/factorial(5)
    assert paths==60 and counts=={(0,-1):360,(4,1):360}
    assert list(totals.values())==[0,0,0,jet,-jet]
    return dict(orientations=[list(k)+[v] for k,v in sorted(counts.items())],
                by_charge={q:[str(q**5*x) for x in totals.values()] for q in (1,2)})


if __name__=='__main__':
    for n in range(2,42,2):
        fan(n)
    checks=sum(node_check(n,k) for n in (2,4,6,8) for k in (1,3,7,11))
    val,r,w=fan(4)
    print(json.dumps(dict(bare=str(val),right=[str(t) for t in r],
                          checked_pairs=checks,graphs=graphs(),wick=signs()),indent=2))
