"""Check first levels by cuts on an unrooted tree and formal gamma quotients."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import prod
import json


def S(a,b):
    return (1,a,b)


def P(a,b):
    return (2,a,b)


TREES = (
    P(S(1,2),S(3,4)),
    S(P(1,S(2,3)),P(4,5)),
    P(P(1,2),S(P(3,4),S(5,6))),
    S(P(S(1,2),S(3,4)),P(5,P(6,7))),
    P(S(P(1,P(2,3)),P(4,P(5,6))),S(P(7,P(8,9)),P(10,P(11,12)))),
)


def network(tree):
    """Build the trivalent tree. Negative labels are internal vertices."""
    adj, types = {0:[]},{}
    def visit(x,z):
        y = z if type(z)==int else -1-len(types)
        adj[x].append(y)
        adj[y] = [x]
        if type(z)!=int:
            types[y] = z[0]
            for t in z[1:]:
                visit(y,t)
    visit(0,tree)
    n = len(adj)-len(types)
    assert set(adj)-set(types)==set(range(n))
    assert all(len(adj[v])==3 for v in types)
    # At a trivalent node the bits of the three incoming branches add to 1 or 2.
    def masks(z,i):
        if type(z)==int:
            return (i<<z,)
        return tuple(u|v for j,k in product((0,1),repeat=2)
                     if j+k==i+z[0]-1 for u in masks(z[1],j) for v in masks(z[2],k))
    cotrees = [tuple((b>>j)&1 for j in range(n)) for i in (0,1) for v in masks(tree,1-i)
               for b in (i|v,)]
    nodes = tuple(types)
    cuts = []
    for bits in product((0,1),repeat=len(types)):
        chosen = {a for a,bit in zip(nodes,bits) if bit}
        if not chosen:
            continue
        boundary = tuple((v,w) for v in chosen for w in adj[v] if w not in chosen)
        if len(boundary)!=len(chosen)+2:
            continue
        k = sum(types[v]-1 for v in chosen)
        cuts.append((boundary,1+k,1+len(chosen)-k))
    return adj,types,cuts,cotrees


def halves(adj,types,alpha,q):
    """Root-independent half-edge exponents in numerator units."""
    @cache
    def received(v,w):
        if w>=0:
            return alpha[w]
        return sum(received(w,u) for u in adj[w] if u!=v)-(types[w]-1)*q
    return {(v,w):received(v,w) for v in types for w in adj[v]}


def first_cut(adj,types,cuts,alpha,q0,m):
    h = halves(adj,types,alpha,q0)
    x = {e:(v-1)%m+1 for e,v in h.items()}
    y = {e:(q0-v-1)%m+1 for e,v in h.items()}
    test = max(x[e]+y[e] for e in x)
    for b,r,k in cuts:
        test = max(test,(sum(x[e] for e in b)+r-1)//r,
                   (sum(y[e] for e in b)+k-1)//k)
    return test+(q0-test)%m


def lift(tree,alpha,q,m):
    """Return one witness by retaining all possible branch powers at fixed q."""
    def visit(z):
        if type(z)==int:
            return {x:{z:x} for x in range((alpha[z]-1)%m+1,q,m)}
        a,b = visit(z[1]),visit(z[2])
        return {u+v-(z[0]-1)*q:{**a[u],**b[v]} for u,v in product(a,b)
                if 0<u+v-(z[0]-1)*q<q}
    for s,row in visit(tree).items():
        if (q-s-alpha[0])%m==0:
            row[0] = q-s
            return tuple(row[i] for i in range(len(row)))


def symmetric(adj,types,alpha,q):
    h = halves(adj,types,alpha,q)
    result = Counter({q:-1})
    for v in types:
        assert sum(h[v,w] for w in adj[v])==q*types[v]
        for w in adj[v]:
            b = h[v,w]
            assert 0<b<q
            result[b if types[v]==1 else q-b] += 1
            if w<0:
                assert b+h[w,v]==q
                result[b] -= 1
    return result


def rooted(adj,types,alpha,q,root):
    result = Counter()
    def beta(a,b):
        result[a]+=1
        result[b]+=1
        result[a+b]-=1
    def visit(v,w):
        if w>=0:
            return alpha[w]
        a,b = (visit(w,k) for k in adj[w] if k!=v)
        if types[w]==1:
            beta(a,b)
            return a+b
        beta(q-a,q-b)
        return a+b-q
    u = visit(root,adj[root][0])
    assert u+alpha[root]==q
    beta(alpha[root],u)
    return result


def rational(G,m):
    """Extract rational factor and formal gamma residues by recurrence."""
    f = Fraction(1)
    residual = Counter()
    for x,power in G.items():
        if power:
            z = (x-1)%m+1
            base = prod((Fraction(i,m) for i in range(z,x,m)),start=Fraction(1))
            f *= base**power
            residual[z] += power
    return f,residual


def check(tree,m):
    adj,types,cuts,cotrees = network(tree)
    n = len(adj)-len(types)
    h = 1+sum(v-1 for v in types.values())
    assert all(sum(c)==h for c in cotrees)
    levels = Counter()
    gamma_count = rooted_count = shifted_count = 0
    witness = None
    for i,(q0,*leaves) in enumerate(product(range(m),repeat=n)):
        alpha = ((h*q0-sum(leaves))%m,*leaves)
        q = first_cut(adj,types,cuts,alpha,q0,m)
        assert 0<q<=m*n
        assert not lift(tree,alpha,q-m,m)
        row = lift(tree,alpha,q,m)
        assert row and sum(row)==h*q
        levels[str(Fraction(q,m))] += 1
        dual = {v:3-t for v,t in types.items()}
        assert q==first_cut(adj,dual,cuts_dual(cuts),tuple(q-v for v in row),q0,m)
        if i%max(1,m**n//60):
            continue
        G = symmetric(adj,types,row,q)
        assert G==symmetric(adj,dual,tuple(q-v for v in row),q)
        for k in range(n):
            assert rooted(adj,types,row,q,k)==G
            rooted_count += 1
        c,res = rational(G,m)
        total = 0
        for j,delta in enumerate(cotrees):
            beta = tuple(a+m*x for a,x in zip(row,delta))
            f,shape = rational(symmetric(adj,types,beta,q+m),m)
            assert shape==res
            total += f/c
            shifted_count += 1
            if j==0 and q0 and any(res.values()) and f!=c:
                witness = dict(q=str(Fraction(q,m)),alpha=[str(Fraction(x,m)) for x in row],
                               gamma_powers={str(Fraction(v,m)):k for v,k in sorted(res.items()) if k},
                               rational=str(c),cotree=list(delta),shift_ratio=str(f/c))
        assert total==1
        gamma_count += 1
    return dict(edges=n,denominator=m,cut_count=len(cuts),classes=sum(levels.values()),
                cotrees=len(cotrees),first_levels=dict(sorted(levels.items())),
                dual_gamma_checks=gamma_count,reroots=rooted_count,shift_ratios=shifted_count,
                witness=witness)


def cuts_dual(cuts):
    return ((boundary,d,c) for boundary,c,d in cuts)


if __name__=='__main__':
    ans = [check(tree,m) for tree in TREES[:-1] for m in (2,3)]
    ans.append(check(TREES[-1],1))
    tree = S(P(1,P(2,3)),P(4,P(5,6)))
    row = check(tree,1)
    assert row["first_levels"]=={"4":1}
    adj,types,_,_ = network(tree)
    alpha = (2,3,3,3,3,3,3)
    scalar,res = rational(symmetric(adj,types,alpha,4),1)
    assert scalar==Fraction(1,24) and all(v==1 for v in res)
    row.update(alpha=alpha,value=str(scalar))
    ans.append(row)
    print(json.dumps(ans,indent=2))
