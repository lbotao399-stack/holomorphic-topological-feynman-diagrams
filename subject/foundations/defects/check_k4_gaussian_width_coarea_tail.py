from itertools import permutations,product,combinations
import sympy as S
E=list(combinations(range(4),2))
def state(sig, inds):
    adj=[[] for _ in range(4)]
    for i in inds:
        a,b=E[i]
        adj[a].append((b,sig[i]))
        adj[b].append((a,sig[i]))
    seen={}
    rank=0
    pin0=False
    for a in range(4):
        if a in seen: continue
        seen[a]=1
        que=[a];bad=False
        for b in que:
            for c,s in adj[b]:
                if c not in seen: seen[c]=seen[b]*s;que.append(c)
                elif seen[c]!=seen[b]*s: bad=True
        rank+=len(que)-(not bad)
        pin0 |= bad and 0 in que
    return rank,pin0
exception=0;allchecks=0
for ch in product((-1,1),repeat=3):
    sig=(1,1,1,*ch)
    if state(sig,range(6))[0]!=4: continue
    ss={frozenset(inds):state(sig,inds) for k in range(7) for inds in combinations(range(6),k)}
    for order in permutations(range(6)):
        vals=[ss[frozenset(order[:k])] for k in range(1,7)]
        p=next(i+1 for i,it in enumerate(vals) if it[1])
        q=next(i+1 for i,it in enumerate(vals) if it[0]==4)
        assert q==p or (p,q)==(3,4)
        if q!=p:
            exception+=1
            sites=set.union(*(set(E[i]) for i in order[:3]))
            assert 0 in sites and len(sites)==3
        allchecks+=1
assert (allchecks,exception)==(5040,432)
# One triangle low, two ordinary quotient cycles.  Exact symbolic boundary.
a,b,e,c,d=S.symbols('a b e c d',positive=True)
t=S.diag(e**2*a**2*b**2,e**2*b**2,e**2,1,c,d)
C=S.Matrix([[1,-1,1,0,0,0],[1,0,0,-1,1,0],[0,1,0,-1,0,1]])
J=S.Matrix([1,0,0,0,0,0])
D=S.diag(e**-2,1,1)
M=(D*C*t*C.T).applyfunc(S.cancel)
H=(-D*C*t*J).applyfunc(S.cancel)
sol=M.subs(e,0).inv()*H.subs(e,0)
assert all(S.simplify(sol[i].diff(z))==0 for i in [1,2] for z in [a,b])
assert S.simplify(S.integrate(2*S.exp(-S.Symbol('u')**2),(S.Symbol('u'),0,S.oo)))==S.sqrt(S.pi)
print(allchecks,exception,'exception classification and exact hol block check pass')
