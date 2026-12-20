"""Exact determinant pencil and discriminant in a true K4 four-face current fiber."""
from itertools import product,combinations
from fractions import Fraction as F
import sympy as S
x,y=S.symbols('x y')
fam=((0,1,2),(0,1,3),(0,2,3),(1,2,3))
edges=((0,1),)+tuple((fam[j][i],4+j) for i in range(3) for j in range(4))
edges+=tuple((i,j) for j in (8,9) for i in range(4))

from functools import lru_cache
from math import prod
special=(13,14,17,18)
ordinary=tuple(i for i in range(len(edges)) if i not in special and i!=0)
E=(edges[0],)+tuple(e for j,k in enumerate(special) for e in ((edges[k][0],10+j),(10+j,edges[k][1])))+tuple(edges[e] for e in ordinary)
V=range(14)
B=S.Matrix([[int(k==a)-int(k==b) for a,b in E] for k in V if k])
par=list(V);tree=[]
def root(i):
    while par[i]!=i:i=par[i]
    return i
for e,(i,j) in enumerate(E):
    a,b=root(i),root(j)
    if a!=b:par[a]=b;tree.append(e)
T=B[:,tree].inv()
C=[]
for e in range(len(E)):
    if e not in tree:
        a=[0]*len(E);a[e]=1
        for j,v in zip(tree,-T*B[:,e]):a[j]=int(v)
        C.append(a)
C=S.Matrix(C)
# Candidate tops: each original subdivision vertex is a leaf of each relevant forest.
def candidates():
    ans=[]
    for t0 in combinations(ordinary,8):
        h0=tuple(e for e in ordinary if e not in t0)
        par=list(range(10))
        def rt(i):
            while par[i]!=i:i=par[i]
            return i
        def join(es):
            for e in es:
                a,b=map(rt,edges[e])
                if a==b:return False
                par[a]=b
            return True
        if not join((0,*t0)):continue
        par=list(range(10))
        if not join((0,*h0)):continue
        for bit in product((0,1),repeat=4):
            a=[1+2*j+u for j,u in enumerate(bit)]
            a.extend(9+ordinary.index(e) for e in t0)
            ans.append(tuple(a))
    return ans
tops=candidates()
assert len(tops)==7168
Fg=B[1:,:]
def det_int(M):
    a=[list(map(int,r)) for r in M.tolist()]; p=1; sign=1; n=len(a)
    for i in range(n-1):
        j=next((j for j in range(i,n) if a[j][i]),None)
        if j is None:return 0
        if j!=i:a[i],a[j]=a[j],a[i];sign=-sign
        v=a[i][i]
        for j in range(i+1,n):
            for k in range(i+1,n): a[j][k]=(v*a[j][k]-a[j][i]*a[i][k])//p
            a[j][i]=0
        p=v
    return sign*a[-1][-1]
where=[]
for t in tops:
    p=det_int(C[:,t])*det_int(Fg[:,t])
    assert abs(p)==1
    where.append((t,p))
print('signed actual fiber rooted forest / complementary tree terms',len(where),flush=True)
def fiber_test(rs,prime):
    R=[S.Integer(1)]*len(E)
    for i,r in rs.items():R[i]=S.Integer(r)
    phi=list(map(S.Integer,(0,1,4,9)))+[S.Integer(0)]*6+list(map(S.Rational,('1/2','9/4','3/4','5/2')))
    for j in range(4,10):
        i=[(e,a) for e,(a,b) in enumerate(E) if b==j]
        phi[j]=sum(phi[a]/R[e] for e,a in i)/sum(1/R[e] for e,a in i)
    J=[(phi[a]-phi[b])/R[e] for e,(a,b) in enumerate(E)]
    lam=B*S.Matrix(J)
    assert all(J) and all(lam[i-1]==0 for i in range(4,10))
    assert all(lam[i-1]!=0 for i in range(10,14))
    def M(u,v):
        p=phi[:];p[8]=u;p[9]=v
        return C*S.diag(*((p[a]-p[b])/J[e] for e,(a,b) in enumerate(E)))*C.T
    mx=M(phi[8]+1,phi[9])-M(phi[8],phi[9])
    my=M(phi[8],phi[9]+1)-M(phi[8],phi[9])
    assert mx.rank()==my.rank()==2
    Xs=[phi[8]+S.Rational(k,10) for k in range(3)]
    Ys=[phi[9]+S.Rational(k,10) for k in range(3)]
    U=S.factor(S.interpolate([(a,S.interpolate([(b,M(a,b).det()) for b in Ys],y)) for a in Xs],x))
    extra=(phi[8]-S.Rational(1,7),phi[9]+S.Rational(1,7))
    assert S.cancel(U.subs(dict(zip((x,y),extra)))-M(*extra).det())==0
    dd=S.Poly(S.discriminant(U,y),x).monic()
    assert dd.degree()==4 and S.gcd(dd,dd.diff()).degree()==0
    def ring(a):
        a=S.Rational(a);return int(a.p)*pow(int(a.q),-1,prime)%prime
    # Evaluate Wick covariances independently with the original grounded graph.
    gs=[ring(1/r) for r in R]
    LL=[[sum(int(B[i,e])*int(B[j,e])*gs[e] for e in range(len(E)))%prime for j in range(13)]+[int(i==j) for j in range(13)] for i in range(13)]
    for i in range(13):
        j=next(j for j in range(i,13) if LL[j][i]);LL[i],LL[j]=LL[j],LL[i]
        a=pow(LL[i][i],-1,prime)
        LL[i]=[a*u%prime for u in LL[i]]
        for j in range(13):
            if j!=i and LL[j][i]:
                a=LL[j][i]
                LL[j]=[(u-a*v)%prime for u,v in zip(LL[j],LL[i])]
    G=[[gs[e]*sum(int(B[i,e])*LL[i][13+j] for i in range(13))%prime for j in range(13)] for e in range(len(E))]
    cov=[[sum(G[e][i]*int(B[i,f]) for i in range(13))*gs[f]*pow(2,-1,prime)%prime for f in range(len(E))] for e in range(len(E))]
    @lru_cache(maxsize=400000)
    def wick(A):
        return 1 if not A else sum(cov[A[0]][f]*wick((*A[1:k],*A[k+1:])) for k,f in enumerate(A[1:],1))%prime
    inv=[ring(1/j) for j in J]; out=0
    for A,sgn in where:
        out=(out+sgn*wick(A)*prod(inv[e] for e in A))%prime
    assert out and ring(U.subs({x:phi[8],y:phi[9]}))
    print('actual nonzero-source elliptic fiber pencil',phi[8:10], 'prime/status',prime,out,flush=True)
    print('square-free quartic monic',dd.as_expr(),flush=True)
fiber_test({1:2,2:3,3:4,4:2,5:2,6:5,7:3,8:2,23:2,24:3},10007)
fiber_test({1:1,2:2,3:3,4:4,5:3,6:2,7:4,8:1,22:3,23:2},10009)
