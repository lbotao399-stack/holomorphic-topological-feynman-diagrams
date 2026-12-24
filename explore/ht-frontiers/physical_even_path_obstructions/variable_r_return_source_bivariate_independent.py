#!/usr/bin/env python3
"""Independent exact row-basis solve via denominator-cleared polynomials."""
import json,sys, math
import sympy as S
D=json.load(open(sys.argv[1]))
p=D['p']; pars=D['pars']; nr=len(pars)
rows=[w for w in D['rows'] if not w.get('skip')]
E=(-12083172146049004000,-4032083088037004000000)
U=(-20129310376289099889855946995000000000,-36310038766724105487104995998000000000000,-16172755750347909975305049003000000000000000)
V=(1337671338669667,1340345007669667000)
H=(1003201598399,804407604400600)
hh=pow(2,-1,p)
assert len(rows)>=64
assert tuple(-15000000000*e for e in (V[0]*H[0],V[0]*H[1]+V[1]*H[0],V[1]*H[1]))==U
def val(c,x):
    a=0
    for b in c[::-1]: a=(a*x+b)%p
    return a
def const(x):
    e,u,v,h=(val(c,x) for c in (E,U,V,H))
    assert e*u*v*h % p
    q=e*u%p
    qprime=(E[1]*u+e*(U[1]+2*U[2]*x))%p
    fac=pow(e,22,p)*pow(u,22,p)*pow(v,-5,p)%p
    # Differentiation identity for d(NY/D): common denominator D where
    # q D'/D is polynomial (the branch factors divide q individually).
    dq_overD=(22*E[1]*u+22*(U[1]+2*U[2]*x)*e-5*V[1]*(u*pow(v,-1,p)%p)*e)%p
    return e,u,q,(qprime*hh-dq_overD)%p,fac
mat=[]
for w in rows:
    z=w['z'];e,u,q,k,fac=const(z)
    assert (e,u)==(w['le'],w['UL'])
    c=[(k*pow(z,j,p)+(q*j*pow(z,j-1,p) if j else 0))%p for j in range(61)]
    mat.append(c+[fac,z*fac%p]+[a*fac%p for a in w['F']])
# Fraction-free style lower elimination: factor is row- and pivot-local;
# use backwards substitution rather than in-place Gauss-Jordan.
det=1
for i in range(63):
    j=next(j for j in range(i,len(mat)) if mat[j][i]!=0)
    if j!=i:
        mat[j],mat[i]=mat[i],mat[j]
        det=-det
    q=mat[i][i]
    det=det*q%p
    qi=pow(q,-1,p)
    for j in range(i+1,len(mat)):
        a=mat[j][i]*qi%p
        if a:
            mat[j][i:]=[(b-a*c)%p for b,c in zip(mat[j][i:],mat[i][i:])]
assert all(not any(row) for row in mat[63:])
X=[[0]*nr for i in range(63)]
for i in range(62,-1,-1):
    inv=pow(mat[i][i],-1,p)
    X[i]=[(mat[i][63+l]-sum(mat[i][j]*X[j][l] for j in range(i+1,63)))*inv%p for l in range(nr)]
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]=(c[i+j]+x*y)%p
    return c
def lagrange(Y):
    c=[0]*len(Y)
    for j,a in enumerate(Y,1):
        b,den=[1],1
        for k in range(1,len(Y)+1):
            if k!=j:
                b=mul(b,[-k,1])
                den=den*(j-k)%p
        t=a*pow(den,-1,p)%p
        c=[(x+t*y)%p for x,y in zip(c,b)]
    return c

A=X[61:]
basis=[(i,j) for i in range(8) for j in range(8-i)]
assert [(i+1,j+1000) for i,j in basis]==[tuple(v) for v in pars[:36]]
index={v:k for k,v in enumerate(basis)}
def differences(v,i,j):
    return sum((-1)**(i+j-u-t)*math.comb(i,u)*math.comb(j,t)*v[index[u,t]] for u in range(i+1) for t in range(j+1)) % p
W=[[differences(v,i,j) for i,j in basis] for v in A]
def bin_(x,i):
    return math.prod(x-k for k in range(i))*pow(math.factorial(i),-1,p)%p
def func(v,r,xi):
    return sum(t*bin_(r-1,i)*bin_(xi-1000,j) for t,(i,j) in zip(v,basis))%p
for k,(r,xi) in enumerate(pars):
    assert [func(v,r,xi) for v in W]==[A[0][k],A[1][k]]
R,U=S.symbols('r xi')
QQ=S.GF(p)
B={}
for i in range(8):
    B[i]=S.Poly(math.prod((R-1-k) for k in range(i))*pow(math.factorial(i),-1,p),R,domain=QQ)
def spec(v,xi):
    return sum((B[i]*int(t*bin_(xi-1000,j)%p) for t,(i,j) in zip(v,basis)),S.Poly(0,R,domain=QQ))
def lag(X,Y):
    c=[0]*len(Y)
    for j,(x,a) in enumerate(zip(X,Y)):
        b,den=[1],1
        for k,z in enumerate(X):
            if j!=k:
                b=mul(b,[-z,1]);den=den*(x-z)%p
        t=a*pow(den,-1,p)%p
        c=[(u+t*v)%p for u,v in zip(c,b)]
    return c
Z=list(range(50))
vals=[int(spec(W[0],t+1000).resultant(spec(W[1],t+1000)))%p for t in Z]
RG=lag(Z,vals)
while RG[-1]==0: RG.pop()
Pa=S.Poly.from_list(RG[::-1],gens=U,domain=QQ)
for xi in [997,998,999,1051,1052,1122]:
    assert int(spec(W[0],xi).resultant(spec(W[1],xi)))%p==val(RG,(xi-1000)%p)
def powrem(a,n,M):
    b=S.Poly(1,a.gen,domain=QQ)
    while n:
        if n&1: b=(b*a).rem(M)
        a=(a*a).rem(M);n//=2
    return b
def roots(M):
    if M.degree()<=0:return []
    V=S.Poly(M.gen,M.gen,domain=QQ)
    G=M.gcd(powrem(V,p,M)-V)
    _,f=S.factor_list(G)
    ans=[]
    for q,j in f:
        assert j==1 and q.degree()==1
        ans.append(int(-q.nth(0))*pow(int(q.nth(1))%p,-1,p)%p)
    return sorted(ans)
common=[]
for t in roots(Pa):
    xi=(t+1000)%p
    gg=spec(W[0],xi).gcd(spec(W[1],xi))
    common.append(dict(xi=xi,g=[int(x)%p for x in gg.all_coeffs()[::-1]],rRoots=roots(gg)))
common.sort(key=lambda w:w['xi'])
print(json.dumps(dict(p=p,rows=len(rows),cleared_minor_unit=det,diffs=W,resPoly=RG,xiRoots=[w['xi'] for w in common],common=common,fieldPairs=sum(len(w['rRoots']) for w in common))))
