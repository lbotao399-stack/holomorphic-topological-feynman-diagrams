#!/usr/bin/env python3
"""Independent exact row-basis solve via denominator-cleared polynomials."""
import json,sys
D=json.load(open(sys.argv[1]))
p=D['p']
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
X=[[0]*8 for i in range(63)]
for i in range(62,-1,-1):
    inv=pow(mat[i][i],-1,p)
    X[i]=[(mat[i][63+l]-sum(mat[i][j]*X[j][l] for j in range(i+1,63)))*inv%p for l in range(8)]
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
C=[lagrange(v) for v in X[61:]]
# Independent complete field gcd check by a full Horner scan.
roots=[r for r in range(p) if val(C[0],r)==0 and val(C[1],r)==0]
special=[(r,val(C[0],r),val(C[1],r)) for r in [0,*[(-3*hh-j)%p for j in range(7)]]]
print(json.dumps(dict(p=p,rows=len(rows),cleared_minor_unit=det,coordinates=X[61:],polys=C,common_field_roots=roots,special=special)))