import sympy as S
from sympy.polys.domains import QQ, QQ_I
from sympy.polys.matrices.domainmatrix import DomainMatrix
from itertools import product
from math import comb
r=S.Rational
angles=[((1-t*t)/(1+t*t),2*t/(1+t*t)) for t in [r(j,10) for j in range(1,9)]]
M=S.Matrix([[a**(2*j) for a,b in angles] for j in range(8)])
WL=M.inv()*S.Matrix([r(1,2*j+1) for j in range(8)])
WA=M.inv()*S.Matrix([r(comb(2*j,j),4**j) for j in range(8)])
rots=[]
for ((mu,sv),wl),((c,s),wa),(sg1,sg2,sg3) in product(zip(angles,WL),zip(angles,WA),product((-1,1),repeat=3)):
    mu*=sg1;c*=sg2;s*=sg3
    rows=((mu*c,-s,sv*c),(mu*s,c,sv*s),(-sv,r(0),mu))
    rots.append(([[QQ.convert(v) for v in row] for row in rows],QQ.convert(wl*wa/8)))
assert sum(w for R,w in rots)==1
q0=QQ.convert(0); q1=QQ.convert(1); zi=QQ_I(0,0)
def shape_value(c,si):
    points=[[q0,q0,q1],[QQ.convert(r(3,4)),q0,q0],[QQ.convert(r(3,4)*c),QQ.convert(r(3,4)*si),q1],[q0,q0,q0]]
    N=0
    rr={(0,1):QQ.convert(r(5,4)),(0,2):QQ.convert(r(3,4)),(0,3):q1,(1,3):QQ.convert(r(3,4)),(2,3):QQ.convert(r(5,4))}
    def dist(i,j):return rr[tuple(sorted((i,j)))]
    for R,weight in rots:
        proj=[[sum((v*w for v,w in zip(pt,row)),q0) for row in zip(*R)] for pt in points]
        Z=[QQ_I(x,y) for x,y,u in proj];B=[QQ_I(x,-y) for x,y,u in proj]
        U=[QQ_I(u,0) for x,y,u in proj]
        def edge(i,j,D):
            X=[zi]*6; uu=(U[i]-U[j])*D; zz=-2*(B[i]-B[j])*D
            if i<3:X[2*i]+=uu;X[2*i+1]+=zz
            if j<3:X[2*j]-=uu;X[2*j+1]-=zz
            return X
        def star(i,j,k):
            a,b,w=dist(i,k),dist(j,k),dist(i,j);L=a+b+w
            za=B[i]-B[k];zb=B[j]-B[k]
            J=(U[i]-U[k])*zb-(U[j]-U[k])*za
            ca=2*J*(L+a)/(a**3*b*w*L**2)
            cb=2*J*(L+b)/(a*b**3*w*L**2)
            A=edge(i,k,ca);Bb=edge(j,k,cb)
            C=2/(a*b*w*L)
            if i<3:A[2*i]-=C*zb
            if j<3:A[2*j]+=C*za
            if k<3:A[2*k]+=C*(zb-za)
            return [x+y for x,y in zip(A,Bb)]
        rows=[star(0,1,3),star(2,3,0),edge(0,1,1/dist(0,1)**3),edge(1,2,q1),edge(2,3,1/dist(2,3)**3),
              [f for i in range(3) for f in (Z[i]/2,U[i])]]
        D=DomainMatrix(rows,(6,6),QQ_I).det()
        test=Z[2]*Z[0]**2*(Z[0]-Z[1])
        N+=weight*(D*test).x
    return S.Rational(N.numerator,N.denominator)
pts=[]
for t in map(S.Rational,[0,"1/2",1,2,3,"1/3",4,5,6]):
    c=(1-t*t)/(1+t*t);si=2*t/(1+t*t)
    val=shape_value(c,si)
    print(c,val,flush=True)
    pts.append((c,val))
x=S.symbols("x")
f=S.factor(S.interpolate(pts[:8],x))
assert all(f.subs(x,c)==v for c,v in pts)
print("exact orientation numerator:",f,flush=True)
h=S.symbols("h")
coeff=S.Poly(f.subs(x,S.Rational(17,9)-S.Rational(26,9)*h),h)
k=S.Rational(9,13)
v={-1:S.Matrix([0,1/(1-k)]),0:S.Matrix([1,0])}
for j in range(4):
    v[j+1]=(2*j*(2-k)*v[j]-(2*j-1)*(1-k)*v[j-1])/(2*j+1)
ke=S.zeros(2,1)
for (j,),c in coeff.terms():ke+=c*v[j-1]
print("elliptic linear coefficient vector, before 4/(13/4)^(3/2):",ke,flush=True)

K=S.elliptic_k(k); E=S.elliptic_e(k)
pred=(4/(S.Rational(13,4)**S.Rational(3,2))*(ke[0]*K+ke[1]*E)).evalf(40)
import mpmath as mp
mp.mp.dps=45
ff=S.lambdify(x,f,"mpmath")
direct=mp.quad(lambda phi:ff(mp.cos(phi))/(mp.mpf(17)/8-mp.mpf(9)/8*mp.cos(phi))**mp.mpf("1.5"),[0,mp.pi,2*mp.pi])
print("azimuth direct value:",mp.nstr(direct,38),flush=True)
print("elliptic value:",pred,flush=True)
assert abs(direct-mp.mpf(str(pred)))<mp.mpf("1e-38")
