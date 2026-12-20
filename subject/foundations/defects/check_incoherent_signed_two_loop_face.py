"""Literal Gaussian and separated-rate checks for a signed two-loop face."""
from itertools import combinations
import sympy as S
import numpy as np
import mpmath as mp

p,b=S.symbols("p b", positive=True)
X,Y,r,s=S.symbols("X Y r s",positive=True)
t=S.Matrix([X*r,b,Y*s,X*(1-r),Y*(1-s)])
H=S.Matrix([[-1,0,0],[0,-1,0],[0,0,-1],[1,-1,0],[0,1,-1]])
G=S.Matrix([[-1,0,0],[0,-1,0],[0,0,-1],[1,1,0],[0,1,1]])
Ch=S.Matrix([[1,-1,0,1,0],[0,1,-1,0,1]])
Cr=S.Matrix([[1,1,0,1,0],[0,1,1,0,1]])
Afix=S.Rational(1,3)
w=2*Afix
h=S.Matrix([1,1,1,0,0])*Afix
lam=S.Matrix([2,-1,3])
assert t.jacobian((b,X,Y,r,s)).det()==-X*Y

for point in [(S.Rational(1,3),3,6,S.Rational(2,3),S.Rational(1,2)),
              (S.Rational(2,5),2,3,S.Rational(1,4),S.Rational(5,7)),
              (S.Rational(1,7),1,9,S.Rational(2,5),S.Rational(4,9))]:
    sub=dict(zip((b,X,Y,r,s),point))
    tt=t.subs(sub)
    dt=t.jacobian((X,Y,r,s)).subs(sub)
    W=S.diag(*[1/u for u in tt])
    Ah=H.T*W*H
    Ar=G.T*W*G
    Jh=W*H*Ah.inv()*lam
    Jr=W*(h-G*Ar.inv()*G.T*W*h)
    energy=(Jr.T*W.inv()*Jr)[0]
    U_h=S.prod(tt)*Ah.det()
    U_r=S.prod(tt)*Ar.det()
    Ph=-Ch*S.diag(*Jh)*dt
    Pr=-Cr*S.diag(*Jr)*dt
    raw_mean=S.Matrix.vstack(Ph,Pr).det()
    co=W*G*Ar.inv()*G.T*W/2
    raw=S.zeros(5,5)
    for i,j in combinations(range(5),2):
        raw[i,j]=co[i,j]*Cr[:,[i,j]].det()
        raw[j,i]=-raw[i,j]
    pulled=dt.T*raw*dt
    raw_cov=Ph[:,[2,3]].det()*pulled[0,1]
    f=(1+b/X+b/Y).subs(sub)
    ex=(w*w*(1/X+1/Y)).subs(sub)/f
    assert energy==ex
    common=(lam[0]*lam[2]/(X*Y)**S.Rational(3,2)).subs(sub)
    assert S.simplify(-raw_mean/(U_h*S.sqrt(U_r))-common*w*w/f**S.Rational(7,2))==0
    assert S.simplify(-raw_cov/(U_h*S.sqrt(U_r))-common*point[0]/(2*f**S.Rational(5,2)))==0
print("Three exact literal signed Gaussian controls: exponent, real mean, covariance and face sign.")

mp.mp.dps=45
z=mp.sqrt(8)
coll=(mp.mpf(2)/3)*(z-7*mp.atan(1/z))
raw = (mp.mpf(2)/3)*mp.quad(lambda x:(x-2)/((x+1)**2*mp.sqrt(3*x+2)),[2,mp.inf])
assert abs(raw-coll)<mp.mpf("1e-20"), (raw,coll)
print("Collision value at A=0 (unit lambda product):",mp.nstr(coll,24))

nodes,weights=np.polynomial.legendre.leggauss(120)
def grid(parts):
    coords=[]; wgts=[]
    for a,b in zip(parts,parts[1:]):
        coords.extend((b+a)/2+(b-a)/2*nodes)
        wgts.extend((b-a)/2*weights)
    return np.asarray(coords),np.asarray(wgts)
def kept_width(u,b,L):
    return np.maximum(0,np.minimum(1-b/u,L/u)-np.maximum(b/u,1-L/u))
def finite(e,L,w):
    x,wt=grid([2*e,L+e,2*L])
    X,Y=np.meshgrid(x,x,indexing='ij')
    uu=1/X+1/Y
    f=1+e*uu
    wx=wt*kept_width(x,e,L)
    return np.einsum('i,j,ij->',wx,wx,np.exp(-w*w*uu/f)*(w*w*f**(-3.5)+e/2*f**(-2.5))/(X*Y)**1.5)
def lim(L,w):
    return float((w*mp.quad(lambda x:mp.exp(-w*w/x)/x**mp.mpf('1.5'),[0,L])
                + w*mp.quad(lambda x:(2*L/x-1)*mp.exp(-w*w/x)/x**mp.mpf('1.5'),[L,2*L]))**2)
max_rel=0
for L in (1,3):
    for w in (.3,.7,1.3):
        B=lim(L,w)
        for e in (.1,.02,.005,.001):
            F=finite(e,L,w)
            bound=33*np.pi*e/(w*w)
            max_rel=max(max_rel,abs(F-B)/bound)
            assert abs(F-B)<bound
print("24 deterministic quadratures inside rigorous rate; max error/bound",max_rel)
print("Separated small-A limit samples at fixed L=1:",[lim(1,w) for w in (.2,.02,.002)])
