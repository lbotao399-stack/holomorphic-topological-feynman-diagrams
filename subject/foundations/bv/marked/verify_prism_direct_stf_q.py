import numpy as np
from math import pi
edges=((0,1),(0,2),(0,3),(1,2),(1,4),(2,5))
def integr(x):
    x=np.concatenate((x,np.zeros_like(x[:,:1])),axis=1)
    z=x[:,:,0]+1j*x[:,:,1]; u=x[:,:,2]
    out=np.zeros((len(x),6,6),dtype=complex)
    for j,(a,b) in enumerate(edges):
        e=x[:,a]-x[:,b]; r=np.linalg.norm(e,axis=1)
        f=e[:,2]/r**3; g=-2*(e[:,0]-1j*e[:,1])/r**3
        out[:,j,2*a]=f;out[:,j,2*a+1]=g
        if b<3:out[:,j,2*b]=-f;out[:,j,2*b+1]=-g
    rad=np.linalg.norm(x,axis=2); c=x[:,3]-x[:,4]; cr=np.linalg.norm(c,axis=1)
    bottom=-2*(u[:,3]*np.conj(z[:,4])-u[:,4]*np.conj(z[:,3]))/(rad[:,3]*rad[:,4])**3
    return (z[:,0]-z[:,1])**2*z[:,3]**2*np.linalg.det(out)*bottom/cr**3

def raw(x,avg):
    x=np.concatenate((x,np.zeros_like(x[:,:1])),axis=1)
    r=[x[:,a]-x[:,b] for a,b in edges]
    U=x[:,0]-x[:,1]; V=x[:,3]; D=x[:,4]
    r01,r02,r03,r12,r14,r25=r
    A=np.stack([np.cross(r01,r03),np.cross(r12,r14),np.cross(r02,r25),np.cross(V,D)],axis=1)
    B=np.stack([np.cross(r02,r03),np.cross(r01,r14),np.cross(r12,r25),np.cross(V,D)],axis=1)
    R=np.prod([np.linalg.norm(v,axis=1)**3 for v in r],axis=0)
    R*=np.linalg.norm(V,axis=1)**3*np.linalg.norm(D,axis=1)**3*np.linalg.norm(V-D,axis=1)**3
    if not avg:
        def zz(y): return y[...,0]+1j*y[...,1]
        return 16*zz(U)**2*zz(V)**2*(np.prod(np.conj(zz(A)),axis=1)-np.prod(np.conj(zz(B)),axis=1))/R
    from itertools import combinations
    ij=list(combinations(range(4),2))
    def dot(a,b): return np.sum(a*b,axis=-1)
    UU=dot(U,U); UV=dot(U,V); VV=dot(V,V)
    def f(C):
        CU=np.einsum("bki,bi->bk",C,U);CV=np.einsum("bki,bi->bk",C,V)
        SC1=0.; SC2=0.; SC3=0.
        for i,j in ij:
            k,l=[z for z in range(4) if z not in (i,j)]
            SC1+=CU[:,i]*CU[:,j]*CV[:,k]*CV[:,l]
            t=(UU*CV[:,k]*CV[:,l]+VV*CU[:,k]*CU[:,l]+2*UV*(CU[:,k]*CV[:,l]+CV[:,k]*CU[:,l]))/6
            SC2+=dot(C[:,i],C[:,j])*t
            SC3+=dot(C[:,i],C[:,j])*dot(C[:,k],C[:,l])
        return SC1/6-(6/7)*SC2/6+(3/35)*SC3/6*(UU*VV+2*UV**2)/3
    return (256/9)*(f(A)-f(B))/R
v=np.random.default_rng(2).normal(size=(150,5,3))
assert np.max(abs(integr(v)-raw(v,False))) <1e-13

print('150 direct wedge comparisons pass')
rows=[];ww=[]
cs,ws=np.polynomial.legendre.leggauss(7)
for z,w in zip(cs,ws):
    r=(1-z*z)**.5
    for ph in np.arange(13)*2*pi/13:
        u,v=np.cos(ph),np.sin(ph)
        rows.append([[z*u,-v,r*u],[z*v,u,r*v],[-r,0,z]])
        ww.append(w/26)
X=np.random.default_rng(7).normal(size=(30,5,3))
Xp=np.einsum("bmi,rij->brmj",X,np.array(rows)).reshape((-1,5,3))
num=raw(Xp,False).reshape((len(X),len(ww)))@ww
an=raw(X,True)
print("direct determinant vs two-term helicity checked 150 shapes")
print("7x13 rotation cubature vs STF, 30 shapes max absolute",np.max(abs(num-an)),"max relative",np.max(abs((num-an)/an)))
assert np.max(abs(num-an))<2e-14

