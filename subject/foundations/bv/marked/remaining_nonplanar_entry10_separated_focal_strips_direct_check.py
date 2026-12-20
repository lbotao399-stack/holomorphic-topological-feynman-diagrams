import numpy as np
from math import pi,sqrt,comb
from scipy.special import ellipk,ellipe
from numpy.polynomial.legendre import leggauss
LL=np.array([[0,0,1],[-2,2j,0]],complex)
EE=np.array([[0,1],[-1,0]])
def S_fast(X,ends):
    P=np.stack([X[:,i] if i>=0 else np.zeros_like(X[:,0]) for i in ends],axis=1)
    rows=[P[:,0]-P[:,1],P[:,0]-P[:,2],P[:,1]-P[:,2]]
    r=np.stack([np.linalg.norm(v,axis=1) for v in rows],axis=1)
    peri=r.sum(axis=1)
    M=np.broadcast_to(np.eye(3),(len(X),3,3)).copy()
    for j,v in enumerate(rows):
        W=(1/(r[:,j]*peri)+1/r[:,j]**2)
        M-=W[:,None,None]*v[:,:,None]*v[:,None,:]
    K=LL@M@LL.T@EE
    out=np.zeros((len(X),6),complex)
    for i,a in enumerate(ends):
        if a<0:continue
        j,k=[v for v in range(3) if v!=i]
        v=(P[:,j]-P[:,k])@LL.T
        out[:,2*a:2*a+2]=(-1)**(i+1)*np.einsum("bij,bj->bi",K,v)/(peri*np.prod(r,axis=1))[:,None]
    return out
def S_weighted(X,ends):
    P=np.stack([X[:,i] if i>=0 else np.zeros_like(X[:,0]) for i in ends],axis=1)
    sides=((0,1),(0,2),(1,2)); ds=np.stack([P[:,i]-P[:,j] for i,j in sides],axis=1)
    r=np.linalg.norm(ds,axis=-1);peri=r.sum(axis=-1)
    ic=np.einsum('bi,bij->bj',r[:,[2,1,0]],P)/peri[:,None]
    hv=(ic[:,0]+1j*ic[:,1])
    ec=np.array([1,1j,0])
    numer=P@LL.T
    denom=peri*np.prod(r,axis=1)
    opposite=P[:,[2,1,0]]
    dl=(opposite-ic[:,None,:])@ec
    out=np.zeros((len(X),6),complex)
    for i,jx in enumerate(ends):
        if jx<0:continue
        j,k=[v for v in range(3) if v!=i]
        Q=numer[:,j]-numer[:,k]
        B=Q[:,1,None]*LL[0]-Q[:,0,None]*LL[1]
        b0=numer[:,j,0]*numer[:,k,1]-numer[:,j,1]*numer[:,k,0]
        BD=np.einsum('bi,bji->bj',B,ds)
        BI=np.sum(B*ic,axis=1)+b0
        for f in (0,1):
            A=LL[f];A0=-numer[:,i,f]
            sg=(-1)**(i+1)
            h=2*sg*(ds@A)*BD
            tr=2*sg*(B@A)
            g=sg*((A@ec)*BI+(B@ec)*(ic@A+A0))
            I0=(tr-np.sum(h*(1/(r*peri[:,None])+1/r**2),axis=1))/(2*denom)
            I1=hv*I0+np.sum(h*dl/(r*peri[:,None]),axis=1)/(2*denom)+g/denom
            out[:,2*jx+f]=I1
    return out

def density(u,v,p):
 z=lambda x:x[:,0]+1j*x[:,1]
 H=np.stack((u,p,v),axis=1)
 a=S_weighted(H,(0,1,-1))[:,:2];b=S_fast(H,(0,1,-1))[:,:2]
 c=S_weighted(H,(2,1,-1))[:,4:];d=(v@LL.T)/np.linalg.norm(v,axis=1)[:,None]**3
 det=lambda x,y:x[:,0]*y[:,1]-x[:,1]*y[:,0]
 return z(u)*z(p)*(z(u)+z(v))*(u[:,2]-v[:,2])*det(a,b)*det(c,d)
rr=[];w0=[]
for q,w in zip(*leggauss(10)):
 s=np.sqrt(1-q*q)
 for phi in np.arange(40)*2*pi/40:
   u,v=np.cos(phi),np.sin(phi)
   rr.append([[q*u,-v,s*u],[q*v,u,s*v],[-s,0,q]])
   w0.append(w/80)
rot=np.array(rr);w0=np.array(w0)
import sympy as S,math,functools,sys,time
from fractions import Fraction
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from collections import defaultdict
W, X,Y,bX,bY,U,V,A,Z,C,D,ne,nb,nt=ring('x,y,bx,by,u,v,A,s,C,D,ne,nb,nt',QQ)
N=int(sys.argv[1]);start=time.time()
# c,d are n·p,n·u; the next three variables are n·e,n·ebar,n·top.
G=[[1,Z,Y,bY,V],[Z,A,X,bX,U],[Y,X,0,2,0],[bY,bX,2,0,0],[V,U,0,0,1]]
@functools.cache
def wick(a):
 total=sum(a)
 if not total:return W.one
 if total%2:return W.zero
 a=list(a);i=next(j for j in range(5) if a[j]);a[i]-=1
 q=W.zero
 for j,n in enumerate(a):
  if n and G[i][j]:
   a[j]-=1;q+=n*G[i][j]*wick(tuple(a));a[j]+=1
 return q/QQ(total+1)
def ave(f):
 q=W.zero
 for a,c in f.items():q+=W.term_new(a[:8]+(0,)*5,c)*wick(a[8:])
 return q
def tsprod(A,B):
 return [sum((A[j]*B[i-j] for j in range(i+1)),W.zero) for i in range(N+1)]
def seriesbin(c,d,q):
 # (1-2ct+dt²)^q
 vals=[W.one]
 for j in range(1,N+1):
  vals.append((-2*(q-j+1)*c*vals[-1]+(2*q-j+2)*d*(vals[-2] if j>1 else W.zero))/QQ(j))
 return vals
def inv(A):
 ret=[W.one/QQ(A[0].const())]
 for i in range(1,N+1):
  ret.append(-sum((A[j]*ret[i-j] for j in range(1,i+1)),W.zero)/QQ(A[0].const()))
 return ret
bb=seriesbin(C,1,QQ(1,2));ib=seriesbin(C,1,QQ(-1,2));ib2=tsprod(ib,ib);ib3=tsprod(ib,ib2)
bb[0]+=1
if N:bb[1]+=1
ip=inv(bb);ip2=tsprod(ip,ip);ip3=tsprod(ip,ip2)
d1=[-x for x in tsprod(ib,ip2)]
d2a=tsprod(ib2,ip3);d2b=tsprod(ib3,ip2)
d2=[-2*x-y for x,y in zip(d2a,d2b)]


bn=-2*bY*nt+2*V*nb
l=(nt,-2*nb);q=(V,-2*bY);LB=(-2*bY,0);Le=(0,-4);Be=4*V
def sc(x):return [x]+[W.zero]*N
def scale(c,k):return [c*z for z in k]
def plus(*a):return [sum((v[i] for v in a),W.zero) for i in range(N+1)]
def shift(a):return [W.zero]+a[:N]
def det(a,b):return plus(tsprod(a[0],b[1]),scale(-1,tsprod(a[1],b[0])))
ibip=tsprod(ib,ip)
wb=plus(ibip,ib2);j=scale(ne+Y,ip)
Sp=[plus(sc(-LB[i]),scale(bn*l[i],plus(sc(W.one),shift(ip))),shift(scale(-bn*q[i],wb)),shift(shift(scale(bn*l[i],wb)))) for i in range(2)]
S=[tsprod(z,ibip) for z in Sp]
GP=[plus(shift(shift(scale(bn*l[i],tsprod(j,ibip)))),
         shift(scale(-bn*q[i],tsprod(j,ibip))),
         scale(-bn*l[i],tsprod(plus(sc(Y),shift(scale(-1,j))),ip)),
         scale(-Le[i]*bn,ip),
         scale(-Be,plus(scale(l[i]+q[i],ip),sc(-l[i]))))
    for i in range(2)]
W1=[plus(tsprod(j,z),tsprod(g,ibip)) for z,g in zip(S,GP)]
ut=tsprod(det(GP,Sp),tsprod(ib2,ip2))

V0=det(W1,[sc(x) for x in l])
X=[plus(scale(Y,z),shift(scale(-1,w))) for z,w in zip(S,W1)]
zz=[plus(sc(q[i]),shift(sc(-l[i]))) for i in range(2)]
VP=tsprod(det(X,zz),ib3)

X=W.gens[0]
mode=sys.argv[2]
sf=(mode[1]=='p'); ua=(mode[0]=='u')
rad=1 if sf else 2 if ua else 0
if ua:
 Sfac=ut
 source=[ne*X,ne**2] if not sf else [Y*(2*Y-X),-ne*(3*Y-X),ne**2]
 normal=[-U,nt]
else:
 Sfac=VP if sf else V0
 source=[2*Y-X,-ne] if sf else [X,ne]
 normal=[U,-nt]
h1=source
source=[W.zero]*(len(h1)+1)
for i,c in enumerate(h1):
 for j,d in enumerate(normal):source[i+j]+=c*d
mixed=seriesbin(D,A,QQ(-1,2))
rest=tsprod(Sfac,(source+[W.zero]*(N+1))[:N+1])
AV=[]
for k in range(N+1):
 z=sum((rest[k-j]*mixed[j]*A**(k-j) for j in range(k+1)),W.zero)
 AV.append(ave(z))
if mode=='v0':assert AV[0]==0
print('focal moving moments',mode,[len(q) for q in AV],time.time()-start, flush=True)
Yring,xx,yy,bxx,byy,uu,vv,aa,bb,pp=ring('x,y,bx,by,u,v,a,b,P',QQ)
l=(uu,-2*bxx);p=(vv,-2*byy);B=-2*byy*uu+2*vv*bxx
LB=(-2*byy,0);Le=(0,-4);Be=4*vv
E=[LB[i]*aa**2*bb**2*pp-B*((l[i]-p[i])*aa**2*(bb+pp)+l[i]*bb**2*(aa+pp)) for i in range(2)]
F=[B*(-aa*(l[i]-p[i])*(xx+aa*yy)+bb*l[i]*(yy*pp-xx-aa*yy))+aa*bb*pp*(Le[i]*B+Be*(l[i]+aa*p[i]-pp*l[i])) for i in range(2)]

if not ua:
 UN=xx*yy*(F[0]*E[1]-F[1]*E[0]) if not sf else (yy-xx)*yy*(F[0]*E[1]-F[1]*E[0])
 dext=(5,5,5)
elif not sf:
 UN=-yy*((xx+aa*yy)*(E[0]*l[1]-E[1]*l[0])+aa*bb*(F[0]*l[1]-F[1]*l[0]))
 dext=(6,3,3)
else:
 h0=(p[0]-l[0],p[1]-l[1])
 JA=aa*bb*(F[0]*h0[1]-F[1]*h0[0])-(pp*yy-xx-aa*yy)*(E[0]*h0[1]-E[1]*h0[0])
 UN=yy*JA
 dext=(3,6,3)
Rring,r2,s0=ring('r2,s',QQ)
def factorial2(n):return math.prod(range(n,0,-2))
@functools.cache
def mom0(u,v,k):
 res=Rring.zero
 for h in range(0,u+1,2):
  j=u-h+v
  if j%2:continue
  c=QQ(math.comb(u,h)*factorial2(h-1)*factorial2(2*k-1)*factorial2(j-1),factorial2(h+2*k+j+1))
  res+=c*r2**(h//2+k)*s0**(u-h)
 return res
@functools.cache
def mom(m):
 x,y,bx,by,ut,pt,A0,s1=m
 r=min(x,bx);s=min(y,by);k=x+y-r-s
 q=Rring.zero
 for i in range(r+1):
  for j in range(s+1):
   for h in range(k+1):
    for h2 in range(0,k-h+1,2):
     c=math.comb(r,i)*math.comb(s,j)*math.comb(k,h)*math.comb(k-h,h2)*(-1)**(i+j+h+h2//2)
     q+=c*(r2+s0**2)**(r-i)*s0**(k-h-h2)*mom0(ut+2*i+h,pt+2*j+h,h2//2)
 return q*(r2+s0**2)**A0*s0**s1
Zring,xi,eta=ring('xi,eta',QQ)
pA=xi;pB=eta;pP=1+xi+eta
pS=(1+xi**2-eta**2)/2;pR=xi**2-pS**2
@functools.cache
def mono(*m):return pA**m[0]*pB**m[1]*pP**m[2]
@functools.cache
def monors(q):return sum((c*pR**m[0]*pS**m[1] for m,c in q),Zring.zero)

results=[]
for k,A2 in enumerate(AV):
 groups=defaultdict(lambda:Rring.zero)
 for m,c in UN.items():
  for l,d in A2.items():
   rr=tuple(m[i]+l[i] for i in range(6))+l[6:8]
   assert rr[0]+rr[1]==rr[2]+rr[3]
   groups[m[6:]]+=c*d*mom(rr)
 out=sum((mono(*m)*monors(tuple(sorted(c.items()))) for m,c in groups.items()),Zring.zero)
 results.append(out)
 print('strip order',k,'terms',len(out),time.time()-start,flush=True)


nodes,wq=leggauss(7);phi=2*np.pi*np.arange(15)/15
n=np.stack(((np.sqrt(1-nodes**2)[:,None]*np.cos(phi)).flatten(),(np.sqrt(1-nodes**2)[:,None]*np.sin(phi)).flatten(),np.repeat(nodes,len(phi))),axis=1)
wn=np.repeat(wq,len(phi))/(2*len(phi));ns=len(n)
vec=np.einsum('rij,i->rj',rot,[0.,0.,1.]);top=rot[:,:,2]
assert np.max(abs(np.einsum('ri,rj,r->ij',top,top,w0)-np.eye(3)/3))<1e-14
for aq,bq in [(QQ(3,4),QQ(7,8)),(QQ(3,2),QQ(5,4)),(QQ(5,4),QQ(2))]:
 aa,bb=float(aq),float(bq);ss=(aa*aa+1-bb*bb)/2;rho=sqrt(aa*aa-ss*ss);P=1+aq+bq
 den=aq**dext[0]*bq**dext[1]*P**dext[2]
 wvec=np.einsum('rij,i->rj',rot,[rho,0.,ss])
 t=1/1024
 p=np.repeat(vec,ns,axis=0);w=np.repeat(wvec,ns,axis=0);nn=np.tile(n,(len(rot),1))
 x=t*nn
 if sf:x=p-x;w=p-w
 u,v=(x,w) if ua else (w,x)
 integrand=density(u,v,p)/np.linalg.norm(u-v,axis=1)
 direct=aa*t**(2-rad)*(w0@(integrand.reshape(-1,ns)@wn))
 pref=sum(float(poly.evaluate(xi,aq).evaluate(0,bq)/(den*aq**(2*k)))*t**k for k,poly in enumerate(results))
 print('single focus direct projected',mode,aq,bq,direct,pref,abs(direct-pref),flush=True)
 assert abs(direct-pref)<1e-8
