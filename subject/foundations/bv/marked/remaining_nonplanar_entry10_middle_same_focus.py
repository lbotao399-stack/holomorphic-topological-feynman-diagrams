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
mode=sys.argv[2]
if mode=='zero':vt=det(W1,[sc(x) for x in l])
else:
 X=[plus(scale(Y,z),shift(scale(-1,w))) for z,w in zip(S,W1)]
 z=[plus(sc(q[i]),shift(sc(-l[i]))) for i in range(2)]
 vt=tsprod(det(X,z),ib3)
# Independent unit vectors n and m; uniform p is also averaged.
G, nz,nb0,nt0,mz,mb,mt,pz,pb,pt=ring('nz,nb,nt,mz,mb,mt,pz,pb,pt',QQ)
M0=[G.zero,pz,G.zero,pb,G.zero,pt,G.zero,G.zero,None,G.zero,nz,nb0,nt0]
M1=M0.copy();M1[10:13]=[mz,mb,mt]
M0[8]=nt0*pt+(nz*pb+nb0*pz)/2
M1[8]=mt*pt+(mz*pb+mb*pz)/2
def conv(poly,coords):
 powers=[[G.one] for a in coords]
 for i,a in enumerate(coords):
  z=max((key[i] for key in poly),default=0)
  for j in range(z):powers[i].append(powers[i][-1]*a)
 q=G.zero
 for m,c in poly.items():q+=c*math.prod(powers[i][k] for i,k in enumerate(m) if k)
 return q
UN=[conv(q,M0) for q in ut];VM=[conv(q,M1) for q in vt]
VN=[conv(q,M0) for q in vt];UM=[conv(q,M1) for q in ut]
print('converted degree counts',[(len(x),len(y)) for x,y in zip(UN,VN)],time.time()-start,flush=True)
def df(n):return math.prod(range(n,0,-2))
@functools.cache
def spherical(a,b,c):
 if a!=b or c%2:return QQ(0)
 return QQ(2**a*math.factorial(a)*df(c-1),df(c+2*a+1))
@functools.cache
def power(n,m,k):
 da=n[0]-n[1]
 val=QQ(0)
 for j in range(k+1):
  h=j+da;i=k-j-h
  if min(h,i)<0:continue
  s=spherical(n[0]+j,n[1]+h,n[2]+i)*spherical(m[0]+h,m[1]+j,m[2]+i)
  if s:val+=QQ(math.comb(k,j)*math.comb(k-j,h),2**(j+h))*s
 return val
Lring,aL=ring('a',QQ)
L=[Lring.one,aL]
for j in range(1,2*N+16):L.append(((2*j+1)*aL*L[-1]-j*L[-2])/QQ(j+1))
@functools.cache
def multipole(n,m):
 if n[0]+m[0]!=n[1]+m[1] or (n[2]+m[2])%2:return ()
 ans=[]
 for j in range(min(sum(n),sum(m))+1):
  s=sum((coef*power(n,m,mn[0]) for mn,coef in L[j].items()),QQ(0))
  if s:ans.append((j,s))
 return tuple(ans)
def contract(f):
 q=defaultdict(lambda:QQ(0))
 for exp,c in f.items():
  s=spherical(*exp[6:])
  if not s:continue
  for j,v in multipole(exp[:3],exp[3:6]):q[j]+=c*v*s
 return q
sourceU=[nz*nz*pz*nt0,pz*(nz*mz*nt0-nz*nz*mt),-pz*nz*mz*mt]
sourceV=[G.zero,-mz*nz*pz*nt0,pz*(mz*nz*mt-mz*mz*nt0),pz*mz*mz*mt]

out=[]
for k in range(N+1):
 f=defaultdict(lambda:QQ(0))
 # Source already contains relative normal; for the p-focus U reflection and reversed normal signs cancel.
 if mode=='zero':
  uu=[nz*pz*nz*nt0,nz*pz*(mz*nt0-nz*mt),-nz*pz*mz*mt]
  vv=[G.zero,-mz*nz*pz*nt0,pz*(mz*nz*mt-mz*mz*nt0),pz*mz*mz*mt]
  sources=[[(0,e,z) for e,z in enumerate(uu)],[(0,e,z) for e,z in enumerate(vv)]]
  raddegree=4
 else:
  # u-active: z_u=pz-r*nz, z_v=pz-r*lambda*mz.
  # v-active: z_u=pz-r*lambda*mz, z_v=pz-r*nz; normal reverses.
  A=[(0,0,2*pz**3),(1,0,-3*pz**2*nz),(1,1,-pz**2*mz),(2,0,pz*nz*nz),(2,1,pz*nz*mz)]
  B=[(0,0,2*pz**3),(1,0,-pz**2*nz),(1,1,-3*pz**2*mz),(2,1,pz*mz*nz),(2,2,pz*mz*mz)]
  sources=[[(i,e,z*nt0) for i,e,z in A]+[(i,e+1,-z*mt) for i,e,z in A],
           [(i,e,-z*nt0) for i,e,z in B]+[(i,e+1,z*mt) for i,e,z in B]]
  raddegree=3
 for order,ss in enumerate(sources):
  for dr,dl,g in ss:
   if dr>k or not g:continue
   for j in range(k-dr+1):
    i=k-dr-j
    p=UN[i]*VM[j]*g if order==0 else VN[i]*UM[j]*g
    lam0=(0 if order==0 else 1) if mode=='zero' else 1
    for h,c in contract(p).items():f[h+dl+j+lam0]+=c
 assert min(f,default=0)>=0
 pos=sum((c/QQ(h+1) for h,c in f.items()),QQ(0));out.append(pos)
 print('radial k',k,pos,float(pos),time.time()-start,flush=True)

from fractions import Fraction
def cv(q,toward):return math.nextafter(float(Fraction(int(q.numerator),int(q.denominator))),toward)
for eps in (QQ(1,16),QQ(1,8)):
 pref=sum((c*eps**(k+raddegree+1)/QQ(32*(k+raddegree+1)) for k,c in enumerate(out)),QQ(0))
 M=QQ(2*450*49) if mode=='zero' else QQ(98,25)*450*261
 ratio=eps/QQ(2,5)
 err=2*M/32*eps**(raddegree+1)*ratio**(N+1)/QQ(N+raddegree+2)/(1-ratio)
 print('prefix',eps,pref,cv(pref,math.inf),'error',cv(err,math.inf),'FULL',cv(pref-err,-math.inf),cv(pref+err,math.inf),flush=True)

