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
G,nz,nb0,nt0,mz,mb,mt,pz,pb,pt,L=ring('nz,nb,nt,mz,mb,mt,pz,pb,pt,L',QQ)
M0=[G.zero,pz,G.zero,pb,G.zero,pt,G.zero,G.zero,None,G.zero,nz,nb0,nt0]
M1=M0.copy();M1[10:13]=[mz,mb,mt]
dn=nt0*pt+(nz*pb+nb0*pz)/2;dm=mt*pt+(mz*pb+mb*pz)/2
nm=nt0*mt+(nz*mb+nb0*mz)/2
M0[8]=dn;M1[8]=dm
def conv(poly,coords):
 powers=[[G.one] for a in coords]
 for i,a in enumerate(coords):
  z=max((key[i] for key in poly),default=0)
  for j in range(z):powers[i].append(powers[i][-1]*a)
 q=G.zero
 for m,c in poly.items():q+=c*math.prod(powers[i][k] for i,k in enumerate(m) if k)
 return q
UN=[conv(q,M0) for q in ut];UM=[conv(q,M1) for q in ut]
mode=sys.argv[2]
sel=VP if mode=='0p' else V0
VN=[conv(q,M0) for q in sel];VM=[conv(q,M1) for q in sel]
C=dn+L*dm;D=1+L**2+2*L*nm
K=[G.one,C]
for j in range(1,N):K.append(((2*j+1)*C*K[-1]-j*D*K[-2])/QQ(j+1))
def df(n):return math.prod(range(n,0,-2))
@functools.cache
def spherical(a,b,c):
 if a!=b or c%2:return QQ(0)
 return QQ(2**a*math.factorial(a)*df(c-1),df(c+2*a+1))
def key(e):
 return (e[0]-e[1], e[2]%2,e[3]-e[4],e[5]%2,e[6]-e[7],e[8]%2)
def kd(f):
 groups=defaultdict(list)
 for e,c in f.items():groups[key(e)].append((e,c))
 return groups
kd0=[kd(v) for v in K]
def match(x):return (-x[0],x[1],-x[2],x[3],-x[4],x[5])
@functools.cache
def factor(a,b,c,d,e,f,g,h,i):
 return spherical(a,b,c)*spherical(d,e,f)*spherical(g,h,i)
def contract(A,B,shift0):
 sm=QQ(0)
 for e,c in A.items():
  buf=B.get(match(key(e)),())
  for f,d in buf:
   z=factor(e[0]+f[0],e[1]+f[1],e[2]+f[2],e[3]+f[3],e[4]+f[4],e[5]+f[5],e[6]+f[6],e[7]+f[7],e[8]+f[8])
   if z:sm+=c*d*z/QQ(e[9]+f[9]+shift0+1)
 return sm
SS=[]
for order in (0,1):
 UZ,VZ,Lu,Lv=(nz,mz,G.one,L) if order==0 else (mz,nz,L,G.one)
 if mode=='0p':
  source=[Lu*UZ*pz**2,Lu*UZ*pz*(Lu*UZ-Lv*VZ)]
 else:
  source=[pz**3,pz**2*(Lv*VZ-2*Lu*UZ),pz*(Lu**2*UZ**2-Lu*Lv*UZ*VZ)]
 normal=[-pt,nt0+L*mt]
 ss=[G.zero]*(len(source)+1)
 for j,c in enumerate(source):
  for k,b in enumerate(normal):ss[j+k]+=c*b
 SS.append(ss)
out=[]
for k in range(N+1):
 ans=QQ(0)
 for order,ss in enumerate(SS):
  el=(1 if mode=='0p' else order)
  for t,g in enumerate(ss):
   if t>k:continue
   for w in range(k-t+1):
    for j in range(k-t-w+1):
     i=k-t-w-j
     if order==0:A=UN[i]*VM[j]*g;ssmall=j
     else:A=UM[i]*VN[j]*g;ssmall=i
     ans+=contract(A,kd0[w],el+ssmall)
 out.append(ans)
 print('cross',mode,k,ans,float(ans),time.time()-start,flush=True)

eps0=QQ(sys.argv[3]);sig=QQ(1,3);rad=4 if mode=='0p' else 2
J=30
h=sum((QQ(2,(2*i+1)*3**(2*i+1)) for i in range(J+1)),QQ(0))+QQ(2,(2*J+3)*3**(2*J+3))/QQ(8,9)
M=198*110*(72*h-QQ(1619,36)) if mode=='0p' else 198*31*(56*h-QQ(3115,108))
pref=sum((c*eps0**(k+rad+1)/QQ(32*(k+rad+1)) for k,c in enumerate(out)),QQ(0))
e=M/32*eps0**(rad+1)*(eps0/sig)**(N+1)/QQ(N+rad+2)/(1-eps0/sig)
from fractions import Fraction
def cv(q,toward):return math.nextafter(float(Fraction(int(q.numerator),int(q.denominator))),toward)
print('cross prefix',pref,float(pref),'error',cv(e,math.inf),'FULL',cv(pref-e,-math.inf),cv(pref+e,math.inf),flush=True)
