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
ibip=tsprod(ib,ip)
wb=plus(ibip,ib2);w1=ip.copy();w1[0]+=1
j=scale(ne+Y,ip)
BV=scale(bn,wb);AV0=scale(bn,plus(wb,w1))
Sprime=[plus(sc(-LB[i]),scale(l[i],AV0),shift(scale(-q[i],BV))) for i in range(2)]
coef1=plus(sc(Be),shift(plus(scale(bn,tsprod(j,ibip)),scale(-bn,tsprod(plus(sc(Y),scale(-1,j)),ip)),scale(-Be,ip))))
coef2=shift(plus(shift(scale(-bn,tsprod(j,ibip))),scale(-Be,ip)))
coef3=shift(scale(-bn,ip))
Iprime=[plus(scale(l[i],coef1),scale(q[i],coef2),scale(Le[i],coef3)) for i in range(2)]
ut=tsprod(plus(tsprod(Iprime[0],Sprime[1]),scale(-1,tsprod(Iprime[1],Sprime[0]))),tsprod(ib2,ip2))
d1=[-x for x in tsprod(ib,ip2)]
d2a=tsprod(ib2,ip3);d2b=tsprod(ib3,ip2)
d2=[-2*x-y for x,y in zip(d2a,d2b)]
bn=-2*bY*nt+2*V*nb
DB=4*bY*nb;DE=4*nt;DP=-2*V*nb+2*bY*nt
p1=(ne+Y)*DB+bn*DE+4*V*DP
p2=(ne+Y)*bn*DP
vt=[d1[i]*p1+(d2[i-1]*p2 if i else 0) for i in range(N+1)]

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
assert multipole((0,0,2),(0,0,2))==((0,QQ(1,9)),(2,QQ(4,225)))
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
 both=defaultdict(lambda:QQ(0))
 for j in range(k+1):
  a=UN[k-j]*VM[j];b=VN[k-j]*UM[j]
  for ff,s in [(a,sourceU),(b,sourceV)]:
   for e,g in enumerate(s):
    if not g:continue
    for h,c in contract(ff*g).items():both[h+e-j-3]+=c
 if k==0:assert dict(both)=={-2:QQ(64,675),-1:QQ(256,2625),0:QQ(128,7875),1:QQ(-256,23625),2:QQ(-64,2625)}
 rat=log=QQ(0)
 for j,c in both.items():
  if j==-1:log+=c
  else:rat+=c*(1-QQ(1,8)**(j+1))/QQ(j+1)
 out.append((rat,log))
 print('k',k,'rational and log',rat,log,'float',float(rat)+math.log(8)*float(log),time.time()-start,flush=True)

if N==10:
 expected="17941/27000 256/2625\n-5210311/42336000 -20416/165375\n-50684831/81648000 35264/231525\n-8724848106571/103733784000 -2991424/16372125\n969301363549523/1383117120000 11906528/84043575\n-2231608973968256023/395571496320000 -25038128/180093375\n7172420848198517/163010232000 7871237728/108164081025\n-597453887325434017673/1714143150720000 -299823632/6676795125\n1175284449922230459443/428535787680000 -5829945824/180273468375\n-1629911275847287916216659/74932543445760000 573420665432/7030665266625\n1879985242737803916770581/10927662585840000 -313526377888/1897163643375"
 assert out==[tuple(QQ(*map(int,z.split('/'))) for z in line.split()) for line in expected.splitlines()]
R=int(sys.argv[2])
ans=[sum((c[i]/QQ((k+2)*32*R**(k+2)) for k,c in enumerate(out)),QQ(0)) for i in range(2)]
print('prefix R',R,'rational log',ans, 'approx',float(ans[0])+math.log(8)*float(ans[1]),flush=True)

# Rigorous log(8) via log(2)=2 atanh(1/3).
J=30
lo=sum((QQ(6,(2*i+1)*3**(2*i+1)) for i in range(J+1)),QQ(0))
hi=lo+QQ(6,(2*J+3)*3**(2*J+3))/QQ(8,9)
LR,UR=sorted([ans[0]+ans[1]*lo,ans[0]+ans[1]*hi])
# Cauchy bounds 2650, 143 on each normalized star (complex radius 1/2).
assert R>16
error=QQ(4*2650*143,32*R**2)*QQ(2,R)**(N+1)*QQ(8**(N+3)-1,(N+3)**2)/(1-QQ(16,R))
from fractions import Fraction
def cv(q,toward):return math.nextafter(float(Fraction(int(q.numerator),int(q.denominator))),toward)
print('prefix interval',cv(LR,-math.inf),cv(UR,math.inf))
print('rigorous remainder',cv(error,math.inf))
print('whole comparable exterior',cv(LR-error,-math.inf),cv(UR+error,math.inf))
assert LR-error>0
