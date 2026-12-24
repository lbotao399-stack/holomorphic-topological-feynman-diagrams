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

charts=[]
def pull(name,x0,x1,side):
 # a in [x0,x1]. b lower varies with triangle, upper may clip at 64 if focus p.
 X=x0+(x1-x0)*xi
 if x1<=QQ(7,8):L0=1-X
 elif x0>=QQ(9,8):L0=X-1
 else:L0=Zring(QQ(1,8))
 H=Zring(64) if sf and x0>=63 else 1+X
 Y=L0+(H-L0)*eta
 if x1<=1:
  f=sum((R*xi**(N-k)/QQ(64*(k+rad+1)*8**(k+rad+1)) for k,R in enumerate(results)),Zring.zero)
  exp=(dext[0]+N-rad-1,dext[1]-1,dext[2])
 else:
  f=sum((R*xi**(2*(N-k))/QQ(64*(k+rad+1)*8**(k+rad+1)) for k,R in enumerate(results)),Zring.zero)
  exp=(dext[0]+2*N,dext[1]-1,dext[2])
 AA=[Zring.one]
 for j in range(max(k[0] for k in f)):AA.append(AA[-1]*X)
 gg=[Zring.zero for _ in range(max(k[1] for k in f)+1)]
 for (i,j),c in f.items():gg[j]+=c*AA[i]
 PP=Zring.zero
 for z in reversed(gg):PP=PP*Y+z
 PP=PP*(x1-x0)*(H-L0)
 xx,yy=QQ(1,3),QQ(3,7)
 get=lambda z:z.evaluate(xi,xx).evaluate(0,yy)
 av,bv=get(X),get(Y);pv=1+av+bv;Tv=min(QQ(1,8),av/8)
 direct=sum((R.evaluate(xi,av).evaluate(0,bv)*Tv**(k+rad+1)/QQ(k+rad+1)/av**(2*k) for k,R in enumerate(results)),QQ(0))
 jac=(x1-x0)*get(H-L0)
 assert get(PP)/(av**exp[0]*bv**exp[1]*pv**exp[2])==jac*bv*direct/(64*av**dext[0]*bv**dext[1]*pv**dext[2])
 charts.append((name,PP,[X,Y,1+X+Y],exp))
ends=[QQ(1,8),QQ(1,4),QQ(1,2),QQ(7,8),QQ(1),QQ(9,8),QQ(3,2),QQ(2),QQ(3),QQ(5),QQ(9),QQ(17),QQ(33),QQ(63 if sf else 64)]
if sf:ends.append(QQ(65))
for a,b in zip(ends,ends[1:]):pull('%s_%s'%(a,b),a,b,sf)
print('atlas',[(n,len(p)) for n,p,_,_ in charts],flush=True)
def ffloat(x):
 return float(Fraction(int(x.numerator),int(x.denominator)))
def bernparts(poly):
 m=max(i for i,j in poly);n=max(j for i,j in poly)
 def ts(j,k,d):return QQ(math.comb(j,k),math.comb(d,k))
 ac=[[sum((c*ts(i,a,m) for (a,b),c in poly.items() if b==j and a<=i),QQ(0))
      for j in range(n+1)] for i in range(m+1)]
 bern=[[sum((ac[i][b]*ts(j,b,n) for b in range(j+1)),QQ(0)) for j in range(n+1)] for i in range(m+1)]
 sig=(min(map(min,bern)),max(map(max,bern)))
 if sig[0]>=0:return poly,Zring.zero,sig
 if sig[1]<=0:return Zring.zero,-poly,sig
 bx=[math.comb(m,i)*xi**i*(1-xi)**(m-i) for i in range(m+1)]
 by=[math.comb(n,j)*eta**j*(1-eta)**(n-j) for j in range(n+1)]
 plus=sum((c*bx[i]*by[j] for i,row in enumerate(bern) for j,c in enumerate(row) if c>0),Zring.zero)
 return plus,plus-poly,sig
def integers_at(pol,M):
 D=math.lcm(*(int(c.denominator) for c in pol.values()))
 # Primitive has common denom. Instead derive fixed integer scaling including grid.
 cc={(i+1,j+1):c/QQ((i+1)*(j+1)) for (i,j),c in pol.items()}
 nx=max((i for i,j in cc),default=0);ny=max((j for i,j in cc),default=0)
 D=math.lcm(*(int(c.denominator) for c in cc.values()))
 cols=[[0]*(ny+1) for _ in range(nx+1)]
 for (i,j),c in cc.items():cols[i][j]=int(c*D)*M**(nx-i+ny-j)
 def he(v,x):
  s=0
  for a in reversed(v):s=s*x+a
  return s
 data=[]
 for x in range(M+1):
  val=[he([cols[i][j] for i in range(nx+1)],x) for j in range(ny+1)]
  data.append([he(val,y) for y in range(M+1)])
 return data,D*M**(nx+ny)
def ints_grid(F,M):
 D=math.lcm(*(int(c.denominator) for c in F.values()))
 e=max(i+j for i,j in F)
 return ([[sum(int(c*D)*i**a*j**b*M**(e-a-b) for (a,b),c in F.items())
           for j in range(M+1)] for i in range(M+1)],D*M**e)
def runchart(name,poly,factors,M):
 p,q,mm=bernparts(poly)
 A,Da=integers_at(p,M);B,Db=integers_at(q,M)
 FF=[ints_grid(F,M) for F in factors]
 dG=math.prod(D**k for (V,D),k in zip(FF,powers))
 lo=hi=0.
 for i in range(M):
  for j in range(M):
   ps=A[i+1][j+1]-A[i][j+1]-A[i+1][j]+A[i][j]
   qs=B[i+1][j+1]-B[i][j+1]-B[i+1][j]+B[i][j]
   assert min(ps,qs)>=0
   a=b=1
   for (V,D),k in zip(FF,powers):
    corners=V[i][j],V[i+1][j],V[i][j+1],V[i+1][j+1]
    a*=min(corners)**k;b*=max(corners)**k
   assert a>0
   low=QQ(ps*dG,Da*b)-QQ(qs*dG,Db*a);high=QQ(ps*dG,Da*a)-QQ(qs*dG,Db*b)
   lo=math.nextafter(lo+math.nextafter(ffloat(low),-math.inf),-math.inf)
   hi=math.nextafter(hi+math.nextafter(ffloat(high),math.inf),math.inf)
 print(name,M,'sign',list(map(ffloat,mm)),'INT',lo,hi,time.time()-start,flush=True)
 return lo,hi

M=int(sys.argv[3]); lo=hi=0.
for name,p,F,powers in charts:
 a,b=runchart(name,p,F,M)
 lo=math.nextafter(lo+a,-math.inf);hi=math.nextafter(hi+b,math.inf)
# Tail constants: bound raw retained L1 moments on b(physical)≤64 using near/mid/Far estimates.
k=N+1
if mode=='u0': M0=8352*400000
if mode=='v0': M0=504*250000
if mode=='up': M0=8352*1100000
if mode=='vp': M0=3456*500000
from fractions import Fraction as F

def exact_bound(ma,Ma):
 a,A=ma;b,B=Ma
 P=1+a+b;PP=1+A+B
 k=2; j=F(2)/P; wb=1/(b*P)+1/b**2
 SS=2*(1+A/P+A*A*wb);QQq=2*A*wb
 gl=2*A*A*j/(b*P)+2/P+4*(1-1/PP)
 gq=2*A*j/(b*P)+4/P;ge=2/P
 U=(gl*(4+2*QQq)+gq*(4+2*SS)+ge*(8+4*SS+4*QQq))/(a*b*b*P*P)
 VL=(j*(4+2*QQq)+2*gq+4*ge)/(a*a*b*P)
 VV=((1+A*j)*(4+4*A+2*SS+2*A*QQq)+A*(2*gl+2*A*gq+4*(1+A)*ge))/(a*b**4*P)
 return U,VL,VV
def abs_M(a,b,mode):
 a0,a1=a;b0,b1=b
 cases=[]
 if a0<=b1:
  U,V0,VP=exact_bound(a,b)
  cases.append(U if mode[0]=='v' else VP if mode[1]=='p' else V0)
 if b0<=a1:
  U,V0,VP=exact_bound(b,a)
  cases.append(U if mode[0]=='v' else V0 if mode[1]=='p' else VP)
 d=max(cases)
 ori=b0 if mode[1]=='p' else a0
 if ori>=2:d=min(d,F(2650 if mode[0]=='v' else 143)/ori**5)
 if mode=='u0':return 8352*a1*d
 if mode=='v0':return 504*a1*a1*d
 if mode=='up':return 8352*(F(5,2)+a1)*d
 return 3456*b1*(F(5,2)+a1)*d
def tail(mode,N,M=16):
 sf=(mode[1]=='p');rad=1 if sf else 2 if mode[0]=='u' else 0
 ends=list(map(F,['1/8','1/4','1/2','7/8','1','9/8','3/2','2','3','5','9','17','33','63' if sf else '64']))
 if sf:ends.append(F(65))
 ans=F(0)
 # For pointwise bounds the normalized analytic prefactor is ab/64 after sphere measures;
 # M includes the analytic normal ratio and remaining source.
 for ax,bx in zip(ends,ends[1:]):
  def lo(x):
   if bx<=F(7,8):return 1-x
   if ax>=F(9,8):return x-1
   return F(1,8)
  def hi(x):return F(64) if sf and ax>=63 else 1+x
  for i in range(M):
   a,A=ax+(bx-ax)*i/M,ax+(bx-ax)*(i+1)/M
   maxjac=(bx-ax)*max(hi(a)-lo(a),hi(A)-lo(A))/M**2
   for j in range(M):
    vals=[lo(x)+(hi(x)-lo(x))*F(y,M) for x in [a,A] for y in [j,j+1]]
    b,B=min(vals),max(vals)
    m=abs_M((a,A),(b,B),mode)
    T=min(F(1,8),A/8)
    ans+=maxjac*A*B*m*T**(rad+1)/64
 return ans*F(1,4)**(N+1)/(N+rad+2)/F(3,4)

E=math.nextafter(float(tail(mode,N,16)),math.inf)
print('FULL',mode,lo,hi,E,math.nextafter(lo-E,-math.inf),math.nextafter(hi+E,math.inf),flush=True)
