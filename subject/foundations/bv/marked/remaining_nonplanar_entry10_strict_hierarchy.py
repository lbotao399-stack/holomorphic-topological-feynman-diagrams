import math,sys,time
from fractions import Fraction
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
def getU():
 import sympy as S,math,functools,sys,time
 from fractions import Fraction
 from sympy.polys.rings import ring
 from sympy.polys.domains import QQ
 from collections import defaultdict
 W, X,Y,bX,bY,U,V,A,Z,C,D,ne,nb,nt=ring('x,y,bx,by,u,v,A,s,C,D,ne,nb,nt',QQ)
 N=11;start=time.time()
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
 normal=seriesbin(D,A,QQ(-1,2))
 source=[ne**2*nt,ne*X*nt-ne**2*U,-ne*X*U]+[W.zero]*N
 FS=tsprod(tsprod(ut,normal),source)
 AV=[ave(f) for f in FS]
 assert AV[0]==0
 print('u n moment terms',[len(q) for q in AV],time.time()-start, flush=True)
 # U orientation polynomial grouped by powers of side quantities a,b,P.
 Yring,xx,yy,bxx,byy,uu,vv,aa,bb,pp=ring('x,y,bx,by,u,v,a,b,P',QQ)
 l=(uu,-2*bxx);p=(vv,-2*byy);B=-2*byy*uu+2*vv*bxx
 LB=(-2*byy,0);Le=(0,-4);Be=4*vv
 E=[LB[i]*aa**2*bb**2*pp-B*((l[i]-p[i])*aa**2*(bb+pp)+l[i]*bb**2*(aa+pp)) for i in range(2)]
 F=[B*(-aa*(l[i]-p[i])*(xx+aa*yy)+bb*l[i]*(yy*pp-xx-aa*yy))+aa*bb*pp*(Le[i]*B+Be*(l[i]+aa*p[i]-pp*l[i])) for i in range(2)]
 UN=-yy*((xx+aa*yy)*(E[0]*l[1]-E[1]*l[0])+aa*bb*(F[0]*l[1]-F[1]*l[0]))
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
 pA=(xi+eta)/2;pB=(xi-eta)/2;pP=1+xi
 pR=(xi**2-1)*(1-eta**2)/4;pS=(1+xi*eta)/2
 @functools.cache
 def mono(*m):return pA**m[0]*pB**m[1]*pP**m[2]
 @functools.cache
 def monors(q):return sum((c*pR**m[0]*pS**m[1] for m,c in q),Zring.zero)
 results=[]
 for k,A2 in enumerate(AV):
  groups=defaultdict(lambda:Rring.zero)
  for m,c in UN.items():
   for n,d in A2.items():
    r=tuple(m[i]+n[i] for i in range(6))+n[6:8]
    assert r[0]+r[1]==r[2]+r[3]
    groups[m[6:]]+=c*d*mom(r)
  out=sum((mono(*m)*monors(tuple(sorted(c.items()))) for m,c in groups.items()),Zring.zero)
  results.append(out)
  print('order',k,'terms before denom',len(out),time.time()-start,flush=True)
 
 
 
 tlo=QQ(1,64);thi=QQ(1,8)
 pref=sum((q*(thi**(k+0)-tlo**(k+0))/QQ(k+0) for k,q in enumerate(results) if k+0),Zring.zero)
 return [dict(q) for q in results]
 
def getV():
 import sympy as S,math,functools,sys,time
 from fractions import Fraction
 from sympy.polys.rings import ring
 from sympy.polys.domains import QQ
 from collections import defaultdict
 W, X,Y,bX,bY,U,V,A,Z,C,D,ne,nb,nt=ring('x,y,bx,by,u,v,A,s,C,D,ne,nb,nt',QQ)
 N=9;start=time.time()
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
 DB=4*bY*nb;DE=4*nt;DP=-2*V*nb+2*bY*nt
 p1=(ne+Y)*DB+bn*DE+4*V*DP
 p2=(ne+Y)*bn*DP
 vt=[d1[i]*p1+(d2[i-1]*p2 if i else 0) for i in range(N+1)]
 normal=seriesbin(D,A,QQ(-1,2))
 source=[-ne*nt,ne*U-X*nt,X*U]+[W.zero]*N
 FS=tsprod(tsprod(vt,normal),source)
 AV=[ave(f) for f in FS]
 print('n moment terms',[len(q) for q in AV],time.time()-start, flush=True)
 
 # U orientation polynomial grouped by powers of side quantities a,b,P.
 Yring,xx,yy,bxx,byy,uu,vv,aa,bb,pp=ring('x,y,bx,by,u,v,a,b,P',QQ)
 l=(uu,-2*bxx);p=(vv,-2*byy);B=-2*byy*uu+2*vv*bxx
 LB=(-2*byy,0);Le=(0,-4);Be=4*vv
 E=[LB[i]*aa**2*bb**2*pp-B*((l[i]-p[i])*aa**2*(bb+pp)+l[i]*bb**2*(aa+pp)) for i in range(2)]
 F=[B*(-aa*(l[i]-p[i])*(xx+aa*yy)+bb*l[i]*(yy*pp-xx-aa*yy))+aa*bb*pp*(Le[i]*B+Be*(l[i]+aa*p[i]-pp*l[i])) for i in range(2)]
 UN=xx*yy*(F[0]*E[1]-F[1]*E[0])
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
 pA=(xi+eta)/2;pB=(xi-eta)/2;pP=1+xi
 pR=(xi**2-1)*(1-eta**2)/4;pS=(1+xi*eta)/2
 @functools.cache
 def mono(*m):return pA**m[0]*pB**m[1]*pP**m[2]
 @functools.cache
 def monors(q):return sum((c*pR**m[0]*pS**m[1] for m,c in q),Zring.zero)
 results=[]
 for k,A2 in enumerate(AV):
  groups=defaultdict(lambda:Rring.zero)
  for m,c in UN.items():
   for n,d in A2.items():
    r=tuple(m[i]+n[i] for i in range(6))+n[6:8]
    assert r[0]+r[1]==r[2]+r[3]
    groups[m[6:]]+=c*d*mom(r)
  out=sum((mono(*m)*monors(tuple(sorted(c.items()))) for m,c in groups.items()),Zring.zero)
  results.append(out)
  print('order',k,'terms before denom',len(out),time.time()-start,flush=True)
 
 
 tlo=QQ(1,64);thi=QQ(1,8)
 pref=sum((q*(thi**(k+1)-tlo**(k+1))/QQ(k+1) for k,q in enumerate(results) if k+1),Zring.zero)
 return [dict(q) for q in results]
 

start=time.time()
Zring,xi,eta=ring('a,b',QQ)

NU=11;NV=9
u0=[Zring.from_dict(q).compose([(xi,xi+eta),(eta,xi-eta)]) for q in getU()]
v0=[Zring.from_dict(q).compose([(xi,xi+eta),(eta,xi-eta)]) for q in getV()]
p=Zring.zero
for k,q in enumerate(u0):
 if k:p+=q*eta**2*(1+xi+eta)**2*(xi**(NU-k)/8**k-xi**NU/64**k)/QQ(64*k)
for k,q in enumerate(v0):
 # v carries a^−4 versus a^−5 for u.
 p+=q*(xi**(NU-k)/8**(k+1)-xi**(NU+1)/64**(k+1))/QQ(64*(k+1))
powers=(5+NU,4,5);charts=[]
cut=list(map(lambda z:QQ(*map(int,z.split('/'))) if '/' in z else QQ(int(z)),('1','9/8','3/2','2','3','4','6','8')))
for a,b in zip(cut,cut[1:]):
 X=a+(b-a)*xi;L=QQ(1,8) if b<=QQ(9,8) else X-1;Y=L+(1+X-L)*eta
 aa=[Zring.one]
 for j in range(max(i for i,j in p)):aa.append(aa[-1]*X)
 gg=[Zring.zero for _ in range(max(j for i,j in p)+1)]
 for (i,j),val in p.items():gg[j]+=val*aa[i]
 h=Zring.zero
 for v in reversed(gg):h=h*Y+v
 PP=h*(b-a)*(1+X-L)
 charts.append((str((a,b)),PP,[X,Y,1+X+Y]))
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
 lo=hi=neg=0.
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
   neg=math.nextafter(neg+math.nextafter(ffloat(QQ(qs*dG,Db*a)),math.inf),math.inf)
   hi=math.nextafter(hi+math.nextafter(ffloat(high),math.inf),math.inf)
 print(name,M,'sign',list(map(ffloat,mm)),'INT',lo,hi,time.time()-start,flush=True)
 return lo,hi,neg



lo=hi=neg=0.;M=int(sys.argv[1])
for name,p,Fc in charts:
 a,b,c=runchart(name,p,Fc,M)
 lo=math.nextafter(lo+a,-math.inf);hi=math.nextafter(hi+b,math.inf);neg=math.nextafter(neg+c,math.inf)
from fractions import Fraction as F
import math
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

def tailbig(mode,N,M=16):
 ends=list(map(F,['1/8','1/4','1/2','7/8','1']))
 ans=F(0)
 for x,y in zip(ends,ends[1:]):
  def lo(t):return 1-t if y<=F(7,8) else F(1,8)
  def hi(t):return 1+t
  for i in range(M):
   a,A=x+(y-x)*i/M,x+(y-x)*(i+1)/M
   jac=(y-x)*max(hi(a)-lo(a),hi(A)-lo(A))/M**2
   for j in range(M):
    vals=[lo(r)+(hi(r)-lo(r))*F(k,M) for r in [a,A] for k in [j,j+1]]
    b,B=min(vals),max(vals)
    if mode=='u':m=abs_M((a,A),(b,B),'u0')/8352/A*8064
    else:m=abs_M((a,A),(b,B),'v0')/A
    ans+=jac*A*B*m/64
 return ans*F(1,4)**(N+1)/(N+1+(mode=='v'))/F(3,4)*(F(1,8) if mode=='v' else 1)


def tail_rest(mode,N,M):
 ans=F(0)
 cuts=list(map(F,('1','9/8','3/2','2','3','4','6','8')))
 for x,y in zip(cuts,cuts[1:]):
  def lo(z):return F(1,8) if y<=F(9,8) else z-1
  def hi(z):return 1+z
  for i in range(M):
   a,A=x+(y-x)*i/M,x+(y-x)*(i+1)/M
   ja=(y-x)*max(hi(a)-lo(a),hi(A)-lo(A))/M**2
   for j in range(M):
    vals=[lo(z)+(hi(z)-lo(z))*F(k,M) for z in [a,A] for k in [j,j+1]]
    b,B=min(vals),max(vals)
    if mode=='u':m=abs_M((a,A),(b,B),'u0')/8352/A*8064
    else:m=abs_M((a,A),(b,B),'v0')/A/a/8
    ans+=ja*A*B*m/64
 return ans*F(1,4)**(N+1)/(N+1+(mode=='v'))/F(3,4)
e=math.nextafter(float(tail_rest('u',NU,32)+tail_rest('v',NV,32)),math.inf)
print('COMBINED MIDDLE STRICT REST',lo,hi,'conditional negative prefix',neg,'error',e,'full net',math.nextafter(lo-e,-math.inf),math.nextafter(hi+e,math.inf),'negative mass',math.nextafter(neg+e,math.inf),flush=True)
