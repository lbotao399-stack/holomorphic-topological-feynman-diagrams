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


# Full retained-domain rational atlas hierarchy, active radius threshold 64.
lane=sys.argv[2]
small=(lane=='u')
powers=(5,2,3) if small else (4,4,5)
denR=Zring.one
terms=[]
for k,poly in enumerate(results):
 d=k if small else k+1
 if not d:continue
 c=QQ(1 if small else 2,d*64**d)
 terms.append((d,c*poly))
Pfix=sum((p for k,p in terms),Zring.zero)
# Declares chart numerators before optional common focusing monomial cancellation.
# Exact boxes make each remaining denominator factor multilinear, hence corner bounded.
charts=[]
def pull(name,X,Y,J):
 p=Pfix.compose([(xi,X),(eta,Y)])*J
 factors=[X+Y,X-Y,1+X]
 for var in (0,1):
  shift=0
  for F in factors:
   if min(e[var] for e in F):
    shift+=powers[factors.index(F)]*min(e[var] for e in F)
    F0=Zring.from_dict({tuple(e[i]-(min(s[var] for s in F) if i==var else 0) for i in (0,1)):c for e,c in F.items()})
    factors[factors.index(F)]=F0
  assert all(e[var]>=shift for e in p),(name,var,shift,min(e[var] for e in p))
  if shift:p=Zring.from_dict({tuple(e[i]-(shift if i==var else 0) for i in (0,1)):c for e,c in p.items()})
 def val(F):
  return F.evaluate(xi,QQ(1,3)).evaluate(0,QQ(2,5)) if hasattr(F,'evaluate') else F
 xx,yy=val(X),val(Y)
 expected=Pfix.evaluate(xi,xx).evaluate(0,yy)*val(J)/((xx+yy)**powers[0]*(xx-yy)**powers[1]*(1+xx)**powers[2])
 assert val(p)/math.prod(val(F)**k for F,k in zip(factors,powers))==expected
 charts.append((name,p,factors))
for h in (-1,1):
 # η=h(1-yDist); (ξ-1,yDist)=(x,xy) or (xy,x).
 pull('focus-%d-a'%h,1+xi,h*(1-xi*eta),xi)
 pull('focus-%d-b'%h,1+xi*eta,h*(1-xi),xi)
for L,H in [(2,3),(3,5),(5,9),(9,15)]:
 pull('regular-%d-%d'%(L,H),L+(H-L)*xi,2*eta-1,QQ(2*(H-L)))
Y=2*eta-1
pull('closing',15+(1-Y)*xi,Y,2*(1-Y))
pInf=Zring.zero
for d,p in terms:
 for (i,j),c in p.items():
  d0=sum(powers)-2+d-i
  assert d0>=0,(d,d0,i)
  pInf+=32*c*xi**d0*(16-xi*Y)**i*Y**j
FI=[Zring(16),16-2*xi*Y,16+(1-Y)*xi]
xx,yy=QQ(1,3),QQ(2,5);ee=2*yy-1
xi0=16/xx-ee
value=sum((p.evaluate(xi,xi0).evaluate(0,ee)*xx**d for d,p in terms),QQ(0))
expected=32/xx**2*value/((xi0+ee)**powers[0]*(xi0-ee)**powers[1]*(1+xi0)**powers[2])
assert pInf.evaluate(xi,xx).evaluate(0,yy)/math.prod(F.evaluate(xi,xx).evaluate(0,yy)**k for F,k in zip(FI,powers))==expected
charts.append(('inverse-a',pInf,FI))
print('atlas sizes',[(n,len(p)) for n,p,F in charts],flush=True)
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
for name,p,F in charts:
 a,b=runchart(name,p,F,M)
 lo=math.nextafter(lo+a,-math.inf);hi=math.nextafter(hi+b,math.inf)
k=N+1;rad= QQ(1,4)**k
if small:
 e0=QQ(11925*210000000,384)*QQ(1,16)**k/QQ(k)/QQ(15,16)
 e1=QQ(11925*143,32)*rad*(QQ(1,64*(k-2))*(1-QQ(1,4)**(k-2))+QQ(1,128))/QQ(k)/QQ(3,4)
else:
 e0=QQ(1287*25000000000,2*384*64)*QQ(1,16)**k/QQ(k+1)/QQ(15,16)
 e1=QQ(1287*2650,2*32)*rad*(QQ(1,512*(k-1))*(1-QQ(1,4)**(k-1))+QQ(1,1024))/QQ(k+1)/QQ(3,4)
E=math.nextafter(ffloat(e0+e1),math.inf)
print('FULL',lane,lo,hi,E,math.nextafter(lo-E,-math.inf),math.nextafter(hi+E,math.inf),flush=True)
