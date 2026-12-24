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

# v exterior contributes a^6 b^3 P^3.  Multiply b^3 to get an even denominator after Jacobian.
out=sum((q/QQ(k*64**k) for k,q in enumerate(results) if k),Zring.zero)*pB**3
out=Zring.from_dict({m:8*c for m,c in out.items() if m[1]%2==0})
print('AGG',len(out),time.time()-start,flush=True)
# Exact power -> Bernstein on (g,h)=( (xi-2)/2,2eta ).
trans=out.compose([(xi,2+2*xi),(eta,eta)])
pdeg=max(a for a,b in trans); qdeg=max(b for a,b in trans)
Ber=[[sum((c*QQ(math.comb(i,a),math.comb(pdeg,a))*QQ(math.comb(j,b),math.comb(qdeg,b))
       for (a,b),c in trans.items() if a<=i and b<=j),QQ(0)) for j in range(qdeg+1)] for i in range(pdeg+1)]
print('B extrema',pdeg,qdeg,float(min(map(min,Ber))),float(max(map(max,Ber))),time.time()-start,flush=True)

# Exact nonnegative Bernstein positive/negative decomposition, no global sign required.
def beta(q,j,x):return math.comb(q,j)*x**j*(1-x)**(q-j)
gpol=[beta(pdeg,i,xi) for i in range(pdeg+1)]
hpol=[beta(qdeg,j,eta) for j in range(qdeg+1)]
pluspoly=sum((c*gpol[i]*hpol[j] for i,row in enumerate(Ber) for j,c in enumerate(row) if c>0),Zring.zero)
minuspoly=pluspoly-trans
def integrator(N0):
 def grid(poly):
  T=Zring.from_dict({(i+1,j+1): c/QQ((i+1)*(j+1)) for (i,j),c in poly.items()})
  cols=[T.evaluate(xi,QQ(i,N0)) for i in range(N0+1)]
  return [[col.evaluate(0,QQ(j,N0)) for j in range(N0+1)] for col in cols]
 vals=grid(pluspoly); wals=grid(minuspoly)
 lo=hi=0.
 for i in range(N0):
  xa=QQ(2)+QQ(i*2,N0);xb=xa+QQ(2,N0)
  for j in range(N0):
   ya=QQ(j,N0);yb=ya+QQ(1,N0)
   pm=4*(vals[i+1][j+1]-vals[i][j+1]-vals[i+1][j]+vals[i][j])
   mm=4*(wals[i+1][j+1]-wals[i][j+1]-wals[i+1][j]+wals[i][j])
   assert pm>=0 and mm>=0
   dp=5 if 'u'=='u' else 4
   pP=3 if 'u'=='u' else 5
   d0=(xa*xa-yb*yb)**dp*(xa+1)**pP; d1=(xb*xb-ya*ya)**dp*(xb+1)**pP
   lower=pm/d1-mm/d0;upper=pm/d0-mm/d1
   lo=math.nextafter(lo+math.nextafter(float(Fraction(int(lower.numerator),int(lower.denominator))),-math.inf),-math.inf)
   hi=math.nextafter(hi+math.nextafter(float(Fraction(int(upper.numerator),int(upper.denominator))),math.inf),math.inf)
 print('CERTIFIED PREFIX',N0,lo,hi,time.time()-start,flush=True)
 return lo,hi
for step in (16,32,64,128):res=integrator(step)
major=QQ(107904*359125,128)*QQ(1,16)**(N+1)/QQ(N+1)/QQ(15,16)
err=math.nextafter(float(Fraction(int(major.numerator),int(major.denominator))),math.inf)
full=(math.nextafter(res[0]-err,-math.inf),math.nextafter(res[1]+err,math.inf))
print('RADIAL REMAINDER',err,'FULL SLICE',full,flush=True)
assert full[0]<full[1]
