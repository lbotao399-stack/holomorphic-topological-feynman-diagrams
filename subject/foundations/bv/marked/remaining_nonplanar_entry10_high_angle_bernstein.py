import sys,time,math,functools,json
from collections import defaultdict
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
S,zu,zv,zp,bu,bv,bp,tu,tv,tp,a,b,P,c,d,Q=ring('zu,zv,zp,bu,bv,bp,tu,tv,tp,a,b,P,c,d,Q',QQ)
def star(z,bz,t,A,B,R):
 l=(t,-2*bz);p=(tp,-2*bp);K=-2*bp*t+2*tp*bz
 LB=(-2*bp,0);Le=(0,-4);Be=4*tp
 E=[LB[i]*A**2*B**2*R-K*((l[i]-p[i])*A**2*(B+R)+l[i]*B**2*(A+R)) for i in range(2)]
 F=[K*(-A*(l[i]-p[i])*(z+A*zp)+B*l[i]*(zp*R-z-A*zp))+A*B*R*(Le[i]*K+Be*(l[i]+A*p[i]-R*l[i])) for i in range(2)]
 return l,E,F
lu,Eu,Fu=star(zu,bu,tu,a,b,P);lv,Ev,Fv=star(zv,bv,tv,c,d,Q)
det=lambda l,r:l[0]*r[1]-l[1]*r[0]
U=det(Fu,Eu)
V=-((zv+c*zp)*det(Ev,lv)+c*d*det(Fv,lv))
# U denominator a^5 b^5 P^5, V denominator c^6 d^3 Q^3.
raw=U*V*zu*zp*(zu+zv)*(tu-tv)
print('raw terms',len(raw),flush=True)
H,aa,cc,p0,G,H0,W0,R,AA,BB,PP,CC,DD,QQ0=ring('aa,cc,p0,g,h,w,R,A,B,P,C,D,Q',QQ)
# Dot variables for vectors u,v,p: p0=u·v, G=u·p, H0=v·p, W0=u·(v×p).
dot=[[aa,p0,G],[p0,cc,H0],[G,H0,H.one]]
cross=[(0,1),(0,2),(1,2)]
def sgn(a,b,c):
 if len({a,b,c})<3:return 0
 return (-1)**((a>b)+(b>c)+(a>c))
gram=[[H.zero for i in range(6)] for j in range(6)]
for i in range(3):
 for j in range(3):gram[i][j]=dot[i][j]
 for j,(k,l) in enumerate(cross):
  gram[i][j+3]=gram[j+3][i]=sgn(i,k,l)*W0
for i,(a1,b1) in enumerate(cross):
 for j,(c1,d1) in enumerate(cross):gram[i+3][j+3]=dot[a1][c1]*dot[b1][d1]-dot[a1][d1]*dot[b1][c1]
@functools.cache
def wick(ex):
 total=sum(ex)
 if total==0:return H.one
 if total%2:return H.zero
 i=next(k for k in range(6) if ex[k]);s=list(ex);s[i]-=1
 r=H.zero
 for j,c1 in enumerate(s):
  if c1 and gram[i][j]:
   s[j]-=1;r+=c1*gram[i][j]*wick(tuple(s));s[j]+=1
 return r/QQ(total+1)
K,k0,k1,k2,l0,l1,l2=ring('k0,k1,k2,l0,l1,l2',QQ)
# Even real orientation average under reflection. Encode imaginary coefficient by two polynomials.
@functools.cache
def av(m):
 left=[i for i in range(3) for j in range(m[i])]
 right=[i for i in range(3) for j in range(m[i+3])]
 assert len(left)==len(right)
 o={(m[6],m[7],m[8],0,0,0):H.one}
 for i,j in zip(left,right):
  nex=defaultdict(lambda:H.zero)
  for e,val in o.items():
   nex[e]+=val*dot[i][j]
   ee=list(e);ee[i]+=1;ee[j]+=1;nex[tuple(ee)]-=val
   if i!=j:
    l=cross.index(tuple(sorted((i,j))))
    ee=list(e);ee[l+3]+=1;nex[tuple(ee)]+=val*(1 if i<j else -1)
  # Must keep the power of imaginary by the total cross exponents. At each multiplication, cross terms contribute one i.
  o=nex
 out=sum((c1*(-1)**(sum(e[3:])//2)*wick(e) for e,c1 in o.items() if sum(e[3:])%2==0),H.zero)
 W2=aa*cc+2*p0*G*H0-aa*H0**2-cc*G**2-p0**2
 return sum((H.term_new(k[:5]+(0,)+k[6:],c1)*W2**(k[5]//2)
             for k,c1 in out.items() if k[5]%2==0),H.zero)
out=H.zero;start=time.time()
for m,v in raw.items():
 out+=v*av(m[:9])*H.term_new((0,)*7+m[9:],QQ(1))
print('contracted',len(out),'shape-degree',max(m[2] for m in out),time.time()-start,flush=True)

N=int(sys.argv[1]);mode=sys.argv[3]
G0,x0=ring('x',QQ);L=[G0.one,x0]
for k in range(1,N):L.append(((2*k+1)*x0*L[-1]-k*L[-2])/QQ(k+1))
raw0=defaultdict(lambda:QQ(0))
for e,c in out.items():
 a2,c2,q,s,t,_,_,a,b,P,c0,d,Q=e
 raw0[(q,(2*a2+a-4,b-4,P-5,s,0),(2*c2+c0-5,d-2,Q-3,t,0))]+=c/128
def upd(x,i,z,h,k,m):return (x[0]+i,x[1],x[2],x[3]+z,h,k,m)
tab=defaultdict(lambda:QQ(0))
for l in range(N+1):
 for (q,u,v),c in raw0.items():
  for k in range(q+1):
   for m in range(min(k,l)+1):
    if (k-m)%2:continue
    f=QQ(math.comb(q,k)*math.comb(k,(k-m)//2)*(2 if m else 1)*math.factorial(l-m),2**k*math.factorial(l+m))
    h=(k+m)//2;z=q-k
    tab[(upd(u,-l-m-1 if mode=='u' else l-m,z,h,l,m),upd(v,l-m if mode=='u' else -l-m-1,z,h,l,m))]+=c*f
 print('separated coupling',l,len(tab),flush=True)
us=sorted(set(i for i,j in tab));vs=sorted(set(j for i,j in tab))
print('moments count',len(us),len(vs),flush=True)



M=int(sys.argv[2]);cut=M+1
from functools import cache
D,z=ring('z', QQ)
@cache
def zp(k):return z**k
def zz(p):return sum((v*QQ(2,k+1) for (k,),v in p.items() if not k%2),QQ(0))
def mul(p,q):
 ans=[D.zero for i in range(min(cut,len(p)+len(q)-1))]
 for i,x in enumerate(p):
  if x:
   for j,y in enumerate(q[:len(ans)-i]):
    if y:ans[i+j]+=x*y
 return tuple(ans)
def add(p,q):
 r=list(p)+[D.zero]*max(0,len(q)-len(p))
 for i,y in enumerate(q):r[i]+=y
 return tuple(r)
@cache
def power(p,n):
 if not n:return (D.one,)
 if n==1:return p
 if n%2:return mul(p,power(p,n-1))
 h=power(p,n//2);return mul(h,h)
one=D.one
X=(-z,(one-z*z)/2); W=(one-z*z,(one-z*z)*z,-(one-z*z)**2/4)
@cache
def binoms(k,d):
 cs=[QQ(1)]
 for i in range(1,cut):cs.append(cs[-1]*(k-i+1)/i)
 return tuple(cs)
@cache
def den(B,P):
 cs=binoms(B,0);ds=binoms(P,1)
 return mul(tuple(c*zp(i) for i,c in enumerate(cs)),tuple(c*(1+z)**i*QQ(2)**(P-i) for i,c in enumerate(ds)))
@cache
def poly(L0,m):
 p=L[L0]
 for i in range(m):p=p.diff(x0)
 out=()
 for (j,),v in p.items():out=add(out,tuple(v*p for p in power(X,j)))
 return out
@cache
def pre(B,P,J,H0,L0,m):
 pol=mul(mul(power(X,J),power(W,H0)),poly(L0,m))
 return tuple(zz(p) for p in mul(pol,den(B,P)))
@cache
def expand_high(h):
 A,B,P,J,H0,L0,m=h;e=-2-A-B-P-J-2*H0
 zz0=pre(B,P,J,H0,L0,m)
 return tuple((k,v/QQ(8)**k/k if k else v) for i,v in enumerate(zz0) if v and (k:=i+e+1)>=0)
# Retain signed low coefficients with different high primitive powers.
joint=defaultdict(lambda:QQ(0))
for ii,((u,v),w) in enumerate(tab.items()):
 if not w:continue
 high,low=(u,v) if mode=='u' else (v,u)
 assert -2-sum(high[:4])-2*high[4]>=-1
 for k,z0 in expand_high(high):joint[low,k]+=w*z0
 if ii%5000==0:print('high exact prefix',ii,len(joint),pre.cache_info(),flush=True)
joint={x:c for x,c in joint.items() if c}
print('high exact signed coefficients',len(joint),flush=True)

from fractions import Fraction as F
def absolute_taylor_bound():
 def pu(lo,hi,k):return (lo if k<0 else hi)**k
 lm={}
 # Upper integral of exact low absolute norm over its entire focal-trimmed support.
 @cache
 def low_int(l):
  A,B,P,J,H0,L0,m=l
  der=QQ(math.factorial(L0+m),2**m*math.factorial(m)*math.factorial(L0-m))
  ans=QQ(0)
  zz=[QQ(j,8) for j in [8,9,10,12,16,20,24,32,48,64]]
  for aa,AA in zip(zz,zz[1:]):
   lb=max(aa-1,QQ(1,8)); hb=AA+1
   d=(hb-lb)/8
   for i in range(8):
    b,bb=lb+i*d,lb+(i+1)*d
    ans+=pu(aa,AA,A+J+2*H0)*pu(b,bb,B)*pu(1+aa+b,1+AA+bb,P)*d*(AA-aa)
  return ans*der
 @cache
 def high_err(h):
  A,B,P,J,H0,L0,m=h
  e=-2-A-B-P-J-2*H0
  der=QQ(math.factorial(L0+m),2**m*math.factorial(m)*math.factorial(L0-m))
  # |X|<=1, |W|<=2 on |t|=1/2; denominator minima 1/2 and 1.
  po=L[L0]
  for _ in range(m):po=po.diff(x0)
  der=sum(abs(v) for v in po.values())
  vmax=pu(QQ(1,2),QQ(3,2),B)*pu(QQ(1),QQ(3),P)*2**H0*der
  return 2*vmax*QQ(4,3)*QQ(1,4)**(M+1)*QQ(1,8)**(e+1)/(e+M+2)
 return sum(abs(w)*high_err(u if mode=='u' else v)*low_int(v if mode=='u' else u) for (u,v),w in tab.items() if w)
err2=absolute_taylor_bound()
print('high Taylor absolute error',float(err2),flush=True)

pair=defaultdict(lambda:QQ(0))
for (e,k),c in joint.items():
 A,B,P,J,H0,L0,m=e
 po=L[L0]
 for _ in range(m):po=po.diff(x0)
 for (d,),v in po.items():
  for i in range(H0+1):
   coef=c*v*math.comb(H0,i)*(-1)**i
   tt=(A-d+2*(H0-i),B,P,J+d+2*i)
   if k==0: pair[1,tt]+=coef
   else:
    pair[0,tt]+=coef
    pair[0,(tt[0]-k,*tt[1:])]-=coef
pair={q:c for q,c in pair.items() if c}
powers=tuple(max(0,-min(t[i] for _,t in pair)) for i in range(3))
print('collected exact coefficients',len(pair),'common denom',powers,flush=True)
Zring,xi,eta=ring('a,b',QQ)
pp=1+xi+eta;zz0=(1+xi**2-eta**2)/2
@cache
def mC(B,P,J):
 return eta**(B+powers[1])*pp**(P+powers[2])*zz0**J
poly0=Zring.zero;poly1=Zring.zero
groups=defaultdict(lambda:Zring.zero)
for (lg,(A,B,P,J)),c in pair.items():groups[lg,B,P,J]+=c*xi**(A+powers[0])
for (lg,B,P,J),t in groups.items():
 if lg:poly1+=t*mC(B,P,J)
 else:poly0+=t*mC(B,P,J)
print('both exact polynomials',len(poly0),len(poly1),flush=True)
def ffloat(x):
 return float(F(int(x.numerator),int(x.denominator)))
def bernparts(poly):
 m=max(i for i,j in poly);n=max(j for i,j in poly)
 ac=[[QQ(0) for j in range(n+1)] for i in range(m+1)]
 CC=[[QQ(math.comb(i,a),math.comb(m,a)) for a in range(i+1)] for i in range(m+1)]
 for (a,b),c in poly.items():
  for i in range(a,m+1):ac[i][b]+=c*CC[i][a]
 DD=[[QQ(math.comb(j,b),math.comb(n,b)) for b in range(j+1)] for j in range(n+1)]
 bern=[[sum((ac[i][b]*DD[j][b] for b in range(j+1)),QQ(0)) for j in range(n+1)] for i in range(m+1)]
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

def expand_chart(p,X,Y):
 AA=[Zring.one]
 for i in range(max((i for i,j in p),default=0)):AA.append(AA[-1]*X)
 BB=[Zring.zero for _ in range(1+max((j for i,j in p),default=0))]
 for (i,j),c in p.items():BB[j]+=c*AA[i]
 d=Zring.zero
 for v in reversed(BB):d=d*Y+v
 return d
@cache
def lnbridge(a):
 # Use atanh series after exact power-of-two reduction, all values rational.
 j=0;z=a
 while z>=2:z/=2;j+=1
 def f(t):
  q=(t-1)/(t+1);ss=sum((q**(2*k+1)/QQ(2*k+1) for k in range(40)),QQ(0))*2
  ee=2*q**81/(81*(1-q*q))
  return ss,ss+ee
 l,h=f(z);p,q=f(QQ(2))
 return l+j*p,h+j*q
def runchart(poly,factors,X0,X1,islog,M):
 if not poly:return 0.,0.
 p,q,mm=bernparts(poly)
 A,Da=integers_at(p,M);B,Db=integers_at(q,M)
 FF=[ints_grid(F0,M) for F0 in factors]
 dG=math.prod(D**k for (V,D),k in zip(FF,powers))
 lo=hi=0.
 for i in range(M):
  L,H=(QQ(1),QQ(1)) if not islog else (lnbridge(X0+(X1-X0)*i/M)[0],lnbridge(X0+(X1-X0)*(i+1)/M)[1])
  for j in range(M):
   ps=A[i+1][j+1]-A[i][j+1]-A[i+1][j]+A[i][j]
   qs=B[i+1][j+1]-B[i][j+1]-B[i+1][j]+B[i][j]
   assert min(ps,qs)>=0
   a=b=1
   for (V,D),k in zip(FF,powers):
    corners=V[i][j],V[i+1][j],V[i][j+1],V[i+1][j+1]
    a*=min(corners)**k;b*=max(corners)**k
   assert a>0
   low=QQ(ps*dG,Da*b)*L-QQ(qs*dG,Db*a)*H;high=QQ(ps*dG,Da*a)*H-QQ(qs*dG,Db*b)*L
   lo=math.nextafter(lo+math.nextafter(ffloat(low),-math.inf),-math.inf)
   hi=math.nextafter(hi+math.nextafter(ffloat(high),math.inf),math.inf)
 return lo,hi

l0=h0=0;size=int(sys.argv[4]);cuts=[QQ(i,8) for i in [8,9,10,12,16,20,24,32,48,64]]
def max_abs_bern(poly):
 if not poly:return QQ(0)
 # Convert rectangular monomial coefficients to Bernstein by finite 1d stages.
 m=max(i for i,j in poly);n=max(j for i,j in poly)
 aa=[[QQ(0) for _ in range(n+1)] for _ in range(m+1)]
 for (a,b),c in poly.items():
  for i in range(a,m+1):aa[i][b]+=c*QQ(math.comb(i,a),math.comb(m,a))
 z=QQ(0)
 for i,row in enumerate(aa):
  for j in range(n+1):
   v=sum((row[b]*QQ(math.comb(j,b),math.comb(n,b)) for b in range(j+1)),QQ(0))
   z=max(z,abs(v))
 return z
LE=QQ(0)
for a,A in zip(cuts,cuts[1:]):
 X=a+(A-a)*xi;ll=QQ(1,8) if A<=QQ(9,8) else X-1;Y=ll+(1+X-ll)*eta;JAC=(A-a)*(1+X-ll)
 Dlo=a**powers[0]*max(QQ(1,8),a-1)**powers[1]*(1+a+max(QQ(1,8),a-1))**powers[2]
 mid=(a+A)/2;ratio=(A-a)/(A+a);l,h=lnbridge(mid)
 lp=Zring.ground_new((l+h)/2)
 for i in range(1,21):lp+=(-1)**(i+1)*(ratio*(2*xi-1))**i/i
 le=(h-l)/2+ratio**21/(21*(1-ratio))
 P0=expand_chart(poly0,X,Y)*JAC;P1=expand_chart(poly1,X,Y)*JAC
 e=le*max_abs_bern(P1)/Dlo
 LE+=e
 lo,hi=runchart(P0+P1*lp,[X,Y,1+X+Y],a,A,False,size)
 print('macroregion b panel',a,A,lo,hi,'log err',float(e),flush=True)
 l0=math.nextafter(l0+lo,-math.inf);h0=math.nextafter(h0+hi,math.inf)
print('entire region b prefix',l0,h0,'log error',float(LE),'high Taylor remainder',float(err2),flush=True)
