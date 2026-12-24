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

lg=defaultdict(lambda:QQ(0));stats=defaultdict(int)
for (u,v),w in tab.items():
 if not w:continue
 h,l=(u,v) if mode=='u' else (v,u)
 A,B,P,J,H0,L0,m=h;e=-2-A-B-P-J-2*H0
 if e!=-1:continue
 stats[L0]+=1
 po=L[L0]
 for _ in range(m):po=po.diff(x0)
 vv=zz(zp(J)*(-1)**J*(1-z*z)**H0*sum(v*(-z)**d for (d,),v in po.items()))*QQ(2)**P
 lg[l]+=w*vv
print('raw L=−1 counts by angular order',dict(stats),'uncollected low log terms',sum(bool(c) for c in lg.values()),flush=True)

if any(lg.values()):
 T,a,b=ring("a,b",QQ);Z0=(1+a*a-b*b)/2;W0=a*a-Z0*Z0;P0=1+a+b
 logs=[(l,c) for l,c in lg.items() if c]
 da,db,dp=[max(0,-min(l[i] for l,c in logs)) for i in range(3)]
 clear=sum((v*a**(A+da)*b**(B+db)*P0**(P+dp)*Z0**J*W0**H0 for (A,B,P,J,H0,L0,m),v in logs),T.zero)
 assert not clear
 print("independent exact leading log cancellation, denominator powers",da,db,dp,flush=True)
