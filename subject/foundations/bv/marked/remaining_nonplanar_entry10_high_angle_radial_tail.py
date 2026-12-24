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
