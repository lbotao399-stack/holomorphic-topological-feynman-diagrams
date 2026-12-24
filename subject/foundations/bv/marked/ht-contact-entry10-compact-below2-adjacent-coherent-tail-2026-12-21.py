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

from fractions import Fraction as F
# Complex conjugation exchanges the two transverse coordinates and
# leaves the real top coordinate fixed.
def conj(p):
 return S.from_dict({e[3:6]+e[:3]+e[6:]:v for e,v in p.items()})
Y,x,y=ring('x,y',QQ)
g=(x*x+1-y*y)/2;P0=1+x+y
def coherent(p,side):
 val=H.zero
 for e,v in (p*conj(p)).items():val+=v*av(e[:9])*H.term_new((0,)*7+e[9:],QQ(1))
 if side=='u':
  assert all(not any(k[j] for j in (1,2,4,5,10,11,12)) for k in val)
  return sum((v*x**(2*k[0]+k[7])*y**k[8]*P0**k[9]*g**k[3] for k,v in val.items()),Y.zero)
 assert all(not any(k[j] for j in (0,2,3,5,7,8,9)) for k in val)
 return sum((v*x**(2*k[1]+k[10])*y**k[11]*P0**k[12]*g**k[4] for k,v in val.items()),Y.zero)
up=coherent(U,'u');vp=coherent(V,'v')
print('exact coherent polynomials',len(up),len(vp),flush=True)
def ichart(p,X,B):
 xx=[Y.one];rr=[Y.zero for _ in range(1+max(j for i,j in p))]
 for _ in range(max(i for i,j in p)):xx.append(xx[-1]*X)
 for (i,j),v in p.items():rr[j]+=v*xx[i]
 z=Y.zero
 for d in reversed(rr):z=z*B+d
 return z
def prim(p,M):
 d={(i+1,j+1):v/QQ((i+1)*(j+1)) for (i,j),v in p.items()}
 I=max(i for i,j in d);J=max(j for i,j in d)
 D0=math.lcm(*(int(v.denominator) for v in d.values()))
 cc=[[0]*(J+1) for _ in range(I+1)]
 for (i,j),v in d.items():cc[i][j]=int(v*D0)*M**(I+J-i-j)
 def ev(c,x):
  t=0
  for v in reversed(c):t=t*x+v
  return t
 ps=[]
 for x in range(M+1):
  q=[ev([row[j] for row in cc],x) for j in range(J+1)]
  ps.append([ev(q,y) for y in range(M+1)])
 return ps,D0*M**(I+J)

cls=sys.argv[1];sub=int(sys.argv[2]);Ny=int(sys.argv[3])
focus='p' if cls=='pN' else '0'
if focus=='p':up=up.compose([(x,y),(y,x)]);vp=vp.compose([(x,y),(y,x)])
eps=[(11,10,10),(13,6,6)] if focus=='0' else [(11,10,10),(7,12,6)]
# Each vertex norm may use either of the two physical star factors with the
# same geometric angular mask; keep both exact scalar integrated norms.
def limits(a,A,act):
 if act:return (QQ(1),QQ(-1),QQ(1),QQ(1))
 if cls=='0p':
  lo=(QQ(1),QQ(-1)) if A<=QQ(7,8) else (QQ(-1),QQ(1)) if a>=QQ(9,8) else (QQ(1,8),QQ(0))
  return lo+(QQ(1,2),QQ(0))
 lo=(QQ(-1),QQ(1)) if a>=QQ(3,2) else (QQ(1,2),QQ(0))
 return lo+((QQ(2),QQ(0)) if focus=='p' and a>=1 else (QQ(1),QQ(1)))
def normtable(act):
 ctl=[2,3,4,5,6,7,8] if act else      [8,10,12,14,15,16,17,18,20,22,24] if cls=='0p' else      [8,10,12,14,16,18,20,22,24,26,28,30,32] if cls=='0N' else      [8,10,12,14,16,18,20,22,24,28,32,36,40,44,48]
 hs=[QQ(i,16) for i in ctl];out=[]
 for l,u in zip(hs,hs[1:]):
  c0,c1,c2,c3=limits(l,u,act)
  for i in range(sub):
   a=l+(u-l)*i/sub;A=l+(u-l)*(i+1)/sub
   X=a+(A-a)*x;B0=c0+c1*X;B1=c2+c3*X;B=B0+(B1-B0)*y
   JAC=(A-a)*(B1-B0)*B/2
   no=[]
   for poly,ep in zip([up,vp],eps):
    G=ichart(poly,X,B)*JAC
    M,dd=prim(G,Ny);z=QQ(0)
    for k in range(Ny):
     a0=a+(A-a)*k/Ny;b0=a+(A-a)*(k+1)/Ny
     for j in range(Ny):
      im=M[k+1][j+1]-M[k][j+1]-M[k+1][j]+M[k][j]
      assert im>=0, (a,A,k,j,ep,float(QQ(im,dd)))
      p0=min(c0+c1*r+(c2+c3*r-c0-c1*r)*QQ(s,Ny) for r in [a0,b0] for s in [j,j+1])
      de=a0**ep[0]*p0**ep[1]*(1+a0+p0)**ep[2]
      z+=QQ(im,dd)/de
    no.append(z)
   out.append((a,A,*no))
 return out
def up_sqrt(x):
 assert x>=0
 q=2**80
 return QQ(math.isqrt(int(x*q*q))+1,q)
def bound(N,TA,TI,mode):
 n=N+1;z=QQ(0)
 for s,S,su,sv in TA:
  for r,R,ru,rv in TI:
   if mode=='u':a,A,c,C,NU,NV=s,S,r,R,su,rv
   else:a,A,c,C,NU,NV=r,R,s,S,ru,sv
   assert S<=r
   lam=S/r
   ma=(C-c)*lam**n;mc=(A-a)*lam**n
   if n>1:
    # Exact radial weight bound in each column on the ordinary sorted domains.
    rlo=min(a,c);ahi=max(A,C)
    ma=min(ma,A*(QQ(1,n+1)+QQ(1,n-1)))
    mc=min(mc,C*(QQ(1,n+1)+QQ(1,n-1)))
   origA=A if focus=='0' else 1+A
   origC=C if focus=='0' else 1+C
   ff=A*A*C*C*origA*(origA+origC)**2/(32*(2*N+3)*r)
   z+=ff*up_sqrt(NU*NV*ma*mc)
 return z
T=normtable(True);W=normtable(False)
for N in [-1,6,8,10,12,16,18,22,26]:
 for m in ['u','v']:
  err=bound(N,T,W,m)
  print('coherent adjacent angular bound',cls,N,m,math.nextafter(float(err),math.inf),flush=True)
