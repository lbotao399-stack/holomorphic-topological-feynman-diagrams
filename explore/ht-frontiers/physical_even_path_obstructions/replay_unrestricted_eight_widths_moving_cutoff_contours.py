from itertools import combinations
from functools import lru_cache
import sympy as S
from htk.graph import Graph
E=sorted({(0,1),(1,2),(2,3),(3,4),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}-{(0,1),(3,4)})+[(3,4)]
A={0,1,2,3,8,9}
I=[e for e,(u,v) in enumerate(E) if (u in A)==(v in A)]
J=[e for e in range(len(E)) if e not in I]
B=S.Matrix(Graph(10,E).incidence()); C=S.Matrix(Graph(10,E).cycle_matrix())
assert len(I)==8
D=1000

e=E.index((0,4));assert e in J
E=E+[(0,10),(4,10),(0,11),(4,11)]
Cp=S.zeros(10,len(E));Cp[:8,:17]=C
for k in range(2):
 Cp[8+k,e]=-1;Cp[8+k,17+2*k]=1;Cp[8+k,18+2*k]=-1
C=Cp
I=I+[18,20]
B=S.Matrix(Graph(12,E).incidence())
assert B.T*C.T==S.zeros(11,10)
assert B[[j for j in range(len(E)) if j not in I],:].rank()==11

for mask in range(1,1<<12):
 nv=mask.bit_count()
 if nv<2: continue
 ec=sum(1 for u,v in E if (mask>>u)&(mask>>v)&1)
 assert ec<=2*nv-3
D=1000000

from sys import argv
WIDTH=int(argv[2]) if len(argv)>2 else 1000000001
CROSS=int(argv[3]) if len(argv)>3 else 1
M0=C*S.diag(*[WIDTH if j in (18,20) else (CROSS if j==e else (D if j in I or j==16 else 1000)) for j in range(len(E))])*C.T
Ci=C[:,I]


from itertools import combinations
from functools import lru_cache
from sys import argv
P=int(argv[1]) if len(argv)>1 else 1000003

m=2;r=1;h=5;Max=8
from math import comb
xi0=1000
base=[S.Rational(1,xi0) if j==e else (S.Integer(1000) if j in I or j==16 else S.Integer(1)) for j in range(17)]+[1]*4
phi=S.Matrix([int(j in A) for j in range(11)])
j0=S.diag(*[1/S.Rational(x) for x in base])*B*phi
Co=C[:8,:17]
old=[j for j in range(17) if j!=16]
new=[18,20]
Ce=Co[:,e]
A0=Co*S.diag(*[base[j] if j!=e else 0 for j in range(17)])*Co.T


from itertools import product
E0=[E.index(q) for q in [(0,8),(1,2),(2,3),(5,6),(0,4)]]
W=[1000*Co[:,j]*Co[:,j].T if i<4 else Co[:,j]*Co[:,j].T for i,j in enumerate(E0)]
M0=A0-sum(W[:4],S.zeros(8))
dct={}
for bit in product((0,1), repeat=5):
 dct[bit]=(M0+sum((v*X for v,X in zip(bit,W)),S.zeros(8))).det()
def coeff(indices,z,w):
 r=0
 for t in product((0,1),repeat=len(indices)):
  B=[0,0,z,w,0]
  for k,l in zip(indices,t):B[k]=l
  r+=(-1)**(len(indices)-sum(t))*dct[tuple(B)]
 return r
def cross(z,w,y):
 M=M0+z*W[2]+w*W[3]+y*W[1]
 return M.det()*(Co[:,E0[0]].T*M.inv()*Co[:,E0[-1]])[0]
y,z,w=S.symbols("y z w")
auto=lambda q: S.expand(sum(coeff(q,i,j)*(z if i else 1-z)*(w if j else 1-w) for i,j in product((0,1),repeat=2)))
A=auto([])+y*auto([1]);AX=auto([0])+y*auto([0,1]);D=auto([4])+y*auto([1,4]);DX=auto([0,4])+y*auto([0,1,4])
L=S.expand(sum(cross(i,j,k)*(z if i else 1-z)*(w if j else 1-w)*(y if k else 1-y) for i,j,k in product((0,1),repeat=3)))
assert S.expand(AX*D-A*DX-1000*L**2)==0
def yp(F,i):return S.Poly(F,y).nth(i)
l0,l1=yp(L,0),yp(L,1)
p0,p1=yp(DX,0),yp(DX,1)
U=S.factor(p0*l1-p1*l0);Q=S.factor(U*l1)
print('relative factors',[(S.degree(p,z),S.degree(p,w),n) for p,n in S.factor_list(Q)[1]])
A0,D0=yp(A,0),yp(D,0)
def rootQ(F,x): 
 ff=S.Poly(F,x);assert ff.degree()==1; return S.cancel(-ff.nth(0)/ff.nth(1))
wd=rootQ(D0.subs(z,0),w);wl=rootQ(l0.subs(z,0),w);wa=rootQ(A0.subs(z,0),w)
zs1=rootQ(D0,z);zs2=rootQ(l0,z)
print('wd,wl,wa',[(r,float(r)) for r in (wd,wl,wa)])
print('z endpoints at wd/wl',[(r,float(r)) for r in (zs1.subs(w,wd),zs2.subs(w,wd),zs1.subs(w,wl),zs2.subs(w,wl))])
for we in [wd,wl]:
 print('corner, w',we)
 for name,F in [('a0',A),('a1',AX),('d0',D),('d1',DX),('ell',L)]:
  f=F.subs({w:we,z:0});r=rootQ(f,y)
  print(name,'yroot',r,float(r),'sgn',S.sign(f.subs(y,0)))
factors=[p for p,n in S.factor_list(Q)[1] if p.has(z)]
assert len(factors)==3
r=[rootQ(p,z) for p in factors]
mf=(r[2]-r[0])/(r[1]-r[0]); u0=mf.subs(w,1); u1=S.diff(mf,w).subs(w,1)
jlog=(3*(2*u0-1)/(1-u0+u0*u0)-2/u0+2/(1-u0))*u1
print('j_w at 1 nonzero',jlog!=0)

Y0=yp(D,0);Y1=yp(D,1)
Zden=S.Poly(Y0,z).nth(1);Znum=S.Poly(Y0,z).nth(0)
assert all(Zden.subs(w,ww)>0 for ww in [wd,wl])
v,t=S.symbols("v t")
from math import comb
def bern(F):
 F=S.Poly(S.expand(F),v,t)
 ns,nt=F.degree(v),F.degree(t)
 cs=dict(F.terms())
 return [sum(cs.get((i,j),0)*S.Rational(comb(k,i)*comb(l,j),comb(ns,i)*comb(nt,j)) for i in range(k+1) for j in range(l+1)) for k in range(ns+1) for l in range(nt+1)]
def test(F,depth=0):
 K=bern(F)
 if min(K)>0:return (1,depth)
 assert depth<12, (min(K),F)
 A=[test(F.subs({v:(v+i)/2,t:(t+j)/2},simultaneous=True),depth+1) for i,j in product((0,1), repeat=2)]
 return (sum(x[0] for x in A),max(x[1] for x in A))
def clear(F):
 n=S.degree(F,z)
 pp=S.Poly(F,z)
 FF=sum(pp.nth(j)*(-t*Znum)**j*Zden**(n-j) for j in range(n+1))
 return S.expand(FF.subs(w,wd+(wl-wd)*v))
forms={'D_y':Y1,'d1_y=0':p0,'d1_y=yD':p0*Y1-p1*Y0,'a1_y=yD':yp(AX,0)*Y1-yp(AX,1)*Y0,'ell_y=yD':l0*Y1-l1*Y0}
for name,F in forms.items():print("triangle",name,test(clear(F)))
ELz=S.Poly(l0,z).nth(1)
assert all(ELz.subs(w,ww)<0 for ww in [wd,wl]) and l0.subs({w:wd,z:0})>0
print('ell0 triangle positive except second corner')
zA=rootQ(A0,z).subs(w,wd);zL=rootQ(l0,z).subs(w,wd)
print("zA at wd",zA,float(zA))
assert zA>0 and zL>100*zA
d0z0=Y1.subs({w:wd,z:0})
assert d0z0>0 and S.Poly(Y0,z).nth(1).subs(w,wd)>0
for t0 in [0,zA/2,zA,zA*2]:
 f0=A.subs({w:wd,z:t0});rt=rootQ(f0,y)
 print("z probe",float(t0),'a0-y root',float(rt),'d0-y root',float(rootQ(D.subs({w:wd,z:t0}),y)))
 FF=[rootQ(G.subs({w:wd,z:t0}),y) for G in [AX,D,DX,L]]
 assert all(ff<0 for ff in [FF[0],FF[2],FF[3]]) and FF[1]<=0
assert S.diff(rootQ(A0,z),w).subs(w,wd)<0
print('first w corner z-root safe, ordered, upper detour sign')
for f in factors:
 ww=rootQ(f.subs(z,0),w)
 gg=S.Poly(Q.subs(w,ww),z)
 assert gg.degree()==3 and S.gcd(gg,gg.diff()).degree()==0 and gg.eval(zs2.subs(w,ww))!=0
print('third local endpoint all three smooth')

Zs=S.Rational(1,10**8);Ze=S.Rational(1,10**6);Zrad=S.Rational(1,10**8)
Ys=S.Rational(1,10**7);Ye=S.Rational(1,10**5)
Ym=S.Rational(1,10**9);YM=S.Rational(1,10**6)
assert 0<Zs<zA-Zrad<zA+Zrad<Ze
aW=A.subs(w,wd);dy0=rootQ(aW,y).subs(z,0)
assert Ys<dy0-S.Rational(1,10**7)<dy0+S.Rational(1,10**7)<Ye
# On |z|<=2*Zs, the y=a0 root stays inside the fixed disk and the y=d0 root stays inside Ys.
def aff_bound(P,r):
 pp=S.Poly(P,z)
 assert pp.degree()<=1
 return abs(pp.nth(0))+r*abs(pp.nth(1))
def aff_lower(P,r):
 pp=S.Poly(P,z)
 assert pp.degree()<=1
 return abs(pp.nth(0))-r*abs(pp.nth(1))
for G0,ctr,rr in [(aW,dy0,S.Rational(1,10**7)),(D.subs(w,wd),0,Ys)]:
 p0,p1=yp(G0,0),yp(G0,1)
 assert aff_bound(p0+ctr*p1,2*Zs)<rr*aff_lower(p1,2*Zs)
# On the straight first middle arc a0 has exactly one positive root inside the fixed y-detour disk.
for zz in (Zs,zA-Zrad):
 assert aW.subs({z:zz,y:Ym})<0 and aW.subs({z:zz,y:YM})>0
# Other y roots are outside positive arcs on the entire first z detour.
for G0 in (AX,DX,L):
 for zz,yy in product((0,Ze),(0,Ye)):
  assert G0.subs({z:zz,y:yy,w:wd})>0
for zz,yy in product((Zs,Ze),(0,Ye)):
 assert D.subs({z:zz,y:yy,w:wd})>0
a0w=S.diff(yp(A,0),w).subs(w,wd)
ay=yp(A,1).subs(w,wd)
ayw=S.diff(yp(A,1),w).subs(w,wd)
N=S.expand(a0w*ay-yp(aW,0)*ayw)
# Negative derivative of the a0 y root for upper w on the whole real left z interval.
p=S.Poly(S.expand(N.subs(z,Zs+(zA-Zrad-Zs)*v)),v)
assert min(sum(p.nth(i)*S.Rational(comb(k,i),comb(p.degree(),i)) for i in range(k+1)) for k in range(p.degree()+1))>0
assert yp(A,0).subs({w:wd,z:Ze})>0 and yp(D,0).subs({w:wd,z:Ze})>0
assert yp(DX,1).subs({w:wl,z:0})>0 and l1.subs({w:wl,z:0})!=0
assert Q.subs({w:wl,z:0})!=0
print('named first w z and y detours; regular second endpoint all certified exactly')
