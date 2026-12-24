import sympy as S
A,u,b,e,X,Y,phi,M,se,sx,lx,ly=S.symbols("A u b e X Y phi M se sx lx ly",nonzero=True)
Db,De,Dx,Dy,Fy,C,K=S.symbols("Db De Dx Dy Fy C K",real=True)
# Basis du,ds,dt,db,dX,dY,de.
def fo(d):return {(i,):v for i,v in d.items()}
def wedge(a,b):
 out={}
 for i,x in a.items():
  for j,y in b.items():
   if set(i)&set(j):continue
   key=tuple(sorted(i+j));sgn=(-1)**sum(p>q for p in i for q in j)
   out[key]=out.get(key,0)+sgn*x*y
 return out
def wp(*vs):
 out={():1}
 for v in vs:out=wedge(out,v)
 return out
def iu(a):return {k[1:]:v for k,v in a.items() if k and k[0]==0}
H=wp(fo({1:lx*X,4:phi/X,3:-phi/b}),fo({2:ly*Y,5:phi/Y,3:-phi/b}),fo({3:phi/b,6:-phi/e}))
Fb,Fe,Fx=(A-u)*Db/b,(A-se*u)*De/e,(A-sx*u)*Dx/X
R=wp(fo({0:-Db,3:-Fb/2}),fo({0:-sx*C*Dx,4:-C*Fx/2,1:K}),fo({0:-Dy,5:-Fy/2}),fo({0:-se*De,6:-Fe/2}))
raw=wedge(H,iu(R))[(1,2,3,4,5,6)]/M
base=A*(1-se)*Db*De*Fy/(b*e*M)
assert S.factor(raw-base*(lx*X*ly*Y*phi*C*Fx/8+ly*Y*phi**2*K/(4*X)))==0
x=S.symbols("x",positive=True)
B=S.gamma(S.Rational(3,2))**2/S.gamma(3)
assert S.simplify(B-S.pi/8)==0
I=S.integrate(x/(1+x)**S.Rational(7,2),(x,0,S.oo))
assert I==S.Rational(4,15)
L=S.factor(S.pi**2/16*2*B*(-2)*I)
assert L==-S.pi**3/120
assert -8*2*L==2*S.pi**3/15
print("Exact exterior algebra verified ordinary, two-source split, and constant-profile star specializations.")
print("Exact marginal log coefficient for the full x-ear amplitude: 2*pi^3/15.")

sy,Cy,Ky=S.symbols("sy Cy Ky",nonzero=True)
py=fo({0:-sy*Cy*Dy,5:-Cy*Fy/2,2:Ky})
full=wp(fo({0:-Db,3:-Fb/2}),fo({0:-sx*C*Dx,4:-C*Fx/2,1:K}),py,fo({0:-se*De,6:-Fe/2}))
full_coeff=S.factor(wedge(H,iu(full))[(1,2,3,4,5,6)]/M)
product=A*(1-se)*Db*De*phi/(8*b*e*M)*(lx*X*C*Fx+2*phi*K/X)*(ly*Y*Cy*Fy+2*phi*Ky/Y)
assert S.factor(full_coeff-product)==0
print("Exact factorization for both independently sourced real split slots passed.")
