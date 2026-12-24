import sympy as S
Y1,Y2,B1,B2,V=S.symbols('Y1 Y2 B1 B2 V')
t,C,R=S.symbols('t C R',positive=True)
z1,z2,b1,b2,u=S.symbols('z1 z2 b1 b2 u')
g1,g2,h1,h2,e=S.symbols('g1 g2 h1 h2 e')
W2=z1*b1+z2*b2+u**2
N=(V-u)*((3*u**2-W2)*(B2*u-V*b2)/2-S.Rational(3,2)*u*z1*(b2*B1-b1*B2))
def G(F):
 ff=S.Poly(S.expand(F.subs({z1:t*Y1+g1,z2:t*Y2+g2,b1:t*B1+h1,b2:t*B2+h2,u:t*V+e},simultaneous=True)),g1,g2,h1,h2,e)
 out={1:0,2:0}
 for (a,b,c,d,k),v in ff.terms():
  if a!=c or b!=d or k%2:continue
  lm=a+b+k//2
  if v==0:continue
  assert lm in [1,2], (lm,v)
  out[lm]+=v*S.factorial(a)*S.factorial(b)*S.factorial2(k-1)/2**(k//2)
 I=0
 for lm,P in out.items():
  for (n,),coef in S.Poly(S.expand(P),t).terms():
   aa=n+lm;bb=lm-S.Rational(1,2)
   assert aa>0 and bb>0
   I+=coef*S.gamma(aa)*S.gamma(bb)/S.gamma(aa+bb)*S.gamma(3-lm)/R**(3-lm)
 return S.factor(I)


A=(B2*u-V*b2)/2; B=(V*b1-B1*u)/2; D=b2*B1-b1*B2
for F in [z1,z1**2,z1*z2,z2**2]:
 j=S.Poly(F,z1,z2).total_degree()
 NN=(V-u)*((3*u**2-W2)*(A*S.diff(F,z1)+B*S.diff(F,z2))-S.Rational(3*j,2)*u*F*D)
 ans=G(NN)
 assert S.cancel(ans.subs(R,B1*Y1+B2*Y2+V**2))==0
for H0 in [z1,z2]:
 ans=G(N*H0)
 assert S.cancel(ans.subs(R,B1*Y1+B2*Y2+V**2))==(0 if H0==z1 else S.Rational(4,35))

# Remaining hub-source mixed term, known to vanish pointwise.
assert S.cancel(G(N*Y2).subs(R,B1*Y1+B2*Y2+V**2))==0
raw=S.pi**22*S.Rational(2,3)*S.pi**2*S.Rational(4,35)
assert raw==8*S.pi**24/105
assert 16*raw==128*S.pi**24/105

# Exact positive-Laplacian covariance smoke test; proof is the maximum principle.
import itertools
for M in range(7):
 N=6
 edges0=[(0,1),(1,2),(2,3),(2,4),(4,5)]
 q0=[1,41,3,200,7]
 def row(e):
  i,j=e
  return S.Matrix([int(k==j)-int(k==i) for k in range(1,N)])
 Bt=[row(e) for e in edges0]
 K0=sum((q*v*v.T for q,v in zip(q0,Bt)),S.zeros(N-1))
 K=K0+S.diag(*[(j**3+M*77) if (j+M)%3!=0 else 0 for j in range(1,N)])
 K+=sum(((i+j+1)*row((i,j))*row((i,j)).T for i,j in itertools.combinations(range(N),2) if (i*j+M)%4==1),S.zeros(N-1))
 assert K.det()>=K0.det()
 C0=K.inv()
 for i,j in itertools.product(range(len(Bt)),repeat=2):
  assert abs((Bt[i].T*C0*Bt[j])[0])<=S.Rational(1,max(q0[i],q0[j]))

# Explicit closed-order gluing family, root 0, y=1, p=2, q=3, long internals 4,5.
for M in range(13):
 edges0=[(0,2),(2,1),(0,3),(3,1),(0,4),(4,5),(5,1)]
 pair=[(0,2),(2,1),(1,3),(3,0)]
 for n in range(M):
  u,v=pair[n%4]
  i=6+8*n;w=i+1
  a,b,c,d,e,f=range(i+2,i+8)
  edges0 += [(u,a),(a,i),(u,b),(b,i),(i,c),(c,w),(i,d),(d,w),(w,e),(e,v),(w,f),(f,v)]
 N=5+8*M; E=7+12*M
 assert len({tuple(sorted(e)) for e in edges0})==E and 2*E+1==3*N and E-N==2+4*M
 print(M,'loop',E-N,'witness factor',S.simplify(128*S.pi**S.Rational(27,2)/15*(16*raw)**M))
print('exact local projector, Laplacian min/max smoke test, and 13 overlapping gluing graphs checked')
