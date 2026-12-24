# Uniform small-ratio closure: exactly two simple roots on the entire finite lower constant curve

For the actual finite separated middle four-terminal matched source H, on the lower constant channel t=t_l(b) there are **exactly two simple real roots for every 1<b<7/5**, one negative and one positive. The new uniform proof covers every 0<h=b−1≤2/25=.08 and overlaps the [previous exact-two interval](MIXED_FOUR_TERMINAL_LOWER_CURVE_POSITIVE_COEFFICIENT_EXTENSION_TO_108.md) [1.08,1.4) exactly at its boundary. It does not infer absence of finite saddles or additional roots off the lower curve. The previously qualitative small-h root-scale results remain unchanged: if ℓ=log(1/h), then hℓ|ξ_-|→3/8, and (1+y)h ξ_+/2 tends to the unique positive upper-layer root at y=1/3, where y=(1−t_l)/h. This proof supplies an explicit uniform count cutoff, not new error bounds on those scale asymptotics.

## Exact lower curve enclosure and zero-phase derivatives

Throughout 0<h≤.08 the lower curve lies strictly within
1/3+(5/2)h < y < 13/20.
To verify the upper edge, use y=13/20, the explicit rational q=(b+1)t/[b(1+t)] decreasing along this test edge, positive B_poly, and A_poly+(13/20)B_poly>0 on the whole edge. The lower bound m(q)>13/20 follows from a positive exact moment series at the minimum q. Hence C<0 at that upper y edge. At the lower test y=1/3+(5/2)h one has B_poly>0 and C>0. For .01≤h≤.08 this is checked with upper positive-moment enclosures at the largest q of each of seven simple h intervals and exact Bernstein signs of A_poly+m_upper B_poly. For smaller h it has a uniform elementary proof. Write δ=1−q and r=−A_poly/B_poly. Rational checks give h/2≤δ≤h and 1−r≤14h on the lower test for 0<h≤.01. For the complete elliptic integrals K,E with parameter q,
1−m=(E/K−δ)/(1−δ) ≥ (2/K−δ)/(2−δ).
Indeed E is concave as a function of δ, E(0)=1, and E'(δ)=(K−E)/[2(1−δ)], so E−1≥δ E'. For K, with u=cos θ, bound δ+(1−δ)u² below by (1−δ)(δ+u²), and integrate the two terms after splitting (1−u²)^−1/2 into 1 and its remainder. The remainder divided by u integrates to log 2, yielding
K ≤ [asinh(1/√δ)+log2]/√(1−δ) ≤ [log(4/√δ)+δ/4]/√(1−δ) ≤ 2+log(1/h).
For h≤.01, hK<67/1000 by monotonicity of h(2+log(1/h)) and the checked rational exponential bound log100<4.7. Hence 1−m≥1/K−δ/2>14h≥1−r, so m<r and C>0. The unique lower crossing and its direction now give the strict enclosure. On C=0 rationalize zero-phase G derivatives using m=−A_poly/B_poly and verify exact Bernstein signs on the skew chart between the two y lines. This gives G′(0)<0 and G'''(0)+G''(0)/2>0 throughout 0<h≤.08. Here G can be taken in any of the established positive pin-dependent normalizations. The derivative signs hold on the closed upper h face and the polynomial tests have positive coefficients in the strict physical interior. The curve/origin replay passes.

## Pointwise scaled endpoint comparison

Write w=1-u for the deficit in the pushed phase coordinate and let w0=3h/5. Use the unnormalized pushed density ρ and the normalization G=πe^(−ξ)mathcalH, so G'' is the transform of the ordinary kernel w²ρ(1−w). Set
a0=h²(1−t)/16=h³ y/16, a1=3a0/(2h).
The exact scaled endpoint comparisons are
ρ(1−w0)>0, and ρ(1−w)≥−a0 w^(-5/2)−a1 w^(-3/2) for 0<w≤w0.
They are verified on the entire closed box 0≤h≤.08, 1/3≤y≤.65, 0≤z=w/h≤.6 after stripping the known scale. Here is the algebraic construction so the sign certificate is independently interpretable. Substitute b=1+h,t=1−hy,u=1−hz into the actual rational A,B,L of ρ and call the results A_h,B_h,L_h. Put W=(1−hz)L_h, D=z² B_h/h, c0=−y/4+(2/3)hy, c_z=2/25+h. The replay proves
1+5z/12 ≤ √W ≤ 1+3z/4,
A_h/√W ≥ c0+c_z z.
For the second statement it verifies A_h≥(c0+c_z z)(1+kz) for both k=5/12 and 3/4 and selects the appropriate sqrt bound by the sign of c0+c_z z. Changing variables w=h z v² in the integral part of ρ therefore gives
z^(5/2)ρ(1−hz)/√h ≥ D/√W+2z³(c0+c_z z/3).
Set S=y/16+(3y/32)z+2z³(c0+c_z z/3). The required lower bound reduces to D/√W+S≥0. Here S>0; the exact conditional Bernstein check on each of seven closed leaves certifies either D≥0 or (S²W−D²)/z≥0, both sufficient, with removable z=0 by algebraic cancellation. At z=.6 the separate tests D>0 and D²>[2z³(c0+c_z z/3)]² W prove strict positivity of the last display. All normalized comparisons are polynomial rational identities with exact denominator signs; this replay passes and uses no shrinking pin charts or small-h uncontrolled errors.

## Positive root: strictly decreasing normalized source on positive phases

The finite-part derivative can be decomposed as a singular comparison and an ordinary residual without any unchecked delta ambiguity. Let S0(s) be the finite-part Laplace transform on 0<w<w0 of a0 w^(-3/2)+a1 w^(-1/2). Let R0(s) be the ordinary Laplace transform of
−wρ(1−w)−1_(w<w0)[a0 w^(-3/2)+a1 w^(-1/2)]
on w∈(0,1). The exact leading density endpoint is ρ(1−w)=−a0 w^(-5/2)+O(w^(-3/2)), from Z(1) or the rectangular B term, so the residual is integrable. The two transforms satisfy (S0+R0)'=G'' by the squared-endpoint identity. Their integration constant relative to G′ is zero: at large positive s, the exact top corner gives G′(s)=−2a0√π√s+O(s^(-1/2)), from the differentiated Watson corner expansion in half-integer powers; S0(s)=−2a0√π√s+O(s^(-1/2)) by Γ(−1/2) and exponential truncation, and R0(s)→0. Therefore G′=S0+R0 exactly.

The chosen a1 w0/a0=9/10, so S0(0)=−2a0/√w0+2a1√w0<0; S0 strictly decreases for s≥0 because its derivative is the ordinary transform of a strictly negative density. The residual density is nonpositive below w0 by the scaled comparison. Above w0 it equals −wρ. Since ρ(1−w0)>0, ρ is negative at both original endpoints, and the global two-turn theorem allows only two sign changes, this residual has only a negative-to-positive sign change as w increases. If w_a is the separator, R0(s)≤e^(−w_a s)R0(0) for s≥0 (weight magnifies the negative side relative to the positive one), and in particular R0(s)≤max(R0(0),0). Thus G′(s)≤max(G′(0),S0(0))<0 for every s≥0. With G(0)>0 and the negative right tail, the positive zero is unique and simple.

## Negative root: exact curvature alternatives

The squared-endpoint kernel has sign −,+,−, hence G'' has at most two real zeros with multiplicity and is negative in both far tails. If G''(0)≥0, then on the negative half-line either G is strictly concave, or G′ first decreases then increases. Its far-left sign is positive (G∼negative const·e^(−s)|s|^(-3/2)), while G′(0)<0, so G has one turning maximum there, and the final increasing-derivative portion, if present, still has negative G′. Since G(0)>0, it follows that the negative zero is unique and simple. If G''(0)<0, let u2 be the right positive-to-negative density sign change. The cutoff sign gives u2>1−w0>1/2. The derivative of e^((1−u2)s)G''(s) is the transform of (u−u2)(1−u)²ρ up to a positive exponential; this density has single sign change +→− as u grows. At s=0 the derivative is G'''(0)+(1−u2)G''(0)>G'''(0)+G''(0)/2>0. By sign comparison under negative exponential phases it stays strictly positive for all s≤0. Thus G''<0 there, and strict concavity with negative left tail and positive G(0) gives again one simple negative root. This completes the count uniformly up to and including h=.08, with no appeal to an unspecified asymptotic neighborhood.

## Exact symbolic replays

Run each block separately with Python and SymPy.

```python
import sympy as s
from sympy.polys.rings import ring
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L
vv=[s.factor(s.cancel((1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*L/x**(j+1))) for j in range(4)]
d=lambda q:s.factor(s.diff(q,x)-q*s.diff(P,x)/(2*P))
A=s.factor(sum((-1)**j*s.factorial(j)*vv[j] for j in range(4)))
B=s.factor(x*(vv[1]-4*vv[2]+18*vv[3])+x*x*(-d(vv[2])+9*d(vv[3]))+x**3*d(d(vv[3])))
print("prek",flush=True)
D=s.factor(d(B)-A)
num,den=s.fraction(D)
print("den",den,flush=True)
Z=s.Poly(num,x,t)
print("degrees",Z.degree(x),Z.degree(t),flush=True)


assert s.factor(den-96*(bs-1)*(x-1)**3*((bs+1)*t*x-bs*t-bs)**2)==0

from fractions import Fraction as F
from itertools import product
from math import comb
def bcoeff(expr,vars,box):
 pp=s.Poly(expr,*vars); dd=pp.degree_list();aa={i:F(c) for i,c in pp.terms()}
 for k,n in enumerate(dd):
  lo,hi=map(F,box[k])
  U=[[sum(F(comb(j,l)*comb(i,l),comb(n,l))*lo**(j-l)*(hi-lo)**l for l in range(min(i,j)+1)) for j in range(n+1)] for i in range(n+1)]
  aa={i:sum(U[i[k]][j]*aa.get(i[:k]+(j,)+i[k+1:],0) for j in range(n+1)) for i in product(*[range(m+1) for m in dd])}
 return aa,dd
def split(a,de,k):
 L={};R={};n=de[k]
 for i in product(*[range(x+1) if j!=k else [0] for j,x in enumerate(de)]):
  ix=lambda j:i[:k]+(j,)+i[k+1:]
  seq=[a[ix(j)] for j in range(n+1)]
  L[ix(0)]=seq[0];R[ix(n)]=seq[-1]
  for j in range(1,n+1):
   seq=[(x+y)/2 for x,y in zip(seq,seq[1:])]
   L[ix(j)]=seq[0];R[ix(n-j)]=seq[-1]
 return [L,R]
def prove(expr,vars,box,depth=10,axes=None):
 co,ds=bcoeff(expr,vars,box);todo=[(co,0)];leaves=0
 axes=axes or range(len(vars))
 while todo:
  a,k=todo.pop()
  if min(a.values())>0:leaves+=1;continue
  assert k<depth
  todo.extend((v,k+1) for v in split(a,ds,axes[k%len(axes)]))
 return leaves

h,y,z=s.symbols('h y z'); ss={bs:1+h,t:1-h*y,x:1-h*z}
Ar=s.factor(A.subs(ss));Br=s.factor(B.subs(ss));Lr=s.factor((x*(1-x)*L).subs(ss)/((1-h*z)*h*z))
W=s.factor((1-h*z)*Lr)
c0=-y/4+s.Rational(2,3)*h*y
cz=s.Rational(2,25)+h
P=c0+cz*z
D0=s.factor(Br*z*z/h)
S=y/16+s.Rational(3,32)*y*z+2*z**3*(c0+cz*z/3)
chart=[('0','.08'),(F(1,3),F(13,20)),('0','.6')]
def signed(R,vs,box):
 N,D=s.fraction(s.factor(R));fact=s.factor_list(D);sg=s.sign(fact[0])
 for v,k in fact[1]:
  a,d=bcoeff(v,vs,box);lo,hi=min(a.values()),max(a.values())
  assert lo>0 or hi<0,(v,lo,hi)
  if hi<0 and k%2:sg=-sg
 return sg*N
def certify(R,strict=True,box=chart,vs=(h,y,z)):
 N=signed(R,vs,box)
 a,dds=bcoeff(N,vs,box)
 if strict:return prove(N,vs,box,12,axes=[2,0,2,1])
 if min(a.values())>=0:return 1
 todo=[(a,0)];leaves=0
 while todo:
  a,k=todo.pop()
  if min(a.values())>=0:leaves+=1;continue
  assert k<11
  todo.extend((v,k+1) for v in split(a,dds,[2,0,2,1][k%4]))
 return leaves
print('lower sqrt',certify((W-(1+s.Rational(5,12)*z)**2)/z),flush=True)
print('upper sqrt',certify(((1+s.Rational(3,4)*z)**2-W)/z,False),flush=True)
for r0 in [s.Rational(5,12),s.Rational(3,4)]:
 print('A lower',r0,certify(Ar-P*(1+r0*z),False),flush=True)
print('S positive',certify(S),flush=True)
a0,d0=bcoeff(signed(D0,(h,y,z),chart),(h,y,z),chart)
a1,d1=bcoeff(signed(s.cancel((S*S*W-D0*D0)/z),(h,y,z),chart),(h,y,z),chart)
todo=[(a0,a1,0)];n=0
while todo:
 a,b,k=todo.pop()
 if min(a.values())>=0 or min(b.values())>=0:n+=1;continue
 assert k<12
 axis=[2,0,2,1][k%4]
 todo.extend((v,w,k+1) for v,w in zip(split(a,d0,axis),split(b,d1,axis)))
print('residual comparison',n,flush=True)
Z=s.Rational(3,5)
P2=(2*z**3*(c0+cz*z/3)).subs(z,Z)
D2=D0.subs(z,Z);W2=W.subs(z,Z)
print('endpoint positive',certify(D2,True,chart[:2],(h,y)),certify(D2*D2-P2*P2*W2,True,chart[:2],(h,y)),flush=True)
```

```python
import sympy as s
from sympy.polys.rings import ring
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L

q=(bs+1)*t/(bs*(1+t));ps=[2,2,1,0]
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j/bs**2*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]
AP=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
BP=-bs**3*t*t-2*bs**3*t-bs**3-12*bs**2*t*t+10*bs**2*t+6*bs**2+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t
m=s.symbols('m')
M=[s.S(1),m]
for k in range(12):
 M.append(s.factor(((k+1)*(1+q)*M[k+1]-(k+s.Rational(1,2))*M[k])/((k+s.Rational(3,2))*q)))
J=[s.factor((1-q*m)/(1-q))]
for k in range(12):J.append(s.factor((J[k]-M[k])/q))
def moment(k,p):
 if p==1:return M[k]
 if p==0:return M[k]-q*M[k+1]
 return J[k]
fs=[]
for n in range(4):
 f=s.factor(sum(s.factorial(n)/s.factorial(n-j)/(n+1)*v*moment(k+n-j,p) for j,(p,U) in enumerate(zip(ps,Qs)) if j<=n for (k,),v in U.terms()))
 fs.append(f)
G=[s.factor(sum(s.binomial(n,j)*(-1)**(n-j)*fs[j] for j in range(n+1)).subs(m,-AP/BP)) for n in range(4)]


h,y=s.symbols('h y')
D0=30240*bs*t**4*(bs-1)*(bs+1)**2*(t+1)*BP
Hv=[s.Poly(s.cancel(D0*g),bs,t).as_expr() for g in G]
from fractions import Fraction as F
from math import comb,factorial
W=s.symbols('W')
P=s.cancel(P/(h**4*(y+1)))
def bb(expr,vars,box):
 poly=s.Poly(expr,*vars);n,m=poly.degree_list(); aa={i:F(z) for i,z in poly.terms()}
 def mat(n,o,p):
  return [[sum(F(comb(j,k)*comb(i,k),comb(n,k))*o**(j-k)*(p-o)**k for k in range(min(i,j)+1)) for j in range(n+1)] for i in range(n+1)]
 U=mat(n,*map(F,box[0]));V=mat(m,*map(F,box[1]))
 B=[[sum(U[i][k]*aa.get((k,j),0) for k in range(n+1)) for j in range(m+1)] for i in range(n+1)]
 return [sum(V[j][k]*B[i][k] for k in range(m+1)) for i in range(n+1) for j in range(m+1)]


v=s.symbols('v')
defs={bs:1+h,t:1-h*y}
U=[s.factor((-Hv[1]).subs(defs)/h**4),s.factor((2*Hv[3]+Hv[2]).subs(defs)/h**5)]


upper=s.Rational(13,20); lower=s.Rational(1,3)+s.Rational(5,2)*h
def br(P,a,b):
 return bb(s.factor(P),(h,v),[(a,b),(0,1)])
def pos(R,a,b,strict=True):
 n,d=s.fraction(s.factor(R))
 den=br(d,a,b)
 assert min(den)>0 or max(den)<0
 num=br(n if min(den)>0 else -n,a,b)
 assert min(num)>0 if strict else min(num)>=0 and max(num)>0
def pin(yv):
 B0=1+h;T0=1-h*yv
 return {bs:B0,t:T0},s.factor((B0+1)*T0/(B0*(1+T0)))
def mratio(q,n=800):
 q=F(q);assert q<F(199,200)
 def mom(k):
  def a(i):return F(comb(2*i,i)*comb(2*(i+k),i+k),4**(2*i+k))*q**i
  x=sum(a(i) for i in range(n))
  return x,x+200*a(n)
 a,b=mom(0),mom(1);return b[0]/a[1],b[1]/a[0]
su,qu=pin(upper)
pos(-s.diff(qu,h),0,F(2,25))
mlo,_=mratio(qu.subs(h,s.Rational(2,25)))
assert mlo>F(13,20)
pos(s.cancel(BP.subs(su)/h**2),0,F(2,25))
pos(s.cancel((AP+s.Rational(13,20)*BP).subs(su)/h**2),0,F(2,25))
sl,ql=pin(lower);dl=1-ql
pos(-s.diff(ql,h),0,F(2,25))
pos(s.cancel(BP.subs(sl)/h**2),0,F(2,25))
pos(s.cancel(dl/h-s.Rational(1,2)),0,F(1,100))
pos(s.cancel(1-dl/h),0,F(1,100))
pos(s.cancel(14-(1+AP/BP).subs(sl)/h),0,F(1,100),False)
assert sum(F(47,10)**n/factorial(n) for n in range(15))>100
assert sum(F(7,4)**n/factorial(n) for n in range(10))**2>32
assert F(1000,67)-F(1,2)>14
for k in range(1,8):
 lo=F(k,100);hi=F(k+1,100)
 _,mh=mratio(ql.subs(h,lo))
 pos(s.cancel(-(AP+s.Rational(mh)*BP).subs(sl)/h**2),lo,hi)
 print('lower curve bracket',lo,hi,flush=True)
for j,R in enumerate(U):
 PP=s.factor(R.subs(y,lower+v*(upper-lower)))
 B0=bb(PP,(h,v),[(0,F(2,25)),(0,1)])
 assert min(B0)>=0 and max(B0)>0
 B1=bb(PP.subs(h,s.Rational(2,25)),(h,v),[(0,1),(0,1)])
 assert min(B1)>=0 and max(B1)>0
 print('on curve derivative sign',j,flush=True)
```
