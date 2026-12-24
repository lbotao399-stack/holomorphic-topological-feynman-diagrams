# Exact scalar corner order seven over C(q)

This result is for the distinct-pin double-scaled continued cut with (1,2,3), not for the full pinned nonzero-source problem. The exact minimum is seven over C(q), and also over C(x) for q=x²/16 by the earlier lower bound. Over Q(q) the minimum is only bounded by 7–8 unless the rationality of an explicit ratio of moments is settled.

## Rational order-eight common divisor

Let L12 and L10 be respectively the homogeneous moment eliminator and the contact-saturated operator from the preceding notes. Convert to Euler D=q∂q, using D a=aD+q a′. For L10 the term c_{j,k} λ^k ∂λ^j becomes, after Laplace transform and division by x,
c_{j,k} (−1)^j (16q)^((j−k−1)/2) ∏_{l=0}^{k−1}(2D+j−l).
Their right Euclidean remainders have orders 9,8, and then the zero operator. The primitive order-eight remainder has ascending coefficients recorded in code below. The proof that it annihilates the physical period is the Euclidean identity, not simply that it right-divides both operators. One can also check it right-divides both independently. The raw numerator/denominator degrees and clearing conventions are explicitly checked below.

## Two exact rational adjoint vectors and the physical right factor

Set C(q)=c8(q)/512 for the quartic leading Euler coefficient c8 of L8. Define u_j=P_j/(q² C²), using ascending affine coordinate q in the following numerator polynomials (each can be rescaled independently):
```
P1=(90596966400*q^5+7139229696*q^4−7800938496*q^3−45627008*q^2−433554*q+8239)/90596966400
P2=(5218385264640000*q^6−2477794033926144*q^4+257124837433344*q^3−3139320578688*q^2+22088485606*q−130720821)/5218385264640000
```
The dlog(q)-formal adjoint is L8* u=∑_{i=0}^8 (−D)^i(c_i u), and direct QQ differentiation gives zero for both u1,u2. Their different leading numerator degrees prove independence. Rank 5 on the seven rational numerator monomials is an independent construction; rank is not needed once these two exact vectors have been verified.

For any u and v define B(u,v)=∑_{i=1}^8∑_{j=0}^{i−1} (−D)^j(c_i u) D^(i−1−j)v. The Leibniz rule telescopes to D B(u,v)=u L8 v−(L8* u)v. Thus for actual Y the two B(u_j,Y) are constants. If Y=y0+y1 q+y2 q²+..., the constants are
```
B1=−(13654848*y0−3409063*y1+370755*y2)/35831100211200
B2=(24770601024*y0−15955468319*y1+1960812315*y2)/687957124055040000
```
in precisely the monic-P normalization above. For the actual period y0=1, yj=b_j m_{2j}/m_0. Take the nonzero combination u=B2 u1−B1 u2 when the constants are not both zero, or either u_j if both were zero. The differential operator R(v)=u^(-1)B(u,v) has order seven, leading coefficient c8, and rational q coefficients over C. It annihilates Y. Moreover
L8=(D+(D u)/u) R.
The earlier seven distinct roots of the Laplace top symbol give the matching lower bound. This lower bound also rules out B1=B2=0: otherwise two distinct normalized order-seven operators u_j^(-1)B(u_j,·) would annihilate Y, and their difference is nonzero of order ≤6. To see the operators differ, their order-six coefficients differ by −c8 times the difference of logarithmic Euler derivatives of the independent u_j. Equivalently the concomitant kernel on this two-dimensional space is exactly one.

The C(q) conclusion does not require arbitrary varying branch constants: the coefficients of the chosen combination are fixed complex numbers supplied by actual period initial values. These numbers are not known to have rational ratio. The proof neither identifies a Q(q) order-seven factor annihilating Y nor asserts Q(q) minimum eight.

## Runnable arithmetic

In the first block supply cc from the earlier contact-saturated program. It is the canonical integer array whose independent hash is checked here. The second block is self-contained and directly verifies the rational adjoint vectors and concomitants.

```python
import hashlib
from sympy import *
q,D,n=symbols('q D n')
K=QQ.frac_field(q);Q=K.gens[0]
# Set cc to the primitive integer coefficient array pol[j-1].nth(k) from the contact certificate.
assert hashlib.sha256(repr(cc).encode()).hexdigest()=='cbea23ac76e8d1aa714ab774021cabbce8fe60c4c383326e911b715dc54cbcd4'
L=sum((-1)**j*c*(16*q)**((j-k-1)//2)*prod(2*D+j-l for l in range(k)) for j,row in enumerate(cc,1) for k,c in enumerate(row) if c)
p=[663552*(n+2)*(n+3)*(2*n+5)*(2*n+7)*(4*n+11)*(40*n+153),-2304*(n+1)*(n+3)*(2*n+3)*(2*n+7)*(4*n+7)*(4480*n**3+38896*n**2+109408*n+100035),2*(n+1)*(n+2)*(2*n+3)*(2*n+5)*(4*n+7)*(4*n+9)*(4*n+11)*(31360*n**3+310672*n**2+1020904*n+1112883),-(n+1)*(n+2)*(n+3)*(2*n+3)*(2*n+5)*(2*n+7)*(4*n+7)*(4*n+9)*(4*n+11)*(4*n+13)*(4*n+15)*(40*n+113)]
S=sum(q**(3-j)*v.subs(n,D-j) for j,v in enumerate(p))
def ope(v):
 V=Poly(expand(v),D);return [K.from_sympy(V.nth(j)) for j in range(V.degree()+1)]
def dl(A):
 B=[Q*v.diff(Q) for v in A]+[K.zero]
 for j,v in enumerate(A):B[j+1]+=v
 return B
def rem(A,B):
 A=A[:];N=len(B); C=B[:]
 for j in range(len(A)-N+1):
  if j:C=dl(C)
  if not j:T=[C]
  else:T.append(C)
 while len(A)>=N:
  k=len(A)-N;c=A[-1]/B[-1];A=[a-c*b for a,b in zip(A,T[k])]
  while A and not A[-1]:A.pop()
 return A
c8=[-3981312*q**3*(1415577600*q**4 + 1161928704*q**3 + 1115048704*q**2 - 32148270*q - 1511895), -6*(782757789696000*q**7 + 502255992176640*q**6 + 342174974607360*q**5 - 56289104363520*q**4 + 2248937634048*q**3 + 137298928970*q**2 + 656112303*q + 913605), -3*(313103115878400*q**7 - 91979476107264*q**6 - 120073670885376*q**5 - 286625935294464*q**4 + 9714771311616*q**3 + 412260690604*q**2 + 7212450784*q + 913605), 1043677052928000*q**6 + 828006897549312*q**5 + 633024519340032*q**4 + 77146116096*q**3 - 636883138752*q**2 - 18266219818*q + 111155275, 2*(182643484262400*q**6 + 108314562134016*q**5 + 87065744375808*q**4 + 7820187561984*q**3 - 585494715456*q**2 + 12274573234*q + 21621985), 32*(1019215872000*q**5 - 512910950400*q**4 - 521181007872*q**3 + 11376969408*q**2 + 350010584*q - 12485935), -448*(79272345600*q**5 + 19022413824*q**4 + 18991159296*q**3 - 4050812112*q**2 + 9709106*q - 43505), -256*(18402508800*q**4 + 8964071424*q**3 + 4616462592*q**2 - 68033658*q - 1522675), 512*(1415577600*q**4 + 814915584*q**3 + 512940288*q**2 - 9719094*q - 304535)]
G=[K.from_sympy(t) for t in c8]
assert not rem(ope(S),G) and not rem(ope(L),G)
# To avoid a long unnormalized step, clear denominators and common polynomial
# content of the first two remainders, preserving their kernels.
def prim(v):
 l=K.field.ring.one
 for a in v:l=l.lcm(a.denom)
 V=[a.numer*l.exquo(a.denom) for a in v]
 g=K.field.ring.zero
 for c in V:g=g.gcd(c)
 return [K.from_sympy(c.exquo(g).as_expr()) for c in V]
S0,L0=ope(S),ope(L)
A=rem(S0,L0)
assert len(A)==10
assert [(v.numer.degree(),v.denom.degree()) for v in A]==[(15,9)]*4+[(14,9)]*2+[(13,9)]*2+[(12,9)]*2
A=prim(A)
B=rem(L0,A)
assert len(B)==9
assert [(v.numer.degree(),v.denom.degree()) for v in B]==[(23,22),(24,23),(24,23),(23,23),(23,23),(22,23),(22,23),(21,23),(21,23)]
B=prim(B)
assert [v.numer.degree() for v in B]==[7,7,7,6,6,5,5,4,4]
assert all(B[j]*G[-1]==G[j]*B[-1] for j in range(9))
assert not rem(A,B)

```

```python
from sympy import *
from sympy.polys.matrices import DomainMatrix
q,D=symbols('q D');p=[-3981312*q**3*(1415577600*q**4 + 1161928704*q**3 + 1115048704*q**2 - 32148270*q - 1511895), -6*(782757789696000*q**7 + 502255992176640*q**6 + 342174974607360*q**5 - 56289104363520*q**4 + 2248937634048*q**3 + 137298928970*q**2 + 656112303*q + 913605), -3*(313103115878400*q**7 - 91979476107264*q**6 - 120073670885376*q**5 - 286625935294464*q**4 + 9714771311616*q**3 + 412260690604*q**2 + 7212450784*q + 913605), 1043677052928000*q**6 + 828006897549312*q**5 + 633024519340032*q**4 + 77146116096*q**3 - 636883138752*q**2 - 18266219818*q + 111155275, 2*(182643484262400*q**6 + 108314562134016*q**5 + 87065744375808*q**4 + 7820187561984*q**3 - 585494715456*q**2 + 12274573234*q + 21621985), 32*(1019215872000*q**5 - 512910950400*q**4 - 521181007872*q**3 + 11376969408*q**2 + 350010584*q - 12485935), -448*(79272345600*q**5 + 19022413824*q**4 + 18991159296*q**3 - 4050812112*q**2 + 9709106*q - 43505), -256*(18402508800*q**4 + 8964071424*q**3 + 4616462592*q**2 - 68033658*q - 1522675), 512*(1415577600*q**4 + 814915584*q**3 + 512940288*q**2 - 9719094*q - 304535)]
K=QQ.frac_field(q);Q=K.gens[0]
C=K.from_sympy(p[-1]/512)
P=[K.from_sympy(t) for t in p]
def adj(f):
 y=K.zero
 for i,a in enumerate(P):
  b=a*f
  for j in range(i):b=-Q*b.diff(Q)
  y+=b
 return y
rows=[adj(Q**(j-2)/C**2) for j in range(7)]
den=K.field.ring.one
for r in rows:den=den.lcm(r.denom)
A=[r.numer*den.exquo(r.denom) for r in rows]
M=Matrix([[r.get((j,),0) for r in A] for j in range(max(r.degree() for r in A)+1)])
DM=DomainMatrix.from_Matrix(M).convert_to(QQ)
print('den factor',factor(den.as_expr()));print('shape',M.shape,'rank',DM.rank())

ns=DM.nullspace().to_Matrix()
for v in ns.tolist():
 P0=Poly(sum(t*q**j for j,t in enumerate(v)),q);P0=P0.monic()
 print('adj numerator',factor(P0.as_expr()),flush=True)
 u=series(P0.as_expr()/q**2/(P[-1].as_expr()/512)**2,q,0,1).removeO()
 Y0,Y1,Y2=symbols('y0 y1 y2');yy=Y0+Y1*q+Y2*q**2
 B0=0
 for i in range(1,9):
  a=series(u*p[i],q,0,1).removeO(); b=yy
  for j in range(i):
   t=b
   for _ in range(i-1-j):t=q*diff(t,q)
   B0+=expand(a*t).coeff(q,0)
   a=-q*diff(a,q)
 print('Green',factor(B0),flush=True)

```

## Optional exact Q(q) criterion, without deciding the period ratio

Every first-order left factor of L8 over Q(q) would yield an adjoint solution with rational logarithmic derivative. The same classification works over C(q). The quartic C is squarefree; the congruence c7+q c8′≡0 mod c8 gives exceptional primal exponent 8 and exceptional adjoint exponent −2 at each of its four roots. The other exponents there are 0,1,…,6. At q=0 the adjoint indicial polynomial is the primal polynomial at −D; its least exponent is −2. Finite ordinary points allow only zeros, and all finite points are regular singular or ordinary, so no higher logarithmic-derivative poles are allowed. At infinity a logarithmic Euler derivative growing as q^k for integer k≥1 is impossible: deg(c_i)+ki has its unique maximum at i=8, using degrees [7,7,7,6,6,5,5,4,4]. For bounded Euler derivative, the highest-q-degree Euler symbol of the adjoint is proportional to (D+4)(D+5); hence the growth exponent is −4 or −5. All residues except that at zero are integers; the integer exponent at infinity means the zero residue is integer as well. Thus any such adjoint solution is rational of the form P/(q² C²), deg P≤6. The exact nullspace verifies that it is in span(u1,u2). If the first-order factor is rational over Q and both basis vectors are rational over Q, the projective combination is rational: e.g. express its logarithmic derivative r in u=a u1+b u2 by solving (u1′−r u1)/(u2′−r u2)=−b/a, a constant in Q(q). Therefore the Q(q) minimum is seven exactly when B1:B2 is a rational projective ratio, and eight otherwise. This does not assert rationality or irrationality of that ratio.


Independent cold replay: [contact basis](corner_upper10_basis.py), [rational Ore verification](corner_exact7_ore.py), and [adjoint/concomitant verification](corner_exact7_adjoint.py). The lower bound is [the analytic singularity argument](MIXED_FOUR_TERMINAL_DISTINCT_CORNER_ORDER_SEVEN_TWELVE.md), not a rational ansatz tested only up to a degree cap.
