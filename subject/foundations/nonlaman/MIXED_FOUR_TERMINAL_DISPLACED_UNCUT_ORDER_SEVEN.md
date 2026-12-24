# Exact order seven for the uncut displaced amplitude at d=(1,2,3)

This uses the pinned four-terminal mixed graph with holomorphic collinear base (1,2,3), fourth holomorphic pin 0, and fourth real-topological coordinate δ (other real pins zero). Write σ=δ² and let the normalized leading source coefficient be H(σ)=J+4σJ'+(4/3)σ²J''+(2/3)σK, with the already fixed nonzero overall factor −3π conjugate(x−y)/64 omitted; derivatives here are in σ. Set z=−σ and F(z)=−H(−z).

The cut has exact order six by [the displaced cut calculation](MIXED_FOUR_TERMINAL_DISPLACED_ORDER_SIX.md); the explicit h-coordinate descendent L=Σ_{j=0}^6 N_j(h)D_h^j is reconstructed below. Its coefficient degrees are 29+j. This note proves that the uncut F has exact minimal homogeneous scalar equation order seven over C(z), and even over algebraic extensions of C(z). The order-seven coefficients are explicit rational functions of z whose constants are given by finite simplex derivative integrals; no claim that these constants are rational numbers or algebraic numbers is made. A weaker order ≤63 over Q(z) follows by differentiating away the polynomial forcing.

## Stieltjes distribution, including the correction at infinity

Use the scalar C density and the C̃ density underlying K; extend each by zero below the first threshold h=1. Write T[f](z)=∫ f(h)/(z−h) dh when convergent, with distributional interpretation for derivatives. The density C̃ equals the simplex integral of w_base/V times sqrt[(h−B)/(h−M²)] on B<h. It tends to C∞=∫ w_base/V>0 and differs from C∞ by O(h^−1). Its first-power transform alone needs one subtraction at an off-support reference z; its derivative is −K(−z). The density C is O(h^−1), with its usual analytic large-h expansion; each of these statements follows by a convergent expansion in 1/h uniform on the compact base simplex for h greater than twice the maximum squared base pin. The numerator weight divided by V is integrable near every corner: V≳v=1−max P_i, and the other two Dirichlet weights have strictly positive sum greater than one. Also both densities are bounded on finite h, since their density factors satisfy absolute bounds by w_base/V before integration.

With derivatives in the sense of distributions in h, set ρ=C+4h C'+(4/3)h² C''−(2/3)h C̃'. Then the exact identity is
F(z)=T[ρ](z)−(2/3)C∞.
Indeed J(−z)=−T[C], F=T[C]+4zT[C]'+(4/3)z²T[C]''−(2/3)z T_sub[C̃]'. Integration by parts gives T[C']=T[C]', T[C'']=T[C]'', and T[C̃']=−K(−z)=T_sub[C̃]'. Polynomial division of h against z−h gives ∫C'=0, ∫C''=0, ∫hC''=0 using C=O(h^−1), but ∫C̃'=C∞. These identities can first be used with cutoff and passed to infinity; they include delta contributions from thresholds. For example C has a nonzero linear onset at 1, hence C'' contains a delta there, which an ordinary piecewise-density argument would miss.

For the leading asymptotics let x=−z>0. By splitting the integral for J^{(j)} at h=x and using C=O(1/(1+h)), J^{(j)}(x)=O(log x/x^(j+1)). For K, rescale h=x s. For every integer k≥0, boundedness of C̃ and domination by (1+s)^−k−2 give
x^(k+1) K^{(k)}(x) = (−1)^k(k+1)! ∫_0^∞ C̃(xs)(1+s)^−k−2 ds → (−1)^k k! C∞.
Leibniz thus gives xK(x)→C∞ and, for j≥1, x^j ∂_x^j[xK(x)]→0: the limits (−1)^j j! C∞ and j(−1)^(j−1)(j−1)! C∞ cancel exactly. Stronger error bounds O(log x/x) after multiplying by x^j follow by subtracting C∞ on the entire positive half-line, so that the remaining density is O(1/(1+h)). Consequently F(z)→−2C∞/3 and z^j F^{(j)}(z)→0 for j≥1; T[ρ] derivatives retain the O(log |z|/|z|^(j+1)) bounds.

## Internal thresholds and polynomial forcing

On each support interval between 1,4,9, the clipped positive triangle is closed on the Kummer cover by doubling along its branch edges; see [the full-support period reconstruction](MIXED_FOUR_TERMINAL_FULL_PERIOD_RECONSTRUCTION.md). Its L± poles are disjoint from the closure away from thresholds. The derivative C̃' is the compact form PQ/(2L_+L_−)η_X on these intervals as well: the moving-boundary value of the original C̃ is zero and the differentiated kernel has integrable (h−B)^−1/2 singularity on the moving face; the factor V cancels as before. Second derivatives of C are also locally controlled on each open interval because its moving-face exponent before differentiation is 3/2. This places the ordinary ρ on every open piece in the same cut connection and the same scalar L. Thus distribution Lρ is supported only at the three true thresholds; apparent roots of the leading polynomial cause no defect because the compact period itself is locally smooth there. There is no defect at h=0 (both densities vanish in a neighbourhood) or outside the support.

The local distribution order of ρ is ≤2 because C,C̃ are locally bounded; smooth multiplication by h or h² does not increase distribution order. Applying L increases it by no more than 6, so an isolated defect can only be a linear combination of δ_a,Dδ_a,…,D^8δ_a. Define P(h)=∏_{a∈{1,4,9}}(h−a)^9. Its derivatives up to order 8 vanish at every threshold, so multiplication by P kills every defect, including delta terms from the C'' contribution, without needing to assume more continuity at any threshold. Therefore P Lρ=0 globally as a distribution.

For compactly supported distributions, Cauchy transform commutes with differentiation, and multiplication by h^l differs from multiplication by z^l by an explicit moment polynomial of degree ≤l−1. To pass to ρ, first truncate far out with χ_R=1 below R, 0 above 2R, and derivatives O(R^−k). Apply D_z^62 to kill all moment polynomials arising from degree ≤62 coefficients in P L. The only residual compactly supported distribution on the h side is the commutator [P L,χ_R]ρ on R≤h≤2R. On this annulus all derivatives of ρ are O(h^−1−j) by the convergent large-h expansions; a typical commutator term is O(R^(56+j) R^−k R^(−1−j+k))=O(R^55). Its Cauchy kernel after 62 derivatives is O(R^−63), and integration contributes O(R), tending to zero. Thus D_z^62(P L T[ρ])=0; its growth O(log|z| |z|^55) on the negative real ray improves the resulting polynomial bound to ≤55. Accordingly R(z)=P(z)L F(z) is a polynomial of degree exactly 56. Its leading coefficient is −(2/3)C∞ LC(N0), nonzero: subtract the constant in F, use the weighted derivative bounds above, and remember P is monic. This proves strict forcing. In the normalization below LC(N0)=1268460 (a common rescaling of the N's changes both sides by the same factor).

## Exact order-seven equation with finite constant data

For k=1,…,57 choose z_k=−k and define f_k=P(z_k) Σ_{j=0}^6 N_j(z_k) F^{(j)}(z_k). These are exact finite data with positive-domain integral expressions. In particular derivatives may be evaluated directly: writing T=t(1−t), Q_σ=Q_0+σ T, one has J^{(m)}(σ)=(−1)^m m!∫w T^m/Q_σ^(m+1) and K^{(m)}(σ)=(−1)^m(m+1)!∫w T^m/Q_σ^(m+2), so Leibniz and z=−σ obtain each f_k from fixed convergent simplex integrals. All degrees used here are exact. Let R(z)=Σ_{k=1}^{57} f_k ∏_{i≠k}(z−z_i)/(z_k−z_i). This equals the forcing identically by interpolation and gives the homogeneous equation
(R D_z−R') ◦ P(z)L F=0.
Its order is exactly 7 and the coefficients are in C(z), or more precisely in Q(f_1,…,f_57)(z). R is a polynomial in z despite the possible transcendence of its constant coefficients; this distinction is why there is no claim of an order-seven equation over Q(z). Without constants, D_z^57 ◦ P(z)L gives a rational-number-coefficient order-63 equation.

For minimality over C(z), an order-six annihilator of F would annihilate its cut, so by exact order six of the cut it would coincide up to a scalar factor with L, contradicting R≠0. For algebraic coefficients, take the normal finite-index subgroup N used in the earlier norm proof, and M the N-orbit space of F. It contains the rank-five primitive representation as a composition factor, and the invariant line T lies in M∩W by the monodromy norm, where W is the six-dimensional cut solution module. The map L:M→span(R/P) is surjective because R/P is a nonzero single-valued rational function with complex constants, independent of the branch of F. Its kernel is M∩W since W=ker L locally. The kernel must therefore contain the rank-five primitive constituent as well as T. Thus dim M≥7. Since a homogeneous order-k equation over the finite cover would have dim M≤k, the algebraic-coefficient lower bound is also seven. Passing between σ and δ uses a further finite cover and does not change the conclusion.

## Exact cut-operator replay (no fit)

The code descends the rational w connection by splitting coefficient rows into even and odd parts, verifies the full 12-column dependence at exact arithmetic, and prints degrees, true-threshold valuations, and indicial polynomials. The large applied coefficients need not be pasted into the manuscript.

```python
import sympy as s
from itertools import combinations
x,w=s.symbols('x w'); K=s.QQ.frac_field(w); PP=lambda f:s.Poly(f,x,domain=K)
d=(1,2,3);u=[(w-di)/(w+di) for di in d]
f=PP(x*(x-1)*s.prod(x+z for z in u)); fd=PP(s.diff(f.as_expr(),w)); inv=f.diff().invert(f)
G=s.zeros(4,4)
for j in range(4):
 R=-PP(x**j)*fd/2;U=(-2*R*inv).rem(f)
 V=(R-U.diff()*f+U*f.diff()/2).exquo(f)
 for i in range(4):G[j,i]=V.nth(i)
def red(R0):
 W=s.zeros(2,4)
 for j in range(2):
  R=s.cancel(x**j*R0)
  for m in (2,1):
   exact=s.cancel(f.diff().as_expr()/(2*x**m)-m*f.as_expr()/x**(m+1))
   fac=s.Poly(s.cancel(x**2*R),x).nth(2-m)/s.Poly(s.cancel(x**2*exact),x).nth(2-m)
   R=s.cancel(R-fac*exact)
  for i in range(4):W[j,i]=PP(R).nth(i)
 return W
R0=(x+u[0])*(x+u[1])*(x-1)**2/x**2; W=red(R0)
Wt=red((x+u[0])*(x+u[1])/x)
pairs=list(combinations(range(4),2));M=s.zeros(6,6)
for idx,(i,j) in enumerate(pairs):
 for k in range(4):
  if k!=j:
   pair=tuple(sorted([k,j]));M[idx,pairs.index(pair)]+=(1 if k<j else -1)*G[i,k]
  if i!=k:
   pair=tuple(sorted([i,k]));M[idx,pairs.index(pair)]+=(1 if i<k else -1)*G[j,k]
g=[(w+d[i])*s.prod(1-u[i]/u[j] for j in range(3) if j!=i) for i in range(3)]
U=s.prod(u);V=s.prod(1+v for v in u); C1=V/(2*w*U); scale=1/(V*g[0]*g[1])
row=lambda W,C:[K.from_sympy(s.cancel(C*(W[0,i]*W[1,j]-W[1,i]*W[0,j]))) for i,j in pairs]
M=M.applyfunc(s.cancel)
todom=K.from_sympy
S=[[todom(M[i,j]/(2*w)) for j in range(6)]for i in range(6)]
def deriv(r):
 return [r[j].diff(wg)/(2*wg)+sum(r[k]*S[k][j] for k in range(6)) for j in range(6)]
wg=K.gens[0]
A0=row(W,scale); A1=deriv(A0); A2=deriv(A1)
B0=row(Wt,scale*C1**2*U/2)
H0=[a+4*wg**2*b+s.Rational(4,3)*wg**4*c-s.Rational(2,3)*wg**2*d for a,b,c,d in zip(A0,A1,A2,B0)]
A=[H0]
for i in range(6):
 A.append(deriv(A[-1]));print('deriv',i+1,flush=True)
h=s.symbols('h');KH=s.QQ.frac_field(h); hh=KH.gens[0]
def neg(v):
 def p(p):return p.ring.from_dict({k:(-1)**k[0]*a for k,a in p.to_dict().items()})
 return K.field.new(p(v.numer),p(v.denom))
def toh(v):
 assert all(k[0]%2==0 for k in list(v.numer.to_dict())+list(v.denom.to_dict()))
 p=lambda u: KH.field.ring.from_dict({(k[0]//2,):a for k,a in u.to_dict().items()})
 return KH.field.new(p(v.numer),p(v.denom))
AA=[[toh((v+neg(v))/2) for v in row]+[toh((v-neg(v))/(2*wg)) for v in row] for row in A]
r0=s.Matrix([[v.as_expr().subs(h,16) for v in row] for row in AA]); piv=r0[:6,:].rref()[1]
print('pivots',piv,flush=True)
rows=[[AA[i][j] for i in range(6)]+[AA[6][j]] for j in piv]
for i in range(6):
 k=next(k for k in range(i,6) if rows[k][i]);rows[i],rows[k]=rows[k],rows[i]
 z=rows[i][i];rows[i]=[v/z for v in rows[i]]
 for k in range(6):
  if k!=i:
   z=rows[k][i]; rows[k]=[v-z*u for v,u in zip(rows[k],rows[i])]
coef=[-row[-1] for row in rows]+[KH.one]
assert all(sum(coef[i]*AA[i][j] for i in range(7))==0 for j in range(12))
print('verify all twelve columns: PASS',flush=True)
expr=[v.as_expr() for v in coef]; den=s.lcm([s.denom(v) for v in expr]); N=[s.factor(s.cancel(v*den)) for v in expr]
assert [s.degree(v,h) for v in N]==list(range(29,36))
assert s.Poly(N[0],h).LC()==1268460
print('degrees', [s.degree(v,h) for v in N],flush=True); print('leading',N[-1],flush=True)
def val(P,a):
 P=s.Poly(P,h);return min(i[0] for i,c in s.Poly(P.as_expr().subs(h,h+a),h).terms())
print('thresholds',{a:[val(v,a) for v in N] for a in (0,1,4,9)},flush=True)
t=s.symbols('t');v=s.symbols('v'); fall=lambda z,j:s.prod(z-i for i in range(j));
for a in (1,4,9):
 ll=min(val(F,a)-j for j,F in enumerate(N)); II=s.factor(sum(s.Poly(F.subs(h,t+a),t).nth(j+ll)*fall(v,j) for j,F in enumerate(N) if j+ll>=0));print('indicial',a,ll,II,'I(-1)=',II.subs(v,-1),flush=True)
```