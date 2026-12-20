# Two extra fractional formal indicial directions at infinity; physical order lower bound twelve

Use the exact triple infinity action result in the [triple-action companion](MIXED_FOUR_TERMINAL_INFINITY_TRIPLE_ACTION_STOKES.md), and the direct and complementary tame density germs Delta and J9 on h=-t^-2, t→0. Both tame germs have two fractional ladders t^(1/2+2j) and t^(3/2+2j). Their normalized first subleading coefficients differ in **both** ladders. This forces four distinct fractional indicial roots (even though there are only two actual tame germ functions), in addition to the constant and inverse-h roots from F and S_top. The resulting sixfold zero characteristic root and triple roots at each ±1/4 imply physical minimal scalar order ≥12, including algebraic coefficient operators by the previously proved infinity coefficient invariance. Upper remains 18. This is not a count of ordinary monodromy branches or of formal actions without physical realizations.

## Finite-part matching, why it gives the actual coefficients

The rational central-scale kernels are obtained by G→−1/kap and J→1/kap from the known exact integrands. In Delta use U=t u; for J9 complementary interval use v=u/t. On the central region δ≤u≤1/δ for fixed small δ and t→0 in a fixed narrow complex sector, phase is bounded above in real part by -c/|t|, so only the rational replacements affect any power coefficient. Both kernels factor as t^gamma times an analytic (in t) rational-power function of u. Their Taylor coefficient integrals over the entire positive u range use the finite part, not an illegal separate divergent integral.

Here is the matching argument at both ends. At low u use u=t x; the exact bounded-x part, up to a fixed x=L, is an asymptotic power series in t² after factoring a fixed even integer power. For Delta it is the U=t²x chart; for J9 it is fixed v=x>V. Both endpoints have the original integrable local weights and the entire G,J source; no split singularity inside that bounded interval has to be crossed. At high u use z=1/u=t x. For Delta this is fixed U=1/x with terminal x=V. For J9 it is v=1/(t²x) with x starting at (t²P)^(-1); fix that moving endpoint by affine scaling in x, and its original square-root weight is integrable. These bounded-x high ends are likewise integer t² series. On the remaining low intermediate tail tL≤u≤δ, the exponential corrections contain exp(kap), with Re kap≤-c x, x=u/t, after choosing L large. At fixed x their expressions yield an asymptotic polynomial in t² under integration: derivatives in t² through any specified order are bounded by polynomial(x)*exp(-c'x) on the truncated range by taking complex t² discs of radius c'/x² (δ small). The tail x>δ/|t| of each integrated coefficient is exponentially small. The same statement at the high intermediate tail uses x=1/(tu) with the exponential corrections exponentially decaying for large x. Thus neither exponential correction generates fractional or logarithmic terms.

For the remaining rational low tail, write the normalized kernel as u^p times an analytic function of u² and eta=t/u near zero; this is immediate from the four explicit kernel formulas in the replay. At the high tail use z=1/u, kernel z^q times an analytic function of z² and nu=t/z. Their convergent two-variable power series can be integrated over the intermediate tail termwise since δ is small and 1/L is smaller than the eta,nu analytic radius. For a low tail monomial u^(p+2m-n) t^n the upper endpoint gives the coefficient of t^n in the central finite-part integral, and the lower gives the outside term t^(p+2m+1). No logarithm occurs because p is half-integral, and the same applies to q. The exact exponents are:
- C in both charts: gamma=1/2, p=q=1/2;
- Delta Kprime: gamma=5/2, p=1/2, q=-3/2;
- J9 Kprime: gamma=5/2, p=-3/2, q=1/2.
Thus outer powers gamma+p+1 and gamma+q+1 are even integers in t, and all the terms in the two fractional ladders are exactly the finite-part central integrals, with no contamination by endpoint models. Normal convergence and the matched analytic estimates give the expansion to arbitrary finite order, uniformly in a narrow complex t sector; contours for u,1/u can rotate within it and all analytic branch choices are inherited from the positive ray. In particular Cauchy differentiation preserves the expansion with the conversion D_h=(t³/2)D_t. This is an application of elementary convergent tail series and exponential domination, not a numerical extrapolation at higher order.

A monomial u^b(1+u²)^(-p) contributes the analytically continued beta integral (1/2)Γ((b+1)/2)Γ(p-(b+1)/2)/Γ(p), equal to the finite part by termwise asymptotic subtraction at both endpoints. There are no beta poles for the actual involved half-integer b and half-integer p. Even n powers in rho normalize to the old I= (1/2)B(3/4,3/4), odd n to J0=(1/2)B(1/4,1/4). Gamma shifts are integers within each parity, so the symbolic multipliers are exact rationals in a,V,T.

## Exact two parity comparisons

Use angle z in [0,1]. Divide the coefficient of t^(5/2) by that of t^(1/2), pointwise before its positive weighted averaging. For Delta and J9 the ratios are respectively
`-(63z^4-168z^3-186z²-32z-81)/(24(z+1)²)`,
`-(21z^4-84z^3-208z²+1248z-1324)/(8(z-2)²)`.
The first is strictly <30 and the second strictly >40 on [0,1]; after clearing denominators, the positive Bernstein coefficients for the two desired inequalities are [639,991,1432,1920,2476] and [44,52,124/3,33,27]. Thus their weighted mean ratios differ.

For the ratio of t^(7/2) to t^(3/2), the analogous formulas are
`-(75z^6-360z^5+105z^4+1240z³-471z²-1568z-309)/(40(z+1)²(z²+1))`,
`-(15z^6-126z^5+450z^4-1032z³+1932z²-2760z+1832)/(8(z-2)²(z²+2z-10))`.
The actual positive angle weights now include the magnitude of the first odd coefficient, hence the factor 1/T+3a−V. The direct interval cell-sum in the triple-action note gives disjoint mean enclosures [6.1342,6.1474] and [5.3473,5.3712]. This proves both parity ratios differ exactly. Overall contour constants/phases cancel in these comparisons.

## Six indicial roots plus two exponential triples

A minimal algebraic monic annihilator is unramified at infinity by the prior physical F additive log monodromy and uniqueness argument. Thus its Laurent coefficients in t have even degrees, and D_h shifts powers by two. Terms of the t^.5 mod t² ladder and the t^1.5 mod t² ladder in the actual Δ and J expansions are therefore tested separately by the leading indicial polynomial. The two leading powers force roots -1/4,-3/4 in h exponents. For each ladder choose a constant combination of the two actual germs canceling that ladder's leading term (the other terms can remain). Its second term on that parity ladder is nonzero by the exact ratio comparison, so the same indicial polynomial must vanish also at -5/4 or -7/4, respectively; no other ladder contributes to that order. The already known F constant and S_top first inverse-h term force roots 0,-1. All six are distinct. The largest-scale argument from the earlier order bounds forces zero root multiplicity at least six in the exponential characteristic polynomial. The actual three same-action solutions in the companion note give triple nonzero roots at both ±1/4. Hence the minimal scalar order is at least 6+6=12. This is an infinity-local lower proof based on physical expansions and derivative enhancement, not the dimension of the ordinary branch span.

## Symbolic fractional coefficient replay

```python
import sympy as S
t,u,D,a,V,T=S.symbols('t u D a V T')
def ser(f):return S.series(f,t,0,4).removeO()
def prod(*fs):
 r=1
 for f in fs:r=S.series(r*ser(f),t,0,4).removeO().expand()
 return r
r=S.Rational
def kern(flag,kind):
 if flag==1:
  if kind=='C': return prod((1+a*a*t*t)/(1-a*t/u+a*a*t*t),(1+t/(u*T)+a*a*t*t)**r(1,2),(1-t*u*V)**r(1,2),(1+(-2*a*t*u+a*a*t*t*u*u)/D)**r(-3,2)),r(1,2),r(3,2),-1
  return prod(1/(1-a*t/u+a*a*t*t),(1+t/(u*T)+a*a*t*t)**r(1,2),(1-t*u*V)**r(-3,2),(1+(-2*a*t*u+a*a*t*t*u*u)/D)**r(-1,2)),r(1,2),r(1,2),-r(1,2)
 if kind=='C':return prod((1+a*a*t*t)**2/(1-a*t*u+a*a*t*t),(1-t*V/u)**r(1,2),(1-t*u/T+a*a*t*t)**r(-1,2),(1+(-2*a*t*u+a*a*t*t)/D)**r(-3,2)),r(1,2),r(3,2),1
 return prod((1+a*a*t*t)/(1-a*t*u+a*a*t*t),(1-t*V/u)**r(-3,2),(1-t*u/T+a*a*t*t)**r(-1,2),(1+(-2*a*t*u+a*a*t*t)/D)**r(-1,2)),-r(3,2),r(1,2),r(1,2)
def gamma_ratio(x,y):
 d=S.Integer(x-y)
 return S.rf(y,d)
def fin(b,p,n):
 a=(b+1)/2
 a0,p0= (r(3,4),r(3,2)) if n%2==0 else (r(1,4),r(1,2))
 return S.simplify(gamma_ratio(a,a0)*gamma_ratio(p-a,p0-a0)/gamma_ratio(p,p0))
def comp(flag,kind,n):
 f,s,p,fac=kern(flag,kind)
 e=f.coeff(t,n)
 res=0
 for term in S.Add.make_args(e):
  i,j=term.as_powers_dict().get(u,0),term.as_powers_dict().get(D,0)
  res+=term/u**i/D**j*fin(s+i,p-j,n)
 return S.factor(fac*res)
for flag in (1,9):
 for n in range(4):
  cc,kk=[comp(flag,z,n) for z in ['C','K']]
  q=r(1,2)+n
  euler=1-2*q+q*(q+2)/3
  out=S.factor(euler*cc+r(2,3)*kk)
  print(flag,n,cc,kk,out,flush=True)

```

The independent cold replay checked every rational beta coefficient and both sets of Bernstein bounds, and reproduced the disjoint rigorous odd-ladder ratio intervals. The six Euler roots and the exponential multiplicities are constraints on the scalar derivative equation; the independently proven ordinary physical monodromy dimensions are unchanged.
