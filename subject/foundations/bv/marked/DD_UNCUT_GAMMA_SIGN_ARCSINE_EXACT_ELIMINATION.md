# Exact real/Gamma elimination and one-noise-root decomposition for the original DD constant marker

This reduces the remaining actual fully uncut constant old-terminal named DD sign problem E−2J or E+2J, not a narrow marker test. The active value is already E=5/126. In the canonical mixed part use native t∈(0,1), l=1−t, 0<r<1/(tl), X~N(0,1), ζ~N(0,4r) independent, x=X−tζ/2, y=X+(2−t)ζ/2. Set α=Var x=1+t²r, P=Var y=1+(2−t)²r, b=Cov(x,y)=1−t(2−t)r, Δ=αP−b²=4r, κ=l, and n=4r/(1+t²r). The Gamma auxiliary λ is 2np, p~Gamma(4,1).

## Exact elimination of all Gaussian coordinates and auxiliary Gamma order

The identity fλ(q)=E[sgn(q+√(λ/(2U))Z)] holds with U~Gamma(1,1) and Z~N(0,1) independent: the conditional result is erf(q√(U/λ)) and its derivative averaged over U is λ/(λ+q²)^(3/2), with value zero at q=0. Thus the two ears are differences of real Gaussian sign correlations for q_±=y±x and noise variance n u, u=p/U. Here u has exactly Beta-prime(4,1) density ν(u)=4u³/(1+u)^5 and CDF V(u)=u⁴/(1+u)^4. Reusing the same Z for the two terms or independent copies gives identical expectations.

For each ear let Q_±=α+P+n u±2b, C_±=P±b and d_±=b±α, the relevant variance and covariances with the added independent noise. The determinant P Q_±−C_±²=Δ+P n u is identical for both. The standard bivariate sign expectation is (2/π)arcsin(C_±/sqrt(PQ_±)); one proof integrates the Gaussian polar angle after representing both signs by linear projections of two unit normals. Insert the actual Wick multiplier 1−κx² by differentiating the rank-one positive reweight exp(−s x²) at s=0:
  E[(1−κx²)sgn(y)sgn(q_±+noise)]
  =(2/π)[(1−κ α)arcsin(C_±/√(P Q_±))
      + κ(−2 b d_±+C_± b²/P+C_± d_±²/Q_±)/√(Δ+P n u)].
Indeed the determinant normalization derivative is −α, and the covariance updates are P′=−2b², Q_±′=−2d_±², C_±′=−2bd_±. Bounded sign variables and Gaussian moments justify differentiation.

In the arcsin average integrate by parts in u using V: both endpoints vanish and the derivative is −C_± n/[2Q_±√(Δ+P n u)]. Subtract the ears before integration. With Q=α+P+n u and H=α²+b², the exact result is
  M(t,r)=(4b/π)∫₀∞ ν(u) S(u)/[(Q²−4b²)√(Δ+P n u)] du,
  S(u)=(1−lα) n u(1+u)(Q−2P)/8
       + l[(-2α+b²/P)(Q²−4b²)+(H+2αP)Q−2(PH+2αb²)].
Useful algebraic checks are C_+/Q_+−C_-/Q_-=2b(Q−2P)/(Q²−4b²), V/ν=u(1+u)/4, and the analogous difference for the d² term obtained by expanding (P±b)(b±α)². The expression equals zero at b=0 by exact factorization. For actual strict times both denominators are positive. After z=√(Δ+P n u) the integral is rational in z, with lower endpoint √Δ and upper infinity. Thus it is elementary in the literal sense (real partial fractions with log/arctan and rational terms); it requires no remaining real or Gamma sampling. Equality with the native physical mark follows from absolutely integrating the bounded sign difference times the original integrable Wick envelope. The entire mixed constant-marker integral is now the remaining actual K_t(r) integration (or its fixed-domain positive w representation) against this exact scalar.

## Exact conditional sign topology in the eliminated noise coordinate

At every physical strict t,r the cubic S has negative constant and linear coefficients and positive cubic coefficient, regardless of the quadratic coefficient. Indeed Q0=α+P, P−α=lΔ, and lα<1 since r<1/(tl) implies lα=l+lt²r<l+t=1. The constant of the square bracket is
  (Δ/P)[α(P−α)−4Δ] = (Δ²/P)(lα−4)<0.
The coefficient of n u within the square bracket is
  α(P−α)−Δ(1+2Q0/P)=Δ[lα−1−2Q0/P]<0.
The other linear term from the first line of S is nonpositive because Q0−2P=−lΔ. Its cubic coefficient is (1−lα)n²/8>0. Descartes' rule and the endpoint signs therefore give exactly one positive root, necessarily simple. Thus the integrand after factoring b is strictly negative at low noise and strictly positive at high noise; no additional sign components in u occur.

This is a sharper sign decomposition than bounding the absolute Gaussian/Wick complement, and it reduces a prospective directed calculation to actual positive/negative scalar noise intervals with elementary endpoints. It is not an unproved sign of their integrated difference: their sizes still depend on t,r. In particular the strict physical small-/large-t opposite signs previously found are compatible with this one-noise-root rule. No claim for either constant-marker named profile or natural tents is made here.

## One-arctangent formula and strict opposing Wick sign before noise integration

There is a numerically safer exact formula before integrating the scalar noise. Write σ=n u, d=Δ+Pσ, h0=P²−b²>0 and z0=2b√d/(d+h0). Since C_±=P±b>0 and the determinants are identical, the difference of the two arcsines is exactly arctan z0 (use each arcsine = arctan(C_±/√d) and subtract; the principal branch is correct because both angles lie in (0,π/2)). Under the reweight exp(−s x²), the same common-determinant identity remains valid, with b′=−2αb, Δ′=−2αΔ, P′=−2b². For b≠0 write L=∂s log|z0| at s=0. Direct differentiation and P−α=lΔ yield the **strictly negative** polynomial identity
  d(d+h0) L = −P Δ²(4−lα) − σΔP[P(3−lα)+2α] − σ²P(αP+Δ).
For verification, set K=αΔ+b²σ, so d′=−2K, h0′=−4P b²+4α b². Then L=−2α−K/d+[2K+4b²(P−α)]/(d+h0), which expands to the displayed identity. All factors in its three coefficients are positive on a strict physical shape (lα<1). The exact Wick-weighted mark at each fixed noise variance becomes
  (2/π)[(1−lα) arctan z0 + l z0 L/(1+z0²)].
At b=0 both terms vanish by continuity. Thus the Wick correction strictly opposes the bare sign b at each fixed noise variance whenever b≠0; this is stronger than the previous comparison after noise or conditional sign averaging. It also avoids numerical subtraction of two nearly equal arcsines. The positive bare magnitude and opposing correction still need global comparison to sign J; the identity itself does not assign that sign.

## Exact rational identity replay

```python
import sympy as S
a,P,b,l,u,n=S.symbols("a P b l u n", nonzero=True)
D=a*P-b*b; Q=a+P+n*u; H=a*a+b*b
kin=lambda i: -2*b*(b+i*a)+(P+i*b)*b*b/P+(P+i*b)*(b+i*a)**2/(Q+2*i*b)
fact=2*b*((-2*a+b*b/P)*(Q*Q-4*b*b)+(H+2*a*P)*Q-2*(P*H+2*a*b*b))/(Q*Q-4*b*b)
assert S.factor(kin(1)-kin(-1)-fact)==0
assert S.factor(((P+b)/(Q+2*b)-(P-b)/(Q-2*b))-2*b*(Q-2*P)/(Q*Q-4*b*b))==0
d=D+P*u; h=P*P-b*b; K=a*D+b*b*u
L=-2*a-K/d+(2*K+4*b*b*(P-a))/(d+h)
rat=-P*D**2*(4-l*a)-u*D*P*(P*(3-l*a)+2*a)-u*u*P*(a*P+D)
assert S.factor(L*d*(d+h)-rat).subs(l,(P-a)/D).simplify()==0
print("All rational factorization checks passed.")
```
