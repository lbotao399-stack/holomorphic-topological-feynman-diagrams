# Moving right-edge overlap: uniform Bessel tilt and curvature

**Result.** For λ>0 and 1/2≤X<1, put u=1−X and t=λ√u.
As t→∞, uniformly in X in this half-interval, the exact linked
native profile m=Xρ satisfies
  (1−X)^2 D_X² log m
    = −t X(2−X)/4 + O(1+u√t),     D_X=X∂_X.
This fills the moving near-right transition λ²(1−X)→∞ even
when X→1. Together with the already proved bounded right-edge
y=λ²(1−X) scaling, it gives eventual strict right-half
native curvature for sufficiently large λ. The constants below
are controlled by explicit moment integrals in principle, but
no numerical large-source threshold or all-X result is claimed.

## Uniform mode ratio all the way to X=1

Set κ=X/(2−X)∈[1/3,1]. The verified positive Laplace formula is
  g_j=C_j(1+κ)^2 Σ_(r=0)^2 a_r L_(4−r)(κ),
  L_m=∫_0^∞ s^(m−1)e^(−κs)K_j(s)ds/Γ(m),
where the a_r are as in the native effective high-mode fence note.
For j≥1 the Gaussian mixture there gives
 K_j(s)/K_j(0) = E exp(−s²/(4A)), A~Gamma(j+1/2,1).
Hence
  0≤1−K_j(s)/K_j(0)≤s²/[4(j−1/2)].
This is a direct positive ratio bound, without any moving saddle.
For ℓ=0,1,2 differentiation in κ is dominated by e^(−s/3).
Integrating the last estimate gives the explicit error
 |∂_κ^ℓ [L_m/K_j(0)−κ^(−m)]|
 ≤ Γ(m+ℓ+2)/[4(j−1/2) Γ(m)] * κ^(−m−ℓ−2).
Divide the a_r by N=2j+3. Their degree and their derivative
bounds on [1/3,1] are fixed; the terms not multiplied by N are
O(1/N) in C². Substituting κ^(−m) gives exactly
  Σ (leading a_r/N) κ^(−(4−r)) = 2κ^-3.
For example the three terms are
2(1−κ)(1−κ²)κ^-3,
(1−κ)(2κ+4κ²)κ^-3, and 2; they sum to 2κ^-3.
Therefore g_j/[C_j N K_j(0)] converges to
2(1+κ)^2 κ^-3 with a uniform explicit O(1/j) C² remainder.
At κ=1 the leading value is 8. Using κ=X/(2−X) and its
bounded derivatives, obtain
  A_j(X)=g_j(X)/g_j(1)=A(X)+O(1/(j+1)) in C²[1/2,1],
  A(X)=(2−X)/X³ .
Finite small j can be absorbed into constants because their exact
polynomials are strictly positive on the closed half-interval.
In particular A_j and inverse A_j are uniformly bounded there,
and the ordinary log-derivatives through order two are bounded.

## Uniform Bessel posterior moments

The actual posterior weights of j given X are proportional to
 w_j(t) A_j(X), w_j(t)=(t²/4)^j/[j!(j+2)!],
by the exact g_j(1)=(48/5)(2j)!/[4^j j!(j+2)!]. Let Z(t)=Σw_j.
The elementary integral identity
 Z(t)=(4/(3π))∫_(−1)^1 e^(t s)(1−s²)^(3/2) ds
follows by expanding the exponential and evaluating beta moments.
In the probability law on s given by this integral, r=t(1−s)
has density proportional to
 e^-r r^(3/2)(1−r/(2t))^(3/2), 0<r<2t.
For t≥1 the normalization has an absolute lower bound by
restricting r to [0,1], and all fixed r moments are uniformly
bounded by full Gamma integrals divided by that bound. Thus
 μ=E_w[j]=(t−E[r])/2=t/2+O(1),
 σ²=Var_w(j)=(t−E[r]+Var(r))/4=t/4+O(1).
Here t∂_t log Z=t E_s[s] and
(t∂_t)^2 log Z=t E_s[s]+t² Var_s(s) give the two formulas
directly. Also Z(t) is comparable to e^t t^(−5/2) for t≥1,
by the same uniform upper/lower normalizers. The generating
function Z(t e^(−c/2))/Z(t) yields a Chernoff bound
P_w(j<t/4)≤C exp(−c0 t) at a fixed sufficiently small c>0:
1−e^(−c/2)−c/4>0. The low tail remains exponentially small
after multiplication by any fixed power of t.

Now A_j/A=1+O(1/(j+1)) uniformly. On j≥t/4 its error is O(1/t),
and the low tail contributes exponentially small errors because
the ratio is uniformly bounded. Using E_w|j−μ|=O(√t) and
E_w(j−μ)^2=O(t), the additional tilt changes the mean by
O(t^-1/2), and the variance by O(1). For example the difference
between tilted and old expectations centered at μ is controlled
by the old centered moment times O(1/t) on the good event, and
by C t^k exp(−c0 t) for k=1,2 on the low tail, then divided by
a bounded-below tilt normalization. Thus the actual posterior
has E[j]=t/2+O(1), Var(j)=t/4+O(1), uniformly in X≥1/2.

## Curvature transmission and complete eventual right half

For the individual native m_j=X u^(j+2)g_j,
  u D_X log m_j = u − (j+2)X + O(u),
  u² D_X² log m_j = −(j+2) X + O(u²)
uniformly in j and X≥1/2 by the logarithmic derivative bounds.
Mixture curvature is mean mode curvature plus slope variance.
The variance of the main −jX term is X² Var(j); bounded
remainders contribute O(u√t+u²) by Cauchy–Schwarz. Therefore
 u² D_X² log m
 = −X E[j] + X² Var(j)+O(1+u√t)
 = −t X(2−X)/4 + O(1+u√t).
Since X(2−X)≥3/4 on this half-interval and u≤1/2, there is
a universal finite T for strict sign whenever t≥T. For t≤T,
use the earlier bounded y=t² theorem with fixed bound T²;
its conclusion is uniform as λ→∞. This gives strict negative
curvature throughout 1/2≤X<1 for sufficiently large λ.
The remaining challenge for the native all-X criterion is near
X→0 with λX diverging, not the moving near-right transition.
No finite numerical work or public write entered this argument.
