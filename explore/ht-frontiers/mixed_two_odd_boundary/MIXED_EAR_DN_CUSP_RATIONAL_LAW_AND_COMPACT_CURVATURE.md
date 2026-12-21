# Exact cusp probability law and universal compact-profile curvature

This result concerns the exact **small-ratio DN cusp master** of MIXED_EAR_DN_EQUAL_EXACT_CUSP_MASTER.md. It does not assert new all-ratio physical signs. With x=|x0|, let β=B/x be the marker scale ratio, and write the competing-label cusp coefficient as c_H(β)=E[H(Z/β)]/40. Here
  Z=1−θ+√[θ(1−θ)/(UT)]Y,
with independent θ uniform [0,1], U~Beta(1/2,11/2), T~unit exponential, and Y density exp(−y²)/√π. This note closes the entire probability law needed by the master and yields exact finite-support scale and curvature formulas.

## Rational law

Let
  ℒ(L) = (64L³+151L²+124L+35)/[63(L+1)^4],       L≥1.
Then
  P(Z>z)=ℒ(2z−1) for z≥1;    P(Z<−z)=ℒ(2z+1) for z≥0.
The density is flat on [0,1] with value f0=65/252, and outside it is
  f_Z(z)=(128L³+220L²+140L+32)/[63(L+1)^5],  L=|z|+|z−1|.
Equivalently, the complete two-sided tail at radius r≥0 is
  Q(r) = ℒ(1)+f0(1−r)+ℒ(2r+1)             if 0≤r≤1,
         ℒ(2r−1)+ℒ(2r+1)                     if r≥1.
These pieces agree at one together with their first derivatives. Thus all exact moments and tail coefficients of the positive cusp law can be read from an elementary probability distribution; no Brownian approximation or numerical screening is involved.

**Derivation.** The established bridge density is (f_Z(z)=F(s)), s=|z|+|z−1|, where (F(s)=2int_s^infty E_U[U/(1+(v²−1)U)^2]dv). A one-sided tail at distance coordinate L therefore equals
   (1/2)∫_L∞ F(s)ds
 = ∫_L∞ (v−L) E_U[U/(1+(v²−1)U)^2]dv.
For 0<U<1, the last rational v integral is
   [1−Lq arctan(1/(Lq))]/[2(1−U)],     q=√(U/(1−U));
use the continuous endpoint limits. The exact Beta normalization B0=63π/256 and U=q²/(1+q²) give the tail as
   B0^(-1) ∫₀∞ [1−Lq arctan(1/(Lq))]/(1+q²)^5 dq.
Now (1-yarctan(1/y)=int_0^1 t²/(y²+t²),dt). After positive Fubini, the inner resolvent with a=t/L is
   I_5(a)=∫₀∞ [a²/(q²+a²)] (1+q²)^(-5)dq
         = (π/256) a(128+325a+345a²+175a³+35a⁴)/(1+a)^5 .
For verification, (I_1(a)=πa/[2(1+a)]) by elementary partial fractions. Changing the second unit scale to b and differentiating with respect to b shows (I_{n+1}=[(2n−1)I_n+aI_n′]/(2n)); thus the five coefficients follow by exact finite recursion. With y=1+a the remaining integrand is 35−5 y^(-2)−10 y^(-3)−12 y^(-4)−8 y^(-5); evaluate its primitive between 1 and 1+1/L and multiply L/63. This gives ℒ above. In particular ℒ(1)=187/504, and the unit-length plateau has mass 1−2ℒ(1)=65/252. Differentiation gives the rational density. The exact tail expansion is
   Q(r) = (64/63)r^(-1) − (5/6)r^(-2) + (8/9)r^(-3) + O(r^(-4)).
The first two terms independently check the earlier heavy-tail method.

## Exact scale and curvature for any nonincreasing compact derivative profile

Take an even nonnegative profile H on the argument of the scaled derivative (H_B(s)=H(s/B)), nonincreasing for s≥0, with H(0+)=1 and compact support. The profile may be a smooth slope or a step; ignore its value at jump points because Z has a continuous law. Put ρ=−dH on (0,∞), so ρ is a probability on cuts and (H(t)=ho((t,infty))) away from its jumps. Write (A(r)=1-Q(r)) and (g(r)=(f_Z(r)+f_Z(-r))/2). Positive layer-cake gives the **exact finite-scale master**
   c_H(β)= (1/40)∫ A(β s) ρ(ds).
For instance the clipped-linear ear marker with derivative 1 on |s|<S and 0 past S has (c_H(β)=A(β S)/40), fully piecewise rational. Although this nonsmooth marker is a valid probability master, the original finite-marker cusp transfer was proved for smooth h; it can be reached as a coefficient limit of smooth profiles by bounded convergence, not assumed to pass every physical cutoff identity without further justification.

The ordinary B derivatives, for fixed x, are
   ∂_B c_H=(1/(20x))∫ s g(Bs/x)ρ(ds),
   ∂²_B c_H=(1/(20x²))∫ s² g′(Bs/x)ρ(ds)
at every point of existence. Compact support makes the differentiation elementary. Ambiguity is confined to atoms of ρ for the second derivative: g is continuous and strictly decreasing, and its only slope jump is at radius one. In fact
   −g′(r)=2 E[U/(1+4r(r+1)U)^2]
          +2 1_(r>1) E[U/(1+4r(r−1)U)^2].
This gives a universal strict concavity and an exact curvature scaling kernel with overall x^(-2); if H is continuous, c_H is C² on B>0. If ρ has an atom of mass m at s>0, the one-sided curvature exhibits the finite downward jump −m s²/(120 x²) when B=x/s, because g′(1+)−g′(1−)=−1/6. There is no slope jump. The sign and position of these curvature features are exact profile consequences, not a numeric fit. It also reproves strict monotonicity and 0<B∂_B c_H<c_H.

## Universal narrow and wide compact-profile tails

Let m_j=∫s^jρ(ds). With compact support, the narrow-scale Taylor series follows from the actual rational A(r) below radius one. In particular
  c_H(β)=(13/1008)m_1 β −(1/240)m_2 β² +(1/420)m_3 β³ + O(m_4 β⁴)
as β↓0. Here (g(r)=65/252−r/6+r²/7+O(r³)) on the right at zero. All later Taylor coefficients are combinations of further positive moments, and the expansion is genuinely convergent for β·sup suppρ<1, from the pole of the rational subunit branch at r=−1. It gives the universal curvature limit ∂²_β c_H(0+) = −m_2/120.

If H has a flat nonzero core (ρ supported on [s0,S] with s0>0), all wide-scale asymptotics are analytic in 1/β once β s0>1. The first three tail terms are exact:
  c_H(β)=1/40 −(8/315)m_(-1) β^(-1) +(1/48)m_(-2) β^(-2) −(1/45)m_(-3) β^(-3)
          +O(m_(-4) β^(-4)).
Termwise differentiation is legitimate on any β≥2/s0 by the uniform rational expansion, giving ∂²_β c_H ∼−(16/315) m_(-1) β^(-3). The absence of a logarithm is a real shape distinction, not a contradiction with tanh. If instead a compact derivative has smooth quadratic roll-off 1−H(s)=κ s²+O(s^(2+δ)) near zero with derivative density ρ(ds)=(2κs+O(s^(1+δ)))ds there, then m_(-1)<∞ but the second inverse moment logs. Splitting the exact tail integral at s=1/β yields
  c_H(β)=1/40 −(8/315)m_(-1) β^(-1) +(κ/24) β^(-2) log β + O(β^(-2)).
For the logarithm use the universal −5/(6r²) tail and ∫_(1/β)^const s^(-2)ρ(ds)=2κ log β+O(1). The remaining r^(-3) tail error, as well as the small s<1/β portion, is O(β^(-2)). This last argument also applies to noncompact profiles with finite tail moments and includes the earlier tanh logarithm. These are marker laws for the cusp coefficient only; they do not turn its monotonicity into an all-ratio amplitude theorem.

## Exact all-order narrow series, including a universal missing power

The subunit CDF branch is analytic on |r|<1. Indeed write
  S_0(v)=32/(63v)−41/(252v²)+1/(36v³)−1/(504v⁴).
Then ℒ(1+2r)=S_0(1+r) and
  A(r)=ℒ(1)+f0 r−S_0(1+r),   0≤r≤1.
Consequently A_0=0, A_1=2f0, and for every n≥2 its Taylor coefficient is exactly
  A_n = (−1)^n (n−11)(n²−25n+102)/3024.
The four rational contributions combine by binomial expansion; equivalently the numerator before removing its sign is −n³+36n²−377n+1122. Thus for compact cut measure with support ≤S the entire narrow series
  c_H(β)= (1/40) Σ_(n≥1) A_n m_n β^n,  |β|S<1,
converges absolutely and has an **identically zero β^11 coefficient for every marker profile**. All other integer n≥2 coefficients are nonzero, since the quadratic discriminant is 217. This is an exact universal missing power of the cusp master, not an approximate cancellation. It does not create a genuine profile null direction if the whole noise-free narrow curve is known: its n≥12 moments determine the compact measure s^12ρ by polynomial density, hence determine ρ on positive s (an irrelevant zero-radius atom would be fixed by normalization).

For r≥1 the exact tail is S_0(r)+S_0(r+1); hence there is a convergent inverse series for r>1, not just three asymptotic terms. For each exponent n≥5, all four binomial contributions from S_0(r+1) have sign (−1)^(n−1), so there is no corresponding missing high inverse power for flat-core markers.
