# Strong-edge opposite sign for the actual named compensated DD period

Scope: same named old core (N,D,N,D,D,N), both sourced-ear labels DD, exterior N,N,D, and same resolved weighted physical rank-five lower chain as SIMPLE_RANK5_NAMED_DD_SHAPE_UNRESTRICTED_WEAK_RATIO_COEFFICIENT.md. Use the invariant h=g01/C_d (ordinary deleted 0–1 conductance in denominator); no restrictions on any other deleted shapes. Filter the old projective period by h≥H. The active and the actual named mixed pieces then have opposite signs in the E,J conventions, and together force the named strong tail to have the opposite sign to its weak sector. This disproves a global pointwise-positive-density proof for the chosen label; it does not settle its uncut amplitude.

## Active DD on the strong edge

In the active E chart the conditional h-law is 3(1+h)^−4 dh, with old no-ear normalization 1/9 and source split 5/4. Use u=X0 sqrt(C_d), v=X1 sqrt(C_d), S=u+v=Z/sqrt(h), T=v−u with independent precision-one Z,T, and λ=p/(1+h) with independent Gamma(4,1) p. In the already calibrated common orientation the DD mark is
  sign(u)[f_λ(S)−f_λ(−T)] exp[−R²(v/u)²], R=|x0|/L,
with R=0 by convention for constant old1. As h→∞, sign(u)→−sign(T), v/u→−1, f_λ(−T)→−sign(T), while f_λ(S) tends to Z/sqrt(p+Z²), an odd quantity independent of T. Thus the conditional mark tends in expectation to −e^−R² by dominated convergence. Since ∫_H^∞3(1+h)^−4 dh=(1+H)^−3, the weighted active tail is
  E_DD(h≥H;R)=−(5/36)e^−R² H^−3+o(H^−3).
The limit for a proportional shell [H,cH] acquires factor 1−c^−3. Physically the dominant ear is now the native direct one, which is the tree-reflected ear image and has the extra DD minus; this explains the contrast with the weak-edge native-reflected survivor.

## Actual mixed J12 sign and magnitude in the same invariant tail

In the named α=β=−1 chart sum the old coefficient is E_DD−2J_DD. The passive swap eliminates the other two mixed characters and identifies J12 with J13; the h cutoff is passive symmetric. In canonical native J coordinates, old1 maps to x=native0 and old0 to y=native2. The old weak/strong original 01 becomes ordinary active edge b, with h=b/C_h (C_h deletes that edge in the ordinary network). The physical ear direction is y→s→x. Its tree-direct residual is x−y=−d, its tree-reflected residual is −(x+y)=−r; DD assigns minus only to its tree-reflected term. Thus the signed remaining mark is exactly
  sign(y)[−f_λ(d)+f_λ(r)] exp[−R²(x/y)²],  d=y−x, r=x+y,
with λ=p/(b+C_h). The hol source after canonical permutation is opposite to the canonical mixed source, so the old cubic orientation gives positive prefactor times (1−κx²), consistent with the archived native J12 coarea sign on the NN pin. This orientation holds for both ear images and every b, not just the pin.

At fixed other times, decompose x=x′+θd, y=x′+(θ+1)d by Gaussian regression. The variable x′ is independent of d and has fixed strictly positive variance σ_*². Adding b precision only on d does not alter x′; sqrt(b)d tends to an independent centered precision-one Gaussian W as b→∞. Hence f_λ(d) tends to W/sqrt(p+W²), which has zero contribution after averaging W against the remaining even x′ Wick and sign factor. The reflected mark sign(y) f_λ(r) tends to +1 away from the null event x′=0, and x/y tends to 1. The conditional signed Wick expectation therefore tends to
  (1−κ σ_*²)e^−R² >0.
Indeed κ Var_(b=0)x<1 by the canonical mixed unmarked positive Schur contraction, and σ_*²≤Var_(b=0)x. Dominated convergence is valid with bounded ear marks and the conditional quadratic Gaussian envelope (equivalently couple independent W, x′, p while normal variance shrinks).

Write dω W(ω) for the fixed positive deleted-time prefactor, normalized without the sourced-ear 5/4. After factoring the hol denominator and the real determinant relative to b=0, the h density is
  p_η(h)=h^(1/2)(1+h)^−4 (1+η h)^−1/2,   η=ρ C_h≥1.
The finite absolute envelope is the integral of W p_η(h)[1+κ Var_h x], hence ∫W η^−1/2 dω<∞ since ∫_(1)^2 p_η≥c η^−1/2. For h≥H, p_η(h)≤η^−1/2 (1+h)^−4, which gives an integrable uniform envelope after multiplication by H³. Rescale h=H t and apply dominated convergence (and the same uniform bound handles the exterior marker). The exact strong-tail constant is
  J_DD(h≥H;R)= c_J e^−R² H^−3+o(H^−3),
  c_J=(5/12) ∫ W(ω) η^−1/2[1−κ σ_*²] dω >0.
This normalization factors the source 5/4 and ∫_1^∞t^−4dt=1/3; both DD images are already in the mark, so no further multiplicity enters J.

There is an explicit strict lower bound independent of deleted geometry. The archived no-ear canonical mixed magnitude **1/36**, with the sourced-ear factor omitted, is exactly ∫ W p_η(h)[1−κ Var_h x] dh dω, using the same old moments stripped of the ear marks. Since Var_h x≥σ_*² and p_η(h)<η^−1/2(1+h)^−4 at finite h,
  1/36 < (1/3) ∫ W η^−1/2[1−κ σ_*²] dω.
Thus c_J>5/144. The named tail is
  O_DD(h≥H;R)=−(5/36+2c_J)e^−R² H^−3+o(H^−3),
with magnitude coefficient >5/24 times e^−R². Multiplying by the original exterior tents and their prefactor gives physical strong-tail magnitude coefficient >25/1152 at constant old1, with opposite orientation to the weak-window +25/576 coefficient of ε once the common exterior orientation is fixed. The strong-tail inequality is strict since the old no-ear density is positive on a non-null open set.

## What remains unproved

The same bounds at fixed h show the signed h-density is continuous for h>0 and, after normalization, tends to a strictly positive constant as h↓0 (mixed density vanishes by dominated convergence), while its h^4-scaled large-h limit is strictly negative. Thus the actual named DD density genuinely changes sign in h; a pointwise-positive proof is impossible. The two opposite tails do not bound the contribution at intermediate h, and their powers only control small pieces of the full period. No cancellation, antisymmetry, or overall sign for the independently named uncut DD amplitude is claimed.
