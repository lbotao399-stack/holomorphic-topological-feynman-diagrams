# Exact robust phase transfer from a signed pure-source reference

Use the normalized expectation A(w,y)=E P(w+yX_m), X_m=(2/m)ΣU_i, U_i independent unit uniforms, y>0. This is a sufficient conditional criterion, not an assertion about any unknown loop coefficient. Set s=w+y, T=X_m−1. Then E T=0, E T²=1/(3m), |T|≤1, and the distribution is symmetric.

Fix a degree-seven pure reference P_* with strictly negative constant and leading coefficients. Choose two disjoint rational positive intervals J_i=[l_i,u_i]⊂(0,R), l₁<u₁<l₂<u₂. Require P_* strictly negative, then positive, then negative in the three complementary closed portions of [0,R], and require P_*′>0 on J₁ and P_*′<0 on J₂. At a shared interval boundary use both the signed endpoint value and the derivative gate. Let η₀,η₁>0 be lower bounds for the absolute values in these respective gates, obtained e.g. with directed Bernstein and subdivision. Such gates capture two simple positive roots without requiring a fixed sign pattern of each individual coefficient.

Let ε_k bound the differences |c_k−c^*_k|. Let S_j bound sup_[0,2R]|P^(j)| uniformly over the admissible boxes. For s≤R, Taylor remainder and the zero mean imply
  |A−P_*(s)| ≤ Σ ε_k R^k + R² S₂/(6m),
  |A_w−P_*′(s)| ≤ Σ k ε_k R^(k−1) + R² S₃/(6m),
  |A_y−P_*′(s)| ≤ Σ k ε_k R^(k−1) + R² S₃/(6m) + R S₂/(3m).
The last term comes from E[T(P′(s+yT)−P′(s))], so it costs the variance, not its square root. Omit terms with k=0 from derivative sums. All constants may be bounded rationally, and strict comparison to η₀ and η₁ gives an explicit m threshold uniform over the coefficient boxes. It also gives uniform tolerance at a fixed finite m when strict.

For a sharper finite-degree test, the expectation is exactly
  A=P(s)+Σ_(j=1)^3 y^(2j) μ_(2j) P^(2j)(s)/(2j)!,
where μ₂=1/(3m), μ₄=1/(3m²)−2/(15m³), μ₆=5/(9m³)−2/(3m⁴)+16/(63m⁵). These follow by multiplying the even moment generating series for the centered uniforms (or differentiating the uniform cumulant series through degree six). Differentiate this expression at fixed w or y as appropriate; the fixed-w y derivative has the extra derivatives of the displayed y powers. This gives optional exact tensor Bernstein tests in (s,y,1/m), 0≤y≤s≤R, including a rational interval of 1/m encompassing infinitely many integer widths. The degree cap makes the Taylor expression exact; no small-m asymptotic expansion is substituted. Correlate the per-coefficient Bernstein contributions before applying directed bounds.

For s≥R exclude roots uniformly: Z=(w+yX_m)/s has mean one and range [0,2], and its moments through seven are increasing. If c₇≤−a<0 and C_k≥|c_k| for k<7, then
  A ≤ s⁷ E Z⁷ [−a+Σ_(k<7) C_k s^(k−7)].
The bracket is strictly negative for s≥R provided it is already so at R. This exact tail check works for every m and across the coefficient boxes.

Under these tests zeros lie only in J₁ or J₂ in the s coordinate. Within each, A is strictly monotone in w with the prescribed sign; for a fixed y below that tube it has one root in the tube by opposite signs at the two s endpoints. Once y enters the tube, accessibility stops at w=0 and the sign of B(y)=A(0,y) determines whether the root is still positive. There B′ has the same prescribed sign, hence there is exactly one simple boundary crossing within each tube. When y exceeds its upper endpoint the tube is inaccessible. Thus for increasing y the counts are 2,1,0, with boundary roots themselves omitted; for increasing g=1/y they reverse. At any surviving positive root the signs of A_w,A_y agree, so the branch increases strictly with g. No hidden positive-source collision can occur. The uniform negative tail and axis accessibility exhaust the domain.

This criterion uses uniform closeness to a two-simple-root signed reference rather than the upper-zone score theorem; that theorem remains available as a weaker-region alternative when only the pure upper sign pattern can be certified. Failure of a strict margin above says that this transfer test cannot decide the phase, not that the normalization or phase is false.
