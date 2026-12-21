# Actual finite double-root saddle in the third small-ratio tuning

At sufficiently small h=b−1>0 there is a genuine finite-phase saddle-node of the actual separated middle matched source H, on the side of the lower constant crossing where C is small **positive**. It has a negative double root on the scale w=hℓ|ξ|→9/8 and one separate simple positive outer-layer root. Passing through the saddle annihilates two finite negative roots; locally the total distinct count changes from three to one via one double and one simple. This is not merely a constant-channel crossing at infinite phase.

Here ℓ=log(1/h), t=1−hy, and mathcalH is the same stripped positive normalization as the earlier small-ratio proofs. Let y_l(h) be the exact lower C=0 curve. Define third-tuning parameter Λ=C/(h²√ℓ), with C the actual finite-part constant in mathcalH. The saddle occurs at
Λ_sd(h)→Λ*=8/[81√(3π)],   w_sd(h)→9/8,
y_sd(h)=y_l(h)−[16√(2π)/81] h^(3/2)/√ℓ + o(h^(3/2)/√ℓ).
This is a literal finite double root for all sufficiently small h, not a claim of an exact closed saddle coordinate at nonzero h.

## Invert the pin against the actual constant

On and near y_l, denote d=3y−1∼1/ℓ and a=1+y. The exact finite-part row gives C=P_h F, with F=(A+B m)/h², P_h=−(b+1)M0_pin/(96π a), M0_pin∼√(ha/2)ℓ. Uniformly when |y−y_l|=O(h^(3/2)/√ℓ), F_y→16: the y derivatives of the scaled polynomial coefficients tend to −20 and 36, m→1, and m_y=O(1/ℓ). The latter follows from q_y=O(h) and the tilted arcsine derivative bound m_q=O([hℓ]^-1), obtained by bounding the derivative numerator O(1/h) and its normalizer below by cℓ (the same elementary endpoint estimates used for the exact curve). Also |∂y P_h|=O(√hℓ) because the logarithmic derivative of L with respect to y stays bounded pointwise; F is small on this window since it vanishes at y_l and F_y is bounded. Therefore
C_y = −D0√h ℓ (1+o(1)),  D0=√(3/2)/(6π)>0
uniformly on that window. It follows by monotone analytic inversion at fixed h that every Λ in any given compact near Λ* is realized by a unique y(h,Λ), with
y(h,Λ)=y_l(h)−(Λ/D0)h^(3/2)/√ℓ + o(h^(3/2)/√ℓ), ∂Λ y=O(h^(3/2)/√ℓ).
The inversion domain follows by integrating the strict derivative bound on a sufficiently large fixed multiple of the indicated window. These sequences preserve y=1/3+1/(3ℓ)+ν*/ℓ²+O(ℓ^-3).

## Uniform differentiated negative-layer reduction

At negative phase ξ=−s, w=hℓs, use J_h(w,Λ)=s mathcalH(−s)/(h²√ℓ). The exact left density expansion from the C=0 theorem, now retaining the finite constant, is
ρ(x)=ρ(0)+√h[-2 a_h(y) h√x +(2/3)b_h(y)d x^(3/2) + h x^(3/2)E1(h,y,x)+d x^(5/2)E2(h,y,x)].
The coefficients and remainders are smooth in y with uniformly bounded y derivatives on a fixed left x interval. Indeed, the exact polynomial numerator is h·32x(x−1)^5 d + h² R_h(x,y), and its denominator, after stripping √h√x, is analytic nonvanishing there. Subtract endpoint values before expanding x and integrate powers against √x to obtain the stated orders, which also apply after y differentiation except for the explicit derivative d_y=3. At the tuning center a_h→√(2/3)/9 and b_h→√(2/3)/12.

For the complementary region use the fixed smooth x cutoff of the earlier proof. The distribution primitives and their y derivatives have L1 norms O(√h ℓ) on that region: the joint rectangular rational weight bounds remain valid after ∂y since each y derivative of the h+δ denominator brings O(h) and hence does not worsen its order, and the y derivative of √L has bounded relative size. Applying the primitives to the cutoff exponential is exponentially suppressed for s=w/(hℓ), including after any fixed number of w derivatives. On the left interval the exact Laplace moment estimates, with two w derivatives, follow by inserting the corresponding factors x^k/(hℓ)^k under the integral. Each such insertion preserves the scaled remainder order on compact w>0. The constant is exactly Λ after scaling. The error from y differentiation before evaluating ∂Λ is controlled by ℓ times the same order, since the d term is amplified by ℓ and d_y is bounded; multiplying by ∂Λ y=O(h^(3/2)/√ℓ) drives nonconstant ∂Λ terms to zero. This proves, uniformly on compact positive w and compact Λ near Λ*,
J_h(w,Λ) → J_0(w,Λ)=Λ−A w^(-1/2)+B w^(-3/2),
in C² in w, with ∂ΛJ_h→1 uniformly. Here A=√(2/3)/(9√π) and B=√(2/3)/(24√π), from the exact Γ(3/2),Γ(5/2) moments. No numerical derivative is used.

The uniform outer signs also hold: for s≥20 log ℓ with w→0 the positive B w^(-3/2) dominates, and for w→∞ the strictly positive Λ term dominates (restrict Λ to a small positive neighborhood of Λ*). The scaled left moment errors are O(hℓ/w) times the relevant negative/positive power; hℓ/w=1/s→0. The non-left complement is negligible even relative to the positive term uniformly beyond that s cutoff, by the same O(√hℓ poly(s)e^(-s/3)) bound before scaling. Bounded and moderate phases are positive by the ν_* law and its uniform errors, unaffected by the exponentially finer shift in y. Positive diverging phases have the earlier uniform matching positivity until the outer layer, exactly one simple root of that layer, and negative beyond. Thus no other root can contribute to the saddle count.

## Literal finite saddle and exact location

The limiting J_0 has a unique minimum at w*=3B/A=9/8 with strictly positive J_0,ww there, and minimum value Λ−Λ*, where Λ*=8/[81√(3π)]. Take a fixed small w interval around w* and sufficiently small Λ interval around Λ*. By C² convergence J_h is strictly convex on that w window, with J_h,w of opposite signs on its endpoints, so for each Λ it has a unique local minimum w_h(Λ) there. It depends analytically on Λ at fixed h by the implicit function theorem. The derivative of its minimum value equals ∂ΛJ_h because J_h,w vanishes, and this is strictly positive by uniform convergence to 1. At the two ends of the Λ interval the minimum has opposite signs, so there is a unique finite Λ_sd(h) where it is zero; convergence gives Λ_sd→Λ* and w_h→9/8. The root there has exactly multiplicity two because J_h,ww>0, and retains that multiplicity for H under its nonvanishing phase multiplier and affine phase coordinate. Just below Λ_sd the local two roots are simple; above it there are none. Away from the w window the uniform outer signs and compact limit strictly exclude zeros for this Λ neighborhood. The positive outer layer independently supplies exactly one simple real root.

Finally substituting Λ_sd→Λ* into the inverse pin location gives the displayed shift with Λ*/D0=16√(2π)/81. The exact replay checks the phase-polynomial orders and saddle constants. The whole result is scoped to sufficiently small h and this third-tuned neighborhood, not all possible C or coincident h-monodromy.
