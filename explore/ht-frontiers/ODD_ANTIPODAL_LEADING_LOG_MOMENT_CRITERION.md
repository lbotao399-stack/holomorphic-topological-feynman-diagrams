# Exact moment criterion for a leading logarithm in odd antipodal height trees

Take N=2k+1≥5 in the [one-moving-height tree](HEIGHT_TREE_TERMINAL_PARITY_AND_TOP_FORMS.md), with exposed antipodal pair +i,−i and all other unmoved pins strictly in the right semicircle. The two exposed pins have total d direct attachments (d=0,1,2); their shapes are α_+,α_− in {1/2,3/2}. Use the normalized spectral convention with the local auxiliary factor √σ and ε=1+σ. The restored odd-terminal physical factor is ℓ=−σ, and it and √σ are analytic nonzero at σ=−1; the direct chord is nonzero for distinct pins.

For every inactive z_i=c_i+i s_i set m_i=s_i/c_i, u_i=1/c_i, and α_i its Dirichlet shape. Let A=Σ_inactive α_i and β=(A+1)/2=(k+2−d)/2. The radial density near T=1−q=0 is
ρ(T)=B T^(β−1) Σ_{n≥0} κ_n T^(n/2), κ_0=1, B>0.
The following formula compiles every κ_n by a finite binomial and Dirichlet-moment sum, with exact inputs for algebraic circle coordinates.

## Finite coefficient compiler

Put ξ_i=c_i x_i/r where x_i are inactive shares and r=Σ c_i x_i. The leading angular distribution of ξ is Dir(α_i). Independently v=r²/T has distribution Beta(A/2,1/2), and y=Im Z is either sign of √(T(1−v)). Write U=Σu_i ξ_i, V=Σm_i ξ_i, X=rU, S=rV. Then the two active factors relative to their nonzero midpoint values multiply to
(1−X)^(d−1) F((y−S)/(1−X)),
F(t)=(1+t)^(α_+−1)(1−t)^(α_−−1)=Σ_h f_h t^h.
This is analytic uniformly for small √T, and directly produces the stated analytic-in-√T density. Average both signs of y. The exact coefficient is
κ_n = Σ_{h=0}^n Σ_{a=0}^{floor(h/2)}
 f_h (−1)^(n−h) binom(d−1−h,n−h)
 × binom(h,2a)(−1)^(h−2a) E[U^(n−h)V^(h−2a)]
 × B_E(A/2+(n−2a)/2,1/2+a)/B_E(A/2,1/2).
Here B_E is the Euler beta function. The proof simply chooses h factors from F, the binomial term of degree n−h in X, and 2a appearances of y surviving the sign average. All mixed U,V moments follow by polynomial expansion and
E[∏ ξ_i^(r_i)] = ∏(α_i)_(r_i)/(A)_(Σ r_i).
In particular κ₁=E[√v][(1−d)E[U]−(α_+−α_−)E[V]].

## Leading singularity criterion

If β is half-integral but not integral, the leading radial term already has a nonzero leading integer-power pole: its normalized coefficient is
B c_k B_E(β,k+1/2−β)(β−k)_k/(1/2)_k,
with c_k=(2k)!/(4^k k!). Thus it cannot have a purely leading log.

If β is integral, all even radial jets together are an analytic density germ and give no divergent half-power by the local [analytic-density cancellation](HEIGHT_TREE_ALL_ODD_INTERIOR_CANCELLATION.md). Odd radial jets have exponent index b=β+n/2. For the **first** nonzero odd jet with n<J := 2k+1−2β=k+d−1, the local leading pole coefficient is
B κ_n c_k B_E(b,k+1/2−b)(b−k)_k/(1/2)_k
and its exponent is b−k−1/2<0. It is nonzero since b is half-integral and the Pochhammer does not contain zero. No other surviving jet can cancel it: higher odd jets have higher first exponents and the even analytic sector has no divergent row. For n=J, b=k+1/2. If all preceding odd κ_n vanish, and κ_J≠0, the leading singularity is instead
√σ C_N(σ)=−B c_k κ_J log ε+O(1).
Indeed the scaling-resonant undifferentiated kernel has log coefficient −B c_j κ_J for each Wick term, and ε^p ∂_ε^p makes it bounded for p>0. The p=0 channel is the displayed term. Terms with higher b are bounded at this order, and the even analytic-density sector is bounded. This is a necessary and sufficient criterion for a nonzero leading order-zero logarithm, without ruling out subordinate higher-order logarithms when κ_J=0 or when a pole comes first.

## N9 impossibility and allowed larger tuning cases

At N9,k=4, d=1 gives nonintegral β=5/2 and therefore an unavoidable leading pole. d=0 gives integral β=3, and d=2 gives integral β=2; in both cases the active shapes are equal, hence κ₁=(1−d)E[√v]E[U] is strictly nonzero. Its index n=1 is below resonance J=3 or5, respectively, so both also have a mandatory leading pole. Thus there is **no tuned leading logarithm at N9 in this boundary-origin antipodal class**, regardless of the arrangement of the inactive pins. This does not say there cannot be subordinate logs.

For N≥7 and d=0 or2 the same reasoning excludes a leading log (whenever β is integral, the first odd jet is nonzero and below resonance; when β is not integral the first radial term already gives a pole). The only larger-count case eligible for leading-log tuning is d=1,k odd (N=3 mod 4): β is integral and J=k. It requires the simultaneous exact moment equations κ₁=κ₃=…=κ_(k−2)=0 and κ_k≠0. The [explicit N7 example with η=1/100](SEVEN_TERMINAL_ANTIPODAL_LEADING_LOGARITHM.md) solves the first such case, with only κ₁=0 required. No additional existence conclusion is drawn from counting equations for N≥11.

## Verification of the first pole factor

After the common continuation phase is removed, the leading undifferentiated singularity from a monomial B κ T^(b−1) has the same beta integral in all p channels, multiplied by c_(k−p). This is because the two numerators combine to one at D=0. The exterior operator ε^p ∂_ε^p acts on ε^(b−k−1/2) by multiplication by (−1)^p(k+1/2−b)_p. With c_(k−p)/c_k=(−1)^p(−k)_p/[(1/2)_p p!], the finite sum is ₂F₁(−k,k+1/2−b;1/2;1)=(b−k)_k/(1/2)_k. For b<k+1/2 the beta integral converges at both scaled ends. Remainders from higher powers of T or ε are less singular; derivatives can be bounded using the corresponding increased denominator power. This analysis uses the fixed nonzero continuation phase, not the sign of a real width integral.
