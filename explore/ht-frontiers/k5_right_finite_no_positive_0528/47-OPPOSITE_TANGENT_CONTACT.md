# Second-order contact controls the phase-free tangent susceptibility

Use the local two-threshold shape model, with common detuning s and signed split σ and p=9/2. Along any analytic common-tangent path through the right onset (s′=σ′=0), write s=a t²+O(t³), σ=b t²+O(t³). If either a−b or a+b is strictly positive, the normalized positive fraction P=I_+/∫|dI| has leading coefficient A_*[(a−b)_+^p+(a+b)_+^p] times |t|^9. If both strictly negative it is locally identically zero. When one is exactly zero, its higher contact is decided separately, and if it is the only potentially active branch the larger contact order governs. Along an active second-order tangent, t²(log P)″→−9 and t²P″/P→72 on each active side. Along inactive sides the log is undefined, not a vanishing susceptibility. These path limits are invariant under regular analytic reparametrization (with amplitude units following the choice of t), and all observables here cancel external source phase. The ambient scaled log-Hessian null tangent is a first-order statement and does not suppress this path response: the second derivative of the detuning itself feeds into the chain rule.

## Two exact tangent paths with opposite outcomes

Keep equal legs (e=0), set right half-opening γ*=π/4, and normalize the common first-order velocity to γ′=1. Let g=r_c′(γ*) be the previously exact negative value. The two paths below have identical tangent vector at the exact right onset.

1. **Straight in disk radius and opening:** r(t)=r_*+g t, γ(t)=γ*+t. The onset curvature satisfies .55294<r_c″(γ*)<.56061 by the exact second derivative optimization below. Hence s/t²→−r_c″/2<0 and P=0 on both sides for sufficiently small nonzero |t|.
2. **Straight in true side lengths:** define R_+(t)=R_-(t)=R_*+R_1t and H(t)=H_*+H_1t with velocities R_1=R_r g, H_1=H_r g+H_γ from that same tangent. The resulting actual triangle path is intrinsically defined and analytic by the strict triangle inequalities and cosine law. Here the second-order detuning coefficient d=lim s/t² is strictly positive and exactly enclosed:
    .01496 < d < .01883.
Thus both sides are active and P(t)∼K|t|^9 with 5.40×10^−10<K<1.53×10^−9 (same pinned phase-free fraction). This restricted function is C^8 but not C^9, with the two invariant susceptibility limits above. The distinction is not coordinate inconsistency: these are different curves with the same tangent and different measured second-order contact. An exactly retuned path r=r_c(γ),e=0 instead has P=0 identically.

## Exact envelope curvature and intrinsic acceleration

Use the actual generic normalized score U(r,γ,θ) at the known simple angular maximum. Along the straight tangent, θ(t)=θ_*+a t, the coefficient of t² is q(a)=A+B a+C a², C=U_θθ/2<0. Terms linear in θ″ vanish by stationarity. Evaluate q(0),q(1),q(−1) with exact directed analytic beta and Cayley Taylor jets. To avoid subtracting large interval terms, optimize around a=1:
    q_max = q(1) + [B+2C]²/(−4C).
Checks give −.16821<q_max<−.16590. As U_r>0 and the first-order tangent is zero, r_c″=−2 q_max/U_r, giving the exact positive interval claimed above.

For the intrinsic-affine path write r(t)=r_*+g t+r_2 t²+… and γ(t)=γ*+t+γ_2 t²+…. From R′′=0 and R=2atanh r,
    r_2=−r_*g²/(1−r_*²).
Let W=cosh H=1+2 sin²γ(C²−1), and W_1,W_2 its jets along the straight (r,γ) tangent. Since H(t) is affine with H_1=W_1/sinh H_*, its prescribed cosh second coefficient is W_* H_1²/2. Thus
    γ_2=[W_* H_1²/2−W_2−W_r r_2]/W_γ.
Exact guards give r_2 about −.072958 and γ_2 about 1.173506. The optimized U coefficient changes by U_r(r_2−g γ_2), because U_γ=−g U_r at onset. Divide by U_r to get the stated exact d interval, without an ambiguity from angular normalization or direction labels.

For intrinsic affine detuning, the phase-free fraction P has coefficient K=[C_total(r_*)/(−I_s(r_*,0))] d^(9/2), using the exact previously certified ratio in (.088218,.088221). The underived external source phase cancels. The exact local form is |t|^9 times a positive analytic numerator divided by 1 plus such a numerator, so derivative limits follow without differentiating a bare little-o estimate. Just the leading nonzero |t|^9 term suffices for the C^8/non-C^9 statement.

## Exact standalone checker

Fixed-point (112-bit) directed Taylor jets and beta Catalan series; the complex |t|≤.001 guard gives |m|<.35 for both beta marker arguments, hence precise Cauchy tail bounds at both derivative orders. Author replay EXIT0. Raw Python fence SHA-256 0d97dffa8c1ba780ee9f198b60012d76ef2a5832f75165fbe2b149425a30bd42.

Replay the exact normalized tangent comparisons with `python 48-check-tangent-contact.py`. The definitions of common and split detuning use the [intrinsic triangle coordinates](43-INTRINSIC_TRIANGLE_ONSET.md).
