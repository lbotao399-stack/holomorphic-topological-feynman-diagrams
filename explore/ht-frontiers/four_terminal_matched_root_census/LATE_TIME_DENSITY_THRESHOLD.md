# Exact t=1 phase threshold and its physical near-boundary persistence
There is a unique b_C in **(1.53320,1.53321)** such that the exact t=1 limiting amplitude for b>1 has one simple real phase root iff 1<b<b_C, and none iff b≥b_C. The root enters from ξ=−∞ as b decreases through b_C; it does not arise from a finite multiple root. This is a distinct fixed-ratio t→1 limit, not the joint b→1 corner. The root need not be negative for all b<b_C, although it is negative near b_C.

## Exact monotone integrable density
At t=1 the pinned derivative numerator factors
Z=−2x(b−1)(b+1)(x−1)^2[(b+1)x−2b]^3,
and den=96(b−1)(x−1)^3[(b+1)x−2b]^2. Thus, writing p=x(1−x)L and L=[2b−(b+1)x]/(b−1),
D′(x)=Z/(den√p)=−(b²−1)√x√L/[48(1−x)^(3/2)]<0.
The endpoint identity exact by continuity is
D(0)= [b(b+1)/24] I0_p [2q m(q)−1],
q=(1+1/b)/2, I0_p=∫₀¹ dx/√p, m=∫ x dx/√p divided by I0_p.
Indeed AC=4b(b−1)^2, BC=−4(b+1)(b−1)^2 at t=1. The moment m(q) strictly increases by covariance and m(q)→1 as q→1 (I0 angular log diverges while its (1−x) moment stays bounded). Thus 2qm increases from <1 at q=1/2 to 2, giving unique b_C. Exact Wallis160 with positive geometric tail checks b=1.53320 gives directed sign floor +954391·10^-12, b=1.53321 gives ceiling −2747347·10^-12.

D is integrable at both endpoints by this derivative and finite D(0). G_phys equals ∫₀¹D(x)e^(ξ(x−1))dx exactly at t=1: this integral has the same second derivative as physical G, via the pinned identity extending to t=1 by dominated convergence on compact b>1 (regularized near x=0, integrable (1−x)^2D near x=1). Both functions vanish as ξ→+∞, eliminating the affine homogeneous terms. For physical G, use its positive angular-gauge ratio, continuous at t=1 for fixed b>1, and angular wedge scaling: U3=0 and U2 vanishes linearly at x=1 with negative coefficient, so G∼−const·ξ^−1/2. If D(0)≤0 the integral is strictly negative. Otherwise D decreases through exactly one sign seam x_* (D→−∞ at x=1), and e^((1−x_*)ξ)G strictly decreases in ξ since its derivative integrand (x−x_*)D(x)e^(ξ(x−x_*)) is strictly negative away from seam. The tail is positive at ξ→−∞ and negative at ξ→+∞, proving one simple real root.

At b→b_C from below, D(0)∼κ_0(b_C−b), κ_0=(b_C+1)I0_p(m+q m′)/(24b_C)>0 at threshold. The exact derivative yields D(x)=D(0)−K x^(3/2)+O(x^(5/2)), K=(b²−1)√L(0)/72>0. The root escapes to ξ=−∞ (compact limits otherwise contradict the strictly negative amplitude at b_C; right-tail sign is uniform). Watson gives |ξ|∼[K_C Γ(5/2)/(κ_0(b_C−b))]^(2/3). This differs from the inverse-square escape with nonzero sqrt jet at t<1.

## Actual nearby physical phases, including the moving threshold
Near (t,b)=(1,b_C), D(0) is analytic with ∂_b D(0)<0 at the limiting threshold; exact endpoint formula and IFT give unique analytic b_C(t) continuing it. The compact ξ sign stays negative uniformly near this point, and far-right sign remains negative by the previous angular wedge estimate on compact b away from 1 (U3 negative for t<1; t=1 U2 linear endpoint contribution strictly negative). For negative S=−ξ large let W=S e^−S G_phys(−S). The regularized density cutoff uniformly gives
W=D(0)+d Γ(3/2) S^−1/2+e_1 Γ(5/2) S^−3/2+O(S^−5/2),
with its S derivative remainder O(S^−7/2). Here d=−2b²(1−t)/(3√L(0))≤0, while the second coefficient e_1=−K at t=1 remains uniformly negative in a small physical neighborhood. Thus W is strictly increasing in S≥S_* after a uniform cutoff. It starts negative there by compact sign and tends to D(0): exactly one simple negative root iff b<b_C(t) in this neighborhood, and none at or above. This is a root-at-infinity threshold, not a finite double fold.

On compact ranges of b>1 away from b_C, t=1 signs and simple root (when present) persist for actual t<1: uniform far-positive sign by the same endpoint angular expansion, uniform far-negative sign by nonzero D0 and uniform Watson or the pinned constant-pair perturbation, and compact C¹ simplicity. Combining the local threshold neighborhood and [the prior b≥10/3 exterior no-root result](EXTERIOR_TILTED_RATIO.md), for any fixed b_min>1 there is a common t_*<1 on b≥b_min: the actual count is exactly one simple **real** root iff b<b_C(t), none otherwise. Only near b_C(t) is its phase claimed negative. The theorem excludes the nonuniform simultaneous b→1 corner, and no explicit numerical t_* is given.

Optional local interpolation: let ν=1−t and h=b_C(t)−b→0+, and S=−ξ for its unique local root. Uniformly as (ν,h)→(0,0),
κ_0 h ∼ α_0 ν S^−1/2 + β_0 S^−3/2,
α_0=2b_C²Γ(3/2)/(3√L0), β_0=K_C Γ(5/2), L0=L(0) at t=1,b_C. This follows by A=κ_0 h(1+o(1)), exact d linear in ν, e_1→−K_C, the error o(S^−3/2), and uniform escape S→∞. If h/ν^(3/2)→ℓ∈(0,∞), σ=νS tends to the unique solution κ_0ℓ=α_0 σ^−1/2+β_0 σ^−3/2. If h≫ν^(3/2), S∼(β_0/(κ_0 h))^(2/3); if h≪ν^(3/2), S∼(α_0ν/(κ_0 h))². No sign cancellation is involved.


## Exact replay

Download the [immutable generator](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/c3bc9761359b736c4e93f2a3f1509096dec08d74/certificates/ht-four-terminal-global-to-seven-tenths/workers/d4_finite_high_tilted.py), keep its original bytes, and run `python check_late_time_density_threshold.py d4_finite_high_tilted.py` with SymPy. The checker verifies both source hashes, executes only the symbolic generator prefix, then checks the exact density factorization and both rational Wallis signs. The root count and persistence are consequences of the analytic sign and tail arguments above.
