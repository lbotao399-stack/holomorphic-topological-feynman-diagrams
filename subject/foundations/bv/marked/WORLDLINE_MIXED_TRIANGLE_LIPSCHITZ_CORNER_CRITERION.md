# Actual archived mixed triangle: zero wall traces, and the sharp Lipschitz corner obstruction

This concerns the actual one-loop H=1,T=1 undecorated marked triangle in the archived `subject/foundations/bv/marked/worldline_walls.md`, Eq. (5); not entry 10. The triangle permits a concrete check of what is needed beyond the worldline mark-balance analogy, since its unmarked spectator product has a singular tangent corner rather than bounded sign factors.

## Identify the physical mark, orders, and spectator trace

Use the archive's physical order (x marked, then y, then x−y), with the endpoint at zero and normal x∈R³. Write x=(z_x,u_x), y=(z_y,u_y), and
     
   Δ(x,y)=u_y bar z_x−u_x bar z_y.
     
The marked six-form coefficient in the archived real orientation is the actual
     
   K_(a,b,c)(x,y) = (π^(5/2)/2) G_a^(3)(x) R_b(|y|) R_c(|x−y|) Δ(x,y).
     
An independent exact exterior wedge replay reproduces −8Δ from the marked / spectator forms before the fixed factors, hence +π^(5/2)Δ/2 with the physical Gaussian factors. It also checks that Δ vanishes identically at x=0, but is not identically zero generally. See `ht-contact-mixed-triangle-lipschitz-corner-wedge-check-2026-12-21.py`.

On any compact part of the collision wall x=0 with y≠0, the actual spectator coefficient
     
   S_(b,c)(x,y)=R_b(|y|)R_c(|x−y|)Δ(x,y)
     
has wall trace **zero for every b,c**, not only when the other regulators coincide. Away from the corner it is uniformly O(|x|), using R_t(r)≤r^−3; the transverse Gaussian tests this with O(√a) error. The other two marked physical charts are obtained by cyclic permutation of the three vertex differences with unit Jacobian and fixed exterior signs, and have exactly the same zero trace. Thus actual smooth mark-dependent multipliers need not match off-wall, or even each other on-wall; the *effective spectator trace* tested by any individual mark on its open wall is zero. This is not a pure-worldline parallel odd-bundle cancellation: the wall trace is checked directly for each mapped mixed mark, and the three open collision walls are not identified.

At the triple corner the preceding uniform O(|x|) coefficient bound fails. The full contact conclusion instead uses the actual Δ and test regularity, as follows.

## Ratio-uniform C^(1,α) marked estimate

For a fixed compact C^(1,α) test, 0<α≤1, subtract its affine Taylor polynomial at (0,0) times a simultaneous-rotation- and top-reflection-invariant compact bump equal to one near the corner. All removed terms give zero exactly at positive cutoffs: Δ has transverse weight −1, hence only the two possible holomorphic linear terms z_x,z_y can survive the angular rotation selection rule; those still vanish by simultaneous top reflection, under which Δ is odd. The resulting remainder is O((|x|+|y|)^(1+α)), with a constant controlled by the compact C^(1,α) test norm. This applies separately to each branch with the relabeled test; no equality between branch coefficients is assumed.

Let s=|x| and R=max(|y|,|x−y|). The linear exterior coefficient satisfies |Δ|≤C s·min(|y|,|x−y|) (replace the y vector by x−y, changing only the orientation sign in its wedge). Consequently on a dyadic shell R≈ρ the absolute y integral of the actual spectator coefficient is at most C s ρ^−2: the maximal factor R_t is ≤Cρ^−3, and the smaller vector has locally integrable bound |q|^−2 with integral O(ρ) on a ball of radius O(ρ). Partition by the maximal vector and use the other as independent coordinate. There is no shell with R<s/2. Multiplying by the test remainder gives C s ρ^(α−1). Sum the shells on fixed compact support, then integrate the positive normalized marked Gaussian in x. For 0<α<1 the resulting branch pairing is O(a^(α/2)); at α=1 it is O(√a(1+|log a|)). The other lower scales b,c are arbitrary and do not figure in the bound. Thus arbitrary fixed smooth spectators satisfy the actual triangle's separate-zero-mark limit, despite the singular tangent corner. This independently verifies wall-trace behavior through the corner rather than assuming a product of bounded step functions.

## Sharp failure if only a Lipschitz corner bound survives the ear

Let χ≥0 be a smooth compact bump equal to one near (0,0). Consider the explicit cutoff-independent spectator
     
    W(x,y)=χ(x,y) overline{Δ(x,y)}/sqrt(|x|²+|y|²),
    W(0,0)=0.
     
It is Lipschitz (quadratic polynomial divided by the radius in R⁶, smooth on its unit sphere with bounded directional gradient and homogeneous of degree one), but not differentiable at the corner: the uncut homogeneous function is even under simultaneous sign reversal, nonzero, and hence cannot equal a linear tangent. It is smooth away from the corner and the actual open-wall trace of the multiplied spectator is still zero.

For physical centered cutoffs (aε,bε,cε) with fixed positive a,b,c, substitute x=√ε X,y=√ε Y *before* doing the mark integral. Gaussian scales ε^−3/2; each R scales ε^−3/2; Δ scales ε; W without its bump scales ε^1/2; the real six-dimensional measure scales ε³. The factors cancel exactly. The marked functional on this Lipschitz spectator has the limit

   C(a,b,c)=(π^(5/2)/2) ∫ G_a^(3)(X) R_b(|Y|) R_c(|X−Y|)
           |Δ(X,Y)|²/sqrt(|X|²+|Y|²) dX dY  > 0.
   
The integral converges absolutely: for |Y|>2(1+|X|), its non-Gaussian factor is O(|X|² |Y|^−5); on the remaining Y-domain the two fixed-scale R_t factors are bounded and Gaussian X dominates a polynomial majorant. Thus the rescaled bump can be removed by dominated convergence. Strict positivity follows from an open set on which Δ≠0. At fixed a,c the limit is strictly decreasing in b, because the exact incomplete-gamma radial primitive R_b(r) is strictly decreasing in b for every r>0 and the integrand is positive on an open set. This is an explicit regulator-ratio-dependent scalar pairing in the actual archived single-mark triangle with a rough corner spectator, not a numerical coincidence or claim about its ordinary smooth-test distribution.

Even each finite-cutoff spectator can be made smooth with uniform Lipschitz bound by using W_ε=χ overline{Δ}/sqrt(ε+|x|²+|y|²). The exact same scaling gives denominator sqrt(1+|X|²+|Y|²) in the positive limiting integral, again strictly b-dependent. Such a moving test is not uniformly C^(1,α) at the corner, so this does not contradict ordinary separate distributional zero of the triangle.

The genuine reduction hypothesis here is therefore a compact smooth-enough spectator through the full collision with cutoff-independent C^(1,α) control (and external tail control when applicable), not just a zero/open-wall trace or a bounded Lipschitz ear. The example uses the archive's actual mixed kernel but deliberately chosen rough spectators; no assertion is made that the actual entry-10 ear supplies either test class, and no arbitrary pre-ear regulator rule follows.
