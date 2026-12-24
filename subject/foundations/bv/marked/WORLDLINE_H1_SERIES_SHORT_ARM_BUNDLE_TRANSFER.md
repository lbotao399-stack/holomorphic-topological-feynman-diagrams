# Closed independent shape masters for a non-theta two-terminal piece

Fix H=T=1. The piece connects 0 to y via two direct segments 0→x→y, and has r≥0 additional short paths 0→a_i→x in parallel with the first segment. It has n=r+1 internal vertices, E=2r+2 edges and scalar residual D=E−2n=0. For r=1 this is a triangle with a terminal segment, not an undecorated path. Keep internal blocks (x,a_1,…,a_r), edges [x,y−x,(a_i,x−a_i)_i] in order, and the test ∏(z_(a_i)−z_x/2)·z_x^j, j a nonnegative integer.

Let t=u_y/|y|. The fully normalized projective/Wick internal transfer to y, before the other pieces' forms or weights, is for j≥1

    S_(r,j)(y) = [i^(r+1) π^(2r+2)/(r+1)] z_y^(j−1)
                   [ t^(r+1) − 1_(r odd) (1/2)_j/(r/2+1)_j ].

For j=0 it is the same prefactor times z_y^−1 times [t^(r+1)−1] for odd r, or [t^(r+1)−t] for even r. The apparent z_y^−1 is harmless: each difference contains t²−1=−|z_y|²/|y|² (r=0 gives zero), so this extends over z_y=0 for y≠0. This is the absolutely convergent **post-Wick shape** transfer for a two-terminal component. It does not assert a raw position-space absolute integral for large j, nor an independent extension at the collapsed terminal y=0 outside a full graph.

## Exact signs and conditional moments

Let Δ(x,y)=(u_y bar z_x−bar z_y u_x)/2. Pure internal anti-top extraction of the bare ordered numerators is

    (−1)^(r+1) Δ(x,y) Π_i Δ(a_i,x).

To see this, each a_i is incident only to its two ordered edges, so both internal differential slots must be filled by that pair; their coefficient in order (dbar z_(a_i),du_(a_i)) is −Δ(a_i,x). The two direct edges then supply −Δ(x,y). All degree-two internal blocks commute with each other. The r+1 holomorphic-real conversions are (−2i)^(r+1), and the E even primitive signs give +. Therefore the exterior sign and volume phase combined are (2i)^(r+1), prior to the halves in Δ and Gaussian covariance.

Write s_(i1),s_(i2) for inverse rates of short arm i, L_i=s_(i1)+s_(i2), D_i=s_(i1)s_(i2)/L_i. Given x, the complex covariance of a_i is D_i, and

    E[Δ(a_i,x)(z_(a_i)−z_x/2)|x]=(u_x/2)D_i.

The a_i mean is parallel to x and canceled by Δ. After a_i elimination the first segment has conductance A=α_x+Σ_i L_i^−1; the terminal segment has B=α_(y−x). Let C=A+B, τ=B/C and R=AB/C. The conditional means of x are τ y and covariance C^−1 holomorphic, (2C)^−1 top. If T_(n,s)=n!/[2^s s! (n−2s)!] with zero when 2s>n or n<0, Wick gives two types: pair Δ's antiholomorphic factor with one of the j test factors, or pair its top factor with one of the r top factors from the short arms. Contract the remaining top powers in s pairs. The full polynomial per surviving s, after taking out Π D_i, powers C, τ, and the common factor 2^−(r+1+s), is

    j T_(r,s) u_y^(r−2s+1) z_y^(j−1)
       − (r/2) T_(r−1,s) bar z_y u_y^(r−1−2s) z_y^j.

The remaining rate factor in that piece is C^(−1−s) τ^(j+r−1−2s). There are ℓ=r+1+s covariances, so the universal piece scale parameter is a_s=(r+1)/2−s>0. This derivation explicitly distinguishes the two real-vs-complex covariance factors.

## Independently convergent shape beta factors

The conditional Gaussian mass contributes π^(3(r+1)/2) (Π D_i)^(3/2) C^(−3/2). Thus the total D_i powers from the mass and source are (Π D_i)^(5/2). Use projective gauge B=1. Inverting each pair of short rates converts their edge measure to Π (s_(i1)s_(i2))^(−5/2) ds_(i1) ds_(i2), canceling the numerator in D_i^(5/2). The pair shape within fixed L_i has unit interval volume; its Jacobian leaves L_i^(−3/2)dL_i. Substituting u_i=1/L_i gives u_i^(−1/2) du_i. Along with direct rate α_x^(1/2) dα_x, summing these r+1 parallel conductances to A gives A^((r+1)/2)dA times

    D_r = Γ(3/2) Γ(1/2)^r / Γ((r+3)/2).

The scale-treated shape factor contributes R^(−a_s). With B=1, C=1+A and R=A/(1+A), the remaining one-dimensional shape integral is exactly

    D_r ∫_0^∞ A^s (1+A)^(−1−j−r/2) dA
      = D_r B(s+1,j+r/2−s).

Every nonzero term is individually absolutely convergent, since j+r/2−s>0. The only attainable zero endpoint is j=0, even r, s=r/2, where both polynomial coefficients vanish. In particular there is no pairwise cancellation of divergent piece-shape terms in this family. The remaining exact scale factor is Γ(a_s)|y|^−2a_s. This proves the result as an independent shape master of the already justified projective separator representation, with correct physical dimensions.

## Finite sum telescopes

Putting the preceding factors together gives i^(r+1) π^(3(r+1)/2) D_r times the finite sum of the displayed Wick polynomials, each weighted by 2^−s Γ(a_s) B(s+1,j+r/2−s)|y|^−2a_s. Set k=r−2s. Euler duplication and cancellation of the factorial s! simplify the polynomial part, after extracting z_y^(j−1), to one common constant times

    (1/2)[ (k/2+1)_j t^(k+1) − (k/2)_j t^(k−1) ].

For k=0 the second term is absent and the first is the limit (1)_j t/2 when j≥1. For k=0,j=0 both terms are absent by the Wick coefficient test. As k runs down by two the displayed expression telescopes. The top common factor simplifies using Γ(r/2+1)Γ((r+3)/2)=2^(−r−1)√π (r+1)!; this yields precisely the stated π^(2r+2)/(r+1) coefficient and endpoint polynomials.

## Independent checks and scope

The exact SymPy replay [exact replay](worldline_h1_series_short_arm_bundle_replay.py) checks all 130 pairs 0≤r≤12, 0≤j≤9 by direct gamma/factorial substitution and verifies the internal wedge sign independently in five raw exterior cases. At r=0,j=1 the answer is iπ² u_y/|y|, the calibrated short arm. At r=1 the answer is −π⁴ z_y^(j−1)[t²−1/(2j+1)]/2 for j≥1 and +π⁴ bar z_y/(2|y|²) for j=0, agreeing with the previously position-space-derived nested transfer, but obtained here directly from absolutely convergent piece shape betas. At r=2k−1,j=1 this recovers the prior even-cycle nested family before its outer integration. The all-r formula applies to the stated series–parallel piece and centered source only; it makes no generic non-theta master arithmetic claim.

See [the general two-terminal scale reduction](WORLDLINE_MIXED_PROJECTIVE_TWO_TERMINAL_SEPARATOR.md).
