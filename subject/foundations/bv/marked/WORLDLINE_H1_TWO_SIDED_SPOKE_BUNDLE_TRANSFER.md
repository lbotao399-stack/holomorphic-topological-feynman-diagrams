# Two-sided spoke-bundle transfer: exact shapes and polar-axis primitive

Fix H=T=1. Take direct ordered path [x,y−x] from 0 to y, attach r two-edge short paths in parallel on 0→x and s on x→y, ordered as those two groups after the direct path. Use one centered linear holomorphic factor at each short internal vertex and z_x^j, j≥0, at x. The transfer is scalar in the hub exterior slots. Put t=u_y/|y|, I_r=1 if r odd and 0 otherwise, and b_j=((s+1)/2)_j/((r+s+2)/2)_j. With the calibrated radial primitive order, the exact transfer for j≥1 is

    S_(r,s,j) =
       i^(r+s+1) π^(2(r+s+1)) / [(r+1)(s+1)] · z_y^(j−1)
         [ (1−I_s) t^(r+1) + (I_s−I_r)b_j ].

For j=0 replace z_y^(j−1)[…] by

    (1/z_y) [(1−I_s)(t^(r+1)−I_r) − (1−I_r)(t^(s+1)−I_s)].

The j=0 expression extends over z_y=0 away from y=0, as its numerator contains t²−1. In particular both bundle counts odd give zero at every j. For both even and j≥1 the response is a pure upper axial power independent of the far bundle except for the coefficient 1/(s+1). These statements concern this component master and its centered test, not arbitrary marked graph weights or collapse extensions at y=0.

## Absolute piece-shape proof and justified Gaussian cutoff bridge

Short-arm extraction produces the factors (iπ²)^(r+s) and u_x^r/|x|^r · (u_y−u_x)^s/|y−x|^s. Equivalently in the projective piece calculation, integrate the short Gaussian internal vertices first: each centered source gives its conditional covariance determinant and one half the corresponding top separation. Invert its two rates and sum them to L; its shape interval integrates to one with measure L^−3/2 dL, as in the one-sided audit. The combined conductances A,B of the two decorated segments accordingly have power weights A^((r+1)/2)dA and B^((s+1)/2)dB times their independent Dirichlet constants D_r,D_s. This is exactly the positive radial representation of the two weighted inverse powers |x|^−(r+3), |y−x|^−(s+3), with calibrated prefactors. It realizes the same post-Wick shape master; no absolute interchange of raw polynomial tails is claimed.

Set B=1 projectively, τ=1/(1+A), C=1+A, conductance R=A/C, d_0=r+s. For the conditional x Gaussian, mean is τy, top variance 1/(2C) and complex covariance 1/C. The determinant Δ has one available factor to pair either with a holomorphic source (count j) or with a top insertion. In the remaining top polynomial, choose k centered factors from the first side and l from the second, k+l=2n; second-side factors add (−1)^l. This gives a finite term weighted by the binomial counts and (2n−1)!!/(2C)^n. The piece scale is a=(d_0+1)/2−n>0. After the piece Dirichlet radial integration, its one remaining shape integral is

    ∫_0^∞ A^η (1+A)^(-1−j−d_0/2) dA
       = B(η+1, j+d_0/2−η).

In the hol pairing branch, (u,v)=(r,s) are the two remaining top multiplicities and η=n−s/2+v−l. In the top pairing branches, the multiplicities are (r−1,s) or (r,s−1), and the same η formula holds. A branch is absent when its initial multiplicity is zero. For the hol branch η≥0 and the second beta index equals j+(r−k+l)/2>0 because j≥1. For the first top branch η≥0 and the second index is at least 1/2 since k≤r−1; for the second top branch η≥−1/2 and the second index is j+(r−k+l)/2+1>0. Hence every included beta term converges independently. There is no hidden synchronized cancellation of divergent shape integrals here.

This also rigorously connects the shape master to an x-Gaussian cutoff in the weighted two-edge form. With e^(−ε|x|²) inserted the ordinary position integral is absolutely integrable (inverse-square radial at each fixed separated endpoint with bounded angular weights, then Gaussian at infinity). In the positive weighted rate representation substitute A'=A+ε, changing only the rate factor A^((r+1)/2) to (A'−ε)^((r+1)/2)1_(A'≥ε) ≤ (A')^((r+1)/2). The conditional Gaussian moment formula is unchanged in variables A',B. Every nonzero Wick term is then dominated by the independently finite scale and beta integral just established. Thus the ε→0 cutoff of the weighted two-edge form equals its canonical post-Wick piece shape master. This is the precise cutoff used in the distribution/Stokes evaluation next.

## Polar-axis primitive and evaluation of the regulated convolution

On R³ let ℓ=bar z du−(u/2)dbar z, t_x=u/|x|, and Q_r=u^r ℓ/|x|^(r+3). Define the locally integrable scalar potential

    φ_r(x)=[t_x^(r+1)−I_r]/[(r+1)z].

For odd r it is smooth off the origin, because the numerator vanishes to transverse order two at both poles. In general the exact distribution identities are

    d'φ_r = Q_r + (1−I_r) [π/(r+1)] sgn(u) δ^(2)(z) dbar z,
    dz∧d'Q_r = −[4iπ(1−I_r)/(r+1)] δ_0 d³x.

The first follows by differentiation away from the polar line, with ∂bar(1/z)=πδ^(2), and the coefficient of the polar line read from t_x^(r+1) at z=0. Its distributional extension through the origin is unique by homogeneity (coefficient degree −2 cannot support an origin delta). For the second identity, d'Q_r vanishes off the origin; either differentiate the string or take a radial Ward flux with dz∧dbar∧du=−2i d³x, ∫χ'=−1, and E_sphere(t_x^r)=(1−I_r)/(r+1). This gives the indicated sign. Products below are well-defined for fixed generic z_y≠0: the polar strings based at 0 and y are separate, and the other factor is smooth near each string or endpoint where a distribution is taken. Extension at polar nonzero endpoints is by the explicit final scalar.

For the x integral of dz_x z_x^j Q_r(x)∧Q_s(y−x), use the second argument as a pulled-back form. With cutoff χ, substitute Q_s=d'φ_s−string and integrate d'φ_s by parts. The three terms are the contact at x=0, the negative polar string at z_x=z_y, and the boundary term dz_x z_x^j d'χ∧Q_r(x)φ_s(y−x).
- For j≥1 the x=0 contact is zero; for j=0 it is −4iπ/[(r+1)(s+1)] times (1−I_r)(t^(s+1)−I_s)/z_y.
- The negative polar-string term exists for s even and equals +4iπ/[(r+1)(s+1)] z_y^(j−1)(t^(r+1)−I_r). Indeed ∂_u[(u/√(|z_y|²+u²))^(r+1)] equals (r+1)|z_y|²u^r/(|z_y|²+u²)^((r+3)/2); read the jump against sgn(u_y−u) and the two endpoints. The pulling back of dbar z_(y−x) supplies the required minus.
- For j=0 the boundary tends to zero. For j≥1 angular phase on a large |x|=R sphere selects exactly the holomorphic Taylor monomial z_y^(j−1) in φ_s(y−x); every lower total order, and all other monomials of this order, vanish on azimuth integration. The coefficient after multiplication by z_x^j is

       −z_y^(j−1)/(s+1)
        [ (-t_x)^(s+1) Σ_(l=0)^(j−1) ((s+1)/2)_l (1−t_x²)^l/l! − I_s ].

  This expansion is rigorously uniform off polar caps with |z_x|≤2|y|. Those caps contribute O(R^−2) to the angular integral because their area element is O(R^−2)d²z_x and 1/|z_y−z_x| is locally integrable. On the complement the Taylor remainder times z_x^j is O_y(1/|z_x|), whose sphere average is O_y(R^−1); the azimuth-invariant cap deletion does not affect phase selection. The radial factor of d'χ∧Q_r is −i χ'(R) t_x^r dR dω, so its integral at infinity uses ∫χ'=−1 exactly. When r,s have same parity the boundary is zero. For opposite parity set A=(r+s+2)/2 and B=(s+1)/2. The angular average in the nonconstant summand is

       Σ_(l=0)^(j−1) (B)_l/l! · E[t_x^(r+s+1)(1−t_x²)^l]
          = (1−(B)_j/(A)_j)/(r+1),

  by the beta moment (1/2) B(A,l+1) and the telescoping difference of (B)_l/(A)_l. For r odd,s even this boundary replaces the constant −1 of the string by −b_j. For r even,s odd it supplies +b_j alone.

This proves the exact raw convolution with coefficient 4iπ/[(r+1)(s+1)] times the declared brackets. Multiply by Γ(3/2)^2=π/4 and by the two calibrated groups' (iπ²)^(r+s) to recover exactly the stated physical transfer phase and magnitude. The cutoff epsilon limit equals the piece shapes by the earlier domination argument.

The exact symbolic beta replay checks 343 parameter triples against these closed polar-distribution formulas, including the one-sided family (s=0), odd–odd cancellations and the calibrated short arm. This is a localized piece theorem for the centered source, not an arbitrary change of physical regulator or marked-graph comparison.

[Fixed exact symbolic replay](worldline_h1_two_sided_spoke_polar_distribution_replay.py).
