# Reduced exact closed integral and rigorous interval for the named rank-eleven coefficient

> **Normalization correction:** The absolute values here use the original real Schwinger convention. See the [measure conversion](ARTICULATION_ORIGINAL_MEASURE_NORMALIZATION.md); relative ratios and whole-graph finite-width error bounds are unchanged.


Use the named fully image-summed k=2 graph and reference source of MULTI_EAR_NAMED_PHYSICAL_FAMILY.md. The closed formula below is for the actual named label's **localized** coefficient, not just its purely signed reference term. It contains the mixed term in a bounded normalized expectation with no remaining Gaussian integrals or Schwinger cutoff. No elementary evaluation of that expectation is asserted. An independent one-dimensional conductance elimination gives a standard beta–hypergeometric representation if preferred for quadrature.

## Loaded core Schur complement

Name old core conductances (a,b,c,d,e,f) on (01,02,03,12,13,23). Let D be the determinant of the internal ordinary Laplacian

    H = [[b+d+f, −f], [−f,c+e+f]].

Let (η,ξ)=H^{-1}(d,e) be the two passive potentials when terminals are at (0,1), and set x=bη, y=cξ, C=x+y, z=bc f/D. Let p=Σ_i 1/t_front,i, q=Σ_i 1/t_back,i be the positive marked-ear loads on sites 0,1. The two precise endpoint determinants after eliminating the internal real positions are

    Δ_E = 4aC+(a+C)(p+q)+pq,
    Δ_M = N+4z(a+C+q),
    N = 4x(a+y)+(a+C)(p+q)+pq.

Here E means only core 01 reflected and M means only core 02 reflected; after gauge conversion they have the same strict sign. Indeed the endpoint Schur matrices are respectively

    [[a+C+p, a−C], [a−C,a+C+q]],
    [[a+C+4z+p, x−y−a], [x−y−a,a+C+q]].

The first follows by adding the reflected real edge to an ordinary two-terminal resistor network. For the second, in the deleted-01 network the real coupling vectors to internal vertices are (-b,c) and (d,e). Thus its 00 diagonal correction relative to the ordinary Schur complement is 4bc H^{-1}_{12}=4z, and its off-diagonal is x−y. The internal matrix is unchanged for both signs. The old loaded Wick polynomial of ODD_EAR_NAMED_PHYSICAL_WINNER.md for M becomes 2x u³ N, in absolute units, since the current voltages are (0,u,uη,uξ), with u=(a+C+Σ ear conductances)^−1. For E the polynomial is 2C u³ Δ_E by endpoint-independent conditional covariance. The identical hol factors, signed internal determinant D, and loaded endpoint Gaussian denominators then give the **pointwise integrated density ratio**

    F_M = (x/C) (N/Δ_M) sqrt(Δ_E/Δ_M).

In particular this relation uses the full exact mixed Wick function, not the absolute value of a speculative oscillatory numerical integral.

## Compact expectation for the named physical result

For reproducibility, take the expectation below with independent deleted-network and ear-simplex variables before weighting by G₂. The deleted-network probability ν is as follows. Draw B,l,m in (0,1) with density

    [B(1−B) sqrt(l(1−l)m(1−m))]
    / [π v A^(3/2)],
    v=B l(1−l)+(1−B)m(1−m),
    A=(B l+(1−B)m)(1−B l−(1−B)m).

Draw an independent U with density (3/2)sqrt U and set

    b=B l, d=B(1−l), c=(1−B)m, e=(1−B)(1−m),
    f=B(1−B) v U/[A(1−U)].

This normalization is exact from DETACHED_K4_EXACT_E_COEFFICIENT.md and the elementary conditional Beta integration. Independently draw (ρ,z_1,z_2,t) from Dirichlet(1,1,1,3), and uniform φ_i in (0,π/2). Set a=Cρ/t, ear conductances c_i=C z_i/t, p=Σ c_i/sin²φ_i, q=Σ c_i/cos²φ_i. The endpoint mass ratio G₂ is the explicit bounded factor in MULTI_EAR_NAMED_PHYSICAL_FAMILY.md. Define

    r = E[G₂ F_M]/E[G₂],   R₂ = 6 E[G₂]/5!.

Then the exact **named physical rank-eleven localized magnitude** is the closed formula

    |K_named| = (R₂/81)(1+2r)
              = [E G₂ + 2 E(G₂ F_M)]/1620.

Here the physical central stencil E+2M and two doubling ear chords each contribute a factor two; the original-measure articulation factor is one, and the two named leaf magnitudes each equal 1/6. In particular this is not a formula for the old fixed singly reflected signed coefficient. The cube/simplex domains, positivity and explicit elementary integrands determine the mixed addition without an open choice of regulator or normalization.

For an optional further analytic elimination before the normalized expectation, fix the other conductances and angles and set A0=C+Σ c_i, Δ0=Δ_M|_{a=0}, S0=4x+4z+p+q. The exact mixed integrand in the remaining original a variable is proportional to the sum of I0 and I1 with the two positive coefficients of N(a), where

    I_j = ∫_0∞ a^(j+1/2)/(a+A0)^6/(Δ0+S0 a)^(3/2) da
        = A0^(j−9/2) Δ0^(-3/2) B(j+3/2,6−j)
          · 2F1(3/2,j+3/2;15/2;1−S0 A0/Δ0),  j=0,1.

The positive real Euler integral specifies the branch for all parameters; substitute a=A0 t/(1−t). This step follows from the fixed five-core conductance factors, real loading, and the two extra hol cycle powers. The compact positive expectation above alone is often simpler for evaluation.

## Rigorous two-sided relative bounds

The Schur expressions give Δ_M≥(x/C) Δ_E, strictly in the interior. Since 0<N≤Δ_M, F_M<sqrt(x/C). Passive interchange 2↔3 preserves the E weight and exchanges x,y while taking native M02 to its identical M03 coefficient. Therefore

    r < E_weight[(sqrt(x/C)+sqrt(y/C))/2] ≤ 1/sqrt(2).

There is also a simple completely explicit positive lower margin, not merely strict positivity. Restrict B,l,m to [1/4,3/4]. The ν probability for these three coordinates is >9/256: on the cube B(1−B)≥3/16, sqrt(l(1−l)m(1−m))≥3/16, v A^(3/2)≤1/32, and π<4. The f splitting variable need not be restricted. Harmonic pinnings give η,ξ in [1/4,3/4], so x/C≥1/28; and z/C≤1 since D≥f, z≤bc, and C≥(b+c)/4. Independently restrict each of ρ,z_1,z_2 to [1/12,1/6], and each φ to [π/6,π/3]. Their probabilities are at least 5/576 and 1/9, respectively. Then t∈[1/2,3/4], a/C∈[1/9,1/3], p,q≤8 C/3, p+q≥8 C/9, and G₂>1/10. These imply N/C²≥8/9, Δ_M/C²<36 and sqrt(Δ_E/Δ_M)>1/7, so F_M>1/7938. Since E G₂≤1 this gives

    r > (9/256)(5/576)(1/9)(1/10)(1/7938) > 10^−10.

Thus the named localized magnitude is strictly bracketed by R₂(1+2·10^−10)/81 and R₂(1+sqrt 2)/81. The lower margin is deliberately conservative; no numerical quadrature was used in this bracket. The exact algebra, probabilities and hypergeometric parameters are checked by check_rank11_named_mixed_reduction.py. At the previously specified finite width δ/A≤10^-610 the omitted-prefix error is still <10^-12; none of the exact integral identities asserts equality to the finite-width amplitude.
