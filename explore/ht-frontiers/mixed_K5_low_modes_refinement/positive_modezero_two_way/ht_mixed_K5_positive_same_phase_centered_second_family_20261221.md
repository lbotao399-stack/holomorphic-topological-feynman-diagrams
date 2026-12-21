# Universal centered second coefficient for the positive three-anchor family

This follows the exact phase-matched analytic family in
ht_mixed_K5_positive_same_phase_centered_tail_family_20261221.md.
Take its balanced site weights W_d, with d_i>1/2, and signed
Poisson transfer exponents using only the same three ideal anchors.
The canonical fixed K5 label fits; other choices are exact positive
integral models, not claimed physical neighboring Schwinger labels.
Use ν>-1 and matching fixed edge exponents with κ=K+(ν+1)/2.
These are algebraically the continuous spectral reindex of the
matching ν=0 decay factors, since the additional weight is
(n w²)^(ν/2); no new signed angular identity is claimed.

Write the two effective Poisson exponent rows for the x,y transfers
*after* merging their site densities as e_x,e_y. They are the original
row (d_i,d_i,1) plus the fixed transfer exponents. The factors measured
at the root u are positive ratios, so the collision root measure is
still W_xW_yW_u dA. Set Dtot=d_x+d_y+d_u>3/2. With expectation
under the normalized exact collision-root weight, define

    A2 = 1/6 − sum(e_x)/4 + E|g_x|²/4;
    B2 = 1/6 − sum(e_y)/4 + E|g_y|²/4 + E(g_x·g_y)/4,

where g_i is the root tangent gradient of the corresponding
Poisson log product. These are finite exact collision moments.
Then if c_0 is the exact leading coefficient already given,
the complete tail satisfies

    κ^5 R_K = c_0 [1 + (2 A2 + (16/7) B2 − 27/28)/κ²]
                 + O(κ^(-4)).

Proof scope: all expansions are under the same global analytic-even
and integrable remainder argument as the canonical shifted proof.
For each finite exponent row, the complex normal-radius constants may
depend on its exponents, but the bounded relative Poisson ratio on the
small disc and real ideal domination still follow. No finite-K error
estimate or arbitrary source-word inference results.

## Physical collision moments

For equatorial anchors (0,3) opposite and the third perpendicular,
the exact dot identity for their Poisson log gradients is
1−4(1−anchor_i·anchor_j)P_iP_j (with diagonal one).
The collision profile is the positive star (Dtot,Dtot,3).
Use the gamma recurrence on the known exact positive three-anchor
star, increasing both involved powers by one. For opposite
anchors the denominator power of 2 gains two; for the perpendicular
pair it gains one. The exact ratios are

    E[P0 P3]=(Dtot+1)(Dtot−3/2)/(4 Dtot²),
    E[P0 P5]=E[P3 P5]=(Dtot+1)/(4 Dtot).

For example the numerator recurrence always gives Dtot+1 times
(half original total exponent minus the unchanged exponent);
the two changed Gamma denominators give their original powers
as factors. Thus the 3×3 gradient moment matrix is explicit and
E|g_x|², E|g_y|², E(g_x·g_y) are just its contractions with e_x,e_y.
For Dtot=3 the ratios (1/6, 1/3) have an independent elementary
Fermi verification: use the signed profiles of the canonical
K^-7 proof but replace the collision transverse c^3 by c^2.
Then the exact cosine integrals are A2=π/2, A4=3π/8, A6=5π/16.
The opposite numerator is π²/16 and the perpendicular numerator
π²/8, both against common π²·3/8 carrier (verify by pairing ψ
reflection for P0P5). This agrees with the star recurrence.

## Universal coefficient reduction

Use the canonical curvature/ellipse derivation but center κ exactly.
The linear shift contribution T²/8 no longer appears: all
remaining order-two channels are as follows. Area/grid plus site
rotation average yields

    A2 · A² + B2 · B²,

after averaging X·Y=B²/2 on its ellipse. Here the area term is
(A²+B²)/6, the Poisson Hess traces are −sum(e_i), and simultaneous
rotation and reflection kills the antisymmetric cross gradient
component. The angular sinhc contributes

    −a(L−B)/6 + B²/12 − L²/24,

and distance curvature contributes −η(1+1/T), just as in the exact
canonical derivation. These are all even-order contributions; no
unpaired sign approximation is used.

Define ρ=B/L, P(q)=(1−q²)(1+6q²+q^4), q²=1−2ρ, and the
canonical ellipse functions A_bar(ρ), E(ρ) from the K^-7 note.
After exact radial integration and t=2a/(L+2a), the compact
factors multiplying sqrt[t(1−q²(1−t))] are

    30 A2 P A_bar(ρ)(1−t)^5,
    30 P[(B2+1/12)ρ²−1/24](1−t)^5,
    −(5/2)P(1−ρ) t (1−t)^4,
    −240 P E(ρ)(1−t)^6.

Every exact rational denominator in A_bar or E cancels with P.
The finite cosine triangular calculation from the exact leading
coefficient checks the three independent coefficients of A2, B2
and the constant, respectively 4/15, 32/105 and −9/70, with every
π² term cancelling. Divide the compact correction by the leading
compact integral 2/15. This gives the relative centered coefficient
2A2+(16/7)B2−27/28 displayed above.

For the canonical exponent rows this reproduces c_2/c_0=−257/196.
For d_x=d_y=d_u=1 and no transfer, both rows are (1,1,1); the
three relevant dot contractions all equal 1, so A2=−1/3 and
B2=−1/12. The relative correction is −51/28. With N=128sqrt(π),
the independently checked noncanonical example is therefore

    κ^5 R_K = (3/40)π^(3/2) − (153/1120)π^(3/2)/κ² + O(κ^(-4)).

Exact replay:
 python3 ht_mixed_K5_positive_same_phase_centered_second_family_20261221.py
SHA 9d7ed414635ee84e9f639509d15d88e8bba219593a8e990ecf04e59ccb0a0e56.
It pins the elementary finite Fourier helper, verifies the rational
collision-gradient reduction and all boundary-independent universal
compact coefficients. No numerical endpoint or signed physical
interpretation beyond the canonical label is inferred.
