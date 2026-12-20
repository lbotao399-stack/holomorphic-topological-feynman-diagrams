# Global Stokes reduction for the six-loop graph with a surviving elliptic azimuth

Core: the five-rim wheel with edge 51 subdivided as 5–6–1, ordered

    01,02,03,04,05,12,23,34,45,56,61.

Attach the single ear on axis 03 as in the actual original graph of hepp_w5_angular_coalescence.md. This yields a complete global reduction to four possibly nonzero singleton faces: two all-integer W4 terms and two terms forming one W5 finite difference. The [harmonic wheel theorem](hepp_wheel_harmonic_zeta_arithmetic.md) classifies the arithmetic of the two W5 terms. This note treats the Stokes reduction and the separately evaluated W4 terms. Source is arbitrary balanced, with the ordinary current word extendable as in the general ear theorem.

After exact ear transfer apply the smooth decaying Gaussian primitive omitting the ear axis coordinate e*=03. By first-block degree/tightness and cut-fiber reflection, any genuine two-block boundary S must be a connected tight subset avoiding 03, of even cycle rank. In a tight restriction with more than one edge the edge set is induced (otherwise the Laman inequality for the same vertices would fail if an omitted original edge were restored). The complete even positive-rank proper tight restrictions use vertex sets (0,1,2,3), (0,2,3,4), (0,3,4,5), and (0,1,2,3,4,5). They all contain 03. Thus necessarily S={f} is one of the other ten individual edges; no higher-codimension correction is needed since the global primitive extends smoothly. The companion script enumerates all tight restrictions independently. The Gaussian integral on the collapsed one-edge cut contributes a positive common normalization that cancels the corresponding Gaussian normalization.

For each singleton f, contract it and add its endpoint holomorphic injections. The surviving ambient primitive carries no other real marked factor (there was just one ear). With gauge x_03=1, its real exterior part has four real slots, a fixed axial column and two Wick covariances. Its holomorphic part has five current slots. As a scalar weight it is therefore U^(-17/2) times a polynomial after compensation of any diagonal (none occurs among distinct real slots here), with sqrt(x_03) from the primitive and no other square-root times. Equivalently, after fixing axial gauge and enforcing homogeneity, only the axial Schwinger index is half-integer. The exact graph-wide factor is the common ear beta π/2 times the uniform ear-path source average. These conclusions are stable under any ordinary current word, with the appropriate integer change in pole order.

The ten singleton faces separate as follows:

| Contracted links | Residual shapes after SP | Exact arithmetic presently implied |
|---|---|---|
| 01,02,04,05 | series-parallel | identically zero, shared real/hol parallel ratio |
| 23,34 | W4 with all integer indices | each confined to π³ and π⁵ times rational source polynomial |
| 12,45 | W4 with two adjacent half-index spokes | identically zero, shared real/hol parallel ratio |
| 56,61 | W5 with only half-index axis 03 | genuine four-terminal family, no complete evaluation |

Series merges add exponents; a parallel merge subtracts q=17/2 (or the integer-shifted q) after summing. A beta contributes π precisely when both of its two arguments are half-integers. The companion replay verifies all resulting wheel structures, parity types, adjacency of the two half-spokes, and SP pi counts. All necessary monomial integrability reductions are on the original faces: their smooth compactified forms give absolute integrability; combining identical monomials then implies the surviving members are separately convergent in a positive Hepp atlas. The two all-integer W4 arithmetic classes follow from the earlier pinned beta and three-terminal formulas.

The two W5 terms have the same inherited ordered quotient graph, the same remaining edge orientation (the surviving cross half becomes 5→1) and opposite outward signs. Indeed, in the chart x_03=1 the split halves are consecutive coordinates; contracting either one changes the omitted-coordinate boundary sign by one transposition. After contracting 56, the source λ_6 joins vertex 5; after contracting 61 it joins vertex 1. Thus the two full contributions are a finite difference of a single W5 boundary kernel in these two source shifts, with the same convex average for the ear source and a common overall chart sign. No cancellation of this difference for arbitrary endpoint sources is claimed. These and the mixed W4 faces are concrete prerequisites to identifying the fully integrated number.


## Six pointwise null faces

The four spoke contractions f=01,02,04,05 and two rim contractions f=12,45 each introduce a parallel pair {i,j} not containing the primitive axis 03. Choose the signed i−j two-cycle as one cycle row. Its real one-form and its holomorphic one-form in that row are, respectively, the real and holomorphic common voltage drops times d log(t_i/t_j), because the parallel ends coincide. The fixed real primitive column c_03 is zero in the parallel row, hence the contraction cannot supply or remove that row, and the real form still contains the same d log ratio as the holomorphic determinant. Their wedge is identically zero before any time integration. This is an exact pointwise identity, also with arbitrary ordinary current words multiplying the holomorphic part. The six zero terms are not being discarded by any speculative parity or numerical argument. A separate grounded-covariance computation checks zero at three rational sources for all six null faces and verifies nonzero values in the other four charts; a full packed signed Wick expansion gave zero surviving monomials in the representative spoke face 01.

## Absolute orientation in the printed original chart

Use chart x_03=1 on the eleven-edge transferred core; its omitted core edge index 2 is even, hence this chart carries the same projective sign as the original edge-01 chart. Let Q_f denote the quotient primitive in retained ascending coordinate order, **including** the positive ear factor π/2 and the uniform effective ear-source average, but not the outward boundary sign. For f=23,34,56,61 the outward signs in the core chart are +,−,−,+ respectively (the positions among nongauge core links are 5,6,8,9). The overall transfer from the printed original graph to the primitive surface sum contributes −λ₇: with t=x/q_f, s=x/(1−q_f), r=t_07/s, the real local row is −D dq_f/[q_f(1−q_f)], the holomorphic local row has +s λ₇ dr, and moving dq_f past five retained holomorphic columns reverses the sign again. The ordered old time map (x,q_f,r)↦(t,t_07,t_73) has negative Jacobian. Using the original positive-domain density with absolute transport Jacobian therefore leaves −λ₇. The decaying ambient primitive contributes no further sign: the cut rank is six, and its fixed-coordinate factor −1/2 replaces one of the five derivative factors −1/2 identically. The original signed scalar graph is consequently

    −λ₇ (Q_23 − Q_34 − Q_56 + Q_61).

A fresh exact pre-integration ear-only check compares the actual old 13-edge Wick expectation with the retained eleven-edge Wick expectation with the axial real mark, at two nonzero rational series fractions and fixed positive core times. They are ±1781484735241455766044410945/2169627603335029793747532759790581, confirming the minus sign before applying any boundary reasoning. See hepp_w5_ear_orientation_global.py. The exact generic-point replay for all ten faces is hepp_w5_boundary_face_sample_exact.py. The global W5 finite difference remains unevaluated.


## Exact W4 boundary-to-original-current transfer

For f=23 or 34 the new parallel pair contains the primitive axis a. Put t_a=x/q_f,t_b=x/(1−q_f), where x is their effective retained spoke. Choose local last cycle row a−b. Its holomorphic one-form is −x Y_axis dq_f/[q_f(1−q_f)] with Y_axis the ordinary retained link current. The real primitive already has the fixed column c_a, so modulo dq_f it fills that one local row and leaves the ordinary four-loop real wedge. The other four holomorphic slots become the ordinary four-loop wedge. Combining sqrt(t_a), U_Q=(t_a+t_b)U_W4-division, and the local holomorphic factor leaves exactly sqrt(1−q_f) times the original marked four-loop density. In both ordered charts the full form transport supplies the displayed local minus, independently checked at two original positive time points in hepp_w5_global_QW4_transfer.py. The fraction integral is ∫₀¹ sqrt(1−q_f)dq_f=2/3; the ear beta π/2 therefore leaves −π/3.

Let K₃(λ; e) denote case 3 (rim-subdivided W4) in the original four-loop table with one ordinary directed canonical edge e (zero-based). At the asymmetric source of the elliptic angular proof this gives

    Q_23 = −(π/3) integral_0^1 K₃((1,2,0,1+p,−2,−2−p); 7) dp,
    Q_34 = −(π/3) integral_0^1 K₃((1,2,0,0,−1+p,−2−p); 8) dp.

Both native quotient-to-canonical edge permutations have 27 inversions and reverse the chosen retained mark, so those two minus signs cancel. This is independent of the final W5 finite difference. The source averages are of degree at most five and finite rational polynomial integration; the direct bulk reduced-weight calculations give independent checks.


## Completed exact W4 face integrals at the asymmetric physical source

The direct rational quotient computation hepp_w5_global_easy_w4_face.py, pinned to a2a2f09724735498075b8050a9ec0b02d33f87c7, now completed both all-integer wheel faces, using the signs in their inherited quotient order before the outward boundary sign:

    Q_23 = (14119579/4082400) π³ − (2453551/7257600) π⁵,
    Q_34 = −(1243/583200) π³ + (407/1036800) π⁵.

The first used 1,779,436 collected covariance/current monomials and 66,115 surviving scalar orbits; the second 1,272,076 monomials and 59,279 surviving orbits. Both exited 0. The original signed contribution of the completed faces (including the six exact pointwise zeros) at λ₇=1 is therefore

    −(353207/102060) π³ + (2047/6048) π⁵.

The only outstanding part of the original full graph is the W5 finite difference Q_56−Q_61. Its individual scalar masters are now proved structurally reducible by the closed cut-chain triangle recursion, but a high-precision weighted evaluation of that remaining difference is not claimed.

The support, ear transfer, face orientations, and both W4 coefficient pairs were cold checked independently. Put `../cores` on `PYTHONPATH`; run the [W4 evaluator](hepp_w5_global_easy_w4_face.py) with arguments `6` and `7` for the two faces.

