# Exactly one signed diagonal zero on [8, infinity)

For the actual A7 fixed-source signed conditional diagonal slice (S(w,w)), there is exactly one zero on [8, infinity); it is a simple upward zero in (800,825). There is separately a simple downward zero at the analytically continued origin, and at least one negative sign-changing zero between the previously certified logarithmic node and 0. This does not determine the sign globally on (0,8), nor does it determine the full subsequent integral J(0).

The exact signed derivative numerator constructed in the earlier order-76 coefficient proof remains strictly positive for every y≥0 jointly for ε∈[0,1/8]. All 77 y coefficients pass the same exact midpoint-Taylor rational guard on each of the four intervals [j/40,(j+1)/40] for j=0,1,2,3, and the final interval [1/10,1/8]. The compact derivative representation therefore gives E'(ε)<0 throughout this interval. For finite w≥8, ε=1/w, so the actual normalized w^(7/2) S(w,w) is strictly increasing. Combined with exact opposite physical signs at 800 and 825, this proves the already enclosed simple upward zero is the only zero on [8,∞); S is strictly negative from 8 to 800 and strictly positive for w≥825. It does not assert the unscaled S is monotone on that domain.

The wider coefficientwise test fails at ε=1/6 at least one coefficient, so it cannot by itself justify w≥6. This does not prove a sign change of the actual derivative. The complement (0,8) is not fully signed. No claim about total J(0).

Replay uses the same authenticated AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS < PRIVATE_STREAM and exact raw 325-channel interpolation and four holdouts as the earlier derivative certificate.

## Sign proof and exact coefficient construction

On the positive diagonal, use s=1/w and y=T/w. The established shape rescaling is S(w,w)=w^(−7/2) E(s) with
 E(s)=C ∫_0^∞ sqrt(y) F6(s,y,1,1)/[Ψ(s,y,1,1)^(39/2) L(s,y,1,1)^15 Q(s,y,1,1)^12] dy,
where C<0 is the physical signed constant. All factors in the denominator are positive for y≥0 and s in the stated real interval. The compact Jacobi formula justifies differentiation under the integral, since on this compact parameter interval all compactified denominator forms are uniformly positive and numerator and derivative are polynomial or bounded analytic factors. Under the same homogeneous normalization the derivative keeps the fixed integrable endpoint weight.

After clearing each of Ψ,L,Q of its rational scalar denominator by a positive integer, and replacing F6 by the positive integer-cleared R, form the exact common derivative numerator
 N = 2 R_s Ψ L Q − R(39 Ψ_s L Q + 30 Ψ L_s Q + 24 Ψ L Q_s).
The derivative E'(s) is a fixed negative constant times the integral of sqrt(y) N /(Ψ^(41/2) L^16 Q^13). Clearing the constants in the displayed way cannot affect this sign. The exact checker proves that all 77 y coefficients of N, from degree 0 through degree 76, are strictly positive uniformly for s∈[0,1/8]. Thus N(y,s)>0 pointwise for all y≥0, and the complete derivative integral has E'(s)<0. An additional padded coefficient for degree 77 is identically zero, not merely numerically small; the total degree bound follows directly from F6 degree≤72, Ψ and Q degree≤2, L degree≤1, and one derivative in s. No interval enclosure of a cancellation-prone signed derivative integral is needed because its combined numerator is positive after exact symbolic summation.

For reproducibility, the checker reconstructs R as follows. The affine/circuit source and private layers are authenticated. The seven radial Taylor coefficients of the raw denominator-cleared numerator N_raw are homogeneous degree 24 in the four projective active coordinates before restriction; on (s,y,1,1) they have total degree at most 24. Reconstruct using all 325 triangular integer samples 0≤i,j, i+j≤24 with exact mixed Newton differences; a common positive 24! makes every interpolation coefficient integral. Verify all seven channels at four independent off-grid points (25,0),(1,24),(7,19),(0,25). Convolve with the exact padded binomial polynomials of Ψ's input determinant powers, using the existing alpha −3/2 and beta −7 convention for the two graph determinants, to form the final degree-72 polynomial R. The temporary tensor contraction is separable in the four active coordinates and exactly sums the same U0 monomials; there is no new raw graph evaluation grid. All transforms introduce only common positive constants, independent of y and s.

For each coefficient p_i(s) of N, compute its exact Taylor coefficients c_{i,k} at the rational interval midpoint. The checker proves
 c_{i,0} > Σ_{k≥1} |c_{i,k}| r^k,
with r the rational half-width. This is an exact Fraction inequality. It guarantees positivity throughout the interval without extrapolating endpoint signs. All coefficients are kept private; the script prints only PASS summaries.

The compact real-factor positivity survives at s=0; the positive active widths after normalization and the existing affine circuit formulas put all three compact factors strictly above zero at both compact endpoints. At the unique zero w0 the ordinary derivative is -w0^(-11/2) E'(1/w0)>0. Both endpoint signs were checked with 2048 rational Bernstein panels in the complete signed compact fiber; w=800 is negative and w=825 is positive. No unscaled monotonicity is asserted.

## Origin

The physical analytic diagonal formula has an explicit factor w, and its continuation is holomorphic on Re w>w_* where w_* = -4011009003/12040039010. Thus S(w,w)/w extends holomorphically at 0. Evaluating the original signed compact fiber at w=0 after removing that factor uses the active homogeneous vector (1,T,0,0), not a numerical limit of positive-w samples. The tree factor is evaluated as its polynomial sum of weighted monomials before setting two entries to zero, so no 0/0 representation is used. The 32 exact compact dyadic panel enclosure shows its normalized stripped integral lies in [2^(-80),2^(-75)]. The physical fixed multiplier C is negative, so the slope of the diagonal S at 0 is strictly negative. Therefore 0 is a simple downward zero; S(w,w)<0 for sufficiently small positive w, and S(w,w)>0 for sufficiently small negative w. Combining only with the previously proved S(w,w)→−∞ as w decreases to w_* gives at least one negative sign-changing zero in (w_*,0), not uniqueness and not a sign for total J(0).

Replay: AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS 0 < PRIVATE_STREAM. Same exact basis and dyadic quadrature proofs as positive real signs.

## Cold replays

Run the derivative script with AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS and the authenticated stream on standard input. Run the sign script with the same inputs and appended point 800 or 825, and the origin script with appended point 0. Signed source/pin tables are not included here. The independent replay reproduced all four exact passes; the earlier first-node log coefficient supplies the negative-side sign at the other end without using extrapolation from positive widths.
