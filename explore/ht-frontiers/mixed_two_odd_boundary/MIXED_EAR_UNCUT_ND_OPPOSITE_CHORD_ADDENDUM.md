# Ungated opposite-chord ND: same absolute comparison and same physical band

This addendum extends MIXED_EAR_UNCUT_ND_LOW_RATIO_COMPARISON.md from the four equal-chord labels to the remaining four opposite-chord core labels with ND ears and NND exterior. Nothing changes in the observable: same two odd unfolded profiles, same passive ear source, B=2^128 A, no conductance gate, old0 positive support in [A/4,A/3], even nontrivial old1 bump in A/24576≤|x1|≤A/16384. In particular 2^-13≤w=|x1/x0|≤2^-12. With fixed ND/NND, the sign of every actual core label is its character ab times the common active orientation. Exterior reversal gives four additional opposite-chord signs (and reverses the already established equal-chord signs).

## Actual mixed image and the misplaced-Wick issue

The exact core expansion in the common old-star gauge is F=abE+(a+b)P+g(a−b)R. When a=−b the only competitor is R, not P. In the representative R=C101 the reflected star chords are {12,23}; switching **passive old2** gives native lone reflected 02. Relabeling (old0,old2,old1,old3) to (native0,native1,native2,native3) preserves the exposed coordinates and places Wick on **old0**. This is precisely the independently audited opposite-chord chart of NN_RANK5_OPPOSITE_CHORD_NEGATIVE_PIN.md. The two odd markers are old0 and ear s, so the passive coordinate switch leaves both marker values unchanged. It also leaves the ND back-image difference unchanged. Only a common orientation of R may depend on the chart; the estimate below is absolute. The mixed shape law and its positive inherited cap are the same K law as in the equal-chord result, with the same exact 4/5 removal of the sourced split factor. No orientation hypothesis about R is needed.

Write native standardized Gaussian variances α=1+t²R_nat, P_var=1+(2−t)²R_nat, covariance d=α−2tR_nat, ordinary conductance scale G=α/(8R_nat), l=1−t and c=d/α. At physical ratio w the two folded endpoint precisions divided by G are
  A_±(w)=a+w²±2cw,          a=P_var/α≥1.
Because the Wick site is old0, its radial factor is now 1−λv, not 1−λw²v, where v is the scale variable and λ=l/G. The key exact identity
  P_var−α=4lR_nat       implies       λ=2(a−1).
The old0 placement does change the *signed* coefficient—one cannot recycle the equal-chord pin argument that Wick enters only at order w⁴—but it does not degrade the following absolute comparison.

## Exact joint bound including both adverse Wick signs

For the linear limiting odd ear marker, the two folded ND differences are intervals in the covariance precision and in the ear length squared. Using the exact mean-value integral on each interval, their product contributes 16 c r v² w² and a normalized two-interval average of exp(−vD). Here D is the interpolated total dimensionless precision, r is the ear conductance ratio, and
  D ≥ a−2w+r(1−2w)
    = (1−2w)(1+r)+(a−1).
All intervals have their actual signs; this lower bound is only used in the absolute comparison. The scale integral with Wick is exactly Γ(5/2) times
  D^(−5/2) [1−(5/2)λ/D]
  = D^(−5/2) [1−5(a−1)/D].
Let B0=(1−2w)(1+r)>0 and D=B0(1+z), z≥0. Since 0≤a−1≤D−B0, the normalized absolute bracket is bounded by max(1,|1−4z|/(1+z)). Consequently
  |D^(−5/2)[1−5(a−1)/D]| ≤ B0^(−5/2).
For the second branch this uses exactly the same elementary inequality |1−4z|≤(1+z)^(7/2); at z≥1/4 its normalized adverse branch reaches its maximum at z=3/4, strictly below one. Thus the uncut R comparison has **identical** positive radial and shape envelope to the already replayed P bound:
  |R_lin(w)| ≤ (4/5)(6144/(9009π)) J_abs (1−2w)^(−5/2) w²/|x0|,
with J_abs<1/100 from MIXED_EAR_UNCUT_ND_NATIVE_PIN_FAST_REPLAY.js. The same exact active lower gives |E_lin|−2|R_lin|>2^-41/|x0| on the prescribed band. This establishes dominance rather than cancellation and does not need a signed native R average.

For the bounded actual ear marker, the pure-phase perturbation is controlled in exactly the same way as for P: A_±≥a−2w≥1−2w, and λ/A_±=2(a−1)/A_±≤2. Thus the absolute Gamma moments for 1+λv obey the same bounds, and K_native√R_nat/α is still integrable under the previously proved shape cap. The moment correction |1−M1| is estimated ray by ray; the passive relabel leaves its physical old0/old1 bounds unchanged. Hence the joint active plus twice-mixed perturbation at B=2^128 A is <2^-47/|x0|. Both opposite-chord signs remain strict as claimed. Combining with the equal-chord result yields all eight physical ND/NND core labels on this small-ratio band, but does not assert an all-width ND theorem or a sign for other ear choices in opposite-chord families.
