# Anchor-transition decision and exact k=2 narrow boundary layer

Scope: corrected Gaussian averaged rank-five DD/NN projective ratio for fixed-k signed finite annular mixtures, normalized by TV and first weight orientation. Here s=L² in fixed units and U_j=Σ(w_i/x_i)(x_i^−2)^j. This note separates a validated conditional branch decision from what can fail as an anchor moment approaches zero. It makes no minimax claim for reconstruction.

## A single robust branch test on fixed-floor strata

For a specified union of allowed r in {0,…,k−1}, assume U_0=…=U_(r−1)=0 and |U_r|≥u_*(r)>0 on the r-th stratum. Let λ_0=(1,0) and λ_r=(a_r,d_(r−1)) for r≥1, in NN/DD coordinates. The exact narrow signatures span distinct projective lines: for r≥1 their slope is η_r=d_(r−1)/a_r, the strictly distinct signatures in the narrow Prony theorem, while λ_0 has slope zero. Let γ be the minimum projective angular separation between two allowed signature lines (measured as the acute angle between real lines), and m_*=min_r u_*(r)||λ_r||>0. If only one stratum is allowed no decision is needed.

Uniform annular Watson bounds give, after stripping the common C_N L s^r,
  V_r(s)=U_r λ_r+E_r(s),   ||E_r(s)||≤C s
on a fixed sufficiently narrow interval, with C depending only on the model bounds and fixed k, not on the profile. The statement includes r=0, where DD in these units is O(s). Choose one width with C s≤(m_*/2) sin(γ/4). Then ||V_r||≥m_*/2 and the sine of its angle to λ_r is at most 2Cs/m_*≤sin(γ/4). A measured projective line with angular error at most γ/8 is within 3γ/8 of the correct line, and farther from every other signature. Nearest-angle classification therefore recovers the exact r in one positive-width reading, regardless of signs of U_r or total signed mass. With sine-distance tolerance ε, require ε≤sin(γ/8), which is equivalent in this range. Once r is known, the previous conditional reconstruction can be run with its corresponding floor. This test is conditional on a supplied positive anchor floor on every allowed stratum, not merely on node separation.

## Explicit balanced-leading-moment transition at fixed node separation

Fix x_1=1,x_2=2 and weights
  w_1(h)=(1+2h)/3,   w_2(h)=(−2+2h)/3.
For |h| sufficiently small these have TV=1, fixed positive first sign, separated supports, a uniform nonzero weight floor, and exactly one sign change. Their leading inverse moments are U_0(h)=h, U_1(h)=(1+3h)/4. At h=0 the anchor is r=1 with signature η_1=32/13; at every h≠0 it is r=0 with signature 0. This transition involves no collision of locations and no small atomic weight.

In common units C_N L, the two amplitude components satisfy uniformly near h=s=0
  A_h(s)=h+(3/88)s+O(|h|s+s²),
  B_h(s)=(12/143)s+O(|h|s+s²).
Here the analytic Laplace density near the narrow end supplies the finite Watson estimate, and h enters linearly through the weights. Thus at s=|h|t for fixed t>0,
  [A_h(s):B_h(s)] → [sgn(h)+(3/88)t : (12/143)t]
on the corresponding sides of h=0. This is an exact two-scale projective limit; at t=88/3 on the negative branch the limiting line is vertical, not a removable 0/0.

For h<0, in sufficiently narrow s the NN reduced component has derivative ∂_s A_h=3/88+O(|h|+s)>0, by the differentiated Watson expansion. It crosses zero once at s_h∼(88/3)|h|. The DD reduced component B_h(s_h)>0, so the crossing is an actual simple ratio pole at L_h=sqrt(s_h). This alone rules out any real affine ratio chart uniform over both signs down to a profile-independent narrow window. On the h>0 side no such narrow pole is needed for failure: A_h≥h+c s and |B_h|≤C s for a fixed sufficiently small S with 0≤s≤S, so the ratios stay bounded in one ordinary affine chart, yet develop a boundary layer. Their first ordinary narrow coefficient is q_1(h)=d0 U_1(h)/h∼12/(143 h). At s_h^+=(88/3)h their real ratio tends to 16/13 while their virtual endpoint q_h(0) is exactly zero. For any polynomial p approximating q_h uniformly on [0,S] to a sufficiently small fixed absolute error, |p(s_h^+)−p(0)| is bounded below and ||p||_[0,S] is bounded above. Markov on this interval gives ||p′||≤2(deg p)²||p||/S, so necessarily deg p≥c sqrt(S/h). Small fixed projective error gives the same conclusion since q_h stays in a uniformly bounded affine chart and angle-to-coordinate conversion is uniform near it. Thus no degree or Gevrey coefficient bounds uniform across the mixed anchor transition follow from separation and weight floors alone; the anchored recovery theorem makes an essential conditioning assumption.

## No universally correct finite noisy branch decision without floors

At h=0 the two reduced amplitude components have norm ≥c s for all sufficiently small positive s. Their difference from the h-perturbed vector is O(|h|), uniformly, by linear dependence on weights and bounded reduced kernels. Therefore for any finite set of such sampled s_j with s_min>0 and |h|≤c′ s_min, their projective angular discrepancy from h=0 is at most C|h|/s_min. A nonzero h can be chosen small enough to fit any fixed positive measurement tolerance at every such width while changing the exact anchor order. This gives a concrete two-scale obstruction, not a lower on shape recovery within a conditioned branch.

In fact even an arbitrary deterministic adaptive procedure with finitely many positive-width readings on each transcript cannot guarantee exact branch labels for all these profiles under any fixed nonzero adversarial tolerance. Follow the exact h=0 transcript, which determines finitely many positive widths. At each such width the h=0 amplitude pair is nonzero: if NN vanishes the DD numerator is strictly nonzero by ordered one-change cancellation. Thus projective data there vary continuously in h. Choose one sufficiently small nonzero h after fixing the transcript so that every selected reading can still be reported exactly as on the h=0 transcript within the tolerance. The procedure sees the same readings and cannot correctly label both. This argument applies to arbitrary finite positive widths, and does not require ordinary ratio coordinates at a pole. It is consistent with noiseless exact finite recovery using other information, and makes no randomized or infinite-sampling assertion.

Finally, in the stronger topology of sup projective discrepancy on all sufficiently narrow positive widths, the parameter-to-data map itself is discontinuous at this transition: every fixed h≠0 has limit slope zero as s→0, while h=0 has limit slope 32/13, a fixed positive projective angle apart. The two-scale example distinguishes this topology from continuity at each fixed positive width.
