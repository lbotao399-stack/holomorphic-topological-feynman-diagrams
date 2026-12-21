# Nonradial local perturbations from an absolute physical two-order bound

This estimate does not use the signed radial tally. It takes the modulus of each of the two physical ordered-radius integrands before angular averaging and before the order labels are added. It does not take the absolute masses of optional diagrammatic/residue terms after *further decomposition* of a star determinant.

Fix the marker distance |p|=1. On the joint ball about either focus, write r=max of the radii about that focus and λ=min/r. Use the two previously certified caps R_0=33/250 and R_p=65/512; they are disjoint. Take r∈[a,R], where a=0 for either full ball. Both physical orders separately retain their own integration. At r=0 and angular coincidence disregard null sets. The normalized angular measures have mass one.

### Pointwise star bounds on real local radii

Use the old star identities (the exact Gaussian-rational local-star audit checked the same normalizations). For any real w≤R with real angular data, b=|w n−p| satisfies b≥1−R. Also P=1+w+b lies in [2,2+2R], since 1−w≤b≤1+w. Set b0=1−R, J≤1 (|z_n+z_p|/P), B≤2 (|Bn|), I=1/2, and H=1/(2b0). Write W=H+b0^{-2}, A=B(1+RI+R²W), D=RBW, g1=R²BH+B(1+R)I+4(1−1/(2+2R)), g2=RBH+4I and g3=BI. The 1−1/P factor in g1 uses the displayed positive real P range. These are pointwise norm bounds on the coefficients of S' and G', not angular averages.

Then the following positive constants bound the respective *scaled* star moduli:
   
  U = H²[g1(4+DB)+g2(4+AB)+g3(8+4A+4D)],
  V_0 = H[(4+DB)+Bg2+4g3],
  V_p = [(1+R)(4(1+R)+(A+RD)B)+R((g1+Rg2)B+4(1+R)g3)]/(2 b0^4).
   
Here U bounds |wU_actual| in both local charts, V_0 bounds |w²V_actual| at the origin, and V_p bounds |wV_actual| in the reflected marker chart. These follow by the existing determinant inequalities |det(Ln,Lp)|≤B, |det(Ln,LB)|,|det(Lp,LB)|≤4, |det(Le,LB)|≤8, and |det(Le,Ln)|,|det(Le,Lp)|≤4. The actual reflected U carries a sign which is immaterial for this modulus bound. All constants are exact rational at rational R.

After isolating r^(d−1)dr/32 with d=5 at the origin and 4 at the marker, the angular-normal ratio has modulus at most one (projection bounded by the length). Therefore the two *separate* absolute integrals are bounded by density r^(d−1) UV_c K_j(λ)dr dλ/32, respectively, with
   
  origin: K_1=1+λ, K_2=λ(1+λ);
  marker: K_1=λ(2+R+Rλ)(1+R), K_2=λ(2+R+Rλ)(1+Rλ).
   
The branchwise λ factors and external source factors are the actual ones in the original local certificate, with r bounded above by R only after taking moduli. No use is made of a signed cancellation, of the Taylor approximation, or of the signed radial pushforward.

### Polynomial envelopes and examples

For any measurable, possibly complex multiplier χ_j with absolute envelope

   |χ_j(r,λ,angles)| ≤ Σ_(k,m) c_jkm r^k λ^m,
   
where c_jkm≥0 and k,m are nonnegative integers, the absolute amplitude change on the chosen shell is at most the sum over j,k,m of the rational costs
   
   (UV_c/32)c_jkm (R^(d+k)−a^(d+k))/(d+k) · ∫_0^1 λ^m K_j(λ)dλ.
   
The λ integrals are elementary finite sums. One may partition support and use different constants on each subball/shell. Magnitudes can vary with all angles, independent local radii and the two order labels; the displayed envelope alone is sufficient. If the unprojected representation is complex, the theorem always bounds the amplitude change in absolute value and ensures a positive real part. A positive *real* result follows for reality-preserving choices (e.g. real functions of real radial data and real angular dot products, invariant under conjugation of the transverse complex coordinates); it is not asserted for an arbitrary multiplier that changes the reality involution.

The two full local balls combined have raw absolute cost <38017/40000000 for |χ|≤1. Thus even arbitrary angularly varying, branch-dependent changes of amplitude |χ|≤14/5 on these supports preserve Re I>0, with exact lower margin 58815133367816943707/2500000000000000000000000 against the corrected public L. More usefully, the raw weighted cost for r²λ² on these supports is <5189/10^9, so |χ|≤500 r²λ² preserves Re I>0 by the exact margin 225540133367816943707/2500000000000000000000000. Here r²λ² is the square of the smaller physical radius; for example χ=500 r²λ² P₂(n·m) is a genuine nonradial real angular modulation because |P₂|≤1. Multipliers may differ across order labels or supports. These conservative absolute bounds are distinct from the much larger *radial tally* budgets. They control additions to the multiplier 1; no sign of an individual angular mode, residue, or local branch is inferred.

Standalone exact replay: worldline_entry10_local_nonradial_envelope_check.cjs. It integrates only explicit polynomial envelopes in the exact rational arithmetic of the recorded normalization, not any new graph cubature.
