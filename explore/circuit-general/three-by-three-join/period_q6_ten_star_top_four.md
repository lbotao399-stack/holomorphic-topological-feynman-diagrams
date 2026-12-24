# The first four homogeneous weights of the actual q6 ten-star graph

Use the strict even family with q=6 and N=10: every leaf has position triple (1,1,5), the two moving-hub edges have unit power, and the fixed anchor-anchor edge is absent. Total position power is 72=q(N+2); proper induced subsets pass the strict cut criterion. The exact centered plane sweep kept transcendental degree at least 17, which by [the fixed-offset filtration theorem](period_fixed_offset_all_star_envelope.md) suffices for weights 18–21. This is an explicit scalar graph, not a circuit of universal kernels.

The complete homogeneous components in that range, denoting B(m,P) as in the diagonal universal theorem, are:
```
W21:  − A10[1]/3628800.
W20:  +(1066259544628813/440646128895248640000) B(10,1).
W19:  −(57191683088433198902173/1355400053328244961157120000) A8[I2]
      +(105047897768956067522173/18297900719931306975621120000) M9[1].
W18:  +(1110113668392660891874902096880417513/3495081844513812178059104560361472000000) W8
      +(79589964345010201297575077116620291361/271567859318723206235192424340086374400000) B(8,I2).
```
Here W8=A8[Y], and A10, A8 and M9 use d²z/π and the same-pole/mixed kernels. The coefficient of W21 separately matches the general local highest-ray formula. The W20 ordinary terms vanish exactly and its diagonal coefficient separately matches the fast next-ray extraction. At weight 19 the diagonal universal is absent. At weight 18 the only possible invariant diagonal term is the displayed B(8,I2), and all even-weight ordinary terms are decomposable by the fixed-letter single-valued theorem. Thus any weight-18 primitive part is precisely that nonzero multiple of the B(8,I2) primitive component. This is a realized coefficient, not in itself a claim that B(8,I2) is primitive.

The full exact plane replay for these four weights is period_q6_ten_star_top_four_plane_replay.py. The compact period_q6_ten_star_top_four_harmonic_replay.py independently converts the 20 filtered ordinary cells into the two high ordinary sectors and the single W8 term. A diagonal coefficient printed in the same replay for B(8,1) is below weight 18; it may be only a partially accumulated term and is not used here. No complete lower scalar evaluation is asserted.

A separate cold run reproduced all 20 high ordinary cells and both relevant diagonal coefficients, then independently reduced the ordinary cells in harmonic coordinates. These four formulas are exact irrespective of any inference about numerical independence. The table's partially accumulated W16 entry is outside scope.
