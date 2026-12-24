# An ordinary physical negative-phase fold on the mixed-sign fixed-q arc

Use the corrected normalized source F_s(ξ) and G(ξ)=exp(−ξ)F_s(ξ). Set z=1/b, q=162/215, t=q/(1+z−q), H(z,s)=(1+z)^5 G(−s); this is the same physical source and coordinate chart as the exact fixed-q arc. The entire rectangle z∈[79713/100000,39857/50000], s∈[158/25,319/50] belongs to the physical domain. It contains exactly one solution of H=H_s=0, in its interior, with H_ss>0 and H_z<0. The actual source there has multiplicity two, and increasing z at fixed q locally produces two simple negative-phase roots. No assertion about other phase points or global fold identity is made.

The exact finite rectangular signs have the following strict displayed lower margins, only for orientation (the replay uses rational coefficient comparisons):
- H_ss>0 throughout, margin greater than 0.4939.
- −H_z>0 throughout, margin greater than 1083.
- −H_s>0 on s=158/25, margin greater than 0.00875.
- H_s>0 on s=319/50, margin greater than 0.01319.
- H>0 on z=79713/100000, margin greater than 0.00590.
- −H>0 at z=39857/50000, s=127/20, margin greater than 0.00516.

All margins are in the positive common normalization dividing by the zeroth complete elliptic master K(q). Strict convexity and opposite edge slopes give exactly one interior minimum for each z. Its value is strictly decreasing because its derivative is H_z, and the two pin-face signs force exactly one zero. The nonzero derivatives give the ordinary fold and prove the local two-root orientation by the real-analytic implicit function theorem or Taylor expansion.

## Replay

Expand the corrected angular source finite rows U_j in x and z after k=q/(1+z) and multiplying by (1+z)^5. The resulting z-degree is at most eight, while each row is polynomial in x. Reflect the normalized source using the finite binomial transform, so the Taylor derivatives are rows of H, not those of F_s. Each arcsine moment is reduced exactly to K and E using the integration-by-parts recurrence. Compute a rigorous interval for E/K by its positive summable elliptic series. For each chart apply two exact common-degree Bernstein transformations, one in each real variable, to the first 72 phase Taylor terms; for H_z differentiate the rational z-polynomial first. Evaluate the resulting linear intervals in E/K.

The remainder is bounded using the original angular formula: a term of j≤3 differentiations of the finite source numerator contributes at most its monomial absolute coefficient norm times (n+1)^3 to the n-th reflected phase derivative, since x and v lie in [0,1] and |1−xv|≤1. The same bound applies to the z-differentiated polynomial numerator with its new coefficient norm. The inverse tilt factor is less than 10 because (1−q)^3>1/100. For up to two extra phase derivatives use (n+3)^3. On |s|≤7, successive tail majorants after n=72 have ratio less than 1/2; hence the exact replay subtracts or adds twice their first omitted term. No approximation to the fold location is part of the proof.

Cold command: `python explore/ht-frontiers/four_terminal_discriminant_wall/verify_mixed_sign_fixed_q_ordinary_fold.py` (SymPy only, no external data). Author replay EXIT0. The fold rectangle is independent of any other negative-phase zero, and no bound on the number of additional folds outside this rectangle is claimed.
