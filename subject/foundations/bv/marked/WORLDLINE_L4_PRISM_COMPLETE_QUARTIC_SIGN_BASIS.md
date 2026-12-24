# Prism: a complete five-dimensional sign basis, not a period evaluation

Use H=T=1, canonical prism, and the ordered unweighted exterior contact of the earlier projective proof. For any raw quartic let Alt be the unnormalized signed sum over the 12 graph automorphisms, with the sign of the canonical primitive-edge permutation and rebase to the original root. In the earlier labels (a,x,y,w,b), define

    f  = Alt[5 z_a³ z_y + z_a³ z_b − 8 z_a² z_y² + 4 z_a z_y³],
    h  = Alt[z_y² z_x (z_w−z_y)],
    g2 = Alt[z_y z_x² (z_w−z_y)],
    g3 = Alt[z_x³ (z_w−z_y)],
    f5 = Alt[z_a z_y (z_a−z_y)^2].

Exact signed-source rank is five. The first four directions vanish under either collapsed triangle, while f5 restricts to the nonzero Vandermonde-sum on the opposite triangle. The new fixed exact replays show

    Im Λ(f) < 0,   Im Λ(h) < 0,   Im Λ(g2) > 0,
    Im Λ(g3) > 0,  Im Λ(f5) < 0,

with zero real parts in the stated orientation. In particular the earlier bound 0<Λ(h)/Λ(f)<3/11 is consistent. All five signs are in the same normalization; raw unprojected source values are one twelfth of their respective Alt values. These are five independent sign constraints on a tensor, not a determination of five period values.

For g2 and g3 the projective coefficient signs are opposite to the sign of the contact because its prefactor is −iπ^(15/2)/2. The same boundary-safe monomial projective IBP orbit matrix used for h is regenerated independently in both fixed verifiers. After integrating away its zero-period columns, **−Q_g2** has 1,763 folded corrected coefficients with minimum 233 and total 666,855; **−Q_g3** has minimum 174 and total 588,390. All retained relation coefficients are integers, and the given correction ledgers are checked with integer arithmetic with no optimization step. The represented periods are strictly positive for −Q, giving the stated strictly positive imaginary contacts. The corresponding forest reconstructions and all prior a priori bounds are checked separately for each g source.

A useful exact projected relation, without integrating anything further, is

    Alt[z_x² (z_w−z_y)^2] = h − f/4 − 3 g2 + (11/12) g3.

Together these identities fix the signed conventions and show why a symmetry projection of another test is not automatically a sixth degree of freedom. Any closed period evaluation, or sign of a general mixed combination across this basis, still requires additional work.

The [full exact rank replay](worldline_l4_prism_full_signed_quartic_rank_replay.py) projects all 70 degree-four monomials and verifies dimension five, not just independence of these five tests. The new signs have a [direct AM–GM replay for g2](worldline_l4_prism_g2_direct_AMGM_replay.py) and [boundary-safe IBP replay for g3](worldline_l4_prism_g3_directed_IBP_replay.py). For the earlier signs see the [first/cone](WORLDLINE_L4_PRISM_SIGN_CONE.md), [h](WORLDLINE_L4_PRISM_SECOND_QUARTIC_IBP_SIGN.md), and [fifth](WORLDLINE_L4_PRISM_FIFTH_QUARTIC.md) certificates.

No independently weighted marks, graph/color prefactors, or whole-physical-action cancellations are included.

Independent shorter g2 certificate: the original −Q_g2 has 18,225 positive coefficients and only six negative coefficients, each −4; these occur at the exact same exponent vectors as the six negative coefficients of Q_f. The same disjoint midpoint partner set works, now with donor coefficients 14+14. Allocate 2+2 per deficit; the remaining positive coefficients sum to 2,997,000. Thus g2 needs **no IBP** for its standalone sign. The direct exact replay [direct g2 replay](worldline_l4_prism_g2_direct_AMGM_replay.py) independently reconstructs this simpler certificate, whereas g3 still uses the staged IBP proof.