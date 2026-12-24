# One common rational finite w box with a nonzero definite integral for all even counts

This uses the actual physical all-even strict signed single-return family with ξ0=1000 and g0=1. All original path/return widths and all three old x,y,z widths retain their complete positive domains. Keep the normalized old width convention of the previous w contour theorem. Fix **any** rational ratio 0<λ<1, for example λ=1/2. The nonvanishing result does not require λ below the separate moving-ratio non-Liouvillian cutoff.

There is a nonempty open interval J of positive real w such that the **definite** signed integral on the old w interval [λw,w] is nonzero for each w∈J and every positive integer count r (m=2r). In particular one common positive rational endpoint w0 lying in J gives both rational endpoints and proves simultaneous nonvanishing at those same endpoints across the family. The proof does not compute w0 or assert nonvanishing at any prescribed numerical endpoint. It also makes no arithmetic class claim for the definite constants and does not take the w interval to the whole positive axis.

Indeed, write B_r(w)=∫_(λw)^w K_r(t)dt with the exact same physical signed kernel. The normalized B_r obtained by multiplying by Q_r/[(-1)^r (2r−1)!! C_r], and any other fixed previously suppressed nonzero network scalar, is a polynomial of degree at most seven in r after integration, since the normalized post-Beta old density lies in the finite span of its eight reference counts. The w integral is over a finite positive interval and each of the eight reference physical integrals is absolutely convergent. Thus
    Btilde_r(w)=∑_(j=0)^d r^j f_j(w)
with d≤7 and real-analytic coefficient functions on the connected positive axis. At least one f_j is not identically zero, and indeed each B_r is nontrivial: at the physical holomorphic disk near w=0, B'_r=K_r(w)−λK_r(λw). If this derivative vanished identically, the k-th Taylor coefficient of K_r would vanish after multiplication by the nonzero 1−λ^(k+1) for every k. Therefore K_r would vanish identically on the physical germ, contradicting the all-even moving-kernel obstruction. This elementary argument works even when no non-Liouvillian result for the chosen slab ratio has been proved.

Pick the largest d with f_d not identically zero and a closed interval I with nonempty interior where |f_d|≥a>0. Define M=∑_(j<d) sup_I |f_j|. For all positive r,
    |r^(−d) Btilde_r(w)−f_d(w)| ≤ M/r, uniformly w∈I.
Every integer r>2M/a therefore gives a nonzero amplitude everywhere on I. For the finitely many remaining positive integers, each real-analytic Btilde_r is nontrivial, so its zeros in the interior are discrete. Select a nonempty open J⊂int(I) disjoint from all those zero sets. For any rational w0∈J, every integral is an actual fixed-endpoint physical number; Q_r and the characteristic-zero normalization factors are nonzero for r≥1. If one restores the raw old width W=1000w, the interval remains rational and the measure gains only a nonzero fixed factor.

## Sharp degree and the large-count scale in the pinned normalization

The p=1000003 compact certificate gives the coefficient pair (466189,905840) on r^7, so the exact characteristic-zero top compact class is nonzero. By the common linear contour transfer, the top coefficient G_7(w) of the normalized old-width kernel therefore has a nonzero compact period and cannot be the zero function (indeed it is non-Liouvillian). Its slab coefficient f_7(w) cannot vanish identically at any 0<λ<1 by the holomorphic-zero Taylor argument above, so d=7 for each ratio. For the small-ratio non-Liouvillian region the same first-loop isolation applies directly to G_7, and gives non-Liouvillian f_7 as well.

In the convention with all other pinned fixed network factors omitted and g0=1, recover the physical coefficient using
    (-1)^r (2r−1)!! C_r/Q_r = (-1)^r (2π)^r/[(2r+1)Q_r].
Since Q_r is monic of degree seven, for any fixed compact positive w interval,
    (-1)^r B_r(w)/(2π)^r = f_7(w)/(2r)+O(r^(−2)),
uniformly in w on that interval. Thus the leading power of r is attained and the eventual sign on intervals bounded away from the zeros of f_7 is determined after the displayed known sign factor. If a different convention restores further graph-wide prefactors, this formula is for the pinned normalization and does not specify those prefactors.

## Proof inputs

The [all-count compact certificate](variable_r_compact_arithmetic_certificate_proof.md) supplies the exact top coordinates and polynomial transfer of the actual old-width density. The [moving-ratio theorem](variable_r_moving_ratio_wbox_obstruction.md) supplies the uniform physical holomorphic disk at zero and the analytically continued compact-cycle extraction. The common fixed rational interval proved here is existential: the endpoints and their numeric amplitudes are not evaluated.
