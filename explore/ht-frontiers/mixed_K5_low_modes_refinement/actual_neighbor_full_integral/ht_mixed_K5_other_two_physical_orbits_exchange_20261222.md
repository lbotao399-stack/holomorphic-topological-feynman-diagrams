# Two further actual mixed K5 orbits: conformal comparison and full bounds

Use exactly the same q=5/2 completed graph, edge order, signed Fermi chart,
and normalized J/4 convention as the actual ten-label census. No canonical
analytic base is included. Its same-phase proof applies to all three
noncanonical orbits because the change in the full physical measure is
exactly a positive product of exp(s_i) powers, independent of transverse
angles. The physical moving ordinary edges are xy and xu, the half edge
is yu. All sums below run over genuine nonnegative paired physical modes.

## 3234342342: exact midpoint gap

Its r=(1,3,3) is the midpoint of A=(1,2,4) and B=(1,4,2); y/u exchange
identifies their integrals mode by mode. The midpoint density is sqrt(AB),
and the pointwise arithmetic-mean discrepancy is
(sqrt(A)-sqrt(B))²/2. This is exactly twice the previously cold-replayed
gap1 of ht_mixed_K5_neighbor_2334343332_exchange_gap_upper_20261221.md
(not twice the sum of gap1+gap2). Thus its mode-zero gap alone exceeds
2*0.155688840950631155; all higher gaps are nonnegative. The same exact
canonical positive upper therefore gives
J/4 < 1.324806965306444191 - 2*0.155688840950631155
    = 1.013429283405181881.
Its original Schwinger scalar is (π^(5/2)/6) J, so I < 11.818894933381301.
All numbers use the pinned earlier lower/upper rounded in the correct
directions. No new stencil is needed.

## 1344344331: strict comparison and elementary full upper

Use r=(2,1,4). Start with the center r_*=(2,5/2,5/2), whose physical
weights and kernel are invariant under y/u exchange. For r=(2,5/2-a,5/2+a)
integration against this exchange-invariant carrier is exactly integration
of cosh(a(s_u-s_y)); this holds even for individual physical modes. For
r=(2,1,4), a=3/2, versus a=1/2 for 2334343332 or its exchange. Therefore
1344344331 strictly dominates 2334343332 mode by mode: cosh is strictly
increasing in the absolute argument and each physical mode is positive
away from the zero-measure equality hypersurface. Tonelli justifies
the exchange before comparing. Its whole J/4 is >.565838237718020.

For an elementary finite actual upper, measure weights relative to
2334343332 with r=(2,2,3). The factor is precisely exp(s_u-s_y), at most
exp(h_yu) since s is 1-Lipschitz in hyperbolic distance h. The original
paired damping is exp(-h_xy-h_xu-h_yu/2); after this multiplication it
is bounded by exp[-(h_xy+h_xu)/2]≤1 by the triangle inequality. The full
paired beta factor is ≤1 by the physical phase inequality. The unchanged
three reference site masses (their gamma stars with positive arguments)
are π/4, π/(4√2), π/(4√2), respectively: the x exponents are (1,1,1),
and the y,u exponents (3/2,1,1),(1,3/2,1). For a star of exponents
a,b,c with sum S, the three ideal-anchor cross distances in this convention
give mass
(2/√π)*2^(-a-b-1) Γ((S-1)/2) Γ(S/2-a) Γ(S/2-b) Γ(S/2-c)
 /[Γ(a)Γ(b)Γ(c)].
This is the same positive star as in the prior physical pair bound, with
measure prefactor 2/π instead of its square. For y and u use
Γ(1/4) Γ(3/4)=π√2 and Γ(5/4)=Γ(1/4)/4.
Multiplying these masses by 128√π gives J/4 < π^(7/2).
Its Schwinger scalar is (4π^(3/2)/3) J, so I < 16π^5/3. This upper is
coarse but covers every physical mode and every ideal region.

The midpoint bound does not order its period against 2334343332.
Indeed neither r tuple lies in the anchor-exchange/y-u-exchange convex
hull of the other: the latter orbit has x coordinate 2, while the
midpoint orbit is {(1,3,3),(3,2,2)} and contains only (2,5/2,5/2) at x=2.
No assumption about additional conjugacies outside the pinned chart is used.
