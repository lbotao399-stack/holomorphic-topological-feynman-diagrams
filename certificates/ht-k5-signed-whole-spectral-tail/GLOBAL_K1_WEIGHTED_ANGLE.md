# A global weighted-angle improvement of the retained K5 mode-one supplier

The finite side-cap bound in WEIGHTED_ANGLE_BOUND.md need not be pushed through its break-even. For the original A-E positive supplier there is a different analytic inequality that contracts it uniformly at every true shape, including the old radial rim. The lower bound is not changed.

With the same root angle setup, put c=|cos theta|, d=|cos(theta+gamma)|, a=asinh(sinh(P)c), b=asinh(sinh(Q)d). Then |X|<=U=min{u,(a+b)/2}, u=(P+Q)/2. For z>0 and s=asinh z,

    z d/dz log[sinh(s/4)] = (1/4) tanh(s) coth(s/4) >= 1/4.

The inequality follows because tanh is increasing. Integrating from zc to z (and taking continuity at c=0) gives sinh(a/4)<=c^(1/4) sinh(P/4), and analogously for b. Also cosh(a/4)<=cosh(P/4) and cosh(b/4)<=cosh(Q/4). Applying the hyperbolic addition formula leads to

    sqrt[(cosh U-1)/(cosh u-1)]
      <= omega c^(1/4)+(1-omega)d^(1/4),

where omega=sinh(P/4)cosh(Q/4)/sinh((P+Q)/4). This is valid at every finite shape with u>0, with the collision by continuity. Both weights are nonnegative and sum to one. Let q_theta be the square of the right side, in [0,1].

The exact original sharp score envelope can be written M(A,D)=max_C[(A-1)(2 C^2-1)+b_C] for C=cosh(|Y|/2) and b_C=cosh Y-cosh(3Y/2)<=0. If A_new-1<=q_theta(A_old-1), the same pointwise inequality with the nonpositive intercept gives M(A_new,D)<=q_theta M(A_old,D). This avoids the small-u assumption needed for the earlier side cap. M(A_old,D) is nonnegative since Y=0 is in the maximization interval. The original positive analytic rim envelope also bounds M(A_old,D): the original geometric inequalities hold for every abstract |X|<=u and |Y|<=D, not just actual placements.

Apply the same root Holder inequality, retaining q_theta at the root and the full original other two profile norms. Minkowski in L6 gives

    [avg q_theta^3]^(1/3) <= (avg |cos theta|^(3/2))^(1/3).

Thus this angular factor multiplies the earlier exact .8053 common Haar cap on *all* true shapes. To verify a rational bound, put Z=cos^2 theta. The normalized moments of (1-Z)^n=sin^(2n) theta are binom(2n,n)/4^n by the classical elementary recursion. The exact positive binomial expansion of Z^(3/4)=1-sum c_n (1-Z)^n, with c_1=3/4 and c_(n+1)=c_n(n-3/4)/(n+1), gives a rational directed upper by truncation at n=128. It is about .55663419806710, strictly below (.82261)^3. The all-shape angular factor is therefore strictly below .82261.

## Non-overlapping k1 replacement

Under the latest accepted .8053 Haar scale, the numerical whole retained positive k1 supplier (including its positive rim, but excluding all earlier geometric deleted cells) is at least .0049006*.8053/.817 by the previous cold ledger and exact star-norm recomposition. This is a floor on a numerical allowance, not on the physical signed contribution. Apply .82261 to this entire retained mode-one allowance, except on the matched 1432-cell small cap already proved eligible for the stronger .738. Its exact old positive charge S follows from the existing selected replay integer total 97675686161359 with current .8053. The resulting rigorous improvement is at least

    (1-.82261) *.0049006*.8053/.817 + (.82261-.738)*S.

The previously booked local two-band debit was .00004653264730736..., and it is included in the preceding full replacement, not added on top; when starting from the .007951 upper add that exact old debit back first. Equivalently start directly at .007997 before the two-band update. The old .837 factor on the larger side cap is superseded, since the global factor is already better. No previously omitted spatial rectangle, negative-side supplier, other k mode, or independently booked adjustment is being charged a second time. The updated rigorous whole interval can be taken as (-.123211,.007138). The sign remains unresolved.
