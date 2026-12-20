# Compact rational scalar eliminator for the rank-11 exponential cut row

This is an exact finite-determinant formula for the monic order-11 annihilator of the exponential de Rham **row** at beta=1 and d=(1,2,3). It does not assert physical cut or uncut minimal order. It specifies the common polynomial denominator as a determinant with rational polynomial entries, without expanding its coefficients or factoring it. The exact rank-11 proof and T-based rational input are in the [bounded outer reduction note](MIXED_FOUR_TERMINAL_EXPONENTIAL_CYCLIC_ROW_RANK_ELEVEN.md).

## A finite rational primitive box from seven scalar coordinate eliminations

Put K=Q(h), A_t=G_kappa+(1-1/(2*kappa))I and E(v)=v'+vA_t for row v. Let q_j=H^j(q), j=0,...,11, using the explicit T inverse for the inner connections and the source row in the companion note. We need solve E(v)=-q_11-sum c_j q_j. A full finite box can be constructed without assuming that the small h=16 logarithmic gauges persist in h.

For coordinate i, given v'+vA_t=r put x=v^T, M=-A_t^T, and build rows l_0=e_i^T, l_{j+1}=l_j'+l_j M, for j up to 7. Determine the first dependence l_n=sum a_j l_j by exact rational Gaussian elimination (n≤7). Define R_0(r)=0, R_{j+1}(r)=l_j r^T+R_j'(r). Then the scalar rational identity is
`L_i x_i = b_i(r)`, where `L_i=D^n-sum a_jD^j` and `b_i=R_n-sum a_j R_j`.
These identities follow repeatedly differentiating x_i, with the explicit r terms retained. They are only used for valuation bounds, not as eliminators of the physical periods.

At finite a in the bad set, write t=kappa-a. At infinity write t=1/kappa and transform L_i by D=-t^2*d/dt first. Write L_i=sum u_j(t) d_t^j, g=min_j(val(u_j)-j), and Phi(p)=sum over active j lc(u_j)*p falling factorial j. This is a nonzero polynomial by independence of falling factorials. Let b=min_j val(b_i(q_j)), with b=+infinity if all these rows vanish. Define m_i(a) as the maximum of zero, g-b (ignored if b=+infinity), and the positive integers m with Phi(-m)=0. These are explicit finite algebraic operations over K(a); positive-integer root testing can be done by exact factorization over that field. If an x_i has a pole of order m>0, its leading term in L_i x_i has order g-m unless Phi(-m)=0, so m≤m_i(a). No good finite point can be a new pole of v: its derivative would have one higher pole order than the analytic matrix product. All bad places are among zeros of W=kappa∏(kappa-d_i)∏D_i and infinity; conjugate poles get the same bound by construction. This produces a specified K-rational exhaustive scalar denominator
D_*(kappa)=∏ over irreducible factors F of W of F^(max over i and roots a of F of m_i(a)).
Let B=max_i m_i(infinity). Each coordinate is P_i/D_* with deg(P_i)≤deg(D_*)+B. This box is intentionally loose, but unlike a numerical truncation it contains **every** rational primitive needed below and uses no remote root choice in the final answer. Determinant factor normalization or a nonminimal scalar coordinate equation can only make the box looser when m_i is calculated consistently.

## Operator as a finite Gram/Cramer determinant

Let e_{i,j}=kappa^j e_i /D_* for 0≤j≤deg(D_*)+B. Form the column list consisting first of the rational rows E(e_{i,j}), then q_0,...,q_10, and finally q_11. Multiply all columns by their monic common polynomial denominator in kappa over K, then express all resulting row-vectors as coefficient columns (same fixed coordinate/monomial order). Clear all residual denominators in h with one polynomial lcm A(h). Let X be the resulting matrix minus the final column, and y the final column, both in Q[h]. By exact rank 11, the exact columns are linearly independent by the infinity twist, their span intersects the span of the first 11 q rows trivially, and y lies in the full column span of X. Full column rank over the formally real field Q(h) implies G=X^T X is invertible (a sum of squares cannot vanish for a nonzero rational vector). Define P(h)=det G, and form z=adj(G)X^T y. If z_j denotes the final eleven entries in ascending order, then the exact compact eliminator is
`P(h) D_h^11 - sum_{j=0}^{10} z_j(h) D_h^j`.
In particular its monic coefficient denominators divide the single explicit polynomial determinant P(h). The matrix construction is finite and contains no generic linear relation guess, basis of periods, or sifting through candidate solutions. It remains entirely over rational coefficients. The h=16/p=65521 test below evaluates the same unique monic operator via a smaller certified fibre box instead of expanding this universal polynomial determinant. This provides a compact exact rational expression, while the degree/factorization of the minimized common denominator remains uncomputed.

## Exact specialization checksum

In ascending derivative order (including the leading monic coefficient), the reduction of its coefficients at h=16 modulo 65521 is
[21532, 51127, 48476, 38072, 15410, 2721, 30708, 23094, 48939, 31385, 12179, 1].
Rational monic coefficients cannot have a pole at h=16 because dividing a hypothetical relation by the largest negative power of h−16 and using injectivity of E_16 at infinity would give a relation among the first 11 fibre classes. On the fibre the monic coefficients are integral at 65521 similarly: multiply by a power of p to produce a first-11-only relation on the good modular box if any had negative p valuation. Thus the checksum corresponds to the actual unique generic row operator, not to an unrelated fibre relation.

[Standalone exact specialization and coefficient checksum](exp_row_annihilator_checksum.py).
