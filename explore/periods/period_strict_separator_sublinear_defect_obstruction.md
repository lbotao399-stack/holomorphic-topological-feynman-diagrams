# Fixed-cotree cone obstruction is stable under small adaptive label defects

## Statement

Fix finitely many admissible strict endpoint-balanced K3,3+e reference rays, each obtained by repeating a fixed cotree shift and keeping endpoint balances. There exists a constant c>0, depending on the reference rays, such that at all sufficiently large q the following holds: **any admissible strict balanced graph label at max-coordinate distance at most c q/log q from one of the reference labels has strictly positive constant coefficient** in its formal (1,x,x²) separator polynomial, x denoting ζ(3). Thus no finite positive combination of labels confined to these tubes can isolate a nonzero formal x or x². In particular, bounded-defect adaptive resets, or schedules with o(q/log q) cotree exceptions to one fixed direction, cannot repair the positive axes indefinitely. This does not cover periodically alternating genuinely different cotrees whose average shifts are linearly far from every fixed cotree direction.

## Quantitative stability for a completed tetrahedron

Let k=q−q0, and take an admissible indexed K4 label
 α(q)=α(q0)+k 1_S+δ(q),  D=||δ(q)||_∞,
near a fixed convergent cotree ray and assume D≤c q/log q with c bounded. Write its exact period as a_q+b_q ζ3. For a star-complement reference, the fixed star edge index sum is O(D+1)=o(q). For sufficiently large q it is ≤q, and the star-complement rationality lemma proves b_q=0 even though the label need not lie exactly on the ray.

For a path-complement reference, the wheel hub choice in period_path_cotree_finite_family_eventual_obstruction.md has two expanding node intervals and one short interval near an endpoint. The node centers, radii, and minimum used for normalization are finite sums of edge indices, with coefficients uniformly bounded. Perturbing indices by ≤D therefore moves normalized interval endpoints by O(D+1). If n=q−2, every node at distance >K(D+1) from {0,n} is still double, for a constant K determined by the reference. There are O(D+1) defects near the endpoints; in particular every triple node t is within O(D+1) of an endpoint.

Apply the exact finite-defect formula already proved, with its defect numerator S(z), triple set T, factors A_t, polynomial quotient P_t and resolvent moments G_t. Uniform bounds are as follows (constants depend only on the reference):
1. S and the triple denominator have degrees O(D+1) and all roots in [0,n]. For a triple node t, t!(n−t)!≥n! / n^{O(D+1)} because t or n−t is small compared with n. The nonzero integer triple differences have magnitude at least one. Hence |A_t|≤(n!)^(−2) q^{O(D+1)}.
2. Use the circle radius R=4n² for polynomial quotient coefficients. On that circle the defect fraction S(z)/∏_(r≠t)(z−r) has absolute value ≤(R+n)^deg S/(R−n)^(|T|−1)≤q^{O(D+1)}. The polynomial quotient coefficients are precisely its nonnegative Laurent coefficients at infinity; Cauchy's bound gives |[z^j]P_t|≤q^{O(D+1)}R^(−j) for 0≤j≤deg P_t=O(D+1).
3. The exact G_t resolvent Σ_j G_t(j)/(z−j) has n numerator roots of magnitude ≤2n and n+1 denominator roots in [0,n]. On the same circle its magnitude is ≤(R+2n)^n/(R−n)^(n+1)≤K'/R with absolute K' (the product of factors 1+O(1/n) is bounded). Thus |Σ_j G_t(j)j^a|≤K' R^a for every a≥0 by Cauchy's coefficient bound at infinity. Pairing with bound 2 gives |Σ_j G_t(j)P_t(j)|≤q^{O(D+1)}; importantly the exponent is linear in D, not quadratic.
4. The perturbed wheel prefactor has four factorial arguments n+O(D+1) and two O(D+1), since the reference has two fixed spokes and two growing rims. Consequently the prefactor is ≤(n!)^4 q^{O(D+1)}. Combining bounds in the exact radial slope formula, then using the central binomial inequality, gives
   |b_q|≤4^(−q) q^{K''(D+1)}
for one reference-dependent K''. This also covers missing/triple degeneracies; if no triples occur the slope is zero.

For the positive actual period, use the fixed reference graph density μ and ratio R_S=t^S/U_G. On a fixed compact positive box where R_S>3/4, μ has positive mass and all logarithms of chart coordinates are bounded. Thus ∏ t_i^δ_i ≥exp(−K'''D) throughout the box, and
   I(q)≥const·(3/4)^(q−q0) exp(−K'''D).
For c chosen small enough, the exponent −log4+K''c in the slope bound is strictly below log(3/4), whereas D=O(q/log q) in the positive lower bound is sublinear. Consequently |b_q|ζ3<I(q) for all sufficiently large q uniformly in the tube, so a_q=I(q)−b_qζ3>0. The use of ζ3 here only requires its finite positive value.

## Passing to a three-terminal source packet

Each completed tetrahedron label in the balanced separator is an affine linear map of source indices and q. For instance the induced triangle powers are h_ij=α_01+α_0k+α_1k−q, and the two completed tetrahedron indices are original indices or these affine combinations and their q-complements. Consequently a source error ≤D produces K4 label error ≤3D. The finitely many reference completed rays have fixed cotree directions (strict convergence and affine slopes force this, as proved in the fixed-packet theorem), of either star or path type. Choose the minimum c allowed by the finitely many factor estimates. Both factors of every admissible source in a tube eventually have positive rational intercept, uniformly. The standard separator beta prefactor is positive, so their product has strictly positive constant coefficient. No nonzero positive combination of such products can cancel that constant channel.

This is an exact asymptotic coefficient-cone obstruction, not an assertion about numerical algebraic relations. It strengthens the previous fixed-ray theorem and makes no claim for periodic average directions at distance Θ(q). No new scans or numerical bounds on zeta irrationality are used.