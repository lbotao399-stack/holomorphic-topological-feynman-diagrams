# Exact definite relative Schwinger integration preserves the physical obstruction

In the verified signed cross-cut-path family, one can perform actual definite integrations in new independent Schwinger coordinates before detecting the same moving-cutoff obstruction. This is not a model positive kernel substituted for the physical signed contraction. The full signed density factorization is exact. Total inverse widths remain held; no claim is made after integrating even one of those totals or after removing all cutoffs.

## Single-return group: full relative simplex

Let m≥2 be even, with m paths across the same old return edge. On path i fix its positive crossing leaf time c_i, and let its internal time t_i range over (0,∞). Put r_i=t_i+c_i, a_i=1/r_i, and s=∑_i a_i. Use the established rank-one cut source with all crossing widths held. Its active exterior coefficient and source exponential are independent of **all** the t_i, as they are of x,y,z,w and of any internally held variation τ under discussion; only crossing widths enter the fixed potential's current. This is crucial: the source is not redefined as the split varies.

Write K for the exact signed physically marked covariance. From the single-return Schur formula, its old-old block depends on the path times only through s, each old-new entry is a_i times a function depending only on s and the old graph variables, and each distinct new-new entry is a_i a_j times such a function. Every new index occurs exactly once in a perfect matching, irrespective of the signs of that matching's factors. Consequently
```
Haf(K) = (product a_i) * H_s ,
```
for the actual signed H_s. Its value at any fixed s can be obtained from any one physical split, with no approximation. The determinant is
```
det M = (product r_i) (1+c_return*s) det A_eff ,
```
where A_eff varies the old return width to c_return/(1+c_return*s). The bosonic factor is det(M)^(-3/2). In the physical Schwinger time coordinates the full coefficient is therefore exactly
```
F(x,y,z,w,τ;t) = (product a_i^(5/2)) * K_s(x,y,z,w,τ).
```
Here K_s includes the complete signed Wick sum, the bosonic active determinant and all fixed cut normalization; it need not be positive. There is no extra t_i-dependence hidden in path source means or the eliminated propagator normalization: the former are the fixed crossing-tree means, and the latter are already included in the physical cycle determinant density.

The change of independent Schwinger variables (t_1,...,t_m)→(s,u_1,...,u_{m-1}), with a_i=s u_i and u_m=1−sum_{i<m} u_i, is nonsingular for s>0 and all u_i>0. Against the original Lebesgue measure, dt_i has absolute factor a_i^-2 da_i, and |∂a/∂(s,u)|=s^(m−1). Thus the physical signed density becomes
```
s^(3m/2−1) * (product u_i^(1/2)) * K_s(x,y,z,w,τ) ds du .
```
If preferred with differential-form orientation rather than absolute measure, order independent relative coordinates as (u_1,...,u_{m-1},s): the a-Jacobian is +s^(m−1) and the reciprocal changes contribute (-1)^m. For the even group this is a positive orientation match to dt_1∧...∧dt_m on this order. Reordering the held ds to the front induces the usual wedge sign, and using the induced fiber orientation yields the same stated coefficient. No relative cut forces a sign change of K_s.

If 0<s<min_i(1/c_i), the inequalities t_i>0 are exactly the entire open simplex u_i>0, Σu_i=1: all c_i s u_i<1 automatically. The full m−1 relative-time integral is absolutely convergent (including each boundary u_i→0, which corresponds to some internal width tending to infinity). Its exact value is
```
s^(3m/2−1) Gamma(3/2)^m / Gamma(3m/2) * K_s(x,y,z,w,τ).
```
For m=2 this is π s²/8 times K_s. No positivity approximation or neglect of signed terms is made: the entire signed active function is independent of u. If constraints are active at a higher fixed s, the same argument yields the exact truncated-simplex Dirichlet multiplier whenever that domain has nonempty interior, but no such domain is needed for the examples below.

## Actual finite fixture and physical analytic continuation

Use the verified finite ten-loop single-return fixture with both crossing leaf times c_i=1000 and both new internal times 1000000001 in the same integer scale. Then r_i=1000001001, a_i=s/2, s=2/1000001001<1/1000. At this held s the full u∈(0,1) relative integration therefore gives a new partial amplitude with a genuine additional indefinite-width-range Schwinger variable integrated over a fixed interval. It is exactly the old verified pointwise-in-both-path-widths amplitude at the symmetric split times 4π/s³, when using the convention that the latter is the coefficient before dt_1dt_2 and the new answer is the coefficient before ds. This follows from multiplying its (s/2)^5 coefficient relation by πs²/8. A three-split exact rational replay of the physical normalized determinant and full signed Hafnian checks the factorization on the actual finite graph; the general proof above, not finite sampling, gives it for every x,y,z,w,τ.

Absolute Fubini on the physical positive germ follows from the exact product and the integrability of the positive Dirichlet factor independently of the signed active integral, already absolutely convergent for these partial amplitudes. One may anchor the moving w primitive at any fixed positive base cutoff and restrict to compact continuation paths. Equality as analytic germs follows on the physical domain; analytic continuation therefore commutes with multiplication by the nonzero scalar, so both genuine physical w monodromies and the recovered elliptic de Rham class remain unchanged up to that scalar. This avoids interchanging a moving family of contours with an unrelated definite width integral. The scalar is also τ-independent, so the held cycle and nonsplit moving held-primitive consequences transfer when using the same chosen held s. In particular this finite ten-loop split-integrated example retains the exact order-three held primitive obstruction.

For any even family member previously proved nonzero at small positive return width, choose any allowed splitting with s<min_i 1/c_i, for example take the initial positive internal times large enough. The even-family existence proof worked with arbitrary fixed positive path totals as the old return width shrank, so its nonzero kernel can be chosen in this inactive-constraint chamber. The relative simplex integrates m−1 further genuine Schwinger variables and leaves the same moving-cutoff obstruction and held nonsplitting. Thus the number of performed new relative-time integrations is unbounded with loop count, though ∫ds is left out.

## Groupwise multireturn extension

Suppose paths return in groups at finitely many designated old crossing edges, all crossing orientations and source held as before. Let P be the assignment matrix whose row i has a 1 in its return group (a consistent cycle orientation can absorb any row sign). After eliminating the old block, the new Schur matrix is R+P D Pᵀ, where R=diag(r_i) and D depends only on the old active precision and fixed return edges, not on the r_i. Let S=diag(s_g) with s_g=∑_{i in g}1/r_i; then PᵀR^-1P=S. The determinant lemma gives product r_i times det(I+D S), up to the old precision factor. The Woodbury inverse can be written without D^-1 as
```
(R+P D Pᵀ)^-1 = R^-1 − R^-1 P (I+D S)^-1 D Pᵀ R^-1 .
```
Its off-diagonal new-new entry is a_i a_j times a group function of S. Its projection against the old-new block gives old-new entries a_i times functions of S, and the old-old correction depends only on S. These are precisely the matching conditions used above, so the signed density is again product a_i^(5/2) times K_S. Apply the same simplex coordinates separately to each group g with m_g paths; for s_g<min_{i in g}1/c_i the full positive relative multiplier is the product over groups of s_g^(3m_g/2−1) Gamma(3/2)^m_g/Gamma(3m_g/2). Group orientation can be fixed by the induced Schwinger density (odd individual group reciprocal factors merely contribute the corresponding fixed orientation signs). This applies to the finite actual two-return twelve-loop fixture: each of its two pairs is at the same symmetric totals and same positive inactive constraints, so two further independent full split intervals preserve its recovered elliptic held cycle obstruction. No assertion of held nonsplitting for that example is needed here.

These are exact genuine conditional integrations in original Schwinger space after a positive coordinate change. They are **not** the integral of one original t_i with another original t_j held fixed, and do not classify the subsequent integrations over the held total s or s_g, the exterior widths, or a fully integrated period.

## Independent exact finite split replay

With the repository `code/` directory on `PYTHONPATH`, run `python verify_definite_relative_schwinger_integration.py`.

For the independent positive-width families proved in [the nonsplit theorem](open_family_nonsplitting_and_affine_independence.md), fixing each allowed inverse total and performing all its relative integrations only multiplies that member's recovered primitive by its own nonzero constant. Therefore the independent affine blocks and the exact scalar sum order remain the same after these conditional integrations. This does not interchange continuation with the unperformed integrations over the totals.
