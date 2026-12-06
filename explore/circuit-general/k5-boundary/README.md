# Boundary integrals for the complete five-vertex graph

Every strictly convergent positive-integer scalar period $I_q(K_5;\alpha)$ reduces to two cuts of the triangular prism. The rational coefficient of each cut has at most a simple pole at every dimension. The complete result is a finite rational combination of multiple zeta values at every integer $q$. The sharper span $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ is verified for the individual values tabulated below. Its unrestricted proof is open.

## Removing the first edge

Use the original edge order $01,02,03,04,12,13,14,23,24,34$. Put vertices 0 and 1 at unit separation and integrate the three remaining positions. At $d=2q$ the position powers are $\beta_{ij}=q-\alpha_{ij}$. Multiplying the normalized position integral by $\prod_e\Gamma(\beta_e)/\Gamma(q)$ gives $I_q$. Fix the powers and continue the dimension to $d=2q-2\epsilon$. Strict convergence gives a regular value at $\epsilon=0$. [Normalization and convergence cuts](../k5-uniform/DERIVATION.md)

Choose two different integrated positions $x,y$. For an edge $ij$ write $\xi_{ij}=|x_i-x_j|^2$. In the divergence with vector $x-y$, differentiation at $x$ uses the Euclidean identity

$$
2(x-y)^a(x-x_j)_a=\xi_{xy}+\xi_{xj}-\xi_{yj}.
$$

Write $a$ for the positive power of $\xi_{xy}$ in the denominator, and $b_j,c_j$ for the powers of $\xi_{xj},\xi_{yj}$ at the three other vertices $j$. Write $E=d-2a-\sum_{j\,\mathrm{other\ vertices}}b_j$. Integration of the divergence multiplies the starting integral by $E$ on the left. For each $j$, the two terms on the right have the following shifts and coefficients.

| Coefficient | Raised power | Lowered power |
|---:|---|---|
| $b_j$ | $b_j$ | $a$ |
| $-b_j$ | $b_j$ | $c_j$ |

The identity holds first for independent powers with strict margins for the differentiated integrals. Such an open set exists about the uniform completed assignment $2q/5$ at sufficiently large $q$. All pair and triple collision margins there grow linearly in $q$. A cutoff at each collision and at infinity can be removed before meromorphic continuation in the powers and dimension. On the integer input, each step lowers $a+\sum_{j\,\mathrm{other\ vertices}}c_j$ by one. Stop at the first zero. The fixed unit line survives, since the lowered edge meets $y$. Exactly one of the ten edges is deleted.

The missing pair is the pair of apices of a triangular bipyramid. Its six faces are vertices of the dual prism. Assign their adjacent-face momenta by differences of the five positions. The three interior positions are independent loop momenta of the cut prism. The face-difference change of loop basis has absolute determinant one, by successively solving along a spanning tree. Cutting the dual of $01$ at unit external momentum gives the two possible prism edge orbits. The eight surviving propagator powers are the surviving position powers in this routing.

## The poles of the explicit coefficients

Suppose $l$ of the first kind of shift and $r$ of the second kind have occurred. Their successive changes to $E$ are $+1,-1$. Sum the products of inverse intermediate denominators over all words with these counts, before assigning the three vertex labels. The result is

$$
\binom{l+r}{l}\frac{E+l-r}{\prod_{h=-r}^{l}(E+h)} .
$$

For the empty word the quotient equals one. For a word ending with a first-kind shift, the last denominator $E+l-r-1$ cancels the numerator of the $(l-1,r)$ prefix. For a last second-kind shift it cancels $E+l-r+1$ from the $(l,r-1)$ prefix. Adding the two fractions gives the displayed numerator by the binomial recurrence. Thus the factors for a prescribed last kind are respectively

$$
\frac{\binom{l+r-1}{l-1}}{\prod_{h=-r}^{l-1}(E+h)},
\qquad
\frac{\binom{l+r-1}{l}}{\prod_{h=1-r}^{l}(E+h)} .
$$

Here $l_j,r_j$ count the two shifts with label $j$. Multiply the applicable fraction by $(-1)^r\prod_j(b_j+l_j+r_j-1)!/(b_j-1)!$. When $a$ first reaches zero, $l=a$, every $r_j<c_j$, and the label multiplicity is $l!r!/\prod_j(l_j!r_j!)$. When $c_i$ first reaches zero, $l<a$, $r_i=c_i$, the other $r_j<c_j$, and the last second-kind shift must have label $i$. Multiply the preceding label multiplicity by $r_i/r$. These finite ranges exhaust the stopping words. Every denominator is a product of distinct linear factors. Summing coincident graph routings preserves the simple-pole bound. This is the path summation used in the triangle and diamond rules. [Ruijl, Ueda and Vermaseren](https://arxiv.org/abs/1504.08258)

Consequently only the Laurent coefficients through $\epsilon^1$ of each **original cut integral** can enter the finite answer. Negative coefficients must also be retained. For an exponent sum $s$ on the eight propagators, the projective Schwinger integrand contains their monomial, the spanning-tree polynomial to power $s-2d$, and the two-forest polynomial to power $3d/2-s$, at unit momentum. Integer powers and changes of $q$ alter the orders of these factors. Their singular polynomials are the same as those of the two planar three-loop propagators $L,M$. Both are linearly reducible with ordinary multiple zeta values by Panzer's Theorem 1.1 and Figure 2. Convergent parametric representatives for the Laurent coefficients follow from partial integration at divergent faces. It differentiates the existing polynomials and increases their denominator powers, so it preserves the polynomial set. One can thus integrate these coefficients in the prism's hyperlogarithmic order at each input. Multiple zeta values are the convergent nested sums over strictly decreasing positive integers. Rational prefactors from the common three-loop measure can be treated in the same convention for both cuts. In particular the common analytic scheme factor of unit value at $\epsilon=0$ drops out of the regular sum. [Prism alphabet and integer indices](https://arxiv.org/pdf/1305.2161) · [Regularization of the parametric integral, §5](https://doi.org/10.1007/JHEP03(2014)071)

The executable replay uses rational dimension transport followed by FORCER's finite ordinary-master expansion. The transfer coefficients can need higher expansion orders than the original cut coefficients. The code checks the table cutoff and unresolved terms explicitly.

## Two obstructed scalar integrals

With $\zeta$ denoting the Riemann zeta function, the independent upward tables and both integration pairs give

$$
\begin{aligned}
I_3(K_5;1,1,2,2,2,2,2,2,2,2)
 &=\frac53\bigl(\zeta(3)-\zeta(5)\bigr),\\
I_5(K_5;2,2,3,4,2,3,3,4,3,4)
 &=-\frac1{181440}+\frac{157}{90720}\zeta(3)-\frac1{504}\zeta(5).
\end{aligned}
$$

At level three all formal falling-factor terms vanish. At level five a nonzero formal term has a divergent lower triangle. The regulated calculation keeps all first-deletion terms in both cases. In the level-three reduction the five ordinary masters have fifth-order pole coefficients $-1/36,0,-1/18,1/12,0$. Their sum is zero. The [Laurent records](ibp_controls.json) give the individual contributions from order $-5$ through zero in all four runs. Across 76 additional meromorphic rows the closed formula and iterated IBP agree on 2,642 reduced leaf coefficients. Every reduced denominator is square-free. The largest test is at $q=64$.

## Level nine with zero position weights

Start from a completed six-vertex graph with integer position powers $\beta_e\ge2$, vertex sums $2q$, each $\beta_e\le q-2$, and internal weight at most $2q-3$ in every triangle. Apply the complete 130-term Cayley–Menger lowering identity. Each monomial is a cycle cover of the six vertices. An edge can reach zero only if its original power is two and the cover transposes its two ends. All such edges therefore form a matching. In any choice of vertex at infinity the five finite vertices lose at most two disjoint edges. [Determinant identity](../k5-uniform/DERIVATION.md)

Delete the zero factors before converting to scalar normalization. If $G$ is the surviving finite graph and $\beta'$ are its positive powers, its contribution in position normalization is

$$
J_{q-1}=\frac{\Gamma(q-1)}{\prod_{e\in G}\Gamma(\beta'_e)}
 I_{q-1}(G;q-1-\beta').
$$

This follows by the same Schwinger and projective scale integrations as for the full graph. Deletion preserves the sum of the finite weights. With no deletion consult the lower $K_5$ table. With one deletion the projective Cremona substitution on each retained edge gives the dual prism with scalar powers $\beta'$. With two disjoint deletions the fifth vertex is the hub of a four-spoke wheel. Its radial residues give its scalar period. The strict upper bounds guarantee each lower integral converges in every frame.

| $q$ | Completed orbits | Labeled inputs | Scalar orbits | Determinant terms |
|---:|---:|---:|---:|---:|
| 5 | 1 | 1 | 1 | 130 |
| 6 | 4 | 130 | 5 | 520 |
| 7 | 19 | 3,150 | 42 | 2,470 |
| 8 | 102 | 32,095 | 332 | 13,260 |
| 9 | 443 | 200,470 | 1,849 | 57,590 |

Every one of the 380 lower-level scalar orbits agrees with its independent upward table. Each level-nine determinant term was evaluated in all six frames. Among them 7,461 have one completed deletion, 1,125 have two and 205 have three. The 1,849 scalar orbits overlap the previous 73 interior orbits in 48 cases, giving 1,801 new orbits and a partial public table of 1,874. [Counts and fingerprint](guarded_checks.json) · [Public scalar table](../k5/tables/K5_q9.json)

## Reproduction

From the repository root with Python, NumPy, NetworkX, SymPy and python-flint installed, run

~~~sh
python3 explore/circuit-general/k5-boundary/verify_guarded.py
python3 explore/circuit-general/k5-boundary/verify_ibp.py --form /path/to/form --forcer /path/to/forcer
python3 explore/circuit-general/period-dispatch/test_k5_bridge.py
~~~

The four Laurent controls were run with FORM 5.0.2 and FORCER revision 68a30bfb2aec3672a2f674ca8666bfc970105e24. [FORCER source](https://github.com/benruijl/forcer/tree/68a30bfb2aec3672a2f674ca8666bfc970105e24)
