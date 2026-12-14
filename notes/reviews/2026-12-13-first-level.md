# Independent review of Paper I, effective rational powers and first levels

The [new subsection](../../papers/I_circuits/sections/effective.tex) passes the mathematical check. It adds an effective bound for the original scalar family. The [earlier relative construction](../../papers/I_circuits/sections/periods.tex) controls integer powers through a larger space of sector forms. Its own two-edge example illustrates the difference. The new bound concerns the actual integrals and preserves residues of the pole and all edge powers. It leaves the identification of constants, minimality for general cores and the practical size of the elimination open.

I checked the three places where specializing the deformation could affect the conclusion.

* At a closed facet, subtraction when the selected barycentric coordinate equals one is allowed. The subtracted point is still in the assigned cone after the same small perturbation. This keeps its level positive and the integral strictly convergent.
* For an off-diagonal equal-height term, the basis assigned to the new column attains the two individual height bounds. Its form is active at the subtracted point but has strictly smaller slope there than the unique maximizer. Decreasing slope order therefore gives the required triangular limit. Rational exponents in the scaling do not affect invertibility of the original polynomial matrix.
* The maximal derivative order minus coefficient order gives a nonzero falling-factorial polynomial. Only its finitely many exceptional indices require new initial coefficients, and each uses convergent shifts on the original graph. Passing from this possibly redundant list to the dimension bound uses a rational basis of the coefficient span **only in the proof**. No test of linear independence of real periods is needed in the algorithm.

The [normalized volume proof and simplex counts](2026-12-13-rational-poles.md) agree with this formulation. I also checked the binary-tree corollary. At a series step the ratio $v=x/(x+y)$ supplies $\mathrm B(a,b)$ and exponent $a+b$. At a parallel step write $u=xy/(x+y)$ with the same ratio. Then $x=u/(1-v)$, $y=u/v$, and the logarithmic measure is $(du/u)\,dv/[v(1-v)]$. Dividing $x^a y^b$ by $(x+y)^q$ gives $u^{a+b-q}v^{q-b}(1-v)^{q-a}$. Thus the new exponent and both beta arguments have the signs in the paper. Positive integration makes the test necessary and sufficient. Every step must keep the **whole** feasible interval, including inherited upper bounds from parallel children and lower bounds from series children. The boxes and nesting justify the finite level search.

## An independent first-level formula

A closed expression via cuts supplies a second check. For at least three edges join the two replacement trees at their roots by one edge, suppressing a degree-two root if present. Equivalently start with the single link between two leaves and for each series or parallel replacement make that leaf a trivalent node of the corresponding type with two new leaves. Label its type by $k_v=1$ for series and $k_v=2$ for parallel. The final leaves label graph edges.

At each node $v$ and incident tree edge $e$ write $x_{v,e}$ for the effective power received from the branch beyond $e$. At a leaf this is its original power. Along an internal edge between nodes $v,w$ and at every node impose
$$
 x_{v,e}+x_{w,e}=q,\qquad
 \sum_{e\ni v}x_{v,e}=k_v q,\qquad 0<x_{v,e}<q .
 \tag{1}
$$
Indeed the sum on either branch is raised toward the root by adding the two child powers and subtracting $(k_v-1)q$. The complementary incoming power must complete that result to $q$. The closing two-edge condition is then automatic. This procedure also works modulo one. It assigns fixed residues to every slot, with the final closing equality modulo one from homogeneity.

Let $\rho_{v,e}$ and $\rho^*_{v,e}$ be the representatives in $(0,1]$ of $x_{v,e}$ and $q-x_{v,e}$ modulo one. For each nonempty connected set $A$ of internal nodes, sum over the incident edges leaving $A$, using the slot at the end in $A$. Write $n_P(A),n_S(A)$ for the counts of parallel and series nodes in $A$. Then the first nonzero level is the smallest level of the prescribed residue satisfying
$$
 \begin{aligned}
 q&\ge \rho_{v,e}+\rho^*_{v,e} &&\text{at every slot},\\
 (1+n_P(A))q&\ge \sum_{\partial A}\rho_{v,e},&
 (1+n_S(A))q&\ge \sum_{\partial A}\rho^*_{v,e}.
 \end{aligned}
 \tag{2}
$$
For a two-edge graph just require the sum of the two least positive representatives to be at most $q$.

To prove (2), subtract $\rho_{v,e}$ from each unknown in (1). The remaining nonnegative integer variables have node totals
$$
 b_v=k_v q-\sum_{e\ni v}\rho_{v,e}.
$$
An internal edge distributes exactly $s_e=q-\rho_{v,e}-\rho^*_{v,e}$ units between its endpoints. A leaf edge supplies from zero through $s_e$ units. All these numbers are integers by the fixed residues. For any set $A$, its total demand must be at least the sum of supplies on internal edges contained in $A$ and at most that on all edges meeting $A$. Substituting the previous formulas cancels the internal half-edges. For connected $A$ there are $|A|-1$ internal edges, giving precisely the two cut bounds in (2). For disconnected $A$ add the bounds over components.

For sufficiency, make all edges supply $s_e$ and introduce one dummy node receiving the unused leaf units. Its demand is total supply minus total ordinary demand, nonnegative by the full-set upper bound. Each edge can send to its ordinary endpoints and only leaf edges can send to the dummy. For a node set omitting the dummy the required demand bound by adjacent supplies is exactly the previous upper inequality. For a set containing the dummy it is the lower inequality on the complementary ordinary nodes. These inequalities ensure an integer allocation. Indeed send units along permissible incidences, rerouting previous assignments by alternating paths. If an unfilled node has no alternating path to spare supply, the nodes reachable from it together demand more than their neighbouring supplies, all of which have been allocated within this reachable set. That contradicts the inequalities. Dropping dummy receipts recovers (1).

As a test of nested bounds, take the closing edge opposite a parallel join of two identical branches. Each branch is a series join of two parallel triples. At integral $q=4$ each triple has effective power exactly one if feasible, so the two branches both have power two. Their parallel join has zero effective power. At $q=5$ taking the three powers $4,4,4$ in each triple gives effective power two, each branch four, and the parallel join three. The closing power two is admissible. The cut test below gives first level five.

## A symmetric gamma quotient

At a series node use $z_{v,e}=x_{v,e}$ and at a parallel node $z_{v,e}=q-x_{v,e}$. In the paper's normalization the full value is
$$
 I_q(G;\alpha)=
 \frac{\displaystyle\prod_v\prod_{e\ni v}\Gamma(z_{v,e})}
 {\displaystyle \Gamma(q)
    \prod_{e=vw\ \mathrm{internal}}\Gamma(x_{v,e})\Gamma(x_{w,e})}.
 \tag{3}
$$
To see this, orient the calculation toward a closing leaf. At each node the three $z$'s sum to $q$. Its beta factor is the product of those three gamma functions divided by $\Gamma(x_{v,e})\Gamma(q-x_{v,e})$ on the parent slot $e$. The closing beta cancels exactly the denominator on the closing leaf and adds $1/\Gamma(q)$. Internal edges occur once in the remaining denominator. Thus the formula is independent of the chosen root. Exchanging series and parallel, replacing each leaf power by its complement in $q$, leaves (3) unchanged and exchanges the last two bounds of (2). Fixed residues make the ratio of any two values in (3) positive rational by gamma recurrence.

For the closing leaf $0$ opposite a parallel join of the two series pairs $12$ and $34$, an exact example is
$$
 I_{8/3}(7/3,2/3,2/3,2/3,1)
 =\frac{27}{20}\Gamma(1/3)\Gamma(2/3).
$$
Adding the cotree indicator $(0,0,1,0,1)$ and raising the level by one multiplies this value by $3/80$.

For the paper's seven-edge example take two parallel triples in series opposite the closing edge. A triple at integral $q=3$ has total power at most six, so subtracting $2q$ cannot leave a positive power. At $q=4$ positivity forces all six leaf powers to equal three. Each triple then contributes effective power one and the series join two, leaving closing power two. In (3) the result reduces to
$$
 \mathrm B(1,1)^2\mathrm B(1,2)^2\mathrm B(1,1)\mathrm B(2,2)
 =1\cdot\frac14\cdot 1\cdot\frac16=\frac1{24}.
$$
The receipt verifies the first level four and this unique value independently using the cut bound and unrooted gamma product.

## Independent replay

[Code](2026-12-13-first-level.py) · [Receipt](2026-12-13-first-level.json)

The replay tests the cut formula for all compatible residues with common denominator two and three on four mixed trees of five through eight leaves, and the integral examples on seven and thirteen leaves. It obtains a witness at the predicted first level and checks absence at the preceding level by enumerating the attainable powers from below. All 10,202 cases agree, including dual thresholds. In 470 selected cases the symmetric gamma quotient agrees with its dual and with all 3,110 choices of closing leaf. For those cases the code raises the pole by one and adds every cotree indicator. All 8,153 shifted quotients have the original formal gamma residues, and the sum of rational ratios equals one separately on each case, as required by multiplication by the cotree polynomial.

~~~sh
python3 -B notes/reviews/2026-12-13-first-level.py | cmp - notes/reviews/2026-12-13-first-level.json
~~~
