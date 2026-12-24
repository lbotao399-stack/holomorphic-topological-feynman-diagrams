# Five independent stars: a weight-eleven scalar witness

Take all cross edges of \(K_{3,5}\) between three hubs and five independent leaves, with any subset of the three hub-to-hub edges. Use the positive cotree scalar \(I_q(\alpha)=\int_\Omega t^\alpha/U^q\) at positive integer \(q,\alpha_e\), \(\sum\alpha_e=q(|E|-7)\), and every strict proper-subgraph inequality. Present position powers are \(b_e=q-\alpha_e\in(0,q)\); omitted hub edges have no factor. The anchored position measure is \(d^{2q}x/\pi^q\) at each free vertex, and \(I_q/J=\prod_e\Gamma(b_e)/\Gamma(q)\). The two fixed hubs are at unit distance. These conventions are the same as in the three- and four-star notes.

**Theorem.** Every such five-star scalar period belongs to the rational span of
\[
 1,\ \zeta(3),\ \zeta(5),\ \zeta(3)^2,\ \zeta(7),\ \zeta(3)\zeta(5),\
 P_{6,4},\ \zeta(9),\ \zeta(3)^3,\ \Omega_{10},\ C_{11},
\]
where \(P_{6,4}\) is the known bare \(K_{3,4}\) scalar of Schnetz (hep-th/9912149, Eq. (27), with its five per-integration normalization factors converted),
\[
 \Omega_{10}=9\zeta(3)\zeta(7)-10\zeta(5)^2
\]
and, in descending nested-sum convention,
\[
 C_{11}
 =-517533\zeta(11)-\frac{27648}{7}\zeta(2)^3\zeta(5)
  +\frac{41472}{5}\zeta(2)^2\zeta(7)
  +311040\zeta(2)\zeta(9)+6912\zeta(5,3,3).
\]
This is an upper span, not a minimal or numerically independent basis. There are actual nonzero formal \(\Omega_{10}\) and \(C_{11}\) coefficients in convergent five-star periods, but no number-theoretic assertion of independence or irrationality.

**Proof sketch.** The [arbitrary independent-star invariant-moment theorem](ARBITRARY_STAR_INVARIANT_MOMENTS.md) gives the ordinary \(0,1,\infty\) simple-pole residues with integrand weight at most ten, rational finite-part boundaries, and invariant moments with \(2i+3j\le 5-2a-2\); only \(a=1,i=j=0\) survives. In particular the apparent extra terms weighted by \(X\) or \(Y\) in the bare \(K_{3,4}\) measure vanish under Möbius inversion/reflection. At the ordinary poles all derivatives lower weight. The exact finite table is obtained by pinned single-valued primitives through weight eleven; the additional 124 cells agree in split and unsplit rational MZV evaluation. Its weight-ten rows give \(\Omega_{10}\). At weight eleven the pure \(F^5\) simple-pole row is exactly \((0,C_{11},-C_{11},0)\). The only other weight-eleven entries that can arise in the reduction are the paired rows from the tangential \(X/2\) or \(Y/2\) primitive of a simple quintic diagonal pole:
\[
 +\frac{5}{2}\frac{F^4X^2}{(z-1)(\bar z-1)}
 -\frac{5}{2}\frac{F^4XY}{z\bar z}
\]
or its \(X\)-\(Y\) counterpart. The paired table entries have the same remainder
\(-26598\zeta(11)+18432\zeta(3)^2\zeta(5)\), with respective \(C_{11}\) multiples \(4/5\) and \(14/15\); the remainder therefore cancels. All other entries lie in the displayed lower-weight part. This verifies the upper span for every convergent integer level, not merely the explicit examples.

## Explicit full-hub-triangle witness

Put \(q=4\), choose hub vertices \(0,1,2\) with all three hub edges, and order every present pair lexicographically. The index vector is
\[
 (3,3,3,3,3,3,3,3,3,3,3,3,3,1,1,1,1,1).
\]
All strict subgraph inequalities pass. In ordered plain terms the exact scalar is
\[
\begin{split}
 -\frac{195131641}{588453465600}
 &+\frac{343001988409}{1716322608000}\zeta(3)
 -\frac{123523493033}{95351256000}\zeta(5)
 +\frac{24149}{7290}\zeta(3)^2
 -\frac{221719}{51840}\zeta(7) \\
 &+\frac{82124657821}{1144215072000}P_{6,4}
 +\frac{20}{3}\zeta(3)^3-\frac{22689293}{1587600}\zeta(9)
 -\frac{3349}{180}\Omega_{10}+\frac{32}{81}\zeta(3)\zeta(5)
 -\frac1{1080}C_{11}.
\end{split}
\]
The additional ordinary \(\zeta(3)\zeta(5)\) term is \(32/81\) after removing the contribution of the displayed \(P_{6,4}\) multiple. The expanded \(C_{11}\) term is
\[
 \frac{172511}{360}\zeta(11)
 +\frac{128}{35}\zeta(2)^3\zeta(5)
 -\frac{192}{25}\zeta(2)^2\zeta(7)
 -288\zeta(2)\zeta(9)-\frac{32}{5}\zeta(5,3,3).
\]
All six ordered choices of the fixed hub pair agree coefficientwise. The replay checks the separate \(P_{6,4}\) multiplier and the full expanded coefficient dictionary. The depth-three MZV occurs with nonzero **formal** coefficient in the fixed algebraic MZV representation; nothing here proves that its real value is independent of other real constants.

A second exact q4 example with hub edges \(01,02\) uses indices \((3,2,3,3,3,3,3,3,3,3,3,3,1,1,1,1,1)\); its ordinary \(\zeta(3)\zeta(5)\) coefficient after removing the identified \(P_{6,4}\) multiple is \(62/15\), and its \(\Omega_{10}\) coefficient is \(-42/11\). Its full vector is checked in the same replay. The example is not a whole-level table.

Run `python3 period_five_stars_weight11_replay.py` for both exact six-anchor witnesses, and `python3 period_five_stars_ordinary11_reference_thin.py <pinned-checkout>` for the 124 reference residue checks.

As an independent normalization and sign check, all five leaves of the full-triangle witness have triangle powers \((1,1,3)\) in eight dimensions. The [positive simplex quadrature](period_five_stars_high_direct.py) integrates the third Feynman parameter using \(\frac12\int_0^1 u^2/[c+(a-c)u]du\), then raises the result to the fifth power before the remaining anchor integration. It gives approximately \(0.00067763058332723\), agreeing with the cold evaluation of the exact combination within \(3\times10^{-14}\). The quadrature does not identify the constants; the residue reduction does.

## Sharpness for two and three extra hub edges

The `--rank-two` and `--rank` replay options verify eleven exact formal coefficient vectors at \(q=4\) for the two-extra-edge and full-hub-triangle graphs, respectively. The determinants, in the generator order displayed above, are
\[
\frac{7734959749}{1974776935219200000000000000},\qquad
\frac{1700563792957}{544850675489141654814720000000000000}.
\]
These are nonzero rational determinants. Hence for either graph the real span of the periods equals the span of the eleven displayed generators at \(q=4\). For every higher integer level, inserting \(U/U\) expresses each lower value as a sum of the convergent upper values, so equality persists for every \(q\ge4\). As throughout, no numerical linear independence of the eleven numbers is needed or claimed.
