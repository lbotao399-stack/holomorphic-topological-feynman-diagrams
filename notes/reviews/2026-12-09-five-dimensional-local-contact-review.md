# Independent review of the five-dimensional local-contact revision

## Scope and decision

Reviewed `notes/5d-cs-all-orders/sections/all_orders.tex`, especially Lemma `lem:full-wedge-contacts`, the fixed-order graph bound, and the local hypotheses used in Theorem `thm:all-orders-traceless`. I also read `verification/source-claim-audit.md` and independently reopened the two analytic/obstruction-theory primary sources cited below. No implementation or score was changed.

**Decision:** the added argument closes the specified cochain-level exterior-structure step, and its finite-order and local-germ qualifications are sound. I found no substantive defect in this bounded revision. This supports a small manuscript credit under the unchanged D1 gate; it does not support full publication credit, a new evaluation of all higher periods, or external referee approval.

## Exterior structure before cohomology

For a connected surviving contact, the manuscript's tight equality and Euler identity give

\[
2|E|=3|V|-4,\qquad n=|E|-|V|+1,
\qquad |E|=3n+1,\quad |V|=2n+2.
\]

The extended edge forms have degree three. Extracting all `|E|−1` Schwinger differentials on the total-collision face leaves

\[
3|E|-(|E|-1)=2|E|+1=3(|V|-1)
\]

spatial exterior degrees. Every spatial factor is a difference of endpoint real or antiholomorphic one-forms. Their independent relative space has exactly the displayed dimension. Thus the spatial product is either zero or its full top exterior form. Decomposing any external one-form into its relative part and its base-vertex part kills the former on wedging and leaves precisely its diagonal pullback. Applying this identity to every external factor produces the full exterior product on the diagonal.

This is an identity of the actual differential-form integrand. It applies to all external form degrees and all finite holomorphic derivative decorations, since the latter differentiate coefficients and commute with the constant exterior decomposition. It is not inferred from a chosen scalar/component test or from a cohomology class. Self-loops vanish already under the endpoint-difference pullback; finite holomorphic coefficient derivatives do not change that exterior zero.

## Analytic inputs and locality

[Wang–Williams, arXiv:2407.08667v3](https://arxiv.org/pdf/2407.08667v3), Proposition 3.18 and Corollary 3.19, concern fixed decorated graphs on compactly supported test forms with finite positive upper heat scale. Proposition 3.21 gives zero on non-Laman total faces and a constant-coefficient holomorphic diagonal differential operator on surviving faces, of order at most the edge-decoration order plus `|E|−1`. Proposition 3.22 supplies proper-face factorization. Proposition 3.23 supplies the odd-geometric-loop reflection zero. These pinpoints support exactly the uses made in the revised proof. The manuscript's separate exterior argument supplies the additional full-product statement.

The limiting argument fixes the graph, its finite decorations, the compact test support and finite `L` before using those distributional results. Pullback and contraction are continuous on that test space. It does not require an infinite upper heat scale or a uniform infrared estimate.

[Costello, arXiv:0706.1533v3](https://arxiv.org/pdf/0706.1533), Proposition 12.0.3(3), is a statement about dependence on local germs. Lemma 14.4.2 states the local obstruction/counterterm assertions for sections on an open set; its proof refers to Lemma 12.0.4. The manuscript uses these local assertions, together with the finite-scale Batalin–Vilkovisky curvature identity. It does not invoke an unrestricted global compact-manifold theorem on the noncompact flat spacetime.

## Characters and finiteness at each formal order

After exterior saturation, the three character equations imply

\[
k_\tau+k_1+k_2+\bar k_1+\bar k_2=2w,
\qquad k_i-\bar k_i=w\quad(i=1,2),
\]

and hence

\[
k_\tau+2\bar k_1+2\bar k_2=0,
\qquad k_\tau=\bar k_1=\bar k_2=0,
\qquad k_1=k_2=w.
\]

All counts are nonnegative. The exclusion of transverse derivatives is therefore a cochain-level consequence, rather than a choice of representative after taking cohomology.

The formal order is `w = n + sum of vertex counterterm orders`, so the nonnegative vertex orders imply `0 ≤ n ≤ w`. The tight equalities then bound `|V| ≤ 2w+2` and `|E| ≤ 3w+1`. At fixed `w`, graph incidence data and assignments of vertex orders are finite. The prescribed characters give a finite derivative degree at every vertex order, so distributing these derivatives onto incident kernels and external tests adds only finitely many decorations. Thus the local identities can be summed before the next induction step. This bound concerns the surviving connected contact graphs; it is not an assertion that the entire effective action has bounded arity at fixed loop order.

## Remaining gates

The new proof is an all-order structural statement with explicitly stated analytic inputs, not an extrapolation from the finite replay archive. The existing cohomology calculation and finite-rank specialization remain separate arguments; this review does not re-award them. It does not evaluate new higher-loop periods, identify the single-superfield theory with a cotangent BF twist, specialize a Laurent-series noncommutative theory at zero parameter, or establish convergence in the loop parameter. Author assignment, external referee review and Reader publication remain open as stated in the source audit.
