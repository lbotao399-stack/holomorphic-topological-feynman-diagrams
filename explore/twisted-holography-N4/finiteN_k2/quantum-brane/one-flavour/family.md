# Quantum cohomology in all five threshold charges

At physical rank two fix the six sums of each odd-coordinate count with each holomorphic jet count to be four. The possible charges are
$$
 (4-r,4-r,4-r;r,r),\qquad 0\le r\le4.
$$
The [physical fan differential](../README.md) preserves these six sums. On the direct sum of these charges its quantum cohomology has dimension **1,333 for traceless letters** and **75,531 for full matrix letters**. The numbers hold at any fixed numerical loop parameter in characteristic zero. Over the polynomial and formal power series rings in that parameter they are free ranks.

**Every physical quantum cycle here is the normalized Berezin image of a closed one-flavour cochain.** This includes arbitrary representatives, even those with central letters. The statement persists at every positive flavour number. It is a surjectivity result and does not assert that the auxiliary kernel vanishes. It uses the gauged differential based on the absolute boundary fan prescription.

## Dimensions

If $\ell$ is the word length, assign degree $\ell+r$. The order-$n$ fan maps $(r,\ell)$ to $(r+n,\ell+1-n)$ and raises this degree by one. The following are the quantum cohomology dimensions.

| Degree | Traceless | Full matrices |
|---:|---:|---:|
| 4 | 0 | 9 |
| 5 | 4 | 383 |
| 6 | 132 | 4,002 |
| 7 | 354 | 15,624 |
| 8 | 640 | 25,945 |
| 9 | 158 | 19,901 |
| 10 | 34 | 7,744 |
| 11 | 10 | 1,718 |
| 12 | 1 | 205 |
| Sum | 1,333 | 75,531 |
| Alternating sum | 281 | 279 |

There are no other degrees. The alternating sums agree with the [charge count](../../threshold-quantum/s1_spin_counts.json). A complete list of the dimensions by **leading** charge and degree follows. The convention for each row is the degree order $4,5,6,7,8,9,10,11,12$.

| $r$ | Traceless | Full matrices |
|---:|---|---|
| 0 | 0, 0, 1, 1, 4, 0, 4, 0, 1 | 1, 9, 53, 183, 348, 449, 412, 239, 63 |
| 1 | 0, 0, 0, 172, 0, 109, 0, 10, 0 | 2, 90, 1032, 4281, 7691, 7122, 3726, 1062, 128 |
| 2 | 0, 0, 130, 0, 632, 0, 30, 0, 0 | 5, 216, 2267, 8908, 14594, 10399, 3258, 409, 14 |
| 3 | 0, 4, 0, 181, 0, 49, 0, 0, 0 | 1, 67, 638, 2215, 3264, 1906, 346, 8, 0 |
| 4 | 0, 0, 1, 0, 4, 0, 0, 0, 0 | 0, 1, 12, 37, 48, 25, 2, 0, 0 |

In particular the leading graded dimensions are $11,291,792,234,5$ and $1757,25134,40070,8445,125$. The positive-order differential mixes rows, so the row decomposition refers to the filtration by increasing minimum $r$.

## Proof of the classical spanning statement

The [derivative-free calculation](../../threshold/README.md#cohomology-and-surjectivity-in-the-charge-sector) handles $r=0$. It gives central letters, products of centered quadratic trace cycles, and one extra threshold class. For $1\le r\le4$ we need only the first two types.

Split off the scalar part of every matrix letter. The physical differential, including the higher fans, acts only on the traceless letters. Indeed a central input on a positive fan contributes a central generator inside a commutator, and a central output meets a commutator in a trace. In the classical variation this is the tracelessness of a graded commutator. The central factor is therefore the free graded-commutative algebra on the scalar letters with zero differential. This argument also identifies the traceless complex as a direct summand. To reconstruct full matrices one needs all residual traceless charges allowed by the central monomials. We test **every** five-tuple componentwise below one of the four displayed positive shifts, including zero. Permutation of the three odd directions and permutation of the two even directions preserve the classical problem. Sorting the two sets of counts separately leaves 111 cases. Including the unshifted box gives 126 cases in all.

Here is the rank argument at such a charge and length. Let $d_\ell$ be the dimension of invariant cochains, $b_\ell$ the rank of the map from length $\ell$ to $\ell+1$, and $a_\ell$ the dimension of the span of products of free quadratic cycles evaluated on diagonal traceless matrices. Then
$$
 a_\ell\ \le\ \dim H_\ell(Q_0)
        =d_\ell-b_{\ell-1}-b_\ell.
$$
In fact the classical variation vanishes on diagonal fields because the matrix entries belong to a supercommutative ring and the superfield is odd. All boundaries consequently vanish there. In particular the diagonal test is used for a lower bound only. The threshold class at $r=0$ illustrates why injectivity should not be assumed.

The [calculation](family.py) counts $d_\ell$ as the difference between weight-zero and weight-one multiplicities for the colour Cartan action on traceless matrices. For $b_\ell$ it constructs products of traces with at most one cubic trace, reaches the exact dimension with independent matrix-entry columns, and applies $Q_0$ with its graded signs. Each rank is tested modulo $2147483647$. A modular nonzero minor supplies a rational lower bound.

For $a_\ell$ it solves the quadratic kernel in free cyclic words over the rationals and clears denominators. The [all-jet calculation](quadratic.md) identifies the generators as Taylor coefficients of traces of pairs of derivatives of the superfield. The four shifted charge boxes contain $97,241,257,16$ independent quadratic combinations. The unshifted box contains 17. They are exactly quantum closed. The script also tests the complete first fan in components for the 83 distinct generator combinations whose three odd counts are positive. All other first fans vanish by charge and higher fans have too many spokes.

On the diagonal, replace each letter by a scalar variable times $\operatorname{diag}(1,-1)$. Each quadratic trace is then twice the scalar product. The code omits the invertible factor two and starts with the constant one. In increasing total weight, multiply every quadratic generator by a basis of earlier products in the residual weight. Row reduction after each multiplication suffices by bilinearity. This gives modular lower bounds on $a_\ell$ in every length. The three modular lower bounds add to $d_\ell$ in every one of the 111 shifted cases at every length. Hence all the ranks are exact over the rationals. In particular **all the shifted traceless cohomology is generated by the indicated products**, and all odd lengths there have zero cohomology.

To restore the central factor, for a letter of weight $w$ multiply the generating function by $1+t x^w$ if odd and by $(1-t x^w)^{-1}$ if even. The variable $t$ counts length and $x^w$ records the five counts. Each weight contains finitely many terms. The resulting full cochain dimensions also agree directly with the Cartan multiplicities using two weight-zero entries. The [rank file](family.json) records dimensions, outgoing ranks and cohomology at every length.

## Quantum lifts and absence of further relations

At every shift, replace a product of quadratic cycles and central letters by the corresponding iterated marked product, with any fixed bracketing. The graded Leibniz rule gives a physical quantum cycle with exactly that leading term, and the same statement holds before imposing finite-rank trace identities. By the [vacuum argument](README.md#the-other-1756-classes) multiplying by the square of the empty meson gives a closed relative lift. Its normalized image is the required cycle. The remaining class is supplied by the [one-flavour construction](README.md#closing-the-complete-operator) with the [centered bilinear](prescribed.md#a-centered-starting-point). These constructions preserve degree by the current and letter count in that calculation.

For precision, choose any basis of classical cohomology in each charge among these representatives. Map their direct sum with zero differential to the physical quantum complex by the just-constructed cycles. Give both sides the filtration by minimum $r$. The map on graded pieces induces an isomorphism in cohomology because the graded physical differential is $Q_0$. There are five filtration steps. Induction with the exact sequences for consecutive steps gives an isomorphism in cohomology for the full map. This also works over the polynomial or power series coefficient ring by extension of the split classical vector spaces. The cycle formulas can be taken rational since the finite lifting equations for their classical leading terms have rational coefficients and a solution.

Finally the statement at the level of physical representatives follows from the chain map. Subtract a sum of normalized images of the chosen lifted cycles. The remainder is a physical boundary $qP$. Write $P$ using invariant traces and choose any free trace representative $\widetilde P$. The relative boundary $D(m^2\widetilde P)$, with $m=\bar\psi\psi$, has normalized image $qP$. Adding it gives exact equality of cochains. The [relative stabilization](../README.md#descent-before-imposing-physical-trace-identities) multiplies the unnormalized image by $2!$ at every additional flavour.

## Reproduction

Run `python -B family.py` for the four shifted sectors and all their subcharges. Add `--dense` to recompute the [9,530 by 6,318 matrix rank](../../threshold-quantum/s2_H_2_2_2_2_2_l6_p2147483647.json) with python-flint. The default replay reads this one archived rank. The [independent check](../../../../../notes/reviews/2026-12-13-one-flavour.md) recomputes it in different coordinates at a different prime. The script also recomputes the fifteen additional unshifted cases and compares the leading row with [the rational boundary ranks](../../threshold/boundary_ranks.json). Use `python -B family.py --write` to regenerate the rank file. An interrupted regeneration can be continued with `--write --resume` after preserving `family.partial`.
