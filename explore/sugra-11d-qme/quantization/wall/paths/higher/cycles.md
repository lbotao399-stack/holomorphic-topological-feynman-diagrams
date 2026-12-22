# Integration on the quotient by trace factors

Let $K$ be the orthogonal evaluation kernel and $V$ the single-cycle complex, both on positive gauge jets at a point. The [resolution by paths](../README.md) has a no-cycle quotient $A_0$. For bounding integrated gauge cohomology there is a filtration with first terms
$$
 \left(
 H^r(A_0)\otimes\operatorname{Sym}^j H(V)
 \right)\big/\text{total translations},\qquad j\ge0.
                                                               \tag{1}
$$
Here the spatial representation of $H^r(A_0)$ has its actual projective action from the construction below. Additional positive vector jets can be included as spectators. In every term with $j>0$ we may move all additional derivatives off one cycle before testing spatial types. This is useful even if the incoming class has no lift as a product of cocycles in $K$.

## A resolution with two copies of the cycles

Use the [Koszul comparison](../nine.md#including-all-products-of-traces). Let $G$ be the tensor of $K$ with the graded exterior algebra on $V$, shifting the degree by minus one per exterior factor. Its differential consists of gauge splitting and Koszul multiplication of an exterior factor on $K$. The cited comparison gives $H(G)=H(A_0)$ as spatial representations.

Now tensor $G$ with the graded symmetric algebra on a **second** copy of $V$. In the Koszul differential replace multiplication on $K$ by the difference of that multiplication and multiplication in the second copy. The augmentation multiplying the second copy into $K$ and discarding positive exterior degree is a quasi-isomorphism to $K$. In fact with the gauge differential temporarily omitted this is the resolution of a polynomial module by the differences of the two sets of variables. Translating the second variables by their commuting graded actions on $K$ reduces it to the ordinary Koszul contraction, valid for odd variables too with the symmetric resolution in that direction. Equivalently first use a free module for the two-copy diagonal of the symmetric algebra and tensor over the first copy with $K$. This resolution is split over the first copy. Taking gauge cohomology afterwards gives the assertion. At fixed total derivative weight all degrees are bounded.

Both copies here consist of actual cyclic cochains. The total translations and the projective operators of the [translation calculation](../README.md#why-integration-costs-no-additional-gauge-degrees) are derivations on their products and commute with gauge splitting on invariant cochains. Thus the augmentation is translation-equivariant, and so is the filtration by the number of factors in the second copy. The associated differential is the one on $G$ and the gauge differential of the second copy.

To justify (1), include the five-translation Koszul resolution before taking this filtration. On $H(G)$ the projective commutator and positivity argument work unchanged. In detail, use the monomial inner product of the translation calculation on each tensor factor and the induced inner products on the permutation summands. The two operators are adjoints on these cochains and both commute with the differential of $G$. Hence they also preserve the orthogonal representatives of its cohomology in each derivative weight. The commutator on any number of factors has the same total-degree and matrix-unit terms. The derivative degree is at least seventeen from $K$ alone. Thus the positive Koszul degrees vanish by the same exterior-strip estimate. Tensoring a free translation module with any spectators, with diagonal translations, preserves freeness. This proves (1), since the abutment computes the integrated complex by the same argument for $K$. No translation rule on an individual open path was used.

## The degree-twenty-five tests

Use the two- and four-form cycle generators in $H(V)$. Their degrees are two and four, and each supplies one exterior strip and at most one horizontal strip for its additional jets. Write $\mu$ for a spatial shape before adding these strips. In gauge degrees nineteen through twenty-two the no-cycle bounds are
$$
\begin{array}{c|l}
19 & \text{width at most five before one horizontal strip}\\
20 & \mu_2\le7,\quad\mu_3\le6\\
21 & \mu_2\le8\\
22 & \mu_2\le9\quad\text{or}\quad\mu_3\le8 .
\end{array}
$$
The first two follow from [nineteen](../nineteen.md) and [twenty](../twenty.md). For the last two apply the [four-plane calculation](../skew4/). At twenty-two the three-omission case has the sharper alternative in its equation (1). Adding the top determinant cube and at most $5-d+1$ exterior factors gives exactly the last line above.

**Two vectors.** At gauge degree twenty-three, integrate off a skew potential for one vector and insert a polynomial field of degree at most two in the other. The [insertion argument](../vectors/#five-vectors) uses a horizontal strip of size at most two after coupling to the two polarizations. In particular the gauge shape needs fourth row at least ten. The [rectangular test](kostant.md#application-at-determinant-order-ten) excludes the no-cycle term for all three Taylor orders. In (1) before integration, a two-form times degree twenty-one has third row at most nine. A four-form times degree nineteen or two two-forms times degree nineteen has fourth row at most seven. Thus these insertions vanish, so a closed vector cochain is zero by generation.

For clarity, in this insertion step one can use the ordinary cycle filtration of the point resolution to obtain the same pointwise bounds, then apply translation freeness of $H(K)$ to the two vector slots. This avoids any need to lift a transport cocycle to a particular factor of (1).

**One vector.** The required point shape is $(11,11,10,10,10)$. With a single two-form times degree twenty-two, first remove its horizontal strip. The second, third and fourth rows still have length at least ten. A vertical two-strip can lower at most two of them. Thus the earlier shape must have second row at least ten and third row at least nine, excluded by the last line of the table. A four-form times degree twenty or two two-forms times degree twenty gives fifth row at most eight. This leaves only the last two no-cycle rows of the [rectangular test](kostant.md#application-at-determinant-order-ten).

**Scalar integral.** The required shape is $(10^5)$. Use (1) with one cycle stripped of its additional derivatives. A single two-form times degree twenty-three is excluded by the exterior-four frame test in the [same calculation](kostant.md#application-at-determinant-order-ten). A four-form times degree twenty-one has second row at most nine. For two two-forms times degree twenty-one, remove the one remaining horizontal strip. The first four rows must all have length ten. Rows two through four require at least six added boxes, whereas the two exterior strips supply four. In degree nineteen one can have a two-form and a four-form or three two-forms. Even before moving derivatives the width is at most eight before at most four horizontal strips. These cannot reach a fifth row of length ten. Hence only $H^{25}(A_0)$ itself can contribute to this scalar integral.

Together with the [three- and four-vector](../skew4/) and [five- and six-vector](../vectors/) tests this reduces the integrated trace problem to the indicated one-vector and scalar no-cycle terms. The [mixed joining](coupled.md) then excludes the one-vector term. The scalar no-cycle term and the earlier wall insertions are separate conditions.
