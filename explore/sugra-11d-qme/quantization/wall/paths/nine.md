# The ninth bulk test in the trace kernel

Let $K$ denote the [formal skew trace kernel in dimension sixteen](README.md). In the integrated complex of positive jets in five dimensions with $45+h$ derivatives on $h$ vector arguments and the gauge arguments together,
$$
                           H^{23}(K,d_X+d_g)=0 .
$$
This vanishing removes the trace-lifting obstruction at determinant order nine. The [insertion of an earlier wall defect](../inserted.md) is a different term in the physical consistency equation.

## Including all products of traces

Use $A$ for the full open-path resolution of $K$ at a point, with the actual positive gauge differential and the resolution differential. Write $V$ for the single-cycle cochain space, retaining all derivative orders. As a graded module $A$ is free over the graded symmetric algebra on $V$. Indeed the freely chosen cycle components are disjoint from all endpoints of the generator. The differential respects this module structure with the gauge differential on $V$. Let $A_0$ denote the quotient setting every cycle to zero.

To follow products without assigning translations to open paths, resolve this quotient by the Koszul complex on the cycle generators. The terms are
$$
                    A\otimes\Lambda^j V,\qquad j\ge0,
$$
with the graded exterior power and a shift of total degree by $-j$. The Koszul map multiplies by one of the cycles and decreases $j$. Use the ordinary total signs. Freeness proves the augmentation is a quasi-isomorphism to $A_0$, also with the internal differentials. All filtrations here are bounded at fixed derivative weight since each cycle needs at least two letters. Replacing $A$ by $K$ in every term is also a quasi-isomorphism by first taking the internal differential. Thus there is an exact sequence in cohomology from the inclusion of $K$ at $j=0$. In degree $q$ its kernel is supplied by the quotient complex at degree $q-1$. The leading terms of that quotient after taking internal cohomology are
$$
        H^r(K,d_g)\otimes
           \left(\Lambda^j H(V)\right)^{q-1+j-r},\qquad j\ge1 .             \tag{1}
$$
The superscript on the last factor is its gauge degree. In particular if $H^q(A_0)$ is zero in a given spatial type and all terms of (1) with $j\ge2$ vanish there, every class in $H^q(K)$ of this type is a sum of products from $j=1$. To see this, lower the largest $j$ in a representative of the quotient class by subtracting boundaries. At $j=1$ the connecting operation is actual cycle multiplication.

There are just two possible single-cycle cohomologies, the closed two- and four-form jets in degrees two and four. By the [first point calculation](nineteen.md) the gauge degree on $K$ is at least nineteen. We use the following spatial bounds, with $\mu$ a partition on the five derivative directions $E$.
$$
\begin{aligned}
 H^{19}(K)&=\operatorname{Sym} E\otimes(\det E)^3\otimes\operatorname{Sym}^2(\Lambda^2 E),\\
 H^{20}(K)&:\qquad \mu_2\le7,\qquad\mu_3\le6 .
\end{aligned}
$$
The second line is the [one-hole calculation](twenty.md). A closed current adds a vertical strip of its form degree and one horizontal strip for its additional derivatives. For bounds one may take the horizontal strips last, even if this overcounts by ignoring the closedness relation. After $l$ horizontal strips the row at position $i+l$ is no longer than the original row $i$, by Pieri.

## The three largest gauge degrees

1. At $q=21$ the [frame test](frame.md) gives vanishing for $A_0$ after the indicated additional tensor factors. In (1) only $j=1$ with a two-form and $H^{19}(K)$ is possible. That product has third row at most six, since before its two horizontal strips the width is at most $5+1$. It cannot reach the ninth determinant with one exterior two-strip. For the other test use the symmetric summand $\operatorname{Sym}^j E$ of the additional first-jet factors, $j=0,1,2$, as required by the Taylor derivatives of a single vector. Remove that horizontal strip from the eleventh determinant first, then the exterior three- and four-strips. The fourth row must retain length at least nine. The same product is therefore absent.
2. At $q=22$ take point type $(10,10,9,9,9)$, equivalently the tenth determinant with an extra exterior three-strip. In (1) a single cycle can give only $H^{20}(K)$ times one two-form. Its fourth row is at most $6+1=7$. Two cycles require $H^{19}(K)$ times two two-forms. This gives width at most seven before three horizontal strips. Three or more cycles have degree too high. Thus this point type vanishes by the frame test.
3. At $q=23$ take point type $(9^5)$. For $j=3$ the only possibility is $H^{19}(K)$ times three two-forms, of width at most eight before four horizontal strips. For $j=2$ one needs $H^{20}(K)$ times two two-forms. Its fifth row is at most $6+2=8$. Higher $j$ is impossible. By the frame test and (1), the entire point cohomology of this type thus comes from products of $H^{21}(K)$ with a two-form or $H^{19}(K)$ with a four-form. **Now integrate.** Use translation on actual invariant traces to move all additional derivatives off the single cycle and onto the other factor. With the remaining exterior two-strip the first possibility vanishes by step 1. With the remaining exterior four-strip the second has width at most six before just one horizontal strip. This proves the integrated vanishing.

In particular step 3 has not assumed that every class in the no-cycle quotient lifts to $K$. The connecting sequence is used before integration, and the integration by parts is performed on genuine products in $K$.

## Vector arguments and total cohomology

Use [translation freeness](README.md#why-integration-costs-no-additional-gauge-degrees) to compute gauge cohomology first with the vector spectators. For $q=19,h=4$ the first point formula gives width at most $5+4$ before the four symmetric derivative strips of the vectors, after eliminating gauge translations. This cannot supply the thirteenth determinant in the closed four-form presentation of the vectors. With $q=20,h=3$, removing three horizontal and three vertical strips from the twelfth determinant requires second row at least nine, again impossible.

For $q=22,h=1$ write the vector as the divergence of a free skew potential and integrate by parts. The coefficient has precisely the excluded type in step 2. For $q=21,h=2$ consider a closed vector two-cochain on the gauge page. Apply the [polynomial insertion argument](README.md#the-three-terms-in-total-degree-twenty-one). Integrate off the first vector potential and take the second vector of Taylor order $j=0,1,2$. The required gauge type tensored with $\operatorname{Sym}^j E$ must couple to $(\det E)^9\otimes\Lambda^2 E\otimes E$. This is exactly the test in step 1 after dualizing the two polarizations by the volume. All such insertions vanish. Cartan's identity and generation by quadratic and lower fields give vanishing of the closed two-cochain. Lower gauge degrees have no classes. Together with the scalar integral in step 3 this proves the total vanishing.

## Consequence for the bulk

Suppose both local equations have been solved through determinant order eight. As at [order seven](../kernel/transport.md#consequence-for-the-order-seven-bulk-equation), take the reflection-even restriction of the ninth wall identity to $\mathfrak{so}_{16}$ and lift it to formal traces. The error in the lifted identity is a total cocycle of degree twenty-three in $K$. Subtract a primitive by the result above, then project to products of cyclic degree two. The full free-current comparison gives a solution of every ninth bulk equation. The same conclusion holds if the preceding wall contribution has been made a total boundary on this restriction by a closed change of the order-eight bulk solution.

Through five vector arguments alone it suffices that this boundary comparison hold through those vector counts. In the complex modulo six or more vector arguments the identical proof applies. The only use of the outgoing vector equation in the gauge-page vanishing is at two vectors. In particular the result applies to the [five-vector, nine-form equation](../inserted.md#consistency-through-five-vectors) under that restricted hypothesis. Neither the kernel proof nor a formal lifting of the order-eight wall cocycle establishes that hypothesis on its own.
