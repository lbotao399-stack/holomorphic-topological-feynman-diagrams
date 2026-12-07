# Original currents on graphs with a $K_5$ core

For a connected admissible purely holomorphic bulk graph at balanced rational sources, let $K_\Gamma[W]$ be its oriented projective integral with the finite word $W$ of original current components inserted. If series and parallel moves reduce its scalar graph to $K_5$, then

$$
K_\Gamma[W]\in\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5).
$$

Here $\zeta$ is the Riemann zeta function. At every holomorphic dimension $H\ge2$, every loop number $n\ge6$ and every insertion order $m\ge0$, these graph periods span the displayed space over $\mathbb Q$. At $H=2$, $n=6$, each of the three subdivision shapes already spans it separately at each order.

## Arbitrary sources and original current words

The [spanning-tree expansion](../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals) writes $K_\Gamma[W]$ as a finite rational combination of positive integer scalar periods. Each surviving tree minor has strict convergence on every proper edge set. Integrating a series pair with powers $a,b$ gives the power $a+b$ and factor $B(a,b)$. At denominator power $q$, a parallel pair gives the power $a+b-q$ and factor $B(q-a,q-b)$. Here $B$ is Euler's beta integral. Positivity of each scalar integrand preserves absolute convergence at each move and the beta arguments are positive integers. Apply the [four-dimensional reduction](../k5-boundary/four_dimensions.md) to the resulting convergent $K_5$ period. This proves the inclusion for every rational source and every original word, including insertions on the eliminated edges.

For the three six-loop subdivisions there is a smaller finite formula. Use the reciprocal numerator $Q(g)$ from the [bare calculation](README.md#reading-the-polynomial), retaining the three series fractions until all marks have been inserted. For each marked original edge choose a core spanning tree $\tau_j$. The conditional flow on that edge is affine in the three fractions, as follows by sending each bivalent source along its unique tree path. Its four coefficients are the value at the origin and the differences at the three unit corners. Multiply these affine flows by the bare numerator and integrate the fractions term by term. A power $x^l$ contributes $1/(l+1)$. For a conductance monomial of exponent $\beta$, on a core chain of length $L_c$ the scalar powers are

$$
q=8+m,\qquad
\alpha_c=5-\beta_c+L_c+
\sum_{\substack{1\le j\le m\\\mathrm{insertion\ trees}}}\mathbf1_{c\notin\tau_j}.
$$

Sum the $K_5$ integrals with these powers and the corresponding fraction-integrated coefficients over the $125^m$ ordered tree choices. The bare monomials obey the strict level-eight cuts. On every proper edge set $F$, each insertion tree omits at least the cycle rank of $F$ edges in $F$. Thus every shifted monomial remains convergent at its new level. This uses the same 518,124 candidate bare exponents at every order. The scalar reduction above supplies values beyond the stored tables. [Conditional flows and original edge orientations](README.md#integration-at-arbitrary-balanced-sources)

## Rescaling a single conductance

Take any positive-loop purely holomorphic graph as above. On an original edge $e$ directed from its tail to its head, $b_e$ puts $+1$ at the tail and $-1$ at the head. Suppose the first holomorphic source component equals $b_e$, and put $\rho=y_e^1$, the current on $e$ in that component. All other source components are arbitrary. The tree average gives $\rho$ as the probability that a spanning tree contains $e$, so $0<\rho<1$. A bridge would violate the admissibility inequality on the components of its deletion.

Multiply the conductance of $e$ by $c>0$. Denote the resulting currents by a prime and put $s=c-1$. For every original edge $f$ and component $i$,

$$
(y_f^i)'=y_f^i+\frac{s\,y_e^i}{1+s\rho}
                   \bigl(\mathbf1_{f=e}-y_f^1\bigr).
$$

The correction has zero divergence. At the original conductances subtract the potentials for the dipole multiplied by $s y_e^i/(1+s\rho)$ from the original component-$i$ potentials. This produces the displayed currents at $f\ne e$. On $e$ the new conductance multiplies the potential difference by $c$, giving $(y_e^i)'=c y_e^i/(1+s\rho)$. These are the unique grounded Kirchhoff currents.

Choose $n$ chord currents as independent coordinates in each component, with $e$ one of the chords. In the first component $\rho'=c\rho/(1+s\rho)$, while every other chord current is divided by $1+s\rho$. Its $n$-dimensional Jacobian is $c/(1+s\rho)^{n+1}$. At fixed first component each remaining component transforms linearly with determinant $c/(1+s\rho)$, by ordering the direct chord first. The joint Jacobian is

$$
\frac{c^H}{(1+s\rho)^{n+H}}.
$$

The purely holomorphic density is the pullback of the oriented volume in these chord currents, up to the fixed tree sign. Conductance rescaling is an orientation-preserving change of projective resistance variables. Pulling back the volume gives the identity even where the original current Jacobian vanishes. [Current-volume convention](../../../code/htk/CONVENTIONS.md)

For a product $W$ of $k$ other component currents on $e$ and $h$ first-component currents on edges different from $e$, each direct factor acquires $c/(1+s\rho)$ and each exterior factor $1/(1+s\rho)$. Therefore

$$
K_\Gamma\!\left[W(1+s\rho)^{-(n+H+k+h)}\right]
=(1+s)^{-(H+k)}K_\Gamma[W].
$$

The currents are bounded by their largest tree flows. On $|s|<1$ the power series converges uniformly on every smaller closed disk, so absolute integrability permits coefficient extraction. With $(a)_m=a(a+1)\cdots(a+m-1)$ and $(a)_0=1$,

$$
K_\Gamma[W\rho^m]=
\frac{(H+k)_m}{(n+H+k+h)_m}\,K_\Gamma[W].
$$

For a source component $L b_e$ the corresponding $m$ direct marks contribute the additional factor $L^m$. For $W=1$ the signed pushforward to $\rho$ is the beta density $\rho^{H-1}(1-\rho)^{n-1}/B(H,n)$ times $K_\Gamma[1]$. Both measures have finite total variation on $[0,1]$ and agree on all polynomials, hence on all continuous functions.

## Six-loop integrals

Use the [original segment order](README.md#reading-the-polynomial). In the three rows below the first source component is the unit dipole on the indicated edge. The second component on vertices $0,\ldots,7$ is $(3,-2,3,-2,0,-1,-3,2)$. The last three columns give the coefficients of $1,\zeta(3),\zeta(5)$ in the bare period.

| Subdivided core edges | Dipole edge | $1$ | $\zeta(3)$ | $\zeta(5)$ |
|---|---|---:|---:|---:|
| $01,23,34$ | $0\to2$ | $97028111/914457600$ | $1724063/5443200$ | $-49663/105840$ |
| $01,02,12$ | $0\to3$ | $-5079989/60963840$ | $-37589/151200$ | $361/980$ |
| $01,12,23$ | $0\to2$ | $-6302881/29030400$ | $-6719287/12700800$ | $7237/8820$ |

Every entry at order $m$ is the corresponding entry of this table times $(2)_m/(8)_m$. In particular the factors at orders two and three are $1/12$ and $1/30$. The determinant of the three bare coefficient rows is $-4579368767359/11707257830768640000$.

A second integration starts from the original reciprocal numerator, expands it in monomials and retains the power $a$ on the unsplit dipole edge. In a projective chart fixing a different time, Kirchhoff's polynomial is $U=U_0+t_e U_1$. Here $U_0$ sums the cotree monomials of trees containing $e$ and $\rho=U_0/U$. With the other positive times fixed,

$$
\int_0^\infty \frac{t_e^{a-1}U_0^m}{(U_0+t_eU_1)^{q+m}}\,dt_e
=U_0^{a-q}U_1^{-a}B(a,q+m-a).
$$

Division by the bare integral at $m=0$ gives $(q-a)_m/(q)_m$. At $q=8$ the three polynomials have 77,472, 35,086 and 43,208 nonzero monomials, respectively. Every one has $a=6$. The verifier integrates these coefficients with the original level-eight table. A separate evaluation uses the stored source-polynomial weights. The two evaluations agree through orders $0,1,2,3,12,100$. As a check at level ten, expand both factors of $U_0$ on the scalar input $(6,4,5,5,5,4,5,5,4,5)$, marking its first edge. All $50^2$ terms, in 189 distinct orbits, are integrated by Gram lowering to level nine. Their sum is $1/12$ of the level-eight value in all three channels. [Reconstruction bounds and exact integrals](dipole_checks.json)

## Sharpness in every dimension and loop order

On each individual shape the dipole row, the historical full-source row, and a third bare row span the three constants. The third is the bivalent-source row for the two path shapes and the first [opposite-source row](triangle_response.json) for the triangle. The three rational coefficient determinants, in the table's graph order, are

$$
-\frac{19981420174823273}{301043772791193600000000},\qquad
-\frac{100144123137923}{3097158156288000000},\qquad
-\frac{516761338211147333}{175608867461529600000000}.
$$

Inverting each rational matrix expresses $1,\zeta(3),\zeta(5)$ as rational combinations of physical periods. This is an equality of spans and uses no independence assumption on the zeta values. At any nonzero source component, the integrated vertex equation expresses its product with an order-$m$ period as a signed sum of order-$(m+1)$ periods on that same graph. Division by the component and iteration give equality at every order on each shape.

The [cotree subdivision identity](../../ht-families/dimension_raise.md) expresses a parent bare period as an integer signed sum of periods one dimension higher. The [parallel-path identity](../../ht-families/README.md#raising-the-loop-order-at-fixed-holomorphic-dimension) expresses it as a rational combination of bare periods one loop higher at fixed $H\ge2$. Both operations preserve admissibility. Suppressing the new degree-two vertices and merging the resulting parallel pair recovers the parent's scalar reduction. Thus the lower span persists at each $H\ge2$ and each $n\ge6$. The vertex equation again raises the insertion order, and the finite scalar reduction gives the matching upper bound.

The [ordinary bulk evaluator](../../../code/htk/bulk_kernels.py) applies the dipole formula to compatible pure or mixed current words in automatic mode. For a six-loop source file the existing source-polynomial evaluator also accepts an original edge, component and power. In the triangle row these are edge 4 and component 0 in zero-based order.

~~~sh
python3 explore/circuit-general/six-loop-source-polynomials/source_polynomial.py triangle sources.json --dipole 4 0 12
python3 explore/circuit-general/six-loop-source-polynomials/check_dipole.py
~~~
