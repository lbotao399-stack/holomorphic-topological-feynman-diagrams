# Matching the orthogonal cubic and quintic interactions

Take the [orthogonal primary solution](../../../../type-i/orthogonal/) on the fivefold. The top polyvector has no internal edge and can be set to zero. Use $A,X,b$ and the [slab normalization](../../../walls/slab.md#disk-and-loop-units). In particular for wall parameter $t$ at $g=1$ the closed inverse pairing acts with coefficient $t$, the transport uses $B=\operatorname{tr}_{32}$ and the loop parameter is $\hbar_{10}=\hbar/t$. These choices are allowed in the orthogonal construction. Its two first-disk factors are free up to their product. The two-gauge closed variation has coefficient $t$, and the polarized four-gauge closed variation has coefficient $4t$. Their product obeys
$$
             4t^2=-\frac{\hbar_{10}}{2(2\pi i)^5}.
$$
The sign uses $c=-A$ in the ordered disk convention.

Let $n$ be string order, $h,r,q$ the numbers of vectors, two-forms and gauge inputs, and $j$ the number of nonempty open traces. Set $N=n-h$. Then the length, derivative and trace counts on interactions give
$$
 h+r+q=2N+3,\qquad
 \#\partial=5N+h-2r,\qquad
 j+r\le N+1.
$$
A closed edge removes one vector and reduces string order by one, so $N$ adds on contacts with one extra unit per loop. The only possible negative order is $N=-1$. It would have $h=1$, $r=q=0$ and derivative count $-4$. This excludes it.

## Cubic terms

At $N=0$ there is just the gauge cubic, the transport $XAA$, the sphere $bXX$ and the vector cubic. The putative single gauge letter has vanishing trace. The first two terms are fixed by the starting disks. There are no derivatives on the sphere and its coefficient is forced by the two-gauge two-vector equation. Indeed the two-transport open sewing is fixed and the closed sewing of the sphere with the transport is nonzero. To see the latter use $e^1,e^2$ as gauge momenta, $-e^2,-e^1$ as vector momenta and the first two dual coordinate vectors in order as transverse polarizations. The current evaluation gives $1$ on the two polarizations for unit colour pairing. Hence the coefficient agrees with the slab solution, namely $1/(2t)$ on $b(X,X)$.

For the three-vector cubic there is a single integrated symbol up to scale by transversality and conservation on three waves. The [two six-input tests](../../../../type-i/gravity/classification.md#two-tests-insensitive-to-the-quintic) give $B=-6b_2 C_2/60$ for its coefficient $b_2$, with $C_2=30B$. Thus $b_2=-1/3$ as on the two ends.

## Quintic terms

At $N=1$ no term without $b$ survives. It would require a five-determinant on four independent momenta. Two $b$ slots force $q=0$ by the trace bound. For one $b$ the possible gauge counts are $0,2,3,4$. A single $b$ can be represented by $p_b\wedge v$ on its momentum $p_b$. The determinant must contain $v$ and four momenta. Indeed five momenta without $v$ give zero by conservation. Up to sign all choices of the four momenta coincide. In particular the determinant extracts the alternating sign under permutations of the gauge slots. For $q=3$ the colour is already alternating. The one remaining vector pairing would have to supply the alternating character on the three gauge slots. It is in the permutation representation on those slots by conservation and transversality, so this channel is zero.

For a gauge argument $U$ and tangent argument $R$ put $p=\operatorname{tr}R^2$, $u=\operatorname{tr}R^4$. The target is the coupling of $tC/6$, $b=\partial C$, to the polarization of
$$
                  \operatorname{tr}_{32} U^4-\tfrac14 B(U,U)p
                              +\tfrac18 p^2+\tfrac14 u .
$$
Use $\partial A$ for $U$ and $\partial JX$ for $R$ with $JX$ the Jacobian. The [six-field equation](../../../../type-i/gravity/classification.md#sufficiency-and-the-four-couplings) proves the projection with no external $b$. With positive $b$ count the hexagon is zero. Every $bXX$ vertex requires at least one internal vector, and an external $b$ there requires two. There are only as many internal vector ends as internal $b$ ends. Thus a hexagon cannot have external $b$. The gauge and transport differential of the displayed quintic vanishes on integration. On $\partial A$ the extra gauge term is a commutator, and on $\partial JX$ the extra term beyond transport is a commutator with $JX$. Both drop out of the invariant polynomial. The transport of $C$ is defined modulo a gradient, harmless since the polynomial is closed. The remaining differential substitutes the gauge and gravitational currents for $b$ and has no external $b$. Hence the target solves the full first-order equation.

The four-gauge term has string order one and is exactly the first disk. The two-gauge colour is unique and detected on a single nonisotropic line. Thus the [rank-ten comparison](../../../../type-i/gravity/classification.md#testing-arbitrary-quintics) controls the whole allowed even, one-$b$ sector. Its single kernel is the [variation of the quartic generator](../../../../type-i/gravity/exchange.md). Apply the full local generator flow at $N=1$ with the required scalar multiple, keeping the induced higher terms. The generator has two vectors and two two-forms and no gauge slot. This preserves positive gauge jets at $N\ge2$. At tree level its sewing with a first disk differentiates the disk current, leaving only positive gauge jets. At positive loops the constant gauge insertion in the gauge cubic removes a time direction by the heat semigroup, and the constant gauge insertion on a first disk is killed by transversality or by putting the spectator on an internal open leg. Higher vertices obey the same gauge condition. These statements use no positivity requirement on the vector jets.

The remaining quintic difference can only be $b^2 X^3$. Project its homogeneous equation to $q=2,r=1,h=3$. The sole operation substitutes $B(\partial A\wedge\partial A)/2$ into one of the two form slots. This is injective, since with total gauge momentum fixed the relative momentum gives a free potential polarization. The factor from the two alternating slots is nonzero. This eliminates the difference and fixes the entire quintic.
