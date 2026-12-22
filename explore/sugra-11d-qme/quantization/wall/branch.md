# Returning to the calibrated branch

The auxiliary wall equations give the first three **unrestricted** equations in the [fourth-order criterion](../../curvature-coupling/fourth-order/affine/). The primitive uses polynomial jets at the constant-form origin. In particular its vector and form momenta need not lie in a proper subspace.

## Grading and the two different truncations

Set $g=1$ temporarily. Take the [initial data](initial.md) and use the bulk projection of the [wall induction](heat.md#solving-the-equations-in-the-order-detected-at-the-wall) through determinant order $n=5$, then use the [projected equation](projection.md) for the bulk at $n=6$. Write $m$ for the power of $t$, $w$ for the number of potential flags and $h$ for the number of vector flags. On a bulk interaction and its bulk defect respectively,
$$
 h+w=m+3,\quad h+w=m+4,\qquad
 n=(m+w-1)/2 .
$$
Both have principal weight $5(m-1)$ before the translation comparison. Indeed their total derivative count on vector and potential fields is $5n+h-w$. The degree in the ordinary polynomial Chevalley–Eilenberg complex is $m+8$ for an interaction and $m+9$ for its defect. Principal weight there is $P=5(m-3)$.

The auxiliary action has no additional term of power zero. The $n\ge2$ interactions have $w\le n+2$ and $m=2n+1-w\ge n-1$. Thus each strictly positive power can be compared first at its lowest form count. Both $n$ and $m$ are additive on tree contractions, and a bulk contact at $l$ loops adds $l$ and $3l$ respectively. Only even loop numbers occur. Truncation at $n=6$ therefore permits *all* the following operations modulo higher $n$, including those carried out in increasing $m$.

For precision, use the integrated algebra with each vector differentiated, with unconstrained closed form jets, and with total derivatives divided out. The phrase "closed form jets" imposes the exterior Bianchi identity, allowing arbitrary constant forms. The negative Lie action is $d_0$, preserving $w$. The other piece $d_2$ of $Q_1$ replaces a vector by $(F\wedge F)^\sharp/2$, raising $w$ by two and $n$ by one. Here $Q_1$ denotes $Q_g$ at unit coupling.

### Translation comparison at fixed count

At $n\ge2$ the five-translation identification with ordinary cohomology holds also for $d_0$ at fixed $w$, down to the small arities used here. To see this, filter ordinary cochains by the number of vector ghosts of strictly positive Taylor order. At fixed $w$ the preserving differential is translation transport, with the exterior translation degree reversed by the volume. At $5-j$ translations the other vector slots number $h+j$. At the specified weight the total translation Koszul weight, including $j$ from the resolution, equals
$$
 \frac{P+2(h+5)+w}{2}+4(h+j)+2w+j=5(n+h+j).
$$
This is greater than $5+4(h+j)$. The [syzygy calculation](current.md#integration-and-gradient-shifts) with vector truncation one leaves only $j=0$. The induced differential is precisely the integrated one. In dual terms, the bracket on the five-translation product discards the returned translation by the zero trace identity in the [chain comparison](../../curvature-coupling/third-order/constant-forms/tower/translation.md#1-five-translations-on-chains). The filtration is finite in each degree. In particular the comparison respects the positivity of vector derivatives on the primitive. The projection of ordinary cochains to the integrated coefficient of all five translations also intertwines $d_2$, up to the common orientation sign. A contribution returning a translation under $d_2$ would require six translations in the original coefficient.

For any retained interval of form counts take the quotient by the counts above the interval, starting with the subcomplex at its lower end. Filter by $w$. The top-translation projection is a chain map on this quotient. The preceding $d_0$ calculation is a quasi-isomorphism on each associated graded piece for $n\ge2$. The filtration is finite, so the projection is a quasi-isomorphism on the whole interval. Thus a simultaneous integrated boundary at $w=1,3,5$ for $m=8$ gives a simultaneous ordinary polynomial boundary, in the absolute model permitted by the [criterion](../../curvature-coupling/fourth-order/affine/). The same comparison applies in the reverse direction when using the extension lemma below.

### Changing the representative

Only the bulk projection is used from this point on. For an odd local generator $G$ the infinitesimal transformation of a bulk input $S$ is $R'_S G$, where $R$ is the full interior defect including its heat operations. The [local consistency identity](../scales.md) gives $R'_S R(S)=0$. Differentiating in $G$ shows that the new defect derivative is linear in the old defect, by graded symmetry of $R''$. Thus flowing for unit parameter preserves zero defect through any common determinant cutoff when all generator components have nonnegative $n$. More explicitly the differential equation for the defect has zero initial data in the quotient by higher $n$. The solution for the input is found successively in $t$ since each generator below has strictly positive $m$. At its own power the change is $Q_1G$. One may choose the sign of $G$ to subtract a given boundary. For fixed $w$ the $d_2$ change is at the next determinant order.

A generator has one fewer vector than the interaction it changes and one fewer derivative. Its $m,n,w$ agree with that interaction. The grading rules follow for the marked contact by replacing one input with this generator. Positive vector jets and dependence on field strengths are preserved by the [insertion argument](heat.md#relative-tests-in-the-wall-operation). At tree level the two cubics together give $Q_1G$ by the integrated Lie action and the quadratic form action. A higher contact has only field strengths on remaining potential flags by the [polarized cubic variation](../../curvature-coupling/fourth-order/#strict-reduction-and-translations). Hence these transformations take place inside the strict integrated algebra. There is no need to transform the wall after projecting.

## The first six powers

At each step the lower powers already coincide with the desired input. The difference at the indicated power is therefore closed in every retained component, by the bulk equation. Write the desired input through this range as
$$
 I+\lambda J+\lambda^2 K-\hbar^2 B .
$$

* **$m=1$.** Only $w=4$ can occur by initialization. Its ordinary vector degree is five and $P=-10$. The [rank-four argument](../../curvature-coupling/fourth-order/affine/RANK4.md) applies since $P+5w=10$. Rank-two support begins in degree six and the origin in degree ten. Hence the fixed-count class vanishes. There is no incoming integrated symbol with a negative number of vectors. Equivalently a four-wave polynomial would need both five-determinants to contain all three independent momenta and two normal covectors. Exchanging the two covectors in the same determinant reverses the expression while the momentum factor is squared and the potential slots symmetric.
* **$m=2$.** The component $w=1$ is fixed by initialization. For the difference at $w=3,5$ the ordinary vector degrees are seven and five at $P=-5$. The [support bounds](extension.md#reduction-to-a-scalar) give zero fixed-count cohomology, since $P+5w>0$ and the degree-five test does not need $P\ne-w$. Match $J$ successively. All its components occur by $n=3$.
* **$m=3$.** The pure vector term is zero by initialization. At $w=2$ the [six-field computation](../../collaboration/current_complex/README.md#finite-one-loop-counterterms-on-the-divergence-free-detector) gives $83-80-3=0$. The primitive in that calculation has three vectors and two potentials. Each of its two determinants contains four of the five conserving momenta and one potential polarization. Any omitted momentum can replace any chosen momentum by conservation, with a sign. Hence inserting a constant vector or a gradient gives zero. The [simultaneous jet comparison](current.md#integration-and-gradient-shifts) realizes these generators with differentiated vectors and field strengths. Remove this boundary first. At $w=4,6$ the ordinary vector degrees are seven and five at $P=0$, so the same support bounds apply. This removes the full third power, through $n=4$. Its induced change at the sixth power must be kept.
* **$m=4$.** The full difference from $\lambda^2 K$ is closed, because the largest count is seven at $n=5$. Its class is in $H^7(A')_{15}=0$ by the [seven-input comparison](../../curvature-coupling/third-order/constant-forms/tower/translation_seven.md), where $A'$ denotes the integrated algebra with constant-vector insertion zero. Match the specified $K$.
* **$m=5$.** The terms through $w=6$ form a truncated cocycle. At $w=8$ its missing equation has ordinary vector degree six at $P=10$. Thus it extends by the [fixed-count vanishing](extension.md). The following equation has no vector available for the quadratic substitution. The [weight-ten theorem](../../curvature-coupling/weight-ten/) and [translation comparison](../../curvature-coupling/third-order/constant-forms/tower/translation.md) give $H^8(A')_{20}=0$. Remove the cocycle at all retained counts. This step can also be omitted for the eighth power, since its only possible odd partners have powers one and three.
* **$m=6$.** The two-loop contact is the same for both inputs. Their difference through $w=5$ is closed. At $P=15$ the next two equations have ordinary vector degrees eight and six. The [extension lemma](extension.md#the-missing-tail-of-a-difference) fills them. The resulting cocycle lies in $H^9(A')_{25}=H^{14}(E(5|10))_{15}=0$ by the [degree-fourteen calculation](../../curvature-coupling/third-order/uniqueness/ambiguity.md). Its primitive matches the chosen $-\hbar^2 B$ through $w=5$. At $n=6$ use the actual additional component at $w=7$ and extend only at $w=9$. The corresponding right side is closed of vector degree six. The same proof gives agreement also at $w=7$.

All comparisons are with the physical *coefficients*, so no arbitrary scalar multiple of $J$ remains. A completion used for one of these differences need only satisfy its linear cocycle equation. Its components beyond the determinant cutoff never enter the transferred master equation.

## Eighth power

At $m=8$ the bulk range contains $w=1,3,5$. The odd–odd tree terms would involve $(1,7)$ or $(3,5)$, each with a zero factor. The two-loop insertion uses power two, and no higher-loop operation can occur. At each retained form count the lower vertices are exactly the required ones. With $u=\hbar^2$, divide the eighth-power interaction by $-\lambda u$ at unit coupling, meaning the ratio of its scalar $t^8$ coefficients, and call the resulting components $C_1,C_3,C_5$. The equations are
$$
 \boxed{\displaystyle d_0 C_1=(R_4)_1,\qquad d_0 C_3=(R_4)_3-d_2 C_1,\qquad d_0 C_5=(R_4)_5-d_2 C_3.}
$$
Here
$$
 R_4=\mathcal O'_2(I)J-\{J,B\}+
           \frac{\{K,K\}}{28\,311\,552\pi^{10}} .
$$
Each lower coefficient is shared by the adjacent equations. This is a polynomial existence proof via finite-dimensional splittings at each determinant order. It does not evaluate every coefficient of the three symbols. Restore $g$ on $C_w$ by $g^{1+(w-1)/2}$ and on the last term of $R_4$ by the coefficient in the [fourth-order equation](../../curvature-coupling/fourth-order/). This has no pole in $g$. These three steps do not yet impose all ten constant two-form actions on a common completed primitive.

The same comparison through $m=6$ applies at any higher determinant cutoff. At $m=8$ the next count is $w=7$ at $n=7$. After this, the [affine tail](../../curvature-coupling/fourth-order/affine/) and [Ward comparison](../../curvature-coupling/third-order/constant-forms/tower/translation.md) would apply.
