# Two vectors in sheaf degree one

Take $M=H^1(\mathcal H^{16})$ on the [first-jet lattice](lattice.md) at determinant nine in the physical permutation sign. On the relative point complex with the lower vector terms removed, a restriction $G:K_2\to M$ satisfying the [three-quadratic equation](third-bracket.md) is of the form
$$
             G=\left.(\mathcal L_X F(Y)-\mathcal L_Y F(X))\right|_{K_2}.
$$
Here $K_2$ is the kernel of the quadratic bracket and $F$ is a linear-equivariant quadratic restriction. In particular the relative second cohomology vanishes. We use all jets of the closed currents.

## Lattice support at two and three quadratics

Filter by the number of currents, taking the first nonzero count of $G$. As in [the lattice calculation](lattice.md#current-count-and-the-finite-range), let $s,r$ count the positive-derivative currents $D,C_4$ and set
$$
                n=s+r,\qquad q'=16-2s-4r .
$$
The passive shape $\lambda$ at $q'$ includes the constant currents. Its width is at most $q'/2$. At $j=2,3$ quadratic arguments and $n<5$, remove the $n$ horizontal momentum strips of the currents. The first $5-n$ rows of the remaining shape must reach length nine each, since transferring the vector outputs to the target can only add boxes. Counting the current potential columns and the lower quadratic indices gives
$$
             9(5-n)\le q'+s+3r+2j=16-n+2j .
$$
Thus $n\ge4$ at two quadratics and $n\ge3$ at three. In either case $q'\le10$. At $q'=10$ there are precisely three positive two-forms. Their potential boxes and the six lower field labels force $\lambda_1+\lambda_2\ge9$, hence $\lambda_1\ge5$.

The [exact lattice ranks](lattice.log) cover all these positions. Consequently the comparison with no new closures and the full old current tensor maps onto the associated current count with zero extra kernel on the outgoing restriction. A linear-equivariant lift of $G$ to this tensor therefore still satisfies the equation on $K_3$. By [extension of the double restriction](third-bracket.md#extension-and-detection), it suffices to prove vanishing of the relative point cohomology in degree two of the separated tensor.

## The permutation sign at zero open degree

Now count **all** existing currents by $s,r$, with open degree
$$
                      q=16-2s-4r .
$$
At $q=0$ the open multiplicity in the comparison is $H^1(\mathcal O(-18))$. It has first rotation spin eight, second spin zero. Permutation acts on this factor through the [signed rotations](saturation.md#alternation). The current slots are fixed. There is no spinor momentum in these representatives. More generally a change of eliminated momentum in a restriction to two quadratics can only use lower Taylor orders on vector arguments, which vanish in relative representatives.

In the harmonic-polynomial realization of spin eight, even flips require every exponent to be even, since they induce all determinant-one diagonal sign changes on the three coordinates. Thus in coordinates $x,y,z$ on the rotation space one obtains a degree-four polynomial in $x^2,y^2,z^2$. The permutation sign requires it to alternate in these three variables. Indeed the quotient of the spinor permutation group acting on the three pairings is $S_3$, with double transpositions in the kernel and transpositions inducing transpositions. The alternating polynomial is the Vandermonde times a symmetric linear polynomial, hence is divisible by $x^2+y^2+z^2$. Its harmonic class is zero. This excludes the entire $q=0$ position. There is also a proof without the sign. For $q=0$, $s>0$, the rank-four test below still applies. At $s=0$, $r=4$, the four potential columns and four lower quadratic indices give width at most eight before the four current strips, too small for the double restriction.

## Positive open degree

At $q>0$ we have $q\ge2$. The restriction at two quadratics needs $s+r\ge4$ by the preceding support bound. If $s=0$ this would give $4r\ge16$, impossible. Thus $s>0$, and $r\le3$. The passive coefficient is a linear subquotient of tensor products of exterior words of lengths two through five, with no further symmetric strip. The [rank-four stabilizer estimate](stabilizer.md) at $Q=16,j=2$ applies to all these cases. It gives the required relative vanishing.

Take the one-cochain primitive, project to the associated count, lift equivariantly to the filtered term and subtract its actual action on $K_2$. This increases the least remaining current count and preserves the outgoing equation. Averaging may impose the permutation sign throughout. The filtration is finite, proving the displayed statement. For a closed relative two-cochain on $M$ the [detection argument](third-bracket.md#extension-and-detection) now removes all vector orders.
