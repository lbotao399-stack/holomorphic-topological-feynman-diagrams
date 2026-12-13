# Review of the first variation in the flat comparison

I checked the [local criterion](../../explore/sugra-11d-qme/curvature-coupling/walker/local.md)
against the [compact product](../../explore/sugra-11d-qme/curvature-coupling/walker/compact.md)
and [normal charts](../../explore/sugra-11d-qme/curvature-coupling/walker/boundaries.md).
The distinction between the two divergence calculations is important.
Only the physical one needs a global vector.

## What survives the substitution

Work through first order in the elliptic amplitude $c$. The
gravitino antifield has mass one and charge at most two.
One symmetric input $X$ already has charge four. At one derivative
a term involving $X$ must therefore use a holomorphic derivative,
and the output must be in the top charge space. This is the vector
representation up to determinant. At zero amplitude the contribution
is a multiple of $\partial_i X^{ij}=0$. Inserting the elliptic
endomorphism and leaving the derivative on $X$ either traces
the endomorphism, pairs it into $X$, or differentiates along
the fifth coordinate. All three operations vanish on the chosen
field. Thus the background antifield vanishes **as a function**
in each adapted chart, including all jets. Vanishing of its value
only at a normal center would not suffice for a differentiated
antifield term in the physical action.

For constant $c$ write $b$ for the algebraic metric coefficient.
The two diagonal entries $u,v(z^1-u y_1)$ have zero divergence.
The second horizontal field has coefficient $bv(z^1-u y_1)$
in direction two. Differentiating it along the first horizontal
field gives $buv(b-1)$. The reference spinor annihilator is the
null span of the horizontal fields. Its parallelism forces this
purely vertical commutator to vanish. Over dual numbers in $c$,
$b(0)\ne0$ makes $b$ a unit, so $b=1$ including its linear term.
The absence of derivatives from mass-zero outputs extends this
conclusion to variable $c$.

## Why the physical divergence is intrinsic

Take the physical Euler derivative in the gravitino antifield
first. Strip the background volume and denote the result by $L$.
On the background the variations coming from the antifield map
give, in a Walker frame,
$$
 \int \langle L,A(dc)+A_1(X,dc)\rangle\,\mathrm{vol}.
$$
The second coefficient and its first jet vanish at the normal
center since $X=\partial X=0$ there in every direction.
The derivative of the null coframe also vanishes. In particular
the Euler coefficient there equals
$-\operatorname{div}(A^{\mathsf T}L)$ using the metric connection.

This equality at **every** point is sufficient. Normal frames at
a given point use the same parallel special unitary structure,
elliptic plane with its fixed polarization, and real direction.
The constant intertwiner $A$ evaluated on this data is a parallel
bundle tensor. Equivalently it is fixed by the product holonomy.
The vacuum line has the chosen parallel spinor, and changing a
spin frame acts in both factors of the displayed pairing. The
assumption that $L$ is natural on this background therefore
gives one globally defined vector field $A^{\mathsf T}L$.
Integrating its divergence on the closed product gives zero.
This step would require more justification for arbitrary
chart-dependent coefficients of $L$.

## Why the change of map needs no global primitive

Let $T_0$ be the tree map and $T_1$ its first change. Use the
identity of evolutionary fields $Q_{\rm phys}\circ T_0=DT_0\,Q$
on a neighborhood of the tested source jets. With the integrated
physical pairing $\omega$, the extra coefficient from the
undeformed action is $\omega(DT_0 Q,T_1)$ up to the action sign.
At the source solution every jet of $Q$ vanishes. Consequently
differentiating the pairing, either map coefficient, or the
coefficients of the differential operator $DT_0$ gives zero.
The derivative of the expression is exactly
$$
 \omega(DT_0\,\delta Q,T_1)
$$
with the same sign. Intertwining only at the chosen solution
would not yield this identity for arbitrary compactly supported
variations.

The surviving equation variation has components $H_jc$ with
$H_j=\partial_{y_j}+X^{ij}\partial_{z^i}$, for $1\le j\le4$.
Moving all derivatives off these components gives local
coefficients of mass seven. Each $H_j$ has zero divergence.
After one more integration by parts the scalar Euler coefficient
at a normal center has eight derivatives, at least one of which
is antiholomorphic. Every $X$ factor requires two holomorphic
derivatives, leaving at most three factors. A mixed expression
would have a surface occurring exactly once. On such a factor
the independent unitary rotations require two more holomorphic
than antiholomorphic derivatives, and a scalar pairing must
then include a divergence of $X$. Thus only the two scale
weights $8,-8$ remain. The same reasoning applies to a local
tree boundary of the component cocycle.

For either sign,
$$
 65537-256(2^{\pm8}+2^{\mp8})=0,\qquad
 65537-2\cdot256=65025.
$$
Hence the three normalized coefficients in the local criterion
cancel the two possible terms pointwise. No integration of
these chartwise primitives on overlaps is involved. The remaining
unit characteristic integral is nonzero, so the coefficient is
$a\beta/24$ under the stated hypotheses. This verifies the
implication without establishing the existence or normalization
of the required interacting map.

I also reproduced [the local receipt](../../explore/sugra-11d-qme/curvature-coupling/walker/local.json)
with its recorded Python command.
