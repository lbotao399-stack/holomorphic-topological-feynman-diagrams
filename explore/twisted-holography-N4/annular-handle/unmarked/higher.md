# A protected obstruction beyond the quadratic current

Use [the normal Laurent convention and secondary bracket](protected.md).
Consider the two genuine single gravitons
$$
 A_p=\operatorname{Tr}((\gamma^1)^p),\qquad
 B_q=\operatorname{Tr}(\beta_1(\gamma^2)^{q-1}),\qquad
 p\ge2,\quad q\ge2.
$$
Let $m=p+q-2$ and take gauge rank $N\ge m$.
Their secondary bracket is a nonzero protected cohomology class
at every such rank. For $q=2$ the regular flavour symmetry
recovers it on the puncture. For **every $q\ge3$**, the
following stronger test fails even with arbitrary coefficients
of the regular action.

* Keep either one of the two normalizable Laurent modes in the
  specified linear dictionary. Allow the other input to be any
  regular bulk symmetry, including a closed flux or descendant lift.
* Use the ordinary rooted primary operation in the homogeneous
  cyclic class of the [degree bound](README.md). Measure the
  single-particle output on the normal Laurent class with label
  $\eta_1^{p-1}\eta_2^{q-1}$. Allow the usual multi-trace products
  of shorter chiral traces independently.

In either orientation the single-particle answer is zero and the
shorter products cannot repair the discrepancy. The statement
concerns a strict operation and the given linear labels. It does
not address independent higher-differential operators in a source
map, a multilinear dictionary, or new boundary observables at the
removed plane.

## The physical bracket

Write $X=\gamma^1$, $Y=\gamma^2$. The normal labels giving the
two operators by the factorial pairing are respectively
$$
 \frac{\eta_1^p}{p!},\qquad
 \frac{\theta_2\eta_2^{q-1}\eta_3-\theta_3\eta_2^q}{(q+1)q!}.
$$
Indeed the two ordered coefficients in the second numerator
occur with $q B_q,-q B_q$ in the generating expression, and
the pair is closed since $d\theta_i=\eta_i$. Thus the
[positive-order vanishing](protected.md#absolute-secondary-bracket)
applies. At tree order the first input is even and the inverse
matter pairing is negative. Traceless matrix completeness gives
$$
 \{A_p,B_q\}_{\mathcal I}=
 -p\tau\left(
 \operatorname{Tr}(X^{p-1}Y^{q-1})
 -\frac{1}{N}\operatorname{Tr}(X^{p-1})\operatorname{Tr}(Y^{q-1})
 \right).
$$
With unrestricted matrices the second summand is absent.
The first trace is cohomologous to the average over all orderings
of its letters. In fact an adjacent exchange replaces $XY$ by
$YX$, a difference $[X,Y]$. In a traced word this is the
variation of $-\beta_3$ in that slot, since the remaining gauge
terms cancel by cyclicity. Positive-order variations of this
primitive vanish. Any two fan derivatives at one odd coordinate
give either two overlapping scalar complements or the
$\theta_3$ from $\beta_3$ times a scalar complement already
containing $\theta_3$. Hence the identification holds as a full
quantum boundary. The averaged word has normal label
$\eta_1^{p-1}\eta_2^{q-1}/m!$.

Put $X=Y$ equal to the diagonal of the $m$ distinct $m$-th
roots of unity, padded by zeros. This is traceless since $m\ge2$.
Set all other letters and jets to zero. Every trace of shorter
positive length vanishes. The bracket is $-p\tau m\ne0$.
Every classical boundary vanishes there because the square of
the odd commuting superfield vanishes. In particular no formal
quantum boundary, nor a combination with products of shorter
chiral traces, can account for the constant term. The test
isolates the indicated flavour multiplicities by homogeneity,
or by separately scaling $X,Y$ before evaluation.

## Why a regular symmetry cannot supply the missing pole

The requested primary output has rank two and barred degree
two. Its test before the final divergence has rank two and barred
degree three, total degree five. One fixed input has degree four
or five and any other slot has degree at least zero.
For $2g+b\ge1$ the maximum available degree is
$10-4g-2b\le8$, less than nine. Thus no such operation can
contribute. At $2g+b=0$ there is just one classical cubic with
primary slots. The fixed input has barred degree two. The other
slot must therefore be a zero-form. In a closed bulk lift, at
descendant order zero its coefficient is holomorphic, since
the flux has barred degree two, and extends over the normal
origin by Hartogs. Extra components at positive barred or
descendant degree do not participate in this cubic.

If $A_p$ is the Laurent state, its representative is
$\partial_{w_1}^p U P/p!$ in the notation of
[the symmetry calculation](protected.md). The required second
slot is a vector field. The primary operation takes the divergence
of one product. Differentiating either factor can introduce **at
most one** extra derivative in $w_2$. Multiplication by a regular
function cannot raise this number. Indeed on Laurent classes,
for a normal monomial $w^\delta$ one has
$$
 [w^\delta\partial_w^\alpha U]=
 \begin{cases}
 (-1)^{|\delta|}\dfrac{\alpha!}{(\alpha-\delta)!}
 [\partial_w^{\alpha-\delta}U]&\delta\le\alpha,\\
 0&\text{otherwise}.
 \end{cases}
$$
The inequality is entrywise and follows by differentiating the
simple pole. The required $q-1$ derivatives in $w_2$ cannot
occur for $q\ge3$. At $q=2$, $V=-w_1\partial_{w_2}$ instead gives
the coefficient $p$ on the unscaled derivative. The reversal
of bracket inputs and the current scale $\tau$ give precisely
$-p\tau$ on the chiral word. The center subtraction vanishes
at $q=2$ in the traceless theory.

If $B_q$ is the Laurent state, its rank is three, so the other
slot must be a regular scalar. The divergence of the state is
zero. Only differentiation of the scalar can contribute in
the product rule, and neither term in the Laurent label has
a derivative in $w_1$. Thus the required $p-1>0$ derivatives
in $w_1$ are impossible. Finally, the output class of derivative
order $m\ge2$ cannot be changed by a flux boundary from the
regular sector, which has normal order at most one. This proves
the strict obstruction in both orientations.

The argument is at the original background $NUP$. It allows
homogeneous internal descendant choices and positive-level
components of the two lifts. It does not replace that background
by an arbitrary dilaton background or assume invariance under
a change of the output dictionary.

## Replay

[Script](higher.py) · [Receipt](higher.json)

~~~sh
python -B higher.py | cmp - higher.json
~~~

The physical test uses an orthogonal traceless diagonal basis and
cyclotomic remainders, without the matrix completeness formula.
There are 128 direct contractions. The script tests all normal
monomial actions that can give a nonzero result on the indicated
poles for 462 higher pairs and checks the 22 quadratic endpoints.
