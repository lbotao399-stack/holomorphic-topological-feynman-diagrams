# Higher orders on D8 stacks

The [fourth-order equation](fourth.md) is solvable for both
$\mathfrak{sl}_3$ roots at every value of the third-order freedom.
The semisimple classification below persists through $\hbar^4$.
The [replay](fourth.log) detects two new rank-dependent
counterterms, and a third class if the ghost can be undifferentiated.
The unitary result below is through $\hbar^3$.

## The third-order equation

In the [nine-dimensional heat scheme](../../ninedim/NINEDIM.md)
the local quantum master equation on $\mathbb C^4\times\mathbb R$
has a solution **through $\hbar^3$** for both of the following
first-order vertices, using the defining trace metric and the
weight $e^{S/\hbar}$.

| Gauge algebra | Quintic including its coefficient |
|---|---|
| $\mathfrak{gl}_N$, every $N\ge1$ | $\displaystyle\pm\frac{N\operatorname{tr}X^5-5\operatorname{tr}X\,\operatorname{tr}X^4+10\operatorname{tr}X^2\operatorname{tr}X^3}{3840\pi^4}$ |
| $\mathfrak{sl}_3$ | $\displaystyle\pm\frac{\operatorname{tr}X^2\operatorname{tr}X^3}{512\pi^4}$ |

The first assertion includes the centre. It follows from an
[odd-order vanishing theorem](stable.md) for the formal trace
complex. The second assertion uses an independent
[finite-colour differential](three.md). At $\mathfrak{sl}_3$ the
second counterterm is unique modulo exact terms and the third
admits **one** free coefficient, with a [four-term representative](three.md#the-surviving-direction).

Work with full-wedge translation-invariant holomorphic local
functionals with the paper's $U(4)$ weights. The claims concern
existence and the freedom in cohomology. The third-order contact
itself need not vanish.

## Positive derivatives

Use the [Taylor cochains](../roots/README.md#the-equation-with-the-original-signs)
of the odd ghost $c$, with $\delta_{\rm CE}c=-c^2$. A positive jet
is a derivative of $c$ of order at least one. Products of such jets
invariant under constant gauge transformations form a subcomplex.
The terms of the differential containing the undifferentiated ghost
are exactly the simultaneous adjoint action. Take total derivatives
of invariant positive-jet polynomials as boundaries for the integration
quotient. This quotient injects into the one allowing arbitrary jets
in the range used below.

To check the last point, polarize the letters with independent
four-component momenta. A positive slot has module the ideal of the
origin in its momentum ring. A full slot is free. Any free slot
gives freeness over the total momentum ring by changing variables.
For positive homological index $i$ the Koszul homology of the four
total momenta on $n$ positive slots is that on no slots with index
$i+n$, by the exact sequence from the ideal into its ring with
residue field quotient, one slot at a time. It vanishes if $i+n>4$.
Otherwise it occurs only in internal degree $i+n$, counting momentum
degree plus Koszul exterior degree. Thus for $n\ge5$ replacing any
one slot by a full slot is injective after balancing, by vanishing
of the first homology of the other $n-1$ slots. This argument also
works at any $n$ in momentum degree greater than four. It passes to
permutation symmetries and invariants by exactness.

## Closedness and the graph inputs

The displayed quintics use the transgression with one undifferentiated
field and four first derivatives. In momentum components its
determinant may omit **any** chosen leg with the alternating sign,
by conservation. The first-order term $j$ is closed. For the unitary
choice use the [explicit seven-field solution](../roots/README.md#an-explicit-primitive-at-arbitrary-rank)
$i_2$ in positive jets. In the traceless case the two-loop contact
and half the tree square are first-jet cochains. Their sum vanishes
on the Cartan by the [quintic equations](../roots/quintics.md) at
$D=0$, $B=\pm15/2$ in that table. The
[first-jet injection](../roots/stacks.md#when-a-cartan-test-is-sufficient)
gives a positive-jet primitive. Indeed one may extend the traceless
equation by a free centre and restrict the resulting primitive.
Take $i_2$ even under the Lie automorphism $X\mapsto-X^{\mathsf T}$
by averaging. It preserves both the metric and the classical
interaction and negates $j$.

With $\epsilon$ the bracket sign of the cited heat scheme, the
next equation is
$$
 \epsilon\,\delta_{\rm CE}i_3
 =\epsilon\{j,i_2\}+o_3^{(2,J)} .
$$
Here $o_3^{(2,J)}$ is the sum of two-loop contacts with one
quintic. It is retained. The centred real Gaussian discards
odd **loop numbers** only. Each term has ten fields and twelve
derivatives in determinant weight three. The right side is odd
under negative transpose. It is closed by the
[quadratic identity](../../../foundations/bv/marked/README.md)
at the first unsolved order, since both lower equations hold.

Every external leg of the right side can be differentiated.

* In the tree omit the internal leg at $j$. The other vertex uses
  only positive jets.
* A tight two-loop graph contributing to the contact is a theta
  graph. Each ordinary cubic vertex with an external field is
  bivalent internally. At zero external momentum, varying its
  two edge times with fixed sum preserves all edge currents,
  so their top wedge vanishes. Equivalently the theta determinant
  has a separate column of that momentum. This gives a positive
  derivative on each such leg even with internal current words.
  At the quintic omit one internal leg. Kirchhoff conservation
  is valid before the parameter integration. All its external
  legs are then differentiated too.

For the simultaneous choice at the ordinary vertices one may use
the explicit eight momentum columns of the theta determinant, or
the following general argument. In $n$ momenta summing to zero
suppose a symbol restricts to zero at each zero slot. The submodule
of such symbols equals the balanced product of the $n$ positive
ideals when $n\ge6$. Indeed impose the conditions successively.
When the next free momentum is set to zero, the other positive
slots still inject into the full balanced module by the preceding
Koszul argument in $n-1$ slots. Right exactness of the quotient
then gives the next positive ideal. Average the resulting expression
over all symmetries. In particular no simultaneous choice of
independent momenta at all sites is assumed.

Closure modulo arbitrary divergences now implies closure in the
positive quotient by the injection above. In that quotient
[the formal trace argument](stable.md) kills the negative-transpose
odd class, and [at rank three](three.md) the entire degree-ten
group is zero. This proves the two assertions.

For $\mathfrak{sl}_2$ take $j=0$, the [existing second-order solution](../../../foundations/bv/heat/semisimple.md)
and $i_3=0$. Direct sums of these constructions have no mixed
contractions. Consequently, with arbitrary translation-invariant
local counterterms allowed, the necessary and sufficient list of
complex semisimple factors through **order three** remains
$\mathfrak{sl}_2,\mathfrak{sl}_3$. Necessity already follows at
order two. An independent nonzero scaling of each simple metric
multiplies the classical action on that factor and can be absorbed
in its formal loop parameter.
