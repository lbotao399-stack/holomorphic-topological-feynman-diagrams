# A residual rotation test for the volume term

**Conditional consequence.** Suppose the flat twist of a change of
the physical action preserves the diagonal scalar action described
below, with neutral couplings and loop parameter. Its full-wedge
terms of ordinary degree $D$, potential count $w$ and determinant
exponent $k$ satisfy
$$
 D+w-2k=4 .
$$
In particular a linear volume insertion is excluded. For that
exclusion alone it suffices that the change of variables fix the
background and intertwine the scalar action to **first order**.
The [tadpole-free theorem](README.md) then protects the measured
two-loop pairing under such flat, translation-invariant, $SL_5$-invariant
full-wedge one-loop changes. This condition allows, for example, the
[degree-five curvature coupling](../rigidity/README.md). It does
not determine the complete twisted image of a supersymmetric action.

## Deriving the scalar action

Consider the complexified flat tangent space in the decomposition
$V\oplus V^\vee\oplus\mathbb C$, with the holomorphic translations
$V$ surviving the twist. Use the spin lift of the circle acting on
these three spaces with weights $2,-2,0$. Thus a weight $b$ means
multiplication by $t^b$ on the chosen circle. In the Clifford model
the spin space is $\Lambda^\bullet V$ as an $SL_5$ module, with
$V$ acting by exterior product and $V^\vee$ by contraction. Each
of the five creation and annihilation pairs contributes twice the
occupation number minus one to the scalar spin generator, by
their commutator. Hence the weights are $2j-5$ on exterior degree
$j$. The pure spinor in degree zero has weight $-5$. Its bracket
with degree four gives the conjugate translations and its bracket
with degree five gives the real translation, as in
[Saberi–Williams, §5.1, equations (89)–(92)](https://arxiv.org/pdf/2106.15639#page=32).

Use physical ghost numbers on field **coordinates**, with the
differential increasing ghost number by one. The local supersymmetry
ghost is a commuting spinor of ghost number one. Combining the spin
rotation with five times ghost number fixes the constant pure spinor
background. See [Costello–Li, §§2.2–2.3](https://arxiv.org/pdf/1606.00365#page=4)
for twisting by this ghost expectation value. Their degree on the
space of ghost fields is the opposite of coordinate degree.
A ghost-number-zero, rotation-invariant functional consequently
retains this scalar symmetry after shifting by the background.
An equivariant transfer with no other charged backgrounds or
parameters preserves it too. The scalar here rotates spacetime.
It is not a new internal R-symmetry. In particular the parity
convention of [Raghavendran–Saberi–Williams, §1.3.2](https://arxiv.org/pdf/2111.03049#page=10)
does not by itself impose this condition.

The starting component identifications are those of
[the introduction, pp. 4–5](https://arxiv.org/pdf/2111.03049#page=4)
and [§1.4, equation (23) and adjoining text](https://arxiv.org/pdf/2111.03049#page=13),
used in the [three-form comparison](../README.md#the-charge-of-the-surviving-three-form)
and the [ghost calculation](../../collaboration/current_complex/README.md#action-of-the-obstruction-on-the-diffeomorphism-ghost).
The diffeomorphism ghost has physical ghost number one. For a
three-form gauge field the gauge parameters have form degrees
two, one and zero in the successive stages of reducibility,
since consecutive exterior derivatives vanish. The ghost numbers
of their coordinates are respectively one, two and three.
Thus at the bottom of the twisted superfields the charges are
$$
 \mu^{0;0}\colon 2+5=7,\qquad
 \gamma^{0;0}\colon -2+10=8,\qquad
 \beta^{0;0}\colon 0+15=15 .
$$
Here the superscripts count antiholomorphic and real form degrees
only. The holomorphic covector index of $\gamma$ is implicit.
The density $\nu^{0;0}$ has charge zero by the differential
$\nu\mapsto\operatorname{div}\mu$ of charge five, since each
holomorphic derivative contributes $-2$.
The [strict coordinates](../../collaboration/cohomology_11d.md)
$X=\mu/(1-\nu)$ and $\beta'=\beta+X^a\gamma_a$ retain charges
seven and fifteen.

These assignments also define a grading directly in the interacting
flat model. In the [tree differential](volume.md#passage-between-integrated-and-absolute-cochains)
the vector action contributes $7-2=5$ beyond the charge of its
operand. The quadratic field-strength term has charge
$2(8-2)=12=7+5$. The two terms in the potential equation have
charges $15-2=7+8-2=13$, and the scalar equation has charge
$2\cdot7+8-2=20$. The density dependence adds no charge.

## Integrated charges

An antiholomorphic component index contributes $2-5$ and a real
component index contributes $-5$. Indeed the free component
differential uses an antiholomorphic derivative of charge two or
a real derivative of charge zero on the preceding component and
raises charge by five. This agrees on the surviving metric and
three-form components with their tensor weights at ghost number
zero. The BV pairing uses one top wedge of five antiholomorphic
directions and one real direction. Thus complementary components
of either canonical pair have charges summing to
$15+5(2-5)-5=-5$, so the BV bracket raises charge by five.
Here one computes the phase of the field components against the
fixed integration frame, with real Jacobian one. One should not
also rotate a second copy of the holomorphic volume.

For a full-wedge monomial write $n_X,n_\gamma,n_\beta$ for counts
and $h$ for holomorphic derivatives. The [degree and character
conventions](README.md#representatives) give
$$
 D=n_X+n_\gamma+2n_\beta,\qquad
 w=n_\gamma+n_\beta,\qquad 5k=h+n_\gamma-n_X .
$$
The integrated scalar charge is exactly
$$
 7n_X+8n_\gamma+15n_\beta-2h-20
 =5(D+w-2k-4).
$$
The density may occur at any order. Each correction raising the
potential count by two and the exponent by one retains the charge.

| Term | $(D,w,k)$ | Charge |
|---|---|---:|
| Tree vector interaction | $(3,1,0)$ | $0$ |
| Cubic potential interaction | $(3,3,1)$ | $0$ |
| Fourth Chern vertex | $(5,1,1)$ | $0$ |
| Linear density | $(0,0,0)$ | $-20$ |
| Two-potential part of the partner | $(12,2,3)$ | $20$ |
| Two-loop detector | $(10,1,3)$ | $5$ |

The last three rows explain why a pair of separately non-invariant
terms can produce a defect in the correct charge. If one assumes
only equivariance on the tangent fields, the derivative at the
background of the transferred change of action is still invariant
by the chain rule. No nonlinear coordinate correction can then
produce a linear term of charge $-20$.

## Vacuum and scope

There is a separate test independent of this scalar action.
The integrated linear density reads the component $\nu^{5;1}$,
paired with $\beta^{0;0}$. Its bracket shifts the variation of
that bottom scalar by a constant. Thus a nonzero **net** linear
density coefficient at one loop changes the equation at zero
fluctuation. Requiring the same flat background to remain a
solution at that order excludes such a net term. In untwisted
language the antifield paired with the scalar ghost of ghost
number three has ghost number $-4$. A direct linear coupling to
that antifield with only a constant supersymmetry ghost background
would require four copies of the spinor by ghost number. On the
pure spinor line these have spin weight $-20$, so any scalar
Lorentz-invariant contraction with only neutral tensors vanishes.

The [central product calculation](cone.md) concerns the larger
formal class of twisted counterterms admitting the tadpole. It gives
no equivariant lift of this pair to the physical theory. Conversely
the scalar selection rule assumes a compatible identification of
the twisted fields and absence of an additional charged source.
It does not prove equivariant quantization, exclude anomalies in
that identification, or classify terms outside the stated local
full-wedge problem.
