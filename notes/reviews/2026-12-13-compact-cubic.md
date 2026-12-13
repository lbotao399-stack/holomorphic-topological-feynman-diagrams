# Audit of the primitive cubic test

I checked the [primitive waves and linear comparison](../../explore/sugra-11d-qme/curvature-coupling/walker/cubic.md)
against the indexed supersymmetry transformations in
[Haupt, Lukas and Stelle, equation (2.8)](https://arxiv.org/pdf/0810.2685#page=7).
I also reproduced the [receipt](../../explore/sugra-11d-qme/curvature-coupling/walker/cubic.json),
including the mixed derivatives in the first momentum. The result
is conditional on the stated map, gradings and choice of minimal
physical fields.

## Which part of the linear map matters

The mixed potential representation is a matrix. Its equivariant
endomorphisms are the identity times a scalar plus the trace times
a scalar matrix. Testing the fifth diagonal matrix forces the trace
part to vanish and determines the identity coefficient. This works
for the mixed metric component too, where both terms vanish.
It requires agreement with the flat map on that polarization.
Information only on a compact background with additional splitting
tensors would not give this step.

For the incident gauge parameter $dz^1\wedge dy_3$, a derivative
with either $dt$ or $dy_4$ passes two legs in the physical three-form.
It passes one if the holomorphic index is kept outside the twisted
exterior algebra. In both cases the relative sign between the
experiments is positive. On the exterior vacuum, the off-diagonal
generator $\Gamma_{1\bar3}$ vanishes, as do
$\Gamma_{1\bar4},\Gamma_{\bar3\bar4},\Gamma_{\bar3t}$.
The parity action of $\Gamma_t$ anticommutes with creation by
$\Gamma_1$, so the antisymmetrized $\Gamma_{t1}$ gives a nonzero
multiple of $\Gamma_1$ there. Its pairing is precisely the one
killed by the $1,\bar3$ metric equation at real momentum.
The only gauge contribution left is the same exterior derivative
of the same algebraic two-form ghost in both tests. This gives a
common conversion $a$ independently of the incident gravitino.

## The quadratic action and the order-three sign

The mass-zero linear lifts on the three chosen components can
only be three-forms and, on the first, a metric variation already
excluded. The remaining possible lift is the first derivative of
the first wave into the gravitino antifield. For example, its
tensor with vector factor $e_3$ and three-vector dual to the two
holomorphic covectors has zero exterior product since the
three-vector already contains $e_3$.

The equation check includes every bare coordinate and its
antifield, with the same spinor ghost background. In particular
the mixed second derivative on the first wave has weight
$-e_1-e_2+e_3-e_4$ in the weight convention of the calculation.
At equation mass two the possible coordinates have doubled mass
three. No symmetric two-index or alternating three-index antifield
has this weight and charge, and shifting all five entries equally
cannot turn it into a signed subset weight of the spinor ghost
antifield. The full check over 1,386 coordinates gives empty
equation lists. Consequently a quadratic field redefinition paired
with any of the on-shell linear inputs in the Hessian contributes
zero at conserving momentum.

Only one of the three inputs can carry an antifield. Its putative
cubic would require a term quadratic in the three-form in the
supersymmetry variation of the gravitino at fixed metric. The cited
variation is linear in the flux. The nonholomorphic order
$3,t,4,5,1,2$ has $2+4+2+2=10$ inversions. Moving these pairs past
holomorphic factors gives no further sign. Changing the unmarked
potential gives the same determinant by momentum conservation,
and exchanging two differentiated potentials exchanges two pairs.
All six contributions have sign $+1$, cancelling the factorial.
Thus the physical stripped coefficient is $-a^3$ and the ordered
twisted coefficient is $+g$. With the [compact hypotheses](2026-12-13-compact-boundary.md)
this fixes the claimed ratio in the common phase convention.
The existence of a comparison satisfying these hypotheses remains
a separate question.
