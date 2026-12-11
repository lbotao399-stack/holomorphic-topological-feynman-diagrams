# Independent review of native collision-face composition

This internal AI review was performed independently of the implementation
on 11 December 2026. It concerns
[`native-face-composition/README.md`](../../explore/six-d-Q3/native-face-composition/README.md)
and both executable certificates in that directory. It gives no external
peer-review credit and makes no score change.

## Primary-source comparison

The cited primary source was opened and compared directly:
[Wang, arXiv:2401.08113v4](https://arxiv.org/html/2401.08113v4).
The finite decorated differential-operator composition is Proposition 11.
The definition immediately before equation (4.8) includes the factor

\[
(-1)^{(|I_S|-1)(|I_G|-|I_S|)}.
\]

Theorem 7 has the separate edge-shuffle factor
\((-1)^{(d+1)\sigma}\). The integration convention is paragraph
**(3)(ii)** of the Conventions. The initial subsection reference was
corrected to this location during review. The note now distinguishes
these two signs explicitly.

The source theorem uses compactly supported test forms. The note's
passage to each finite holomorphic jet by a cutoff equal to one near
the collision diagonal is valid for the local constant-coefficient
operator. It does not assert convergence of an unrestricted global
exponential insertion.

## Full-source current composition

The block inverse is an exact identity over the original grounded
incidence matrix. The internal resistances are multiplied by the
collision parameter before taking its zero value. The internal
potentials vanish to first order and their quotient by that parameter
has the stated finite limit. Substitution into the original edge
currents gives

\[
y_e^G\big|_{\delta=0}=y_e^{G/S}\quad(e\notin I_S),
\qquad
y_e^G\big|_{\delta=0}=y_e^S(s;\lambda^S)\quad(e\in I_S),
\]

\[
\lambda_v^S=\lambda_v-
\sum_{e\notin I_S}B_{ev}y_e^{G/S}.
\]

Every incident external current is retained with its original incidence
sign. The exact response matrix establishes this for every original
source column, rather than only a momentum witness. Differentiation
in positive shape coordinates commutes with the face restriction
because the block denominators are nonzero there. The mixed Jacobian
block is retained and is nonzero in every test. Its contribution
vanishes only after wedging with the complete outer top form.

This proves the Leibniz substitution for each finite product of original
currents, including repeated insertions and derivatives on the inner
and outer sides. The same block elimination composes at nested
connected collisions. It does not remove any current or source.

## Original orientation and graded signs

The first draft did not explicitly transport the adapted cycle basis
back to the original sorted cotree. This was raised during review.
The added subsection now gives the integral unimodular basis change,
the inverse-transpose transformation of current differentials, and
the original incidence orientation. In six dimensions, the determinant
from the incidence sign and the three determinant factors from the
current form multiply to its power \(1-3=-2\), hence to one. In eight
dimensions the corresponding fourth power is one. The source-affine
change in the chosen particular current has zero resistance
differential. This supplies the missing orientation transport without
changing the original edge order.

For an inner rooted order \(b\) and an outer rooted order \(a\), the
six-dimensional inner projective fiber has dimension \(3b\), while
there are \(3a+1\) outer complete edge contractions. A complete edge
is odd, including its original component derivative. Literal left
integration through the outer product therefore contributes

\[
(-1)^{3b(3a+1)}=(-1)^{b(a+1)}.
\]

This equals the factor in Wang's composition definition, so their
product is one. In eight dimensions the fiber dimension is \(4b\),
giving one already. Independently, the scalar edge-shuffle sign is
cancelled by the original component-derivative permutation in eight
dimensions; both are even in six dimensions. These cancellations
leave the original field and color Koszul signs in place.

The classical factor \(1/2\) is derived from the full cubic superfield,
before taking coefficients. The existing heat/native multiplier is
geometric in the order, so a product of two multipliers depends only
on the total order. Pure interaction faces with an internal cycle
vanish by the original odd diagonal; the two-vertex case is the
classical Jacobi identity. These facts identify the surviving heat
boundary terms with the ordinary native compositions.

## Independent executable replays

Both default commands were run after the orientation correction:

```sh
python explore/six-d-Q3/native-face-composition/check.py
python explore/six-d-Q3/native-face-composition/signs.py
```

They completed with exact agreement against the committed-format
certificates. The current-map replay contains:

| Check | Exact count |
|---|---:|
| Original source-response entries | 256 |
| Original resistance-derivative entries | 2,368 |
| Nonzero full boundary wedges | 4 |
| Original/adapted incidence-oriented form comparisons | 12 |

The four cases put the collision both inside and outside the original
root in three and four complex dimensions. The twelve basis changes
are an inner/outer swap, a determinant-one shear, and a
determinant-minus-one shear in each case. They compare the full
incidence-oriented form, including the original sorted tree minor.

The graded replay contains:

| Check | Exact count |
|---|---:|
| Complete inner/outer order pairs | 338 |
| Heat-mark parity comparisons | 7,436 |
| Literal edge-shuffle comparisons | 14,872 |
| Nontrivial pushforward signs | 42 |
| Controls rejecting omission of that sign | 42 |

The archived integrated six-dimensional controls through order five
are checked arithmetically. Omitting the native pushforward changes
their odd-order zero residuals to \(10/3\), \(-17117/5760\), and
\(36346319257/940584960000\). This is a control using previously
computed periods, not a new integration of those graphs.

The final certificate SHA256 values are:

```text
checks.json 2a9bcacc48a4e8c54c5463ac61ae7a26ecc5e1a223f76b3657b15a366ea95c8c
signs.json  95f0d66217ca477b54e78ede798d621e5e23850aa7db5cdc42eada49e2f8e4b8
```

## Conclusion and unchanged remaining gates

The full-source boundary composition and its original-orientation
graded sign are established for the original
\(\mathbb C^{3\vert2}\) and \(\mathbb C^{4\vert1}\) theories. This
closes that specific face-composition proof obligation in the existing
all-order arguments. With their established marked-form and Wick
normalization results, the conclusion is a formal all-order identity
on every finite original holomorphic jet and every metric Lie algebra
covered by the original cubic theory. Its analytic input remains the
cited heat-kernel theorem; the finite checks support the local lemmas
and do not evaluate every high-order scalar period.

This review does not close full B4 under the unchanged rubric. Its
separately listed direct physical-color high-order calculations remain
separate, and the ten-dimensional bare theory has no odd coordinate
that removes its pure interaction cycles. The computed nonzero
ten-dimensional third-order square is not promoted to an independently
closed anomaly class. Its remaining class calculation and any coupled
closed-sector correction under B5 are untouched. No A1 or A5 credit is
claimed for these composition lemmas.
