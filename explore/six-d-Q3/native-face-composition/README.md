# Native current composition at every collision face

The original heat-to-current proofs leave one six-dimensional sign
implicit. The composition convention immediately before Wang's equation
(4.8) contains

\[
(-1)^{(|I_S|-1)(|I_G|-|I_S|)}.
\]

For a rooted inner operator of order `b` and outer operator of order `a`,
this is `(-1)^(b(a+1))` in six dimensions. It cannot be replaced by one.
The graded inner integration supplies the same factor when the face is
written as the ordinary sequential native operators. Their product is
one. The eight-dimensional factor is already even. The edge-shuffle
sign in the scalar quadratic theorem is a separate sign and is cancelled
by the original component-edge derivatives.

Below the full original-current boundary map is obtained by an exact
block inverse, including every source and every attachment to an interior
vertex. These two statements complete the geometric and graded
composition step used by the existing six- and eight-dimensional
all-order arguments. They do not compute the ten-dimensional anomaly
class or a coupled closed-sector correction. No score is assigned in
this directory.

The notation is that of the existing
[six-dimensional heat proof](../all-orders/all_orders.tex),
[eight-dimensional normalization proof](../../taxonomy/8d-order-three/all-orders-sign/PROOF.md),
and [original sourced locality theorem](../../circuit-general/sourced-locality/README.md).
In particular, `B` is the original grounded incidence matrix, `L` the
grounded Laplacian, `lambda` the original source, `y` the original edge
current, `S` the colliding connected vertex set, and `s` its positive
internal resistances before multiplication by `delta`.

## 1. Every original current at a shrinking connected subgraph

Fix an anchor vertex in `S`. Use its original coordinate together with
the differences between every other coordinate in `S` and the anchor.
If the root lies in `S`, use the root as anchor. This is an invertible
unit-determinant change of coordinates. The source on the retained
anchor is the sum of all original sources in `S`; the other source
coefficients are unchanged.

Multiply exactly the resistances on the edges internal to `S` by
`delta`. With the relative coordinates first, the grounded Laplacian
has the exact block form

\[
L(\delta)=
\begin{pmatrix}
\delta^{-1}L_S+L_{\mathrm{in,in}}&L_{\mathrm{in,out}}\\
L_{\mathrm{out,in}}&L_{G/S}
\end{pmatrix}.
\]

Here `L_S` is the grounded Laplacian of the internal edges at the
resistances `s`. The three other blocks are the contributions of the
complementary edges in these fixed coordinates; `L_{G/S}` is their
quotient grounded Laplacian. Both `L_S` and `L_{G/S}` are positive
definite when they have nonzero size. The graph and its quotient are
connected. The empty quotient block has its usual empty inverse and
determinant one.

Solving the first block equation gives exactly

\[
x_{\mathrm{in}}(\delta)
=\delta(L_S+\delta L_{\mathrm{in,in}})^{-1}
\bigl(\lambda_{\mathrm{in}}
      -L_{\mathrm{in,out}}x_{\mathrm{out}}(\delta)\bigr).
\]

The second block equation is therefore

\[
\begin{split}
&\left[L_{G/S}
 -\delta L_{\mathrm{out,in}}
 (L_S+\delta L_{\mathrm{in,in}})^{-1}
 L_{\mathrm{in,out}}\right]x_{\mathrm{out}}(\delta)\\
&\qquad=\lambda_{\mathrm{out}}
 -\delta L_{\mathrm{out,in}}
 (L_S+\delta L_{\mathrm{in,in}})^{-1}
 \lambda_{\mathrm{in}}.
\end{split}
\]

These are rational identities before taking a limit. At `delta=0`
their denominators are nonzero, so every entry and every derivative
in the positive shape coordinates has a well-defined value there:

\[
x_{\mathrm{out}}(0)=L_{G/S}^{-1}\lambda_{\mathrm{out}},
\qquad
\left.\frac{x_{\mathrm{in}}(\delta)}{\delta}\right|_{\delta=0}
=L_S^{-1}\bigl(\lambda_{\mathrm{in}}
 -L_{\mathrm{in,out}}L_{G/S}^{-1}\lambda_{\mathrm{out}}\bigr).
\]

For every original external edge, substituting the first equality into
the original incidence formula gives exactly its quotient current.
For every original internal edge the factor `delta` in the potential
difference cancels the factor `delta` in its resistance. Hence

\[
\begin{aligned}
y_e^G\big|_{\delta=0}&=y_e^{G/S},&&e\notin I_S,\\
y_e^G\big|_{\delta=0}&=y_e^S(s;\lambda^S),&&e\in I_S,\\
\lambda_v^S&=\lambda_v-
 \sum_{e\notin I_S}B_{ev}\,y_e^{G/S}.&&
\end{aligned}
\]

The last equality retains all external edges incident to every original
vertex, with their original incidence signs. It is the original
Kirchhoff equation at that vertex. The anchor equation follows from
source conservation. Deleting the second term changes the internal
current in all four nonzero controls below.

This calculation is an identity of the entire source-response matrix.
No source direction, original edge or field component has been selected
to state it. It holds in each holomorphic coordinate with that index
uncontracted. Consequently the substitution preserves any specified
finite product of original currents, including repeated edges and
derivatives on both sides of an attachment. The rational block identities
also allow differentiation before or after restriction to the face.

## 2. The full current exterior form

Choose a spanning tree containing an internal spanning tree of `S`.
Order the quotient cotree cycles first and the internal cotree cycles
second. At the collision face, each quotient current is independent of
the internal shape coordinates. The current Jacobian, with quotient
shape coordinates first, therefore has the block form

\[
\begin{pmatrix}
\partial_{t_{\mathrm{out}}}y^{G/S}&0\\
\partial_{t_{\mathrm{out}}}y^S(s;\lambda^S)&
\partial_s y^S(s;\lambda^S)
\end{pmatrix}.
\]

The lower-left block is generally nonzero: the injected sources depend
on the outer currents. Keeping it gives the exact determinant identity

\[
\det
\begin{pmatrix}
\partial_{t_{\mathrm{out}}}y^{G/S}&0\\
\partial_{t_{\mathrm{out}}}y^S&\partial_s y^S
\end{pmatrix}
=\det(\partial_{t_{\mathrm{out}}}y^{G/S})
 \det(\partial_s y^S).
\]

Equivalently, the complete ordered cotree current form restricts to the
outer form followed by the inner form. Terms in the inner differentials
containing outer differentials vanish only after wedging with the complete
outer top form. They have not been removed from the current map.

The dimension of the inner projective resistance space is `|I_S|-1`.
The current form contributes `3 b_1(S)` degrees in six dimensions and
`4 b_1(S)` in eight dimensions. The surviving faces have equal degrees.
These are exactly the relevant Laman equalities already proved in the
heat graph inventory. On such a face every original current insertion
is evaluated by the source substitution of Section 1. This is precisely
the Leibniz expansion of the inner local differential operator acting on
the external propagators and external fields.

Nested connected collisions follow by repeating the same exact block
solve. On intersections of the positive coordinate charts the answers
agree because both solve the original Kirchhoff equations. This is the
current version of the original Gaussian elimination associativity.

### Returning to the original cotree and edge orientation

The original edge order is unchanged in this calculation. For its
original sorted tree and cotree, retain the existing orientation

\[
\sigma_T=\varepsilon_T\det B_T,
\qquad
\varepsilon_T=\operatorname{sgn}(T,\operatorname{cotree}(T)).
\]

The adapted cycle basis need not have the original cotree order. Its
change-of-basis matrix is the restriction of `C_adapted` to the original
cotree columns, because `C_T` is the identity on those columns. Both are
integral bases of the cycle lattice, so the determinant of this square
restriction is `+1` or `-1`. The original current decomposition gives

\[
\begin{aligned}
C_{\mathrm{adapted}}
 &=C_{\mathrm{adapted},\operatorname{cotree}(T)}C_T,\\
dY_{\mathrm{adapted}}
 &=\left(C_{\mathrm{adapted},\operatorname{cotree}(T)}^{\mathsf T}\right)^{-1}dY_T,\\
\sigma_{\mathrm{adapted}}
 &=\sigma_T\det C_{\mathrm{adapted},\operatorname{cotree}(T)}.
\end{aligned}
\]

Changing the particular flow in the current decomposition adds only an
affine term in the fixed original source. Its resistance differential
is zero. The formula for `sigma_adapted` follows from the complementary
minor identity in the existing six-dimensional marked-form lemma,
equation `eq:6d-marked`; the same identity contains the fourth power of
this incidence sign in the eight-dimensional proof.

There are three copies of the inverse transpose in six dimensions and
four copies in eight dimensions. Their determinants give respectively

\[
\begin{aligned}
\sigma_{\mathrm{adapted}}\bigwedge_c d^3Y_{\mathrm{adapted},c}
 &=\sigma_T
 (\det C_{\mathrm{adapted},\operatorname{cotree}(T)})^{1-3}
 \bigwedge_c d^3Y_{T,c}
 =\sigma_T\bigwedge_c d^3Y_{T,c},\\
\bigwedge_c d^4Y_{\mathrm{adapted},c}
 &=(\det C_{\mathrm{adapted},\operatorname{cotree}(T)})^{-4}
 \bigwedge_c d^4Y_{T,c}
 =\bigwedge_c d^4Y_{T,c}.
\end{aligned}
\]

Thus the adapted block determinant is returned to the original native
form with its original `sigma_T`, including a reversal of the inner and
outer cycle order. This cycle-coordinate transport is separate from
the edge-grouping permutation in Wang's theorem, whose graded signs are
computed in Section 3. The exact replay checks the original incidence
minor and original sorted cotree, then compares the complete oriented
form under three integral basis changes in each of the four cases.

## 3. The omitted graded-integration sign

Use the total Schwinger propagator, keeping its time differential in
place:

\[
P_t=-dt\wedge\bar\partial^*H_t+H_t.
\]

Its degree is three in the six-dimensional theory and four in the
eight-dimensional theory. The original pair of component derivatives
has parity zero and one, respectively. Thus every **complete edge
contraction**, including the total Schwinger form and the original
component derivatives, is odd in both theories. The term containing
the heat kernel has the same total parity as every term containing a
time differential. Every cubic interaction vertex is even in the
original graded convention. The two odd-coordinate integrations per
six-dimensional vertex are even; the eight-dimensional component
description already contains its odd pairing.

The following elementary integration identity fixes the sign. An
oriented fiber with `m` odd differential generators has integration
degree `m` modulo two. If `E` odd edge contractions stand to its left,
moving that integration through them gives

\[
\int_{\mathrm{inner}}
 \Delta_1\cdots\Delta_E\,\alpha
=(-1)^{mE}\Delta_1\cdots\Delta_E
 \int_{\mathrm{inner}}\alpha.
\]

To verify this directly, put the fiber generators in increasing order
after the `E` edge symbols and integrate by successive left derivatives.
Each derivative passes the same `E` odd symbols. There are `m` such
derivatives, giving `(-1)^(mE)`. Ordinary real coordinate integrations
have even dimension and add no sign. This is the graded tensor-product
rule for integration used in Wang's Conventions, paragraph (3)(ii).
The dependence of external currents on the inner outputs remains the
complete Leibniz dependence from Sections 1 and 2.

For the inner graph of order `b`, the fiber parity is its projective
Schwinger dimension, `|I_S|-1`. The external product has exactly
`|I_G|-|I_S|` complete edge contractions. Wang's composition definition
already multiplies the nested integral by the same sign. Therefore
conversion from that nested integral to the ordinary sequential native
operator gives

\[
(-1)^{(|I_S|-1)(|I_G|-|I_S|)}
(-1)^{(|I_S|-1)(|I_G|-|I_S|)}=1.
\]

In the two original theories the entire calculation is

| Theory | Inner edges | Outer edges | Wang composition sign | Native graded integration sign | Product |
|---|---:|---:|---:|---:|---:|
| Six dimensions | `3b+1` | `3a+1` | `(-1)^(3b(3a+1))` | `(-1)^(3b(3a+1))` | `1` |
| Eight dimensions | `4b+1` | `4a+1` | `(-1)^(4b(4a+1))` | `(-1)^(4b(4a+1))` | `1` |

The six-dimensional exponent is `b(a+1)` modulo two. For example,
`(a,b)=(0,1)` gives two minus signs; `(a,b)=(1,1)` gives two plus signs.
Neither value has been imposed by a low-order Ward fit.

This sign is distinct from the edge permutation in Wang's Theorem 7.
In six dimensions the source theorem gives `(-1)^(4 sigma)=1`, and
the even component-edge derivatives give one. In eight dimensions the
source theorem gives `(-1)^(5 sigma)`, while the odd component-edge
derivatives give `(-1)^sigma`. Their product is again one. The original
component-field and color Koszul signs remain in their native order.

## 4. Local operators, the classical factor and every finite jet

The external analytic input is
[Wang, arXiv:2401.08113v4](https://arxiv.org/html/2401.08113v4):
Definition 7 and Proposition 3 specify the total Schwinger propagator;
Proposition 9 gives the oriented boundary formula; Theorem 6 gives a
constant-coefficient holomorphic differential operator on each surviving
collision; Proposition 11 gives its finite decorated-graph composition;
the definition immediately before equation (4.8) fixes the composition
sign; Theorem 7 gives the quadratic relation. The source was read in
this version on 11 December 2026.

The theorem is stated on compactly supported test forms. A local
holomorphic polynomial or exponential germ can be multiplied by a smooth
cutoff equal to one near the full collision diagonal. Theorem 6 depends
only on its finite holomorphic jet there, so the cutoff does not change
the local coefficient. Its derivatives vanish near that diagonal.
This applies independently to each finite input jet. It does not assert
convergence of a global exponential test function without a cutoff.

The classical slot factor also holds on the complete superfield. Varying
the original cubic in a superfield direction of the same parity gives
three identical terms by invariant pairing and the graded bracket:

\[
\left.\frac{d}{d\varepsilon}\right|_{\varepsilon=0}
\frac{\mathrm i}{6}
\int\Omega\,
\langle\mathcal C+\varepsilon\delta\mathcal C,
 [\mathcal C+\varepsilon\delta\mathcal C,
  \mathcal C+\varepsilon\delta\mathcal C]\rangle
=\frac{\mathrm i}{2}\int\Omega\,
\langle\delta\mathcal C,[\mathcal C,\mathcal C]\rangle.
\]

Berezin integration is linear. Thus this is the factor `1/2` on the
whole six-dimensional superfield, before selecting any coefficient.
For the eight-dimensional original graded symmetric cubic tensor the
same calculation is

\[
\partial_{\phi^A}
 \left(\frac16V_{BCD}\phi^B\phi^C\phi^D\right)
=\frac12V_{ABC}\phi^B\phi^C.
\]

The established heat-versus-native multipliers consequently apply also
at order zero on every original field and every finite holomorphic jet.
They are the already calibrated geometric multipliers; no new fit is
made here.

In the scalar quadratic relation, a collision without the original
insertion contributes the classical Jacobi identity when it has two
interaction vertices. A larger allowed pure interaction collision has
an internal cycle: with `k` interaction vertices it has `(k-2)/2`
independent cycles in six dimensions and `(k-2)/3` in eight dimensions.
The first case requires even `k>=4`; the second requires `k=2 modulo 3`
and `k>=5`. The original odd diagonal vanishes on such a cycle. This
holds before evaluating any holomorphic momenta or colors.

Only collisions containing the insertion remain. In six dimensions
their label factors are

\[
\frac{1}{(2n+2)!}\binom{2n+2}{2b+1}
=\frac{1}{(2a+1)!(2b+1)!},\qquad a+b=n.
\]

In eight dimensions they are

\[
\frac{1}{(3n+2)!}\binom{3n+2}{3b+1}
=\frac{1}{(3a+1)!(3b+1)!},\qquad a+b=n.
\]

Sections 1--3 identify these entire terms with the ordinary native
compositions, with sign one in front of each split. The previously
proved common heat multipliers are independent of the split. Hence the
existing all-order conclusion is an equality on the full algebra of
finite original holomorphic jets, for every metric Lie algebra in the
stated classical theory:

\[
\sum_{a+b=n}Q_aQ_b\mathcal O=0.
\]

This is a formal identity at each fixed order. There are finitely many
cubic graphs and finitely many decorations for each specified input
word. No convergence of the full series in the coupling is claimed.

## 5. Exact checks and retained limitations

The response check uses the inverse of the original grounded Laplacian
over `Q(delta)`. It independently constructs the quotient graph, sums
the original sources at the contracted vertex, and solves the internal
Kirchhoff problem with every injected exterior current. It then
compares every original source column and independently differentiates
every original resistance in both calculations. There are no limiting
numerical evaluations.

The four controls are a pair of original squares in three complex
dimensions and a pair of original pentagons in four complex dimensions,
with the collision both containing and not containing the original
root. Every full boundary wedge is nonzero, and every mixed Jacobian
block is retained and nonzero. All inputs and all response matrices
are archived.
The twelve additional cycle-basis controls include the inner/outer swap,
a determinant-one shear and a determinant-minus-one shear; they retain
the original six-dimensional incidence orientation.

The separate sign replay uses literal left integration of ordered odd
words, every possible outer heat mark, and explicit component-derivative
permutations for all pairs `0<=a,b<=12`. The arbitrary-order conclusion
comes from the graded integration proof, not extrapolation from these
finite words.

```sh
python explore/six-d-Q3/native-face-composition/check.py
python explore/six-d-Q3/native-face-composition/signs.py
```

The corresponding certificates are [checks.json](checks.json) and
[signs.json](signs.json). The original exact marked-form, Wick-weight,
and low-order integrated identities remain separate evidence and
are unchanged.

The ten-dimensional bare theory has no odd coordinate that kills all
pure interaction cycles. Its nonzero one-loop anomaly therefore
prevents carrying over this proof. In particular, the already computed
third-order bare curvature is not asserted here to be an independently
closed classical anomaly class. Its coupled theory and the remaining
original B4/B5 gates require their own calculations.
