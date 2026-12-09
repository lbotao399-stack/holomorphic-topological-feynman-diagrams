# Every scalar descendant in the second Type I disk

The full second-disk identity has an explicit local cyclic solution for every
scalar descendant and every incoming polyvector. Both closed momenta and all
ordered open momenta are retained. The incoming polyvector need not be
divergence-free. This closes the scalar-descendant family; pairs of two
positive-rank descendants and the remaining quantum exchanges are separate
calculations.

## Original fields and first disk

Use the first-disk operation `U_1`, the ordinary Hochschild differential `b`,
and the Gerstenhaber bracket of [the preceding calculation](../README.md).
The scalar field is `u^s phi`, with positive integer `s`; the other field is
`u^ell mu`, where `mu` has polyvector rank `k` and `ell` is nonnegative.
Their incoming holomorphic momenta are `q` and `r`, respectively.
Contraction is defined by
`(iota_r mu)(v_1,...,v_(k-1)) = mu(r,v_1,...,v_(k-1))`.
The first disk of the latter field has the existing arity `m = k+2 ell`.

The scalar first disk is multiplication of its `2s` ordered open inputs by
`s! phi/(2s)!`. The other first disk is the full original formula, including
its divergence term. Equivalently, for each ordered subset of `k` open slots
it has coefficient `ell!/m!` when every complementary consecutive block is
even, and zero otherwise. Its terms containing `r` have the coefficients in
[`descendant_disk.py`](../descendant_disk.py). No transversality substitution
is made below.

The Type I conditions are `s` odd and `k+ell` odd. The formulas are valid
before imposing these conditions. The physical fivefold has `0 <= k <= 5`.
A divergence-free rank-five polyvector at nonzero holomorphic momentum is
zero: contraction of a nonzero volume polyvector with a nonzero covector
cannot vanish. Accordingly, the nonzero divergence-free top-field
specialization has `r=0`. The unrestricted formula includes moving top fields
and their nonzero linear divergence.

All coefficients below use the repository's calibrated ordered-slot first
disk. In particular, `U_1(u phi)=phi/2` has cyclic action
`phi Tr(A^3)/6`, since the operation is the open derivative of the action.
The introduction of Costello--Li 1505.06703 instead writes
`phi Tr(A^3)/3`. For that displayed scalar coupling, the coefficient in the
introductory action must be replaced by `phi/2` to obtain the repository's
normalization. These two raw action coefficients are not asserted equal.
The theorem and archives use the specified repository normalization at
every descendant level; the field-variation proof starts from that same
first disk and fixes its second disk without an additional normalization
choice.

The underlying simplex first-disk formula is Costello--Li,
[Definition 3.1.3 and Lemma 3.2.1](https://arxiv.org/pdf/1505.06703#page=34).
The two closed coordinate systems and their transformation are
[Costello--Li, (32)--(38)](https://arxiv.org/pdf/1905.09269#page=12).

## Complete cyclic vertex

There are `m+2s-1` open inputs including the spectator. Label their momenta
`p_0,...,p_(m+2s-2)` in their original matrix-word order and impose only

\[
p_0=-q-r-\sum_{i=1}^{m+2s-2}p_i.
\]

Read every index in the following formula modulo `m+2s-1`. Each summand
uses exactly `m` consecutive arguments of the original first disk; its
coefficient field still has momentum `r`.

\[
\boxed{
\begin{aligned}
&U_2^{\mathrm{BCOV}}(u^s\phi,u^\ell\mu)
       (p_1,\ldots,p_{m+2s-2})\\
&\quad=(-1)^k\frac{s!}{(2s)!}
\sum_{j=0}^{m+2s-2}(-1)^{(m+2s-2)j}\,
\phi\,U_1(u^\ell\mu)
 (p_{j+2s-1},\ldots,p_{j+m+2s-2}).
\end{aligned}}
\]

Thus the first spectator is replaced by `phi A^(2s-1)` and every signed
cyclic placement is included. This is the actual full cyclic vertex. There
is no restricted tensor test in its definition. Every coefficient is a finite
sum of the original rational factorial coefficients. The formula has no
momentum denominators and applies to every finite holomorphic jet.

The Kodaira--Spencer representative is

\[
\boxed{
U_2^{\mathrm{KS}}(u^s\phi,u^\ell\mu)
=U_2^{\mathrm{BCOV}}(u^s\phi,u^\ell\mu)
-(-1)^k U_1(u^{s+\ell-1}\phi\mu).
}
\]

The product field in the last term has momentum `q+r`; its divergence term
must be included. The exponent `s+ell-1` is always nonnegative.

## All-level Ward calculation

The signs in this section use the ordered coefficient convention of
[`scalar_descendant.py`](../scalar_descendant.py). An open coefficient `A`
is odd and `Q(A)=A^2`. The scalar coefficient `phi` is even. Consider the
even local field variation sending `A` to `s! phi A^(2s-1)/(2s)!`.
These are total Batalin--Vilkovisky superfield parities: the Dolbeault form
degree and its coefficient's ghost degree are counted together. With the
polyvector slots and the powers of `u` written explicitly, the remaining
coefficient degrees are `2-2s` and `2-k-2ell`, respectively; their parities
are even and `k` modulo two. Thus the same graded multiplication includes the ghost and
antifield terms, without a choice of a single Dolbeault component. The
Dolbeault differential obeys the graded product rule and adds the ordinary
linear chain identity; the displayed momentum symbols concern its full
holomorphic part.
The odd Leibniz rule and the ordinary variation of `A^2` give, respectively,

\[
\begin{aligned}
Q\!\left(\frac{s!}{(2s)!}\phi A^{2s-1}\right)
 &=\frac{s!}{(2s)!}\phi
   \sum_{j=0}^{2s-2}(-1)^j A^{2s}
  =\frac{s!}{(2s)!}\phi A^{2s},\\
\delta\!\left(QA\right)
 &=\frac{2\,s!}{(2s)!}\phi A^{2s}.
\end{aligned}
\]

Their difference is minus the original scalar first-disk operation. Apply
this commutator to the cyclic action of the original polyvector first disk.
That action has `m+1` open slots and coefficient `1/(m+1)` relative to its
operation. Varying its `m+1` slots cancels this divisor by cyclicity. Taking
the open derivative of the resulting action gives all `m+2s-1` signed
cyclic placements displayed above. Passing the odd differential through the
incoming rank-`k` coefficient contributes `(-1)^k`. The two original open
ends of each Hochschild face have signs `+1` and `(-1)^(m+2s-1)`;
merging the ordered inputs `i,i+1` has sign `(-1)^(i+1)`. These are precisely
the signs in the full original Hochschild differential. The two possible
orders of the first-disk insertions have relative sign
`-(-1)^((2s-1)(m-1))`. Consequently the resulting identity is

\[
\boxed{
\begin{aligned}
&bU_2^{\mathrm{BCOV}}(u^s\phi,u^\ell\mu)
 +U_2^{\mathrm{BCOV}}(u^s\phi,u^{\ell+1}\iota_r\mu)\\
&\qquad=[U_1(u^s\phi),U_1(u^\ell\mu)]_G.
\end{aligned}}
\]

The second term is the variation of the original incoming closed field. It
is present even when a particular closed-field cohomology representative
would make it vanish. The proof is an identity of field variations and
cyclic actions for arbitrary positive `s` and nonnegative `ell`; it does not
extrapolate from a finite table.

For the product first disk, its original linear Ward identity gives

\[
 bU_1(u^{s+\ell-1}\phi\mu)
 =U_1(u^{s+\ell}\phi\iota_{q+r}\mu).
\]

When the rank decreases from `k` to `k-1`, the sign in the second
Kodaira--Spencer operation reverses. The two `iota_r` terms therefore
cancel without omitting either one. The complete second identity is

\[
\boxed{
\begin{aligned}
&bU_2^{\mathrm{KS}}(u^s\phi,u^\ell\mu)
 +U_2^{\mathrm{KS}}(u^s\phi,u^{\ell+1}\iota_r\mu)\\
&
=[U_1(u^s\phi),U_1(u^\ell\mu)]_G
 -(-1)^k U_1(u^{s+\ell}\phi\iota_q\mu).
\end{aligned}}
\]

The last term is the first disk on the original Schouten bracket in the
stated coefficient convention. In particular the result is not only a
Hochschild primitive of a selected part of the bracket.

The quadratic part of the closed coordinate change (38) is
`Sigma^2/(2u)`. Its polarized cross term on these two inputs is
`u^(s+ell-1) phi mu`. The associated first-disk contribution, with the
rank-`k` ordered coefficient sign, is exactly the difference between the
two displayed second-disk representatives. At this closed-field order a
BCOV cubic sphere has no descendant insertion; since `s>=1`, it supplies
no quadratic closed term. This agrees with the first boxed Ward identity.
Higher arities of the nonlinear coordinate change are not used or inferred.

Cyclicity follows by rotating the literal full cyclic sum. For Type I,
`2s-1` is `1` modulo `4`. Reversal of this block has the same combined
transpose and odd-slot sign as reversal of the single original spectator.
Also the new open arity differs from `m` by a multiple of four, so its
reversal sign equals the original one. Both second disks therefore satisfy
the orthogonal trace reversal identity whenever the two incoming fields
satisfy the Type I conditions.

## Zero arity, scalar pairs and the earlier first descendant

For `k=0`, the scalar-scalar bracket and both linear divergence terms vanish.
The full cyclic formulas still retain the homogeneous coefficients

\[
\begin{aligned}
U_2^{\mathrm{BCOV}}(u^s\phi,u^\ell\mu)
 &=\frac{(2s+2\ell-1)s!\,\ell!}{(2s)!(2\ell)!}\phi\mu,\\
U_2^{\mathrm{KS}}(u^s\phi,u^\ell\mu)
 &=\left(
 \frac{(2s+2\ell-1)s!\,\ell!}{(2s)!(2\ell)!}
 -\frac{(s+\ell-1)!}{(2s+2\ell-2)!}
 \right)\phi\mu.
\end{aligned}
\]

The remaining ordered open arguments are multiplied in their original
order. These coefficients have a role in the preceding rank-one chain
identity and cannot be discarded independently. For `ell=0,s=1`, the
zero-arity coefficients are `1/2` and `-1/2`; both have zero Hochschild
differential.

For `s=1` and `iota_r mu=0`, the formula reduces identically to

\[
U_2^{\mathrm{BCOV}}(u\phi,u^\ell\mu)
 =(-1)^k\frac{k+2\ell+1}{2}U_1(u^\ell\phi\mu),\qquad
U_2^{\mathrm{KS}}(u\phi,u^\ell\mu)
 =(-1)^k\frac{k+2\ell-1}{2}U_1(u^\ell\phi\mu).
\]

This is the previous calculation with exactly the same representative.
For the divergence-free primary vector, the Kodaira--Spencer representative
vanishes for every `s`. Its Bershadsky--Cecotti--Ooguri--Vafa coordinate image
retains the product first disk required by the coordinate change.

### A complete off-shell rank-one check

At `s=1,ell=0,k=1`, keep both incoming closed momenta. For the single
open argument `p_1`, the complete results, with the common scalar coefficient
`phi` removed, are

\[
\begin{aligned}
U_2^{\mathrm{BCOV}}&=-\mu(p_1)-\tfrac12\mu(q)-\tfrac12\mu(r),
&U_2^{\mathrm{KS}}&=0,\\
[U_1(u\phi),U_1(\mu)]_G&=-\tfrac12\mu(q)+\tfrac14\mu(r),
&(-1)^kU_1(u\iota_q\mu)&=-\tfrac12\mu(q).
\end{aligned}
\]

The incoming-linear terms are `3 mu(r)/4` and `mu(r)/4`, respectively.
Thus the two full equations read

\[
-\frac{\mu(q)+\mu(r)}2+\frac{3\mu(r)}4
=-\frac{\mu(q)}2+\frac{\mu(r)}4,
\qquad
0+\frac{\mu(r)}4
=\left(-\frac{\mu(q)}2+\frac{\mu(r)}4\right)
 +\frac{\mu(q)}2.
\]

The full variation would fail if either incoming divergence term were deleted.

## Exact archives and independent replay

[`coefficients.json.gz`](coefficients.json.gz) gives every nonzero ordered
coefficient for the 36 Type I cases with `s=1,3,5`, `0<=ell<=3`,
`0<=k<=5`, and `k+ell` odd, plus the zero-arity boundary case. Its six columns contain exactly 39,917
nonzero rational coefficient entries, compressed with a fixed zero timestamp.
Each record
contains both second disks, both incoming-linear terms, the complete
first-disk bracket and the closed bracket. The two independent source
momenta are labeled `-2` and `-1`; nonnegative labels are ordered open
momenta. This retains the complete polynomial in both source momenta.

[`calculate.py`](calculate.py) constructs the formula directly and checks
all ordered coefficients. [`independent.py`](independent.py) reconstructs
the original first disks from the exterior simplex integral, varies every
original action slot, and independently builds the signed matrix-word
faces and brackets. It imports neither the construction nor the original
first-disk coefficient generator. It compares every coefficient, tests the
omission of the incoming divergence, and rejects alterations of the cyclic
sign, the coordinate-change term and an archived coefficient.
The 220 complete-symbol identities are 74 Ward identities, 74 cyclic
identities and 72 Type I reversal identities. The zero-arity boundary case
has the first two identities and is outside the Type I reversal sector.

Run from the repository root:

```sh
python explore/type-i/descendant-second-disk/calculate.py
python explore/type-i/descendant-second-disk/independent.py
```

The result completes the original scalar-descendant second-disk family
in the flat holomorphic local theory. It does not supply pairs of two
positive-rank descendants, the remaining constant top-field quantum
exchanges, the three-loop threefold exchange, or the untwisted
supersymmetric eleven-dimensional higher-derivative action.
