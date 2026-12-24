# The coefficient equations after fixing representatives

Use the [vector flags](vector-flags.md) and
[ninth inputs](flag-sources.md). Here $d_X$ includes the
coefficient differential and ordinary vector transport.
We give details of three restrictions in this construction.
A prescribed representative can impose a gauge equation on
the **next** coefficient. In particular its next coefficient
cannot always be declared an arbitrary independent field.

## Translations and the value of the vector

For a space of positive skew and ordinary spinor inputs one
can take all gauge splittings over total translations.
Indeed the scalar adjoints in the
[translation proof](../README.md#why-integration-costs-no-additional-gauge-degrees)
and the [spinor adjoints](../twelve/joint.md#the-last-spinor-error)
preserve the kernels and images. The same proof applies to
formal metric and Clifford diagrams before taking an evaluation
kernel. All input spaces in the splittings below have at least
fourteen skew letters. Their translation Koszul Laplacian is
strictly positive in positive exterior degrees by that proof.
In particular one can choose translation-linear,
linear-field-equivariant gauge inverses on images and
projections on gauge classes. One can prescribe the usual
representatives on the free-current and exterior-mark
classes. For this last assertion use the inverse to the
map from those representatives to gauge classes, which
intertwines translations.

An integrated expression on the old inputs therefore has
independent test coefficients after moving the common momentum
off those inputs. A constraint such as the use of a closed
four-form is a relation on its **jet module**. To use the
full test $\int a\wedge C_4$ one must divide $a$ by the image
of the spatial derivative on scalar coefficients, or retain
the scalar equation when working with a lift to $a$.
In the first description the translation generators for the
entire product, including $C_4$, are free. In the second,
whenever the additional source is an integrated relation,
lift that relation to an exact one-form by the
[gradient sequences](../../current.md#integration-and-gradient-shifts).
They are exact here also with independent coefficient jets
because of the free momentum on that field. The scalar is
unique since there are no constant functions linear in a
free coefficient field. Thus its differential is forced by
the one-form equation and injectivity of the spatial
derivative. These two procedures give the same integrated
identities, including their variations.

Let $V$ be the difference vector and $Z=X+V$ in the notation
of the [coefficient construction](vector-flags.md#independent-coefficients).
The terms with $X(0)$ in the transport on each test jet are
the common $-X^j\partial_j$ on that jet. This includes $V$
since $-V^j\partial_j X^i$ differentiates $X$.
After integration the coefficient action has this same
value term, and terms from the positive jets of $X$ only.
With its induced action on coefficient jets the value part
on a whole product is a total derivative. The nonlinear
terms from taking $V$ as a variation do include its value.
For example at degree one in $V$, putting $V=v$ constant
in the mixed term of $dV$ produces the variation of the
old coefficient in direction $-v^j\partial_j X$. On actual
Taylor coefficients it cancels $v^j\partial_j$ of the base
coefficient in the adjoint transport. This is just the
chain rule on all positive $X$ jets. On independent
coefficients keep the value slot and its own equation.
Setting that slot to zero in the independent algebra would
lose this identity. The point comparisons are made only
after the indicated old slots have been differentiated and
$V=0$ has been imposed. All remaining explicit vector
arguments are positive.

## The tenth pair and its first variation

One may keep **full** Clifford grades also on the one-flag
spinor coefficient in (5) of the
[ninth source calculation](flag-sources.md#compatibility-of-the-last-ordinary-and-paired-rows).
For this version add $+e[1]$ to its right hand side, with
$e[1]$ an independent one-flag operator of assignment seven
in the high gauge cycles $m-l\ge7$. It specializes to the
first variation of the [eighth error](output-eight.md#the-ninth-equation-on-the-paired-input).
Take its ordinary adjoint transport. The high subspace and
the gauge cycles are stable under transport. The missing
zero-flag field has assignment eight, so there is no
inhomogeneous term from it. The discrepancy of the resulting
equation on $e[1]$ begins in assignment eight on substitution.
The whole-field equation on $\Delta[1]$ is treated in exactly
this way using its first jets and whole pair momenta.

In the tenth source the additional term from $\Delta[1]$
is $G\Delta[1]$ on the left. The finite residue has only
finite poles, so the first contact identity on it holds in
all grades. The only possible two-spinor first-order Jacobi
return on ordinary zero- and one-flag inputs uses at most
one old matrix and four ordinary actions. In fact the
three-triple input at nine has **two** old flags in the
retained complex, and the Jacobi hexagon cannot cut a vector.
These statements apply before the two-spinor grade quotient.
At two old flags only the pure metric row is retained.
Its identity uses the pure first derivative, which has no
Jacobi return. The pure source has no dependence on $e$
or $\Delta$. Thus one may use full-grade consistency on the
tenth pair. In the last derivative the only spinor contribution
from the new error can be $A e[1]$, zero in the quotient.
Its pure hexagon is zero and a pure second contact on two
spinors cannot cut a vector. The same conclusion for (7) of
the source calculation follows.

To construct the coefficient fields with the
[fifth and sixth representatives](ten-six.md), use $S_0,S_2$
for the two first sources on the left, thus
$S_0=(TH)^{[0]}$ and $S_2=(TH)^{[2]}+G\Delta-e$ in the range
just specified. Write
$$
 \begin{aligned}
 F_h^0&=d_g J_0(h)+d_XJ_0(h-1)+(S_0)_h,\\
 F_h^2&=d_g^S J_2(h)+d_XJ_2(h-1)+\beta J_0(h)+(S_2)_h .
 \end{aligned}                                                     \tag{1}
$$
The subscript $h$ counts vectors **before** removing the flags.
All terms of (1) are polarized on every retained flag.
With the full first source already constructed the identities
on possible residuals are
$$
 \begin{aligned}
 d_g F_h^0+d_X F_{h-1}^0&=d_X^2J_0(h-2),\\
 d_g^S F_h^2+d_X F_{h-1}^2+\beta F_h^0&=d_X^2J_2(h-2).
 \end{aligned}                                                     \tag{2}
$$
These follow by the graded product rule even while the square
on the new coefficient fields is still to be checked.

First use $J_0(h)=0$ through five and the current representative
at six. The first source begins at seven. Define $d_XJ_0(6)$
as the negative of its seventh gauge class on the actual
free-current representatives. This is a prescription for
the independent coefficient differential, since their
values are independent after translation elimination. Solve
$F_7^0=0$ on the remaining gauge boundary by a translation-linear
inverse. Write $J_0(7)$ as that primitive plus an independent
gauge cycle. On a metric entry already specified by the
[oriented change](nine-variation.md#the-unvaried-primitive)
use the specified primitive instead. It satisfies the same
equation on independent inputs. In particular the
seven-metric variation of the bare source is included.
The right hand side of the first line of (2) at eight is
now an exact current, so vanishes by injectivity. This proves
the square on the sixth coefficient. In using this argument
a derivative of the newly introduced cycle may temporarily
be taken to be ordinary operator transport, since that action
preserves the gauge kernel. The identity is independent of
this temporary choice.

Now impose $F_6^2=0$ by (4) of the
[flag source calculation](flag-sources.md#the-induced-equations-at-assignment-four).
The tree and tangent variations there are in the free marks.
Only single paths occur in the extra source. Thus the
omissions of multiple paths in the fifth-row list impose no
additional equation. The second line of (2) at seven gives
$d_X^2J_2(5)=d_g^S F_7^2$. Its left hand side is in the free
undifferentiated marks. Indeed the second application of
transport cancels the action on the argument slots, leaving
the square on their coefficient fields. These representatives
inject into gauge cohomology by the
[full singleton comparison](../spin-reduction.md#removing-the-spinor-derivatives).
Hence both sides are zero. With the known lower terms,
the equation for $J_2(7)$ is now a closed gauge equation
on $23-7=16$ skew inputs. Its gauge group is zero in full
grades. The same comparison leaves only odd skew counts
$3b+5c+2s+4r$ with $b+c$ odd, by transpose.
Consequently $J_2(7)$ too is a gauge primitive on the
known right hand side plus a free gauge cycle.

On the two free cycles at seven define the differential by
$F_8^0=F_8^2=0$, using the **full derivative of the chosen
primitive** in each row. The first residual without that
definition is gauge closed by (2) and the square on $J_0(6)$.
After solving it, the second residual is gauge closed by (2)
and the square on the prescribed $J_2(6)$. That prescription
uses only $J_0(6)$ and lower labels whose square has already
been checked. Thus the required right sides have values in
the stated cycle spaces. At higher counts use the ordinary
coefficient equations on unrestricted terms. Applying (2) at
the next count proves the squares on the cycles and then on
the later fields. Through $t=8$ only a field of assignment at
most six needs a square check. At fixed determinant and
assignment a primitive depending on the pure seventh cycle
can enter the spinor equation, so put that pure label before
the spinor one. The other extra terms have later assignment
or lower determinant. This gives the same ordinary transport
on the graded fields as in the flag construction.

If the [difference-zero gauge change](twelve-pure.md#the-two-spinor-coefficient-at-seven)
is required on $J_2(7)$, perform it after this construction.
The gauge inverse there acts linearly on the old slots and
the complete change includes the vector differential of
its primitive at eight. The whole pair equations and their
variations persist. This procedure avoids imposing an
additional restriction on the cycle differential. It can
be chosen to act trivially when the difference-zero symbol
has already been removed, by taking a linear section on
that symbol.

## Substituting the projected primitive

If an entry $L$ is prescribed as an expression $U$ in the
earlier fields, the coefficient rule for $L$ is automatic
precisely when its complete equation holds on $U$ before
specialization. In this case (2) gives the same square
test as for a free cycle. In particular the nine-metric
entry of $K_0$ uses the [operator identity](nine-variation.md#the-unvaried-primitive)
before making the [first variation](nine-variation.md#the-first-variation).
For the ordered paired part use the actual field values
$C_7=0,\ C_8=M+\Delta$ in the finite residue convention of
[the ordered equations](nine-high.md#the-paired-equations-hold-before-taking-the-loop).
At $C_8$ this notation includes the principal-part lift of
$M$ and the ordered projections. Apply the same first variation
to the residue before moving the spinor derivatives by parts.
The pair adjoints and the translation reductions are linear
and commute with this operation by prolongation.

In that calculation the extra source for the $C_8$ equation
is $-d_g C_9-\widehat A(Z'_9)$. The fields on the right
have assignment nine before variation and at least eight
after it. The $C_7$ equation uses $d_g C_8=0$, valid on
the first variation as well. Consequently after pullback
and in the retained quotient the $C_8$ variation has
exactly ordinary operator transport as prescribed in (1)
of the [source list](flag-sources.md#coefficients-needed-at-determinant-nine).
This does not discard the tree on $\Delta[1]$. The term
$A Z'_9$ in the **tenth** two-spinor source was already
differentiated once, so its new variation uses $Z'_9[2]$
at assignment seven. Confusing these two occurrences of
the ninth row would lose a retained term.

The pure nine-metric primitive has degree twenty-six, hence
at most eight vectors. The identity for it needs nine, and
its first variation needs eight remaining vectors. The
coefficient of assignment eight before variation contributes
its one-flag operator of assignment seven. In particular
the transformation includes the shift of the one-flag
inputs by twice their two-flag terms. The omitted equations
at ten remain beyond the test. This verifies the pullback
inside the independent quotient, retaining the tree on
the resulting metric coefficient.
