# The nine-current projection with four metric spectators and two fourth traces

Use the [free four-vector equation](four-vectors.md) on the component
with four old $D$'s and the [bracket variations](five-source.md).
At six vectors the pure term has two copies of $C_4$. At five the
spinor term has one $C_4$ and one $[Q,F,F,F]_4$. At four include both
the $[Q,Q,F,F]_4$ mark with one $C_4$ and the product of the two
$[Q,F,F,F]_4$ marks, with arbitrary derivatives on the whole products.
Here $F=\partial A$ and $Q=[\Psi,\Psi]/2$.
We use the first two equations of this descent, including the
differentiated variation on the surviving $C_4$. In particular the
coefficient of the two products need not be transport closed.

Temporarily hold all four old $D$'s independent, with ordinary
transport. Denote by $\Phi$ the sum of the rows just given, and
let $\mathscr R$ be the wall tangent on the skew and spinor fields.
Use the first hexagon only on the displayed arguments. Its pure and
two-spinor outputs $V,S$ have a joint primitive $J_0,J_2$ modulo
the terms specified below:
$$
 \begin{aligned}
 V&=dJ_0+V_{\rm rem},\\
 S&=d_SJ_2+\beta J_0+S_{\rm rem},\\
 \pi_9 T^{[0]}(J_0,J_2)&=0 .
 \end{aligned}
$$
The pure remainder has two intact cyclic degree-four factors.
The spinor remainder has at least one. The last assertion still
holds after specialization of the old currents and their spinor
completion. We describe the additional cuts on those currents at
the end.

## The primitive

Let $Y$ be the left gradient of $\Phi$ in the independent $Q$.
The equations in these rows give $d\Phi=0$ modulo $Q^3$ for
$dA=A^2-X^a\partial_a A+Q$, $dQ=RQ$. Write $Y=Y_0+Y_1$, with
subscript the number of $Q$'s. Thus $Y_0$ is one symmetric skew
triple times a coefficient with one intact $C_4$, after integrating
off $Q$. The part of $Y_1$ from two products is $kQ$ with the
[self-adjoint operator](mixed-mark.md). The other part of $Y_1$
retains a $C_4$.

Take the odd derivation $J A=-Y$, with all other independent fields
fixed. Take $J_0,J_2$ to be the pure and two-spinor terms of
$\mathcal W'_{\mathscr R}(J')$. The [tangent identity](weil-mark.md#the-first-contact-with-both-outputs)
applies to this $\Phi$ verbatim: its proof uses only closure in
degrees zero through two of the independent $Q$. It gives precisely
the two asserted equations with remainder
$J\mathcal W(\mathscr R)$. In particular it includes the variations
on the explicit skew letters of the two products.

At zero spinors the variation of the total wheel pairs $Y_0$ with
one first derivative of $A$ times metric and tangent traces. This
is the polarized [order-one calculation](../../initial.md#order-one);
the undifferentiated slot can be placed on the varied entry.
The symmetric triple therefore gives a second symmetric fourth
trace. In spin degree two a variation by $Y_0$ still has the
original $C_4$. A variation by $Y_1$ uses the pure total wheel.
Only the term $kQ$ needs a test. The relevant input of $k$ is
again a single first derivative times scalar metric and tangent
traces. By cyclicity its pairing with either triple gives a symmetric
fourth trace before applying any derivatives of the coefficient.
All those derivatives preserve the cyclic degree.

## Pure term of the primitive

In $J_0$ the derivative on the three explicit letters of $Y_0$
keeps the intact $C_4$. The two remaining letters and the adjoint
string can give at most two cycles: this is the double cut on one
fourth trace with two index lines. Thus there are at most seven
cycles altogether. Differentiating the other $C_4$ instead gives
the adjoint operator with one symmetric triple at either end.
The adjoint commutators make a single chain between them, so there
are at most five cycles altogether. A subsequent skew loop adds
at most one. A subsequent tree retains the intact fourth trace in
the first case and adds at most two cycles in the second. This
excludes nine metric factors.

## Two-spinor term of the primitive

The upper row of the tangent $J'$ gives three possibilities.

1. The spinor derivative of $-kQ$ gives the mixed mark $-kb$ and
   one ordinary off-diagonal action, where $b$ is the derivative of
   $Q$. The other term from $Y_1$ retains $C_4$.
2. The skew derivative on $Y_0$ with two ordinary off-diagonal
   actions needs only the cut on its other $C_4$. It gives the
   adjoint-to-adjoint operator between the two triple labels.
3. The skew derivative on $Y_1$ has no ordinary off-diagonal
   action. It is a skew wheel with the entire external $Q$ still
   on the mark.

For cases 1 and 2 use the [two auxiliary
marks](operator-chain.md#the-pure-projection-of-the-primitive),
with independent adjoint coefficient labels. In case 1 the single
oriented mixed block gives half the corresponding full marked
Hessian, up to the common parity sign. In case 2 only the
skew-adjoint projection of the marked block contributes. To see
both assertions, reverse the five unmarked sites and transpose
the six operators in their graded cyclic trace. Reversing five
momentum columns has sign $(-1)^{10}=1$. The reversed incoming
currents are the negatives of the original outgoing ones, exactly
the symbol rule for formal adjoint. The six odd coefficients supply
$(-1)^{15}$ on reversal, and restoring the marked site by cycling
past the five ordinary ones contributes $(-1)^5$. The five
skew-adjoint background entries supply another $(-1)^5$. Thus
the wheel derivative changes sign on replacing its mark by the
formal adjoint. Equivalently in the [simplex coordinates](../oriented.md#the-simplex-identity),
reversing the five vertices other than zero is even, the five-form
contributes $(-1)^5$ and reversing the six odd coefficients gives
$(-1)^{15}$. With five unmarked adjoints the total sign is again
$(-1)^{5+15+5}=-1$. For the mixed block the negative adjoint is the
opposite mixed Hessian block. With an odd left parameter $\epsilon$
use $v=\epsilon k$ in $H_1$ of the auxiliary calculation. Pulling
$\epsilon$ to the left gives blocks $-kb$ and $-ck$ since
$b^\dagger=-c$ and $c$ is odd. The argument also works with an odd
auxiliary parameter multiplying the mark.

The second-contact test on the auxiliary marks gives zero on
five cycles with both labels in one cycle. The total number of
letters counting each labelled triple once is at most eleven:
case 1 has two labels and at most four ordinary gauge actions
before the next hexagon, case 2 at most three. If the labels lie
in different cycles one is therefore paired with a single skew
letter. Its substitution gives cyclic Lie degree four.
This proves the zero projection in both cases.

In case 3 all spinor derivatives can be moved off $Q$. For the
doubleton with $C_4$ only the cut on $C_4$ matters. The adjoint
string feeds its remaining triple into the doubleton, leaving
one path paired with $Q$ and no new cycle. For the two products
distinguish the output triple of $kQ$ from the triple paired with
$Q$. A cut on the latter gives a single chain between the skew
output and that cut, hence one path on $Q$. In either single-chain
case $2a+m+l=9$. A cut on the output triple leaves the triple
paired to $Q$ and gives at most two new cycles. Thus
$2a+m+l\le13$. At equality the next loop needs five actions and
must pair the surviving triple with a single extra skew matrix,
which gives cyclic Lie degree four. A total derivative on that
triple does not change the argument.

## The old currents and the direct second contact

Complete the four spectator currents in the primitive to the full
metric current. Its gauge differential is zero. Through spin degree
two completion therefore supplies exactly the changes on the
spectators in the two equations. On the additional quadratic term
in the primitive the first pure case has an intact fourth trace.
The second pure case has at most four remaining cycles and no
Clifford ends on the spinor metric factor. Its next spinor loop
cannot reach nine cycles.

For the first derivative on the original input, any additional tree
preserves every $C_4$. A cut on an old metric current of the pure
row retains a fourth trace. If the other cut is on one of the
two fourth traces it joins two cycles, leaving at most five in all.
In the spinor row the only additional cut without an intact fourth
trace is one skew flag on the old metric current and one on $C_4$.
This joins them, with one triple still paired to the whole $Q$.
It has $2a+m+l=9$. The metric completion of the pure row with two
internal skew flags is covered by the spectator substitution above;
other internal flags preserve a fourth trace. Contracting inside a
four-spinor metric completion also preserves a fourth trace.

In the direct second derivative the pure row requires cuts on both
fourth traces. In a forest each receives only Lie words, preserving
its cyclic degree. A skew theta touching both has at most three
segments from the cuts and four uncut metric spectators. With a
spinor theta the two cuts must be on the skew arm, one on each
fourth trace. Its two marked endpoint labels are independent. The
[two-arm bound](../theta-contact.md#the-two-spinor-arms) gives at
most three new traces. In the spinor row a theta must have both
spinor flags and one skew flag on $C_4$, again giving the same
independent-label bound. A two-spinor metric completion of the pure
row leaves a fourth trace even with the third flag present. A
four-spinor input cannot enter this direct second contact.

## Mixed product and higher fourth traces at five

The [five-vector list](multi-five.md) also has the quintuple with
one fourth trace and three two-forms. Its pure input is zero. Use
the same tangent primitive with the two-spinor term $B_5 C_4$
and the corresponding four-spinor terms $E_4 C_4$ and $B_5 B_3$.
Here $B_j=[Q,F,\ldots,F]_{j+1}$, $E_j=[Q,Q,F,\ldots,F]_{j+2}$
have $j$ explicit letters $F$. The notation for products includes
the full old-current coefficient operators and all derivatives
of the whole factors. The [two variations](five-source.md#the-two-explicit-variations)
use $+5/2$ on the differentiated scalar coefficient and
$4\partial B_3$ on the fourth trace. The
[free equation](four-vectors.md#the-coefficient-complex) has
both terms, so the commutator with $J$ still gives the full
Hessian through two external spinors.

In $J\mathcal W$ a variation with an intact fourth trace keeps it.
On the product of bilinears the initial pure wheel pairs its
gradient with a first jet $F$. Pairing with a triple gives a
fourth trace, and pairing with a quintuple gives a symmetric
sixth trace. Both lie in the [excluded cyclic degrees](nine-spin.md#pure-input).
This test uses the full jet of the pairing after transferring
derivatives by parts. With $s=3$ spectators the pure primitive
has at most $s+2$ cycles plus an intact fourth trace or $s+1$
cycles without it. For a mixed or skew block with two endpoint
labels there are at most four further gauge actions. A cut
leaving an entire $Q$ has at most two additional cycles and one
open path. Thus
$$
                   2a+m\le\max(2s+2+4,2s+4+1)=12 .
$$
This excludes the projected contact independently of spinor
order. An extra old skew cut removing the fourth trace joins it
to its metric partner, with no derivative left on $Q$ and
$L=2s+1=7$. The first tree retains the fourth trace and the
theta with two spinor flags and one skew flag has at most
$s+3=6$ cycles.

The remaining five-vector triples have $(s,r)=(2,2),(0,3)$
with $r$ old fourth traces. At $r=2$ two skew cuts must join
the two fourth traces, leaving $L=2(s+1)+1=7$. For $r=3$
a fourth trace remains. A four-spinor contraction in these rows
retains at least one fourth trace, including after varying a
fourth trace in the original two-spinor coefficient.
For the other pure terms at six with $r\ge3$ the first loop
retains a fourth trace. The [direct bounds](ten-pure.md#direct-contact)
exclude nine for all these terms.

## Change of representatives

Write $U$ for the pair of primitive terms denoted by $J_0,J_2$
above. In the [equations of the tenth pair](../../eleven-nine.md#a-common-two-spinor-lift)
add $U$ to the pair, thereby subtracting its full order-zero
differential from the first source. In the joint projected
insertion retain the compensating term $-\pi_9 T^{[0]}U$, which
vanishes by the preceding calculation. The pure part of $U$
either has a fourth trace or has at most five cycles. It does
not affect any metric adjustment at seven or more, or the
eight-cycle pure representative. All terms of its two-spinor
part have zero ten-current contact as well, by the same estimates
or the compressed bound of eleven letters for the five-cycle
test. These are changes in the calculation of the formal class.
They require no change of the actual lift used for the integrated
trace comparison.
