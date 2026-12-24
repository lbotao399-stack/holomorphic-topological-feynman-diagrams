# The three contributions at four assigned vectors

Use the [ordered source](ten-four-ordered.md), the
[representative of the ninth projection](nine-variation.md)
and the [pure adjustment at eleven](twelve-pure.md#the-pure-adjustment).
Here $P_*,E_*$ include $-Z^{\rm op}D_7,+J^{\rm op}D_7$ respectively,
with $D_7$ the residual on the right of the constrained equation.
Write $B$ for the spinor-to-pure hexagon and $G$ for the four-to-two
hexagon. We compute the leading part of
$$
             d_S K=-E_*,\qquad P_*+\pi_{11}BK .
$$
The operator $d_S$ is the gauge and transport differential with
abelian spinors. In the pure expression $\pi_{11}$ selects exactly
eleven cyclic factors of Lie degree two.

For a coefficient with $h$ vectors and $r$ [old vector tests](vector-flags.md)
its assignment is $i=h-r$. Keep the outgoing equation at eight
total vectors. First we determine the actual equations on the
low coefficients. Only after doing this do we take the quotient
discarding assignments at least five. In the last step the
subtracted primitives must be differentiated in the full system.

## The remaining pure coefficient

At determinant eleven the term with two fourth traces at two
vectors has zero projected contact. A tree keeps both traces.
A loop either keeps one or joins the two into one cycle,
leaving at most nine cycles. Its bracket variation retains
at least one fourth trace. With nine or fewer cycles, a
nonmetric input can be omitted in both tests. The loop reaches
at most ten and the tree keeps the higher Lie degree. Its
bracket has level at most seventeen, and at equality either
a higher cyclic degree survives or the open Lie degree is at
least three by the [adjoint argument](nine-spin.md#pure-input).

The metric inputs at ten and above have been removed. Use
$\pi_9 K_0=-U_9$ with the full [first variation](nine-variation.md#the-first-variation).
The unvaried coefficient has assignment at least five. Thus the
remaining pure input at assignment at most four is
$\int a_4\wedge C_4$ with nine old metric currents $D$. The
subscript on a coefficient below counts its unvaried vector slots.
For the first tree write $A$ for replacement of one such slot by
the two-current vector $R_{(2)}$, using its prescribed sign and
all its derivatives. In $\iota_R$ and $\mathcal L_R$ below use
$R=R_{(2)}$. Write $\nabla=d_X+\mathcal L_X$ for transport of
a coefficient form, including the induced coefficient differential
when using independent fields.

Keep the first gauge jet $F$, spinor bracket $Q$, and symmetric
traces of the [marked calculation](five-source.md). The entries
in each row multiply the four displayed marks in order, under
the integral, with coefficient first.
$$
\begin{array}{c|c|rrrr}
 n &\text{old }D&C_4&-4B_3&6E_2&-4[Q,Q,Q,F]_4\\\hline
 9&5&\alpha_8&\omega_7&\eta_6&\xi_5\\
 10&7&a_6&w_5&\eta_4&\\
 11&9&a_4&w_3&&
\end{array}
$$
All marked traces here have degree four. The coefficient forms
have spatial degrees one through four. A subscript is omitted
on a mark when its full expression is given. The last entry
$w_3$ will be obtained from the actual two-spinor equation.

In each of the first two pure equations with one fourth trace,
the tree gives $A$ on the previous one-form and the no-site
spinor loop gives minus contraction on the previous two-form.
For the latter use the [variation of the total wheel](seven-cartan.md#the-tangent-primitive).
With the previous two-form $\omega$ the variation is
$\omega\wedge\iota_R C_4=-(\iota_R\omega)\wedge C_4$.
The skew-block derivative with one marked triple adds at most
two cycles to the old currents, below the required three.
Thus the ten-cycle term in the fifth equation at eleven is
exactly $(A a_6-\iota_R w_5)\wedge C_4$.
This also follows directly from the [circle count](twelve-pure.md#the-pure-adjustment).
At ten use the [eight-cycle equation](ten-pure.md#the-inhomogeneous-term).
No cut on old metric currents reaches either count.

## Coefficient equations

For the two lower rows use the [equation at six](ten-six.md#the-gauge-equation-at-six)
and the [equation at five](ten-four-free.md#closure-before-the-spinor-evaluation).
The one-trace components satisfy
$$
\begin{aligned}
 \nabla\omega_7&=\partial\alpha_8,&
 \nabla\eta_6&=\partial\omega_7,&
 \nabla\xi_5&=\partial\eta_6,\\
 \nabla w_5&=\partial a_6-A\omega_7+\iota_R\eta_6,&
 \nabla\eta_4&=\partial w_5-A\eta_6+\iota_R\xi_5 .
\end{aligned}                                                       \tag{1}
$$
In particular the six-spinor term of the ninth input enters the
four-spinor term of the tenth input. For spatial degree $p$ let
the numerical coefficients of the four columns be
$1,-4,6,-4$ in order. Varying a first jet in column $p$
gives $(5-p)/p$ times the spatial derivative of the next mark.
The ghost sign $(-1)^{9-p}$ and the integration sign
$(-1)^{p+1}$ multiply to one. This gives respectively
$4,-6,4$ times the derivative of the preceding coefficient.
Conversely varying a bracket in column $p+1$ gives $p/(5-p)$
times the contraction of the preceding mark. The ghost sign
$(-1)^{8-p}$ and the sign $(-1)^{p+2}$ for contracting the
vanishing six-form multiply to one. The three coefficients are
$-1,4,-6$. Thus the last term in the equation for $\eta_4$
has the indicated plus sign. Products with an additional
fourth trace or with two odd marks give no term in (1).
A substitution on the latter retains a second marked factor.

Use scalar coefficients $\gamma_9,\gamma_7,\gamma_5$ for the
spatial exact terms on these same current slots. The lifted
pure equations and their scalar partners are
$$
\begin{aligned}
 \nabla\alpha_8&=\partial\gamma_9,& \nabla\gamma_9&=0,\\
 \nabla a_6&=\partial\gamma_7-A\alpha_8+\iota_R\omega_7,&
 \nabla\gamma_7&=-A\gamma_9+\iota_R\alpha_8,\\
 \nabla a_4&=\partial\gamma_5-A a_6+\iota_R w_5,&
 \nabla\gamma_5&=-A\gamma_7+\iota_R a_6 .
\end{aligned}                                                       \tag{2}
$$
Here $\partial$ is the spatial exterior derivative. An integrated
zero paired against one closed four-form is a spatial gradient on
the other slots by [the translation sequences](../../current.md#integration-and-gradient-shifts).
These slots include at least five two-forms. The spatial derivative
on their scalar coefficients is injective. The same comparison
holds before specialization by the [free coefficient argument](flag-kernels.md#translations-and-the-value-of-the-vector).
This gives the left column, and applying $\nabla$ gives the right.

Indeed $\iota_R\Omega$ is the prescribed multiple of $D\wedge D$
for the volume $\Omega$. The alternating identity on six indices
gives $\iota_R D=0$, hence $\mathcal L_R D=0$. Consequently on
these forms
$$
 \{\nabla,A\}=\mathcal L_R=\partial\iota_R+\iota_R\partial,\qquad
 A\iota_R=\iota_R A,\qquad A^2=\iota_R^2=\partial^2=0 .
$$
The first equality uses the [variation of the transport vector](seven-old.md#the-remaining-equation),
also on the independent [Taylor coefficients](vector-flags.md#the-coefficient-differential).
Two replacements by the same even vector cancel on the alternating
slots. In particular
$$
\begin{aligned}
 \nabla(Aw_5-\iota_R\eta_4)
 &=\mathcal L_R w_5-A(\partial a_6-A\omega_7+\iota_R\eta_6)
              -\iota_R(\partial w_5-A\eta_6+\iota_R\xi_5)\\
 &=-\partial(Aa_6-\iota_Rw_5).
\end{aligned}                                                       \tag{3}
$$
Use (1) and (2) before truncation, polarizing any required
variation with the [change of base vector](vector-flags.md#a-further-variation).
In particular retain $\gamma_9[2]$ and $\gamma_7[1]$ in the
twice-varied first and once-varied second gradient equations.
Their assignments are seven and six. Only after polarization
can assignments of at least eight be omitted.

## The three-vector two-spinor term

Work in the [ambient quotient](triple.md#universal-operators-on-the-paired-error).
For $a$ cycles, $m$ open paths, relative spinor order $l$ and $q$
skew letters, discard $m-l\ge7$, $L=2a+m+l<17$, cyclic Lie degrees
above two and, at exactly seventeen, open Lie degrees at least three.
At seventeen the [entire level](nine-spin.md#the-whole-last-level)
contracts with Euler denominator $17-2a>0$. We use no further
exclusion on products of matrices.

Above seventeen the gauge cohomology in degrees $16$ through $20$
is zero. In degree $21$ it is represented by a single exterior
triple and nine metric currents. Indeed in the high filtration
$m-l\ge7$ the ordinary splitting page has $x,b,c$ singleton,
triple and quintuple paths and $s$ metric cycles with
$$
 q=2s+x+3b+5c,\quad m=x+b+c,\quad
 L\le q+x-b-3c-7\le q-4 .
$$
Here $x\le5$ and $b+c\ge2$. Even at $q=22$ the odd $L$ cannot
exceed seventeen. Thus through degree $21$ the high quotient
does not add classes or lose the indicated triple. In the
uncut calculation the [singleton contraction](../spin-reduction.md#removing-the-spinor-derivatives)
sets $x=l=0$, with $b+c$ odd and $2s+b+c>17$, proving the list.

For the actual two-spinor coefficient of degree twenty-six the
source first enters this quotient at four. In fact the ordered
four-spinor term starts at four, the first derivative on the
tenth pair can use just the tree on $J_2(5)$ at this count,
and the direct second derivative of the ninth input starts
later. The only surviving pure bracket at four is the variation
of $a_4 C_4$ away from the metric slots. Terms on a spin-metric
partner keep the fourth trace. This applies also after the
[correction at seven](simultaneous-seven.md#the-two-evaluation-kernels).

Through three, lift the high error by the
[degree-twenty-seven calculation](eleven-spin.md#lifting-the-high-clifford-error).
For clarity its six possible rows above seventeen are in the
[replay](twelve-low.log). They have $h\le2$, at least one $D$
and at most seven exterior factors counting momentum indices
separately. The outgoing equation at three is present. Their
point groups vanish by the [rank-four contraction](../marked-scaling.md#point-assertion)
with base weight at least $110-70=40$. After removing this
invisible error, the uncut gauge comparison through three
leaves
$$
 (h,b,c,s)=(1,1,0,10),\quad(1,0,1,9),\quad(3,1,0,9).
$$
The first two have homogeneous transport at two. The same
point contraction removes them. Take the last representative
to be $-4\int w_3\wedge B_3$. Only ambient boundaries and
elements annihilated by $\pi_{11}B$ have been used in this
calculation of the class.

At four the term $6\eta_4\wedge E_2$ gives a gauge derivative
of the no-site tangent primitive and $4(\iota_R\eta_4)\wedge B_3$.
The $E_4$ row gives a quintuple with at most eight spectator
cycles. It has $L\le17$ and is excluded at equality. An old
fourth trace remains intact. A product of two odd marks gives
a gauge derivative and a mark retaining $C_4$, or zero by the
six-form contraction. These are the [zero-site tangent identity](ten-six.md#the-gauge-equation-at-six)
and [product formula](seven-rest.md#one-old-fourth-trace) with
the new current counts. On $J_2(5)$ only the triple with seven
old $D$ can reach this gauge class by the tree. The equation
on the surviving triple is therefore
$$
 -4\nabla w_3+4\partial a_4-4Aw_5+4\iota_R\eta_4=0 .              \tag{4}
$$
The triple injects into the gauge group by the preceding
calculation. In particular (4) holds for the actual coefficient
forms and can be used to prescribe the independent differential
of $w_3$. Its square is zero by (2) and (3).

## The leading projected contact

Now discard assignments at least five. In this quotient
$\nabla a_4=\nabla\eta_4=\nabla(Aw_5)=0$ and
$$
       \nabla w_3=\partial a_4-\omega^\#,\qquad
                      \omega^\#=Aw_5-\iota_R\eta_4 .
$$
The independent three-form calculation below only uses the
closure of $\eta_4$ in this quotient. The same applies to the
other four-vector marks with their full old derivatives.

Take $U_2$ to be the tangent primitive on the four-vector marks
with **all** vector placements, differentiating only explicit
marked slots. A solution of the leading two-spinor equation is
$$
                     K=-4\int w_3\wedge B_3-U_2 .                 \tag{5}
$$
Indeed the [two-bracket identity](eleven-cartan.md#the-two-bracket-marks)
gives the full differential on $E_2,E_4$, with the lower
tree counts discarded by their last level. An intact fourth
trace is excluded. For the products $B_jB_k$ without a fourth
trace use the [tangent derivative](two-mark.md#the-primitive)
on those products alone, since their coefficients are now
closed. The pure primitive vanishes. In the total wheel
variation the pairing on $B_3$ produces a fourth trace and
the pairing on $B_5$ gives zero. These assertions are on
entire factors before distributing derivatives. For $s\le5$
old $D$ the mixed block has $2a+m\le2s+2+4\le16$ and the
skew derivative retaining the external bracket has
$2a+m\le2s+4+1\le15$ by the [two-label bounds](two-mark.md#two-spinor-term-of-the-primitive).
Both miss eleven under $B$, irrespective of relative momentum.
The two cuts on $K_0$ and the tree on its prescribed metric
entry are the only pure terms here. In particular $T_2$ on
$J_2$ takes no old vector and uses assignment at least five.
The saturated $J_0$ with two old flags retains a nonmetric
factor at assignment four. All ninth labels have assignment
at least five by the [source list](flag-sources.md).

Write $U_0$ for the oriented derivative on a two-form
coefficient in the [coefficient-first convention](seven-cartan.md#substitution-and-the-remaining-tree).
In $\pi_{11}$ modulo pure boundaries the three terms are
$$
\begin{array}{l|l}
 \text{fourth-trace cut and triple in (5)}
       & +\pi_{11}U_0[Aw_5-\iota_R\eta_4]\\
 \text{spinor loop on }-U_2
       & +\pi_{11}U_0[\iota_R\eta_4]\\
 \text{tree on }\pi_9 K_0
       & -\pi_{11}U_0[Aw_5].
\end{array}                                                       \tag{6}
$$
The first line is the [oriented identity](seven-old.md#the-remaining-equation)
with source (4). The second uses the [independent four-current
support test](eleven-cartan.md#the-two-bracket-marks), which
retains the derivative to the next row before setting the
higher forms to zero. For the quintuple the five-current
support test there gives zero. The third line is the
[old vector variation](nine-variation.md#the-first-variation).
Thus (6) sums to zero. The differential on the primitives
used here must still be restored on assignments five and higher.

~~~sh
python3 -IB twelve-low.py | cmp - twelve-low.log
~~~
