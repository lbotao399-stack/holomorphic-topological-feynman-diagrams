# The five old currents and the sourced tenth triple

Use the [independent calculation](seven-cartan.md). Denote by
$J_0,J_2$ the tenth pair, with equations
$dJ_0=-V$ and $d_SJ_2+\beta J_0=-S$. Here $V,S$ include all ninth
sources with their prescribed signs. We determine the change due
to the single mark $\sigma\Phi$ from that calculation, leaving
every other source in the equations. Write $B$ for the
spinor-to-pure hexagon, $\pi_9$ for nine metric factors and
$L=2a+m+l$ for $a$ closed cycles, $2m$ Clifford ends and relative
spinor order $l$.

## Loop cuts on old arguments

Use independent differential operators $K_i$ on five two-forms,
with outputs of spatial degree $i$ and assigned vector counts
$9-i$, for $0\le i\le3$. Use
$\nabla K_i=\partial\circ K_{i-1}$ for $i>0$ and $\nabla K_0=0$,
with the [operator transport and finite order bounds](seven-support.md).
Let $\tau$ send each independent form in $\Phi$ to the corresponding
operator evaluated on five full metric currents, with arbitrary
derivatives. This intertwines the order-zero differential through
the required spin degrees. A derivative of the three-form
coefficient $\eta$ here is the derivative of the operator value,
including its input jets.

Let $T_\ell$ denote the first loop. Use the pure and two-spinor
outputs, respectively, of
$$
                (V_{\rm old},S_{\rm old})
                       =T_\ell(\tau\Phi)-\tau(T_\ell\Phi).         \tag{1}
$$
Thus the second term includes the metric completion of the five
old currents in the first pure output. The difference uses
$K_2,K_1$ alone. The four-spinor term with coefficient $K_3$
can only contract two spinors in a two-spinor output, so cancels
in (1). This also shows why none of the following operator tests
uses a vector degree above two after the second projection.

Every term of $V_{\rm old}$ has at most seven cycles. A cut on
two distinct factors joins them. When both cuts are on old
arguments the fourth trace stays intact. A pure output from a
spin metric loop also retains that trace. At seven this leaves
one intact $C_4$ and six cycles. Thus $\beta V_{\rm old}$ has,
besides $L<13$ and intact fourth traces, only one first-jet triple
with six other cycles. Indeed transfer the derivatives off the
whole inserted bracket. For a cut on $C_4$ use
$\beta C_4=4\partial B_3$ before integrating by parts. The
other six cycles need not be represented by closed currents.

There is a two-spinor cochain $J_{\rm old}$, linear in
$K_2,K_1,K_0$ and their jets, such that
$$
  S_{\rm old}=d_S J_{\rm old}+Q_{\rm old},\qquad
                    [\pi_9 B J_{\rm old}]=0 .                     \tag{2}
$$
Here $Q_{\rm old}$ has only the three exclusions just specified.
In particular its projected spinor loop vanishes as a cochain.

## The first equation and the second contact

Apply the differentiated heat identity to the two terms in (1)
with independent coefficients. For the first term hold the
operators fixed, then restore their transport. For the second
term perform the calculation on independent forms before applying
$\tau$. Each input has zero order-zero differential through four
spinors, and the [Jacobi Hessian](jacobi.md#contraction-with-the-jacobi-tensor)
vanishes even without a high Clifford cutoff. In the intervening
spin kernel the original pair is a single skew action or a scalar
spin metric, with at most four further actions, giving just
$k=2,6,10$ after skew projection. In the four-spinor term use all
bracket pairings and the metric placements with scalar trace $128$.
The two spinor contractions interchange with opposite signs as in
[the paired calculation](jacobi.md#an-arbitrary-four-spinor-input).

Neither input has explicit vector arguments. In the first derivative
identity restoring coefficient transport contributes a tree
replacing the transport vector by $R$. The two calculations differ
there by the input action of that Lie derivative, since
$$
  \mathcal L_R(K_i(D,\ldots,D))=
   (\mathcal L_R K_i)(D,\ldots,D)
     +\sum_{\substack{1\le j\le5\\\text{input slots}}}
             K_i(D,\ldots,\mathcal L_R D,\ldots,D).
$$
In spin degree two any term on the pure mark retains $C_4$.
The triple uses just the pure $R$ and pure $D$ in this formula.
Its two-current vector has $\iota_R D=0$ by the alternating
six-index identity in dimension five, or by writing $D$ in
skew normal form. Hence $\mathcal L_R D=0$ there. The other
vectors add at most one current. This leaves the undifferentiated
triple with at most six old cycles. Together with the preceding
test on $\beta V_{\rm old}$ this proves $d_S S_{\rm old}=0$
modulo the three exclusions.

For the pure second derivative use the identity on each input
with its coefficients independently transported, as in the
[closed four-current calculation](seven-cartan.md#the-closed-four-current-expression).
The possible new forest terms from a coefficient-transport vector
retain $C_4$. In the difference of the direct second contacts,
the [theta count](ten-pure.md#direct-contact) leaves no term at
nine. Both surviving cuts there were on explicit letters with
all five old currents intact. Thus
$$
                   \pi_9 B S_{\rm old}=0 .                         \tag{3}
$$
Here are the other terms in the difference of the compositions.
The tree on $V_{\rm old}$ cannot reach nine except at seven input
cycles, where it keeps $C_4$. The skew loop there reaches at most
eight. The tree on the remaining pure output commutes with
substitution on its explicit vector slots, since the operator
coefficients have no such slots. The remaining skew loop difference
requires a cut on an old current. Its input has at most eight
cycles, and every term at eight has the intact fourth trace by
the [first-loop count](ten-pure.md#the-inhomogeneous-term).
Such a cut either leaves it intact or joins two cycles. Finally the
spin metric completion of this pure output gives at most the input
cycle count plus one, again retaining the fourth trace at eight
input cycles. All these terms vanish in projection. This proves (3)
with the full relative derivatives on the metric slots.

## Proof of (2)

Use the full formal two-spinor complex before the cutoff in $m-l$.
Work modulo $L<13$ and intact fourth traces. In the
[singleton-free comparison](../spin-reduction.md#removing-the-spinor-derivatives)
one may leave arbitrary closed cycles beside the undifferentiated
exterior triples and quintuples. Indeed the differential on the
extra cycles is their own positive gauge splitting and transport.
The open word representatives are separately gauge covariant.
Taking the cycle differential first on this subcomplex reduces it
to precisely the usual current representatives by the
[cyclic comparison](../../current.md#relative-colour-calculation).
The differentiated spinors have already been eliminated on the
subcomplex, so there is no translation quotient remaining on the
cycles. Both inclusions are comparisons, also with the independent
operators by the finite label filtration. The extra differential
on them acts only on the operator coefficients, with no actual
gauge inputs substituted until evaluation.

It follows that the quotient by this enlarged subcomplex is acyclic.
At total degree twenty-five the number of remaining skew arguments is
$q=23-h\le16$, since the least assigned vector count is seven.
For $b$ triples and $c$ quintuples in an undifferentiated
representative, $b+c$ is odd by skew transpose, with
$$
              2a+b+c\ge13,\qquad 2a+3b+5c\le16 .
$$
Thus $b=1,c=0,a=6$. The projected loop must pair this triple
with one extra skew action, giving a symmetric fourth trace.
This proves the first part of (2). The
[first derivative identity](../spin-contact.md) on a two-spinor
input alone and (3) now give $d\,\pi_9 B J_{\rm old}=0$. The
spinor loop commutes in the graded sense with the coefficient
differential. The cyclic gauge calculation leaves nine free
two-forms and $9-h$ explicit vectors for assigned count $h$.
These counts are $2,1,0$ for $K_2,K_1,K_0$. The
[operator point test](seven-support.md#injectivity-of-the-next-differential)
applies directly in those degrees. Its determinant exponent is
three and its base weight is at least twenty. This proves (2).
Substitute the actual operators in (2), retaining all derivatives.
The [open Lie projection](nine-spin.md#pure-input) removes the
remaining single triple at thirteen even before the six cyclic
spectators are replaced by currents.

## The remaining equation

Use $\sigma$ for substitution of the actual coefficients including
the old metric completions. On the tenth pair make the change
$$
                   (J_0,J_2)\longmapsto (J_0,J_2)
                                +\sigma U+(0,J_{\rm old}) .
$$
Only this calculation's contribution is displayed. By (2) and
[the extra tree](seven-cartan.md#the-tangent-primitive) the
remaining first source from the original mark is
$$
         (T_{\rm tree}\sigma-\sigma\Lambda)\Phi
                             +(V_{\rm old},Q_{\rm old}) .          \tag{4}
$$
On the pure part each term with seven or more cycles retains a
fourth trace. At eight cycles it is precisely a fourth trace with
seven currents. In the two-spinor part, modulo the three exclusions,
the only remaining term is
$$
                 -4\int\omega^\#\wedge B_3,\qquad
        \omega^\#=(T_{\rm tree}(\sigma\omega)-\iota_R(\sigma\eta))_
                                         {\text{seven metric currents}} .
$$
The source is at six vectors. Indeed the spin metric on a term
coming from the pure mark keeps $C_4$. All terms with the other
gravitational choices on the single triple have at most six
spectator cycles. This argument pertains to this single mark,
independently of the other terms in the tenth equation.

Keep the [one-fourth-trace component](ten-pure.md#the-coupled-cut)
of the changed pure term at six vectors, written $\int a\wedge C_4$
on seven $D$'s, with its metric completion removed from the
two-spinor equation. For its single triple at five vectors write
$-4\int w\wedge B_3$. When the other sources of this component
have been subtracted or isolated, the sourced equation is
$$
                     \nabla w=\partial a-\omega^\# .               \tag{5}
$$
The sign follows from $d_S(-4w\wedge B_3)=-4\nabla w\wedge B_3$
and $\beta_4(a\wedge C_4)=4\partial a\wedge B_3$ after integration.
With several sources retain their sum in (5).

There is also a sign check at the next vector count. On the
two-current part of $R$, $\mathcal L_R D=0$. Thus
$\{\nabla,T_{\rm tree}\}=\mathcal L_R$ on the substituted forms.
Indeed $\{\delta,T_{\rm tree}\}$ on $X$ is zero by
$\delta R+[X,R]=0$. On $D$ it gives $-\mathcal L_R D$.
The spatial Lie action adds $\mathcal L_R$. Hence in the seven-current component
$$
  \nabla\omega^\#
    =\mathcal L_R(\sigma\omega)
       -\partial T_{\rm tree}(\sigma\alpha)-\iota_R\partial(\sigma\omega)
    =-\partial\big(T_{\rm tree}(\sigma\alpha)-\iota_R(\sigma\omega)\big).
$$
The last parenthesis is exactly the coefficient of the pure
$C_4$ source at eight cycles in (4). With $dJ_0=-V$ its derivative
therefore enters $\partial\nabla a$ with the same sign as
$\nabla\omega^\#$, as required by $\nabla^2w=0$.

The [oriented primitive](../oriented.md#the-primitive), with every
coefficient ordered first as in the
[substitution rule](seven-cartan.md#substitution-and-the-remaining-tree),
gives the contact from these two cuts as
$$
        dU_0[w]+J_w\big(\mathcal W(R_{\rm skew})+
                         \mathcal W(R_{\rm spin})\big)
                                   + U_0[\omega^\#] .
$$
Here $R_{\rm skew},R_{\rm spin}$ are the two initial tangent
operators and $J_w A$ is the skew gradient of the triple as
in the oriented calculation. Indeed the differentiated coefficient
in $dU_0[w]$ is $U_0[\nabla w]$ and the marked pure Hessian is
$U_0[\partial a]$. The total wheel variation retains a fourth
trace, so the last term is exactly the additional contribution
in projection. The cuts on old currents of these tenth terms
cannot reach nine without leaving a fourth trace. Equation (5)
of the [two-loop calculation](seven-cartan.md) gives the opposite
term. Thus this entire sourced single mark contributes zero to
the joint class at nine after the indicated changes. This
cancellation does not assert a seventh-vector point primitive
of the original triple.

In applying a closed adjustment of the seven-metric part of the
changed $J_0$, one must separately verify that the *other* ninth
sources also have zero seven-metric projection. For that adjustment
the outgoing equation is at eleven vectors and the new bulk
term is at ten vectors, seven field strengths and power fourteen.
