# Both theta contributions from the single triple at seven

Take independent forms $\gamma,\alpha,\omega,\eta$ of spatial
degrees $0,1,2,3$ and assigned vector counts $9,8,7,6$.
Their parities are the vector counts modulo two. Use the
[coefficient equations](seven-low.md), with $\nabla=d+\mathcal L_X$,
$$
 \nabla\gamma=0,\qquad \nabla\alpha=\partial\gamma,\qquad
 \nabla\omega=\partial\alpha,\qquad \nabla\eta=\partial\omega .
$$
For actual coefficients the optional first two equations follow
from the others. Indeed $\partial\nabla\alpha=0$ and
[spatial exactness](../../current.md#integration-and-gradient-shifts)
holds below degree five on five two-form arguments. Thus
$\nabla\alpha=\partial\gamma$ and injectivity at degree zero
gives $\nabla\gamma=0$.

Write $F=\partial A$ for the skew first jet, $Q=[\Psi,\Psi]/2$
for the spinor bracket, $C_4=[F,F,F,F]_4$, $B_3=[Q,F,F,F]_4$,
$E_2=[Q,Q,F,F]_4$ in the [fixed normalization](five-source.md).
Use the mark
$$
           \Phi=\int\alpha\wedge C_4-4\omega\wedge B_3+
                                       6\eta\wedge E_2 .
$$
Let $T$ be the first contact, $T_2$ the second and $\delta$ the
full order-zero differential including the coefficient transport.
On the pure and two-spinor pair it acts by
$(d,d_S+\beta)$ in the [pair convention](../second-contact.md).
Thus $\delta\Phi=0$ through four spinors. The coefficient derivatives
on the last two terms cancel the explicit variations on the first
two, and $\partial\gamma$ integrates to zero against $C_4$.

## The extra tree

Let $R$ be the divergence-free vector replacing $X$ in the
[first tree](../../inserted.md#three-operations), including the
spin metric and tangent terms. Thus $\iota_R\Omega$ is the Euler
derivative in the bulk potential of the order-one bulk interaction,
evaluated at the initial wall substitution. The
[star formula](../../heat.md#the-two-identities) fixes its sign.
It is closed by the metric and tangent identities, and
$\delta R+[X,R]=0$ by transport covariance. Add an odd derivation
$\Lambda$ on the independent coefficients only, commuting with
spatial derivatives. Its action is given by
$$
 \Lambda\gamma=\iota_R\alpha,\qquad
 \Lambda\alpha=\iota_R\omega,\qquad
 \Lambda\omega=\iota_R\eta,\qquad \Lambda\eta=0,\qquad
                  \widehat T=T+\Lambda .
$$
For any expression $U$ whose pure part uses only $\gamma,\alpha,\omega$
and their derivatives as independent coefficients,
$$
              (\delta\widehat T+\widehat T\delta)U
                        \big|_{\mathrm{pure}}=0 .                 \tag{1}
$$
With coefficients held fixed this is the
[formal first derivative identity](../spin-contact.md). With
coefficient transport restored the loop differentiates only gauge
arguments and the additional commutator with the tree is
$-\mathcal L_R$ on the independent forms. On $\omega$ the correction
gives $\iota_R\partial\omega+\partial\iota_R\omega=\mathcal L_R\omega$.
The same formula holds on $\alpha$ and on $\gamma$, for which
$\iota_R\gamma=0$. At $\eta$ the term $\iota_R\partial\eta$ would be
missing. It is not needed in (1), since a coefficient variation cannot
lower the number of spinors.

## The tangent primitive

Let $Y$ be the left gradient of $\Phi$ in an independent $Q$, and
let $J$ act by $JA=-Y$ and zero on every other independent field.
Let $U$ be the pure and two-spinor components of the
[oriented derivative](weil-mark.md) $\mathcal W'_{\mathscr R}(J')$,
where $\mathscr R$ is the gauge and spinor tangent. That identity gives
$$
                    T\Phi=\delta U+J\mathcal W(\mathscr R)
                           \quad\text{through two spinors}.       \tag{2}
$$
There is no tree on the independent mark itself. Its four-spinor
term is included in the first loop. The pure component $U_0$ uses
only $\omega$, since at zero spinors the only block of $J'$ is
the skew derivative of its symmetric triple.

The [initial cancellation](../../initial.md#order-one) says that
the variation of the total gauge wheel under $JA$ is minus the
variation of the order-one tree. The bulk wheel has no gauge input.
The spinor-degree-two equality is also formal by the
[small-colour comparison](../second-contact.md#the-hessian-terms).
The variation of the initial potential is $t B(JA,F)$ modulo a
gradient. Indeed the two terms in $J\big(B(A,\partial A)/2\big)$
are $B(JA,\partial A)/2-B(A,\partial JA)/2$.
Hence, with $\langle\ ,\,\rangle=t B$,
$$
              J\mathcal W(\mathscr R)
                         =\int\langle Y,\iota_R F\rangle\Omega .
$$
For an even skew test $M$ the gradient obeys
$$
   \langle M,Y\rangle\Omega=
         -4\omega\wedge[M,F,F,F]_4+12\eta\wedge[M,Q,F,F]_4 .
$$
Moving the odd test $\iota_R F$ through $\omega$ gives a minus
sign, while $Y$ itself is even. Thus
$$
 \begin{aligned}
 J\mathcal W(\mathscr R)
    &=\int\omega\wedge\iota_R C_4+4\eta\wedge\iota_R B_3\\
    &=\int-(\iota_R\omega)\wedge C_4+
                                  4(\iota_R\eta)\wedge B_3
     =-\Lambda\Phi .
 \end{aligned}
$$
The second equality contracts the vanishing six-forms. All these
identities retain zero and two external spinors, including the
spin metric in the first term. It follows that
$$
                   \widehat T\Phi=\delta U
                                \quad\text{through two spinors}.  \tag{3}
$$

## The closed four-current expression

Use $\pi_4$ for four cyclic Lie-degree-two factors, with five old
currents still inside the independent coefficients. Then
$$
       \left[\pi_4\big(T_2\Phi-\widehat T U\big)_{\mathrm{pure}}\right]=0 .
                                                                    \tag{4}
$$
This treats the two [theta candidates](ten-pure.md#direct-contact)
together with the loop on the primitive, with all additional vector flags.

First hold the independent forms fixed in the
[second derivative identity](../second-contact.md).
Restoring their differential gives no discrepancy on $\pi_4$.
In a theta the coefficient transport commutes with insertion with
the graded signs, since the theta cuts only gauge or spinor slots.
This includes arbitrary spatial derivatives of the coefficient.
In a tree or an open forest an extra cut on the transport vector
may occur. Such a term retains $C_4$, since a pure output must use
the pure input and every incoming skew value there is a Lie word.
Thus the projected identity gives
$$
               d\,\pi_4(T_2\Phi)_{\mathrm{pure}}
                           =-\pi_4(T^2\Phi)_{\mathrm{pure}} .
$$
Here $T_2$ cannot consume four spinors. Adding the four-spinor
term of $\Phi$ to the inner $T$ changes the composite by zero
by [pair exchange](free.md#ordinary-paired-lifts).

One may replace $T^2$ on the right by $\widehat T^2$.
The new double trees and the tree on any coefficient variation
keep $C_4$. The other new terms are the two orders of $\Lambda$
and the first loop. On disjoint slots these cancel, including the
product rule on coefficient derivatives. A loop cut on the inserted
$R$ can matter only on $(\iota_R\omega) C_4$ with the second cut
on $C_4$. A spin metric cut needs both spinor flags and leaves $C_4$.
A skew cut on each factor joins one of at most two metric cycles
of $R$ to the fourth trace. There are then at most two cycles,
below the projection. In the triple term the pure-output loop
needs both spinors on the triple itself. Thus (1) and (3) give
$$
          d\,\pi_4(T_2\Phi)_{\mathrm{pure}}
            =-\pi_4(\widehat T\delta U)_{\mathrm{pure}}
            = d\,\pi_4(\widehat T U)_{\mathrm{pure}} .
$$
The difference is linear in the independent coefficients. The
[degree-three support and its derivative](seven-support.md) apply
in the ordinary-form version. This proves (4) before substitution,
including the primitive, with no point claim in degree six on
five two-forms.

## Substitution and the remaining tree

Restore the five old two-forms and all actual vector jets of the
coefficients. Denote this substitution by $\sigma$. When a spinor
output is needed complete each old $D$ to its skew plus spinor
metric current. The substitution intertwines $\delta$ through the
required spin degrees by the coefficient equations and metric
covariance. In the first loop on $U_0$ a cut on an old current
gives at most eight cycles. Indeed $U_0$ has five old cycles and
at most two more from the skew derivative of the triple, and a
skew loop adds at most one. On the metric completion of $U_0$ the
spinor pair has no Clifford ends, so its loop adds at most two cycles
to the six remaining ones. On $U_2$ both spinor flags are already
needed. In the direct second contact all old cuts miss nine by the
[theta bounds](ten-pure.md#direct-contact).

Define on pure fields
$$
       \omega^\#=
       \big(T_{\rm tree}(\sigma\omega)-\iota_R(\sigma\eta)\big)_
                                      {\text{seven metric currents}} .
$$
Only the two-current part of $R$ is needed here. Write $U_0[w]$
for the oriented pure derivative above, with $\omega$ ordered
first and replaced by $w$, leaving that order unchanged also when
$w$ is even. Thus the tree on the coefficient of $U_0$ gives
$U_0[T_{\rm tree}(\sigma\omega)]$. The tree on its explicit vector
arguments was already included in (4). All other differences between
$T\sigma U$ and $\sigma\widehat T U$ miss the projection by the
preceding counts. Specialization of (4) therefore gives
$$
             \pi_9\big(T_2\sigma\Phi-T\sigma U\big)_{\mathrm{pure}}
                        \equiv -\pi_9 U_0[\omega^\#]\pmod{d}.       \tag{5}
$$
The independent four-current projection becomes nine on adjoining
the five old metric factors. The term on the right of (5) must
be retained. It is the defect of the single-triple equation at
determinant ten after changing the pair by $+\sigma U$, as in
the [old-current equation](seven-old.md).
