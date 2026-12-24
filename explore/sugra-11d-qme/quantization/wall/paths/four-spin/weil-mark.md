# One fourth trace and its two marked descents

Use the [one-mark equations](../coupled-nine/secondary.md#the-sourced-coefficient)
with the six old two-forms treated as independent transported fields.
Use the prescribed skew pairing, $F=\partial A$, $Q=[\Psi,\Psi]/2$.
Here the three coefficient forms $\alpha,\omega,\eta$ have degrees
$1,2,3$ and assigned vector counts $6,5,4$. Write
$\nabla=d+\mathcal L_X$ for their transport. The three equations
are $\partial\nabla\alpha=0$, $\nabla\omega=\partial\alpha$ and
$\nabla\eta=\partial\omega$. By [spatial exactness](../../current.md#integration-and-gradient-shifts)
write $\nabla\alpha=\partial\gamma$. The resulting pure variation
integrates to zero against the closed fourth trace. The same
argument uses counts $8,7,6$ with five old two-forms.
Form the integrated expression
$$
       \Phi=\int\big(
          \alpha\wedge[F,F,F,F]_4
        -4\omega\wedge[Q,F,F,F]_4
        +6\eta\wedge[Q,Q,F,F]_4\big) .
$$
For several marked factors the first identity is understood on the
integrated pure expression. The commutator calculation uses only
the first three integrated equations in powers of $Q$.
The statement below concerns derivatives on the displayed gauge and
spinor arguments only. The homogeneous marked doubleton is obtained
by setting $\alpha=\omega=0$.

## The commutator

Temporarily keep the adjoint scalar $Q$ independent. Use the
differential
$$
     dA=A^2-X^a\partial_a A+Q,\qquad
     dQ=RQ,\qquad R=\operatorname{ad}(A)-X^a\partial_a .
$$
It agrees with the full wall differential on functions of $A,Q,X$
when $Q$ is specialized, since the spinor bracket is equivariant.
One has $d\Phi=0$ modulo terms cubic in $Q$, including all its jets.
Indeed the variation of the fourth trace is $4\partial[Q,F,F,F]_4$.
The variation on the three explicit skew letters is
$12\omega\wedge[Q,\partial Q,F,F]_4$, giving
$-6\partial\omega\wedge[Q,Q,F,F]_4$ after integration. These are
exactly canceled by the two coefficient variations.

Let $H,Y$ be the two left gradients, with the variations of $A,Q$
written first in their pairings against $H,Y$ respectively. With
the coefficient-first form convention and a commuting skew test $U$,
$$
       \langle U,Y\rangle\,\Omega
         =-4\omega\wedge[U,F,F,F]_4
                  +12\eta\wedge[U,Q,F,F]_4 .
$$
Taking the $Q$ gradient of the closed equation gives
$$
                       dY-RY=-H\pmod{Q^2}.                     \tag{1}
$$
The unit derivative of $dA$ supplies $H$, and the derivative of
$dQ$ supplies $-RY$ by skew adjointness of $R$.

Return to the spinor variables and let $J$ be the odd derivation
sending $A$ to $-Y$ and zero on $X,\Psi$ and the independent
coefficient fields. It commutes with spatial derivatives. Thus
$$
        [d,J]A=-dY+RY=H\pmod{\Psi^4},\qquad
        [d,J]\Psi=-\rho(Y)\Psi .
$$
The second equation is the left spinor gradient of $\Phi$, with
the [fixed spinor sign](../coupled-nine/secondary.md#the-sourced-coefficient).
For example on the middle row $-Y$ is exactly the skew matrix
$F_\omega$ of the [one-path calculation](../oriented.md#the-two-tangent-operators).

## The first contact with both outputs

Let $\mathscr R$ be the full tangent in the skew and spinor arguments
of the wall differential and $M$ the tangent of $J$, using variations
on the right. Taking the tangent of $(d+tJ)^2$ at a commuting
parameter $t$ shows
$$
      dM-[\mathscr R,M]+J\mathscr R=[d,J]' .
$$
Here the prime on the right is the tangent. Its diagonal components
in spinor degrees zero and two are exactly the Hessian of $\Phi$.
The off-diagonal components needed there have degree one. In
particular the possible fourth-spinor error on the skew component
cannot enter: taking a single spinor derivative leaves at least three
spinors and requires an additional off-diagonal action to close a
trace.

Let $\mathcal W$ be the [oriented wheel](../oriented.md#several-marked-vertices),
with its common physical normalization on both blocks. Through two
external spinors one obtains
$$
             T_{\rm loop}(\Phi)
                      = d\mathcal W'_{\mathscr R}(M)
                          +J\mathcal W(\mathscr R).               \tag{2}
$$
Indeed take the first order of the wheel identity with $d+tJ$ and
$\mathscr R+tM$. In the formal calculation before chiral evaluation
the only possible background curvature through this degree is the
spin-to-spin block of spinor degree two, from Jacobi on three
spinors. Its double marking with $M$ at zero spinors is zero, since
the latter has only the skew-to-skew block. This proves (2) also
for the formal scalar spin trace. It does not require that the
tangent $M$ be skew adjoint.

For a homogeneous $\eta$ the operator $Y$ is $kQ$, where $k$
is symmetric, determined by the second term of its gradient above.
Let $U,V$ be the left skew gradients of the spin and skew wheels
at zero spinors, in that order. The pure part of
$J\mathcal W(\mathscr R)$ vanishes. Its two-spinor part is
$$
                         -\langle Q,k(U+V)\rangle .
$$
This term cannot in general be dropped. Its next spinor contraction
tests $\langle U,kV\rangle$, since the two equal odd $U$ arguments
in the symmetric pairing cancel. The [order-one computation](../../initial.md#order-one)
expresses $U+V$ by the metric current and tangent traces.
