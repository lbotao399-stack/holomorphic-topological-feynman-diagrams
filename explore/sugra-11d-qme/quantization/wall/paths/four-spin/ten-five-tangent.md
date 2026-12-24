# The six-to-four contact at five vectors

Write $\Phi=Y'_5$ for the [ordinary coefficient at nine](six-transport.md)
and $R_0$ for the six-to-four hexagon with no new vector.
Here $Q=[\Psi,\Psi]/2$, $F=\partial A$, $D$ is the metric
current, and $B_j,E_j$ are the [one- and two-bracket
marks](six-reduced.md). Write $C_4$ for the fourth trace.
Temporarily let $Q$ be an independent adjoint variable, and
hold all old current and vector slots fixed under the gauge
differential. Take the left $Q$ gradient $Y$ of $\Phi$ with
the original wall pairing, including integration by parts
on the varied slot. Put $\mathscr J A=-Y$ and let $\mathscr J$
vanish on the other independent arguments.

In the [oriented derivative](weil-mark.md#the-first-contact-with-both-outputs)
of the gauge and spinor wheel $\mathcal W(\mathscr R)$ take
$$
 U_4=\left[\mathcal W'_{\mathscr R}(\mathscr J')\right]_{\Psi^4}
$$
at no added vector. Let $R$ here denote the pure no-vector
tree on two metric currents of the [initial cancellation](seven-cartan.md#the-tangent-primitive).
With $d_g$ the gauge differential with abelian spinors, one has
$$
 R_0\Phi=d_g U_4+\mathscr J\mathcal W(\mathscr R),\qquad
 \mathscr J\mathcal W(\mathscr R)
       =\int\langle Y,\iota_R F\rangle\Omega .                       \tag{1}
$$
The rightmost wheel variation in (1) always means the component
with four external spinors and no added vector.

Indeed the ordinary invariant $\Phi$ is cubic in $Q$. For
$dA=A^2+Q$, $dQ=[A,Q]$ its variation is of order at least
four in $Q$, since each whole marked trace is gauge invariant.
Differentiating once with respect to $Q$ leaves an error of
order at least three. The commutator $[d,\mathscr J]$ therefore
has the skew gradient of $\Phi$ modulo order six in spinors and
the spinor gradient exactly. In differentiating to the tangent,
a spinor derivative of that skew error still leaves at least
five spinors. The only background curvature in the formal
calculation is the spin-to-spin Jacobi term of order two.
A second mark $\mathscr J'$ is of order at least three, so
cannot contribute with it. This gives the same oriented
wheel identity as for two external spinors. Its primitive
starts at four spinors, since an off-diagonal tangent of
order three requires another off-diagonal entry. Only two
spinor cuts on $\Phi$ can leave four spinors. Thus the
Hessian term is exactly $R_0\Phi$ and the differential at
this order is $d_g$. No cut on the old metric currents is
involved. The last equality in (1) uses the pure initial
wheel gradient since $Y$ itself is of order four.

## The remaining free terms

Put $T_j=[Q,Q,Q,F^j]_{j+3}$ with $j=1,3,5$. Take all vector
and old-current coefficients first. The single-mark coefficient
$\gamma$ with $\Phi=\int\gamma\wedge T_j$ has odd ghost parity
and spatial form degree $5-j$. Moving the odd test $\iota_R F$
past $\gamma$ in its gradient gives
$$
 \mathscr J\mathcal W(\mathscr R)
       =-\frac{3}{j+1}\int\gamma\wedge\iota_R E_{j+1} .
$$
The factor three chooses the bracket, and contraction of the
$j+1$ first jets gives $j+1$ equal terms by symmetry and the
exterior signs. In particular the $j=5$ answer is zero by
$E_6=0$ in five dimensions.

For the product write $\Phi=\int\gamma(E_2,B_3)$, with the
odd bilinear coefficient first, allowing separate derivatives
on the two whole factors. The same gradient gives
$$
 \mathscr J\mathcal W(\mathscr R)=
       -\tfrac23\int\gamma(\iota_R B_3,B_3)
       -\tfrac14\int\gamma(E_2,\iota_R C_4).
$$
Indeed varying either $Q$ of $E_2$ gives one of the three
first-jet contractions of $B_3$. The single variation in $B_3$
gives one of the four contractions of $C_4$. The first input
$E_2$ is even. Restoring derivatives from the Euler gradient
differentiates the entire substituted expression by the
product rule. The results are free $E_2,E_4,E_2 C_4,B_3 B_3$
with spectator currents and their full jets.

## Keeping the original simultaneous equations

Every term of $U_4$ has an untouched original $Q$. A skew
derivative of $Y$ leaves both brackets, and a spinor derivative
leaves one. All derivatives on the surviving bracket use its
sum momentum. The [ordered pairing test](finite-pair.md) thus
applies with exterior degree two and within-pair order zero.
Let $B_U$ be the signed principal part of $U_4$ with its pole
at infinity moved by the negative Laurent polynomial. Take
the constrained section $\mathcal V=(B_U,0)$ with five
vectors. It evaluates to $U_4$ and its contraction is the
ordinary $G U_4$ in the retained grades.

In the [simultaneous equations](simultaneous-seven.md) one
may use the changes of variables
$$
 \mathcal U' = \mathcal U+\mathcal V,\qquad
 \mathcal A' = \mathcal A-\mathbb D\mathcal V,\qquad
 V'=V+G\mathcal V.
$$
The new four-spinor variable evaluates to the old coefficient
plus $U_4$. Its evaluated source at five contains just the
second term of (1) in place of $R_0\Phi$. Keep the transport
of the same section at six and all placements of $G$ at five
through seven. Since $G\mathbb D+d_SG=0$ and $BG=0$,
$$
 \begin{aligned}
 \mathbb D\mathcal U'+\mathcal A'&=\mathbb D\mathcal U+\mathcal A,\\
 G\mathcal A'-d_S V'&=G\mathcal A-d_S V,\\
 G\mathcal U'-V'&=G\mathcal U-V,\qquad BV'=BV.
 \end{aligned}
$$
This is a change of variables in the source calculation.
It leaves the actual insertion and its contacts unchanged.
Neither $G\mathcal V$ nor the transported source is discarded.
In particular $V'$ by itself need not have zero evaluation,
and $\mathcal U'$ must be used with the corresponding
subtraction shown above.
