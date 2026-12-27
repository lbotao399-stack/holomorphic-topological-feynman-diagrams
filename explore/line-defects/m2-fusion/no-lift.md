# The scalar action has no filtered Lie lift

Take the traceless factor of either [regular specialization](regular.md)
at $e=0$, with $K\ge2$ and $\epsilon_1\ne0$. For a polynomial $f$,
let $D_f$ be the derivation induced by $[t(f),-]$ on this factor.
Consider the outer action of the Moyal Lie algebra of polynomials
modulo constants, with multiplier $2\sinh(\epsilon_1 x/2)/\epsilon_1$.
There is **no** Lie lift whose derivation for homogeneous degree $d$
raises the [GRZ](https://arxiv.org/abs/2309.16929v3) diagonal filtration
by at most $d-2$. This allows arbitrary inner changes to the rotations.
It suffices to impose the bound through degree three.

## Possible changes at low degree

A current $T_{m,n}(X)$ has weight $m+n+1$, parameters have weight
zero. By GRZ (2.10)–(2.13) and the ordered basis, the associated
graded is the symmetric algebra on $\mathfrak{sl}_K[z,w]$. Its
Poisson bracket of degree $-1$ is the current bracket. The leading
action of $D_f$ has degree $d-2$ and sends $gX$ to $\{f,g\}X$,
where $\{z,w\}=1$.

The Poisson centre consists of scalars. Bracket a polynomial in
finitely many current modes with $z^N Y$, for $N$ larger than
all its jet degrees. For each original jet the coefficient of
the corresponding shifted jet is the colour bracket of the
gradient in that jet with $Y$. All shifted jets are distinct
and absent from the polynomial. If the bracket vanishes for every
$Y$, each gradient is zero by the trivial centre of
$\mathfrak{sl}_K$.

Thus a nonconstant element of weight $r$ has adjoint action of exact
degree $r-1$. In particular the centre is scalar. The outer action
is faithful. If the action of a nonconstant $f$ were inner, its
leading generator would have to be linear in the currents, since
the leading action on a current is linear and a current bracket
preserves polynomial length. It would commute with constant
colours, which have no invariants in that linear space.

Write a proposed lift as $D_f+\operatorname{ad}U_f$, where
$U_f$ is unique modulo scalars and has weight at most $d-1$.
The linear actions are unchanged. For the quadratics write
$U_{z^2}=T_{0,0}(A)$, $U_{w^2}=T_{0,0}(B)$ and
$U_{zw}=T_{0,0}(C)$ modulo scalars. By [GRZ (A1)–(A2)](https://arxiv.org/pdf/2309.16929v3#page=8),
$$
 [A,B]=4C,\qquad [C,A]=-2A,\qquad [C,B]=2B.
$$
The linear actions are $\partial_w,-\partial_z$ on the jet labels.
Commuting a cubic action with these two translations gives
$U_{\partial_w f}$ and $-U_{\partial_z f}$ from its correction.
Hence modulo the enveloping
algebra of constant colours,
$$
 \begin{aligned}
 U_{z^3}&=3T_{1,0}(A),& U_{z^2w}&=T_{0,1}(A)+2T_{1,0}(C),\\
 U_{zw^2}&=T_{1,0}(B)+2T_{0,1}(C),&U_{w^3}&=3T_{0,1}(B).
 \end{aligned}                                                     \tag{1}
$$
Indeed the only other words of weight at most two use just constant
colours. No rotation covariance of the corrections was used.

## The cubic singlet

The Moyal brackets of $(z^3,w^3)$ and $(z^2w,zw^2)$ are respectively
$9z^2w^2+3\epsilon_1^2/2$ and $3z^2w^2-\epsilon_1^2/2$.
The first minus three times the second vanishes modulo constants.
By (A4) and the [trace splitting](regular.md#centrality),
$$
 [D_{z^3},D_{w^3}]-9D_{z^2w^2}
 =-\frac{3\epsilon_1}{2}
       \operatorname{ad}T_{0,0,0,0}(\Omega_{\mathfrak{sl}_K}).
$$
The $t_{0,0}$ and $(e\,t_{0,0})^2$ terms act trivially.
For the original derivations replace $z,w$ by $z+u w,w+v z$.
By (A2) and homogeneity the quartic term becomes
$9(1-uv)D_{(z+u w)^2(w+v z)^2}$ and the right side gains
$(1-uv)^3$. Taking the $uv$ coefficient and dividing by nine gives
$[D_{z^2 w},D_{z w^2}]-3D_{z^2w^2}$ with coefficient
$+\epsilon_1/2$ on the same inner derivation.
The singlet therefore has inner generator
$-3\epsilon_1T_{0,0,0,0}(\Omega_{\mathfrak{sl}_K})$.

On ordered words use a linear functional $L$ which is zero on
every word containing a positive jet. On the enveloping algebra
of constant colours take the defining trace minus $K$ times
the trivial character. It kills scalars and constant-colour
commutators. In particular
$$
 L\big(T_{0,0,0,0}(\Omega_{\mathfrak{sl}_K})\big)=K^2-1 .
$$
The extra inner generator for a pair $f,g$ is
$D_f U_g-D_g U_f+[U_f,U_g]$. Cubic derivations kill constant
colours and send linear jets to quadratic jets by the second
relation of (A3) and rotations. Commuting a linear jet through
constant colours keeps a linear jet. Consequently only the
brackets of the displayed terms in (1) can contribute to $L$.

For traceless $X,Y$, (A3) at $n=1$ gives
$$
 L([T_{1,0}(X),T_{0,1}(Y)])=-K\epsilon_1\operatorname{tr}(XY).
$$
Indeed its two quadratic terms together are
$\epsilon_1 T_{0,0,0,0}((X\otimes Y-(XY+YX)\otimes1/2)\Omega)$
before the trace splitting. In the traceless factors the two
traces of $X\otimes Y$ and $(XY+YX)\otimes1/2$ multiplied by
$\Omega$ are respectively $-\operatorname{tr}(XY)/K$ and
$(K-1/K)\operatorname{tr}(XY)$ by matrix-unit completeness.
Terms linear in constant colours have trace zero. The pure
$z,z$ and $w,w$ brackets have positive jets.

Applying $L$ to the corrected singlet generator now requires
$$
 \begin{aligned}
 0&=-3\epsilon_1(K^2-1)
 -K\epsilon_1\left(9\operatorname{tr}(AB)
 -3\left(-\operatorname{tr}(AB)+4\operatorname{tr}(C^2)\right)\right)\\
 &=-3\epsilon_1\left(K^2-1-12K\operatorname{tr}(C^2)\right).
 \end{aligned}
$$
Here $\operatorname{tr}([A,B]C)=\operatorname{tr}(A[B,C])$ gives
$\operatorname{tr}(AB)=-2\operatorname{tr}(C^2)$.
But $A/2,-B/2,-C$ are the raising, lowering and Cartan matrices
of a finite-dimensional $\mathfrak{sl}_2$ representation. Thus
$\operatorname{tr}(C^2)$ is an integer, and the last parenthesis
is $-1$ modulo $K$. This proves the obstruction. The argument
also applies over the branch ring by extension to its fraction
field. At $\epsilon_1=0$ the ordinary Hamiltonian action on
polynomial currents gives a Lie lift.

The [classification](derivations.md) shows that this covers the entire
outer Lie algebra. The rotation-shift obstruction was derived independently
by `six_recheck`. The [matrix replay](no-lift.py) uses the ordered terms of (A3)
individually for all 65 conjugacy classes of rotation shifts at
ranks two through eight.

~~~sh
python3 -IB no-lift.py | cmp - no-lift.log
~~~
