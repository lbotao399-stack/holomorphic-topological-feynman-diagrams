# A nontrivial first curvature action at a cube

On the [nonzero cube](cube-support.md) the first curvature variation
of the binary action cannot be removed by a linear change of the
tangent coordinates. This is a test of the action on fluctuations.
It gives no nonzero value of the seventh-order obstruction.

Keep the common factor $dz$ and write $Z=zy+t^3$,
$R=q+Z$ with $q=((x^1)^2+(x^2)^2)/2$. Use the first correction (4)
of [the binary action](singular-transition.md#curvature-and-the-moyal-correction)
with its common scalar stripped. Write $\lambda$ for its coefficient
only in this calculation, modulo $\lambda^2$. Use raw potential coefficients.

Take the preserving generators
$$
\begin{array}{c|l}
 G & W\\\hline
 z^2R & -3zyt-11t^4/4\\
 z^3  & -3zt
\end{array}
$$
Indeed $\partial_z G(z,Z)+\{Z,W\}=0$ in each case, with the first
derivative holding $y,t$ fixed. Both corrections at this background
vanish since $G_{RR}=0$ and $W_{yyy}=0$.

The projection of a potential itself varies. At $G=0$ the binary gauge
direction with Hamiltonian $W$ is
$$
               zW_t-3t^2W_y-12\lambda W_{yyy}.
$$
Consequently $W=y^l t$ gives the relation
$$
     z y^l=3l y^{l-1}t^3+
           12\lambda l(l-1)(l-2)y^{l-3}t                       \tag{1}
$$
in the variation quotient. The two outputs on the right are independent
for $l\ge5$ by the tangent calculation. The same generators still give
a basis to first order. For clarity on this point, the only possibility
of an extra first-order relation is a variation of a kernel of the
undeformed gauge map. The kernel with $G=0$ consists of functions of
$z,Z$ by inverting $z$ and then setting $y=0$. These lift under the Weyl
substitution in the cited calculation. For $G=z^p R^r$, $p\ge2$, use
the polynomial $W_0$ of [the cube calculation](cube-support.md#coordinates-and-adjoint-calculation)
with zero integration constant. Its first-order correction is
$$
        W_1=12tz^2\partial_Z^3 W_0+6t^2G_{RRR}(z,Z)
$$
in the coordinates $z,Z,t$. This is polynomial back in $z,y,t$.
In fact $z\partial_t W_0=-G_z-yG_R$ at fixed $z,Z$ and
$\partial_Z y=1/z$. Differentiating three times shows
$$
 z\partial_t W_1
  =12z^3\partial_Z^3W_0
      -\left.\partial_z\right|_{y,t}(12tz^2G_{RRR}(z,Z)).
$$
This cancels (4), since the binary Hessian determinant is zero and its
adjugate on the gradient gives $6tz^2$. These lifts exhaust the kernel
modulo the constant Hamiltonian.

Now vary $Z$ by $K$. In the two rows take $K=y^l,y^{l+1}$ respectively.
Before projection the outputs are
$$
 \partial_z(G_R(z,Z)K)+\{K,W\}+2\lambda K_{yyy}W_{ttt}
 =
 \begin{cases}
 (2-3l)zy^l-11l y^{l-1}t^3-132\lambda l(l-1)(l-2)y^{l-3}t,\\
 -3(l+1)zy^l .
 \end{cases}
$$
All terms involving second or higher $R$ derivatives of $G$ vanish.
Apply (1) and take the cochain minus sign. In the two rows the ordinary
coefficient on $y^{l-1}t^3$ and the curvature coefficient on
$y^{l-3}t$ form the matrix
$$
\begin{pmatrix}
 l(9l+5)&36(l+3)l(l-1)(l-2)\\
 9l(l+1)&36(l+1)l(l-1)(l-2)
\end{pmatrix}.
$$
Its determinant is $-792l^2(l-1)(l-2)(l+1)$. Already at $l=5$,
$$
   \det\begin{pmatrix}250&17280\\270&12960\end{pmatrix}=-1425600 .
$$

Indeed, set $i=l-3\ge2$. A linear correction to the coefficient of
$y^it$ contributing at the first curvature order must increase
$(e,\delta)$ by $(8,2)$ in the [cube weights](cube-support.md#the-exterior-count).
The only possibility is the coefficient of $y^{i+2}t^3$. This is also
the only output of the ordinary action on the two specified inputs.
The ordinary outgoing differential of the coefficient of $y^it$ uses
only the translation and the coefficient of $y^{i+1}t$ by (2) of
[the period calculation](cube-support.md#the-first-scalar-differential).
There is no extra term from the rotation curvature, since
$\delta(c_{j,k}\gamma)=2-j<i+1$. Changing the translation letter
alone or changing this last potential coefficient alone cannot therefore
produce either of the two indicated input products. Thus the second
column would have to be a common multiple of the first for a linear
change of basis to cancel the variation. The determinant excludes this,
including on regular potential inputs at $l\ge6$.

Run `python3 -IB cube-curvature.py | cmp - cube-curvature.log` with SymPy
for the [polynomial checks](cube-curvature.log).
