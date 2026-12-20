# Signed sourced ear from the cycle matrix

[Canon §7, equation `eq:ear`](../../foundations/text/sections/s07_moves.tex), $(H,T)=(2,0)$. Let $n$ be the original loop number. The permutation $\pi$ puts $uv,vw,uw$ first and preserves the order of the remaining edges. In the reduced graph the retained edge $*$ from $u$ to $w$ comes first. Write $T_*$ and $J$ for its time and current.

For $0<r,z<1$, use the printed times and let $R$ denote their sum.

$$
(t_{uv},t_{vw},t_{uw})
=\left(\frac{rT_*}{z},\frac{(1-r)T_*}{z},\frac{T_*}{1-z}\right),
\qquad R=\frac{T_*}{z(1-z)} .
$$

Balance at $v$ and the voltage along both paths give

$$
\begin{aligned}
y_{vw}-y_{uv}&=\lambda_v,&
r y_{uv}+(1-r)y_{vw}&=zJ,\\
y_{uv}&=zJ-(1-r)\lambda_v,&
y_{vw}&=zJ+r\lambda_v,& y_{uw}&=(1-z)J,\\
\lambda'_u&=\lambda_u+(1-r)\lambda_v,&
\lambda'_w&=\lambda_w+r\lambda_v .
\end{aligned}
$$

In the reduced integral cycle matrix $C'$, write $C'_*$ for the column of $*$. Lift the old cycles through $uw$ and append the triangle as the first row. Its unit coefficient on $uv$ gives an integral basis. With $M'=C't'C'^{\mathsf T}$, $t'$ the diagonal reduced time matrix,

$$
C=\begin{pmatrix}
 1&1&-1&0\\
 0&0&C'_*&C'_{\rm rest}
\end{pmatrix},\qquad
CtC^{\mathsf T}
=\begin{pmatrix}
 R&-\dfrac{T_*}{1-z}C'_*{}^{\mathsf T}\\
 -\dfrac{T_*}{1-z}C'_*&
 M'+\dfrac{T_*z}{1-z}C'_* C'_*{}^{\mathsf T}
\end{pmatrix}.
$$

Since $T_*^2/[(1-z)^2R]=T_*z/(1-z)$, the Schur complement is $M'$ and $U=R U'$, where $U=\det(CtC^{\mathsf T})$. In each of the two holomorphic directions $i$ the [kernel forms](../../../code/htk/CONVENTIONS.md) satisfy

$$
\begin{aligned}
\psi_0^i
&=y_{uv}^i\,dt_{uv}+y_{vw}^i\,dt_{vw}-y_{uw}^i\,dt_{uw}
=-R\big[(1-z)\lambda_v^i\,dr+J^i\,dz\big],\\
\psi_{\rm rest}^i
&=\psi'^i+C'_*\frac{J^i T_*}{1-z}\,dz,\\
\psi_0^1\wedge\psi_0^2
&=R^2(1-z)\langle\lambda_v,J\rangle\,dr\wedge dz,\qquad
\langle\lambda_v,J\rangle=\lambda_v^1J^2-\lambda_v^2J^1 .
\end{aligned}
$$

The extra $dz$ terms vanish in the wedge. Moving $\psi_0^2$ past $n-1$ rows and cancelling $R^2$ against $U^2$ gives the pulled form

$$
\Omega=(-1)^{n-1}(1-z)\langle\lambda_v,J\rangle\,dr\wedge dz\wedge\Omega'.
$$

The projective orientation is induced by the ordered time volume contracted with its Euler field. That field pulls back to the reduced Euler field and passes the two interval differentials with positive sign. In the head order,

$$
\det\frac{\partial(t_{uv},t_{vw},t_{uw})}{\partial(r,z,T_*)}
=-\frac{T_*^2}{z^3(1-z)^2}.
$$

Hence for the scalar edge densities $D,D'$ against the corresponding positive projective measures,

$$
D(t)\frac{T_*^2}{z^3(1-z)^2}
=(-1)^n\operatorname{sgn}(\pi)\,(1-z)\langle\lambda_v,J\rangle D'(t').
$$

For nonnegative powers $a,b$ of $z,1-z$ in the inserted current monomial, the remaining split integral is

$$
\int_0^1 z^a(1-z)^{b+1}\,dz
=\frac{a!\,(b+1)!}{(a+b+2)!}.
$$

[Replay](ear.py) solves both grounded incidence systems separately. It changes the ground and spanning-tree order across the split. Every retained edge of the 870 marked forests is tested, as is every edge of a single edge, $K_{3,3}$ and the triangular prism. [Results](ear.log) give 12,177 nonzero matches. Omitting $\operatorname{sgn}(\pi)$ fails 5,652 times. Omitting $(-1)^n$ fails 2,763 times. The last three cores also give 19 zero checks with $\lambda_v=0$. Expanding $(1-z)^{b+1}$ independently verifies the integral for $0\le a,b\le9$.
