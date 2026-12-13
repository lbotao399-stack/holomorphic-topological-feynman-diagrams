# Strict signs for all twelve perpendicular three-vertex paths

At $\theta=\pi/2$ there are two scalar coefficients for the [twelve ordered paths](census.md). In census labels the order on the three-attachment line gives the following values, with $\hbar^4/z^4$ and color removed. The two orders of the other line agree.

| Three-attachment order | Scalar |
|---|---:|
| $012$ | $-3J/(32\pi^2)$ |
| $021,\ 102$ | $3(J-L)/(64\pi^2)$ |

Here $J,L$ are the two positive integrals below. They also have convergent sums from [the path calculation](path.md). We prove the separated bounds
$$
\boxed{\frac{64}{3675}<J<\frac{757}{2160}<
\frac{5504}{405}-\frac{4\pi^2}{3}<L<\frac{\pi^2}{18}.}
$$
In particular **all twelve scalars are strictly negative**. This is a statement before the color sum and uses the vertex orientations in the census.

## Resistance coordinates

Start from the perpendicular specialization of [equation (2)](path.md). Denote the seven reciprocal conductances there by
$$
(X,Y,Z,W,U,V,T)=(a_0^{-1},a_1^{-1},a_2^{-1},b_1^{-1},b_2^{-1},k^{-1},l^{-1}).
$$
Use the projective slice $W+U+V+T=1$ and put $S=W+U=1-V-T$. For a homogeneous polynomial from the path calculation use a tilde to denote substitution of the reciprocal conductances and multiplication by $XYZWUVT$. Define
$$
\begin{aligned}
 A&=\widetilde B=(X+Y+V)(X+Z+T)-X^2,\\
 p_1&=Y[V(X+Z+T)+XT]/A,\qquad p_2=Z[T(X+Y+V)+XV]/A,\\
 K&=\widetilde G/A=S+p_1+p_2,\\
 \widetilde R_2&=X+Y+V-V^2,\quad
 \widetilde R_1=X+Z+T-T^2,\quad
 \widetilde R_0=Y+Z+V+T-(V+T)^2.
\end{aligned}
$$
The perpendicular angular factor in (2), apart from $\pi/8$, is $(1-\omega)(u+v_*)/(1+p_*)$. Write $r=-\widetilde R_{ij}$ for the positive off-diagonal magnitude. Rationalizing the last denominator uses $\widetilde R_i\widetilde R_j-r^2=\widetilde G$, giving
$$
\frac{-\widetilde F_i/\sqrt{\widetilde R_i}+\widetilde F_j/\sqrt{\widetilde R_j}}
{\sqrt{\widetilde R_i\widetilde R_j}+r}
=
\frac{-\widetilde F_i\widetilde R_j-\widetilde F_jr}
     {\widetilde G\sqrt{\widetilde R_j}}
+\frac{\widetilde F_j\widetilde R_i+\widetilde F_i r}
     {\widetilde G\sqrt{\widetilde R_i}} .
$$
For the three orders in the table the pairs $(i,j)$ of **bulk** extremes are $(1,2),(1,0),(0,2)$. The two coefficients on the right after canceling $\widetilde G$ are respectively
$$
(-V,-T),\qquad (-(T+V),T),\qquad (V,-(T+V)).
$$
The scalar prefactor transforms using
$$
\widetilde D-\frac{XYZ\,\widetilde G}{A}=A(W+p_1)(U+p_2).
$$
Under inversion $\prod e_\alpha de_\alpha$ contributes $\prod r_\alpha^{-3}dr_\alpha$ in resistance coordinates $r_\alpha$. The ratio $D/G^3$ contributes $(XYZWUVT)^2$, and $1/\sqrt{R_iR_j}$ contributes the remaining $XYZWUVT$. The projective slice leaves ordinary measure $dX\,dY\,dZ\,dV\,dT\,dW$.

All dependence on the split $W+U=S$ is therefore through
$$
Q=\int_0^S \frac{(W+p_1)(S-W+p_2)}{K^3}\,dW.
$$
With $h=S/K$, $\lambda=p_1/K$,
$$
 Q=\frac{h^2}{2}-\frac{h^3}{3}+h\lambda(1-h-\lambda)
 =\frac h4-\frac{h^3}{12}-h\left(\lambda-\frac{1-h}{2}\right)^2 .
$$
Both bounds from these expressions increase with $h\in[0,1]$. Thus, for $0\le h_0\le h$,
$$
h_0^2/2-h_0^3/3\le Q\le 1/6 .
$$

The remaining pair integrals are
$$
(J,L)=\int_{X,Y,Z>0,\ V,T>0,\ V+T<1}
 \frac{Q\,dX\,dY\,dZ\,dV\,dT}{A^{5/2}}
 \left(\frac V{\sqrt{\widetilde R_2}},\frac{V+T}{\sqrt{\widetilde R_0}}\right).
$$
Exchanging the two leaves gives the same $J$ with $T/\sqrt{\widetilde R_1}$, proving the table. These reductions are polynomial identities checked in [path_right.py](path_right.py).

## Bounds for the two leaves

To bound $L$ put $w=V+T$, $a=Y+Z+w$ and $r=(Y+V)/a$. Then
$$
 A=a[X+ar(1-r)],\quad \widetilde R_0=a-w^2,\quad
 K=1-\frac{w^2}a-\frac{(V-wr)^2}{X+ar(1-r)}.
$$
Set $\alpha=w/a$. The range of $V$ has length $a\min(r,1-r,\alpha,1-\alpha)$ and the remaining Jacobian is $a$. With $C=1-w\alpha$ we have $h\ge (1-w)/C=1-x$, where $x=w(1-\alpha)/C$. The pointwise bounds on $Q$ are now independent of $X,r,V$. For either bound integrate $X$ by the power primitive and then use
$$
\int_0^1\frac{\min(r,1-r,\alpha,1-\alpha)}
 {[r(1-r)]^{3/2}}dr=8\sqrt{\alpha(1-\alpha)}.
$$
The changes $a=w/\alpha$, $w=x/(1-\alpha+\alpha x)$ reduce the bound to
$$
\frac{16}{3}\int_0^1\frac{dx}{\sqrt x}
 \int_0^1\frac{\alpha(1-\alpha)\,d\alpha}{1-\alpha+\alpha x}
 \begin{cases}
 (1-x)^2/2-(1-x)^3/3 &\text{lower},\\
 1/6 &\text{upper}.
 \end{cases}
$$
For the upper bound integrate $x$ first to get $2\arcsin\sqrt\alpha/\sqrt{\alpha(1-\alpha)}$. Reflection $\alpha\mapsto1-\alpha$ replaces the arcsine by its mean $\pi/4$, giving $\pi^2/18$.

For the lower bound the $\alpha$ integral is $[(1-x^2)/2+x\log x]/(1-x)^3$. Thus the lower value is
$$
\frac89\int_0^1\frac{1+2x}{\sqrt x}
  \left[\frac{1+x}2+\frac{x\log x}{1-x}\right]dx
=\frac89\left[\frac{12}5-3\left(\frac{\pi^2}2-4\right)+\frac89\right].
$$
Here the logarithmic terms integrate by the geometric series, using the sum of odd inverse squares. Both bounds are strict on positive-volume domains.

## Bounds for an adjacent pair

For $J$ put $a=X+Y+V$, $\alpha=V/a$ and $r=(Y+V)/a$. Now
$$
 A=a[Z+T+ar(1-r)],\quad \widetilde R_2=a(1-\alpha V),
 \qquad K=1-\alpha V-\frac{[T+(1-r)V]^2}{Z+T+ar(1-r)} .
$$
In particular $K\le1$ and $h\ge S$. Replacing $Q$ by either bound from $h_0=S$ and integrating $Z$ gives the corresponding integral against
$$
 \frac{2\,d\alpha\,dV\,dr\,dT}{3\sqrt{1-\alpha V}\,[T+Vr(1-r)/\alpha]^{3/2}},
\quad 0<\alpha<r<1,\quad V,T>0,\quad V+T<1.
$$
For the lower bound use $T+Vr(1-r)/\alpha\le (T+V)/\alpha$ and set $x=T+V$. The result is
$$
 \frac23\int_0^1\alpha^{3/2}(1-\alpha)d\alpha
  \int_0^1\frac{(1-x)^2/2-(1-x)^3/3}{\sqrt x}\,dx
 =\frac{64}{3675}.
$$

For the upper bound use $Q\le1/6$ and integrate $T$. This gives $2/9$ times the difference of two positive integrals. The first equals
$$
\int_0^1\!\!d\alpha\int_0^1\!\!dV\int_\alpha^1\!\!
 \frac{\sqrt\alpha\,dr}{\sqrt{V(1-\alpha V)r(1-r)}}
=4\int_0^1\arcsin\sqrt\alpha\,\arccos\sqrt\alpha\,d\alpha=2 .
$$
The second has the same domain and integrand
$[(1-\alpha V)(1-V+Vr(1-r)/\alpha)]^{-1/2}$.
Since $r(1-r)\le1/4$, it is bounded below by $\min(1,2\sqrt\alpha)$. Its integral is at least
$$
 \int_0^1(1-\alpha)\min(1,2\sqrt\alpha)\,d\alpha
 =\frac{17}{120}+\frac9{32}.
$$
This proves the claimed upper bound. The strict separation of the two intervals follows already from $\pi<22/7$.

[Exact identities and bounds](path_right.json) · [All-angle calculation](path.md)
