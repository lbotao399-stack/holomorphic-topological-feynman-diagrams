# Six length integrations across a triangle and all its outgoing edges

On each of the [eight triangular six-loop cores](five_lengths.md)
one may integrate **all six lengths** meeting the triangle.
Thus the twenty scalar integrals have eight-dimensional formulas.
The same reduction applies to their sums with the
[additional ordered placements](fold.md). After removing the
common factor $\pi$ from these six integrations, each term requires
at most two successive integrations of meromorphic differentials
on a curve of genus at most one. In particular there is **no**
third integration of a logarithmic word. We make no assertion
that the genus-one upper bound is attained.

Use the [opposite-side integration](genus.md) with
$A=A_0+y,\ B=B_0+z$. Here $z$ is the outgoing length at the second
vertex of the triangle and $B_0$ the corresponding resistance after
the triangle and its three outgoing edges are deleted. In particular
$A_0,B_0,C$ and the residual determinant are positive and constant
in $A,B$. Fix the projective gauge outside the six lengths.
Put $h=A+B$, $k=B+C$, $D=AB+Ch$, and write
$$
 f_1=\operatorname{arsinh}(A/\sqrt D),\quad
 f_2=\operatorname{arsinh}(B/\sqrt D),\quad f_3=K_3/\pi .
$$
We suppress the factor $\pi$ and factors independent of $A,B$.

## Where the poles can occur

After integrating the opposite side the angle terms are
$$
 c_1 f_1/\sqrt h,\qquad c_2 f_2/\sqrt h,\qquad
 c_3 f_3\sqrt{C/(AB)} .
$$
The first rational coefficient has denominators only from $A,h$,
the second only from $B,h$, and the third only from $A,B,C$.
Indeed before the opposite-side integration the respective
rational factors use just powers of $Q=x+h$ and of one of
$Ax,Bx,Cx+D$. For the first two the only leading coefficients and
separations needed at the simple pole are $A,B,h$ as appropriate.
For the third the corresponding quantities are $C$ and
$h-D/C=-AB/C$. This also follows by taking the residue at that
pole prior to reducing higher poles.

The algebraic terms are rational multiples of
$$
 1,\quad \sqrt h,\quad \sqrt{A+C},\quad\sqrt k,\quad 1/\sqrt{Dh}.
 \tag{1}
$$
The possible finite poles in $A$ of the rational multiples lie in
$$
 0,\quad -B,\quad -C,\quad -BC/k,\quad B .
 \tag{2}
$$
In fact the only divisions in the opposite-side partial fractions
come from the leading coefficients, nonzero shifts and differences
of the five shifts
$0,h,D/C,D/(A+C),D/k$. These involve only
$A,B,C,h,k,D,A+C,A-B$. Polynomial numerators, including the
ordered position integrals, add no denominators.

## Removing the last angle integrations

First integrate in $A$ at fixed $B$, from $A_0$ to infinity.
The second multiplier $c_2/\sqrt h$ has a primitive $\sqrt h$
times a rational function, by expanding in powers of $h$.
The third has a primitive $\sqrt{AC/B}$ times a rational function,
by expanding in powers of $A$. For the first use
$$
 \frac{c_1}{\sqrt h}=\partial_A(\sqrt h\,r)
                 +\frac{s(B)}{A\sqrt h}.
 \tag{3}
$$
Here $r$ has poles only at $A=0,-B$ in $A$ and $s$ is a Laurent
polynomial in $B$. Indeed $h\partial_A+1/2$ acts diagonally on
powers of $h$ with eigenvalues $m+1/2$. To remove a pole
$A^{-j}$ for $j\ge2$ the multiplier on $A^{1-j}$ is
$(1-j)B$ at the highest pole. Only powers of $B$ are inverted.

Integrating the primitives by parts adds just terms of type (1)
with (2). To see this, the three derivatives before multiplying
by the primitives are
$$
 \frac{kA+2BC}{2D\sqrt{h(A+C)}},\qquad
 -\frac{B\sqrt k}{2D\sqrt h},\qquad
 \frac{\sqrt{AB/C}\,C}{2AD}
 \left(\frac B{\sqrt h}+\frac C{\sqrt{A+C}}-\sqrt k\right).
$$
At infinity the second angle $f_2$ is an
odd analytic function of $1/\sqrt h$. Consequently the
second boundary product can have a constant term, which must be
retained. It is rational times $\sqrt k$, by the expansion of
$f_2=\operatorname{artanh}(B/\sqrt{hk})$. In the third angle the last summand is
$-\pi/2+\arctan\sqrt{BC/(Ak)}$. Its odd powers of $1/\sqrt A$
also contribute rational multiples of $\sqrt k$ after multiplication
by $\sqrt{AC/B}$ and the rational primitive factor. The first two
summands are analytic in $1/A$ and give no constants. The first
product has no constant term since $f_1$ uses only integer powers
of $1/A$ and a logarithm. At $A_0$, each angle times its
multiplier uses at most two square roots of affine functions of
$B$ per term. For $f_1$ use
$\log(A_0+\sqrt{h_0(A_0+C)})-\tfrac12\log D_0$,
where $h_0=A_0+B$, $D_0=kA_0+BC$. For $f_2$ use the
hyperbolic tangent formula. For $f_3$ use its three arctangents
separately, adjoining $\sqrt B$ and at most one of
$\sqrt{h_0},\sqrt k$. Thus the remaining boundary integrals
use genus zero and at most one logarithm before the last integration.

## The exceptional simple fraction

The last term in (3) contributes $s(B)J(B)/\sqrt B$, where
$$
 J(B)=\int_{A_0}^\infty \frac{\sqrt B}{A\sqrt h} f_1\,dA .
$$
This integral converges separately. By the [conic formula](genus.md)
its value at a regular initial point has weight at most two.

With $W=\partial_B+(A/B)\partial_A$ the kernel without $f_1$
has zero divergence along this vector field. Also
$WD=(2AB+Ch)/B$, giving
$$
 W f_1=\frac{AC\sqrt h}{2BD\sqrt{A+C}} .
$$
Hence
$$
 J'(B)=\frac{f_1(A_0,B)}{\sqrt{B h_0}}+
  \frac{1}{2\sqrt{Bk}}\log
  \frac{\sqrt{k(A_0+C)}+C}{\sqrt{k(A_0+C)}-C}.
 \tag{4}
$$
Indeed the integral term is $C/(2\sqrt B)$ times the integral
of $1/(D\sqrt{A+C})$ in $A$. Substitute $u=\sqrt{A+C}$ so
$D=ku^2-C^2$. The upper boundary from transport vanishes.
On compact regular $B$ intervals the integrand and its derivative
are dominated at infinity by a constant times
$(1+\log A)/A^{3/2}$.

Since $s$ is Laurent, $s(B)/\sqrt B$ has a primitive $\sqrt B$
times a Laurent polynomial. Integrate by parts again. The new
integral uses (4), with just one affine radical in each term.
The boundary uses the original conic value of $J$. At infinity
one may instead initialize $J$ at a finite point and integrate
(4), taking Laurent and logarithmic constant terms. This uses
at most two letters even for endpoint constants.

## Integrating the algebraic terms

For the first four types of (1), use $A$, $\sqrt h$ or
$\sqrt{A+C}$ as the rational parameter. Each simple pole in that
parameter uses at most one additional root in $B$. For $\sqrt h$
its square lies in
$$
 B,\quad 0,\quad B-C,\quad B^2/k,\quad 2B,
$$
and for $\sqrt{A+C}$ in
$$
 C,\quad C-B,\quad 0,\quad C^2/k,\quad k .
$$
The order is that of (2). A single partial fraction therefore uses
at most one affine radical up to squares, apart from the endpoint
root. A factor $\sqrt k$ multiplying a rational function uses
the parameter $A$ itself. Higher pole coefficients are obtained
locally at each pole by differentiation and use the same field.

For the last type of (1) take $r=\sqrt{D/h}$. Then
$$
 A=B^2/(k-r^2)-B,\qquad dA/\sqrt{Dh}=2\,dr/(k-r^2).
$$
The possible squared poles in $r$ are
$$
 C,\quad\infty,\quad C^2/(C-B),\quad 0,\quad (B+2C)/2,\quad k .
$$
The last comes from $A=\infty$. Each finite pole thus again
requires at most one affine radical. The endpoints are
$\sqrt{D_0/h_0}$ and $\sqrt k$. Evaluate them **separately**.
Each endpoint contribution is algebraic or algebraic times a
single logarithm, in the field of that endpoint and one pole.
Over the complex constants each generator has at most two branch
points on the $B$ sphere. Thus even two independent roots require
at most four branch points in a degree-four cover with index two.
The genus is at most one. Higher poles change neither the field nor
the number of logarithms.

Split at an interior $A=B$ when necessary. At that point all
algebraic substitutions use at most one affine radical for the
endpoint. At any singular endpoint pull primitives back to the
same physical length before taking constant terms, including
logarithms of the leading scale of the substitution. These scales
belong to the stated endpoint fields. Use the
[local subtraction rule](adjacent.md#the-alphabet-and-the-genus-bound)
also in $B$, splitting at collisions and zeros or poles of the
individual factors. Primitives can be based separately on each open
piece, with logarithms continued along that interval. Absolute
convergence before integrating the six lengths cancels every
divergent term of the combined expression at each step. In (4)
the auxiliary $J$ can be expanded at infinity by integrating its
displayed derivative from a regular point. Its constant is multiplied
by a half-integral power of $B$ in the primitive, so does not enter
the constant term there. No step assigns a separate divergent
integral a physical value.

[Exact checks](six_lengths.json) include the angle derivatives,
both integration-by-parts rules, the pole lists, and a definite
six-variable control.

~~~sh
python3 -B six_lengths.py | cmp - six_lengths.json
~~~

## Definite six-length control

Use the positive numerator of the [five-length scalar test](five_control.md)
at $V=A_0=C=1$ and $B_0=5/4$. Let $U$ have the same meaning as
in that control, including its dependence on $B=B_0+z$. Put
$u=\sqrt{1+B}$, $t=(u-1)/(u+1)$, $b_\pm=3\pm2\sqrt2$ and
$L=\log((1+6t+t^2)/(1-t)^2)$. The dilogarithm on real arguments
at most one is defined by integrating $-\log(1-s)/s$ from zero.
Define
$$
\begin{aligned}
 H(t)={}&\frac{t^2-t^{-2}}{64}L
       +\frac{t^{-1}-t}{8}
       +\frac{3\sqrt2}{8}\log\frac{t+b_-}{t+b_+}\\
 &+\frac{\operatorname{Li}_2(-b_+t)+\operatorname{Li}_2(-b_-t)
                -2\operatorname{Li}_2(t)}{16}.
\end{aligned}
$$
Then
$$
 \frac52\int_{(0,\infty)^6}\frac{x_1 U_x U^4}{U^{15/2}}
            \,d^3x\,dx\,dy\,dz
   =\frac{4\pi}{3}\left[H(1)-H(1/5)\right].
$$
At one take the first product in $H$ to be zero by continuity.
Indeed the fifth integral uses
$\operatorname{artanh}(B/(1+B))=\log(1+2B)/2$.
After removing $4\pi/3$ the last differential is
$$
 \left(\frac{u^2\log(2u^2-1)}{(u^2-1)^3}-\frac2{(u^2-1)^2}\right)du
 =\left(\frac{(1-t^2)^2 L}{32t^3}-\frac{(1-t)^2}{4t^2}\right)dt.
$$
Differentiate $H$ and use $b_+b_-=1$ to obtain this expression.
