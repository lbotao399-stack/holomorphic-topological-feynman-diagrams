# Seven integrations on the two marked cores without triangles

The [17 and 45 marked terms](adjacent5.md) on cores 1 and 2
admit **four-dimensional formulas**. Keep their isomorphisms,
brackets, scalar factors and five integrated lengths. Of the seven
other lengths, use one for scale and integrate two more directions.
The first is a single algebraic integral of genus at most one,
with all poles, branch values and endpoints fixed in the second
direction. For the second we give a rule using at most four
successive meromorphic differentials on algebraic curves.
The [two remaining angle integrals](periods.md) enter through their
values at fixed initial points and a differential equation with
an explicit right side of weight at most two.

We use the same positive measure on a projective section as in
[the position calculation](fold.md#five-loops-with-a-distinguished-square-root).
These changes of variables make no new rank claim or evaluation
of the four remaining integrations.

## Four-terminal network

Write $t_1,t_2,t_3$ for the lengths on edges $0,1,2$, and $x,y$
for those on edges $7,10$ or $7,11$ respectively. Delete vertices
0 and 5. The remaining network has seven lengths $T_j$ and four
terminals, in order $2,3,6,7$ or $2,4,6,7$ respectively. Pass to
conductances $1/T_j$ and eliminate the two internal vertices by
minimizing the energy at fixed boundary voltages. Denote the six
resulting conductances in lexicographic pair order by
$$
                  (a,b,e,G,c,d).
$$
Let $\tau$ be the tree sum of this terminal network in conductances,
and $V$ the product of the seven lengths times the two-by-two
internal Laplacian determinant. The full cotree polynomial $U$
equals $V$ times the product $t_1t_2t_3xy$ times the tree sum
after adding the five edges back to the terminal network.
This follows by taking the Schur complement in any grounded
tree determinant, grounding a terminal. In particular the exterior
cotree polynomial is $V\tau$, and $U$ with the five lengths set to
zero equals $V$, since the five edges themselves form a tree on
the six vertices after elimination.

Call the three shifts $a,b,c$ of [the two-integral rule](periods.md#coefficients-of-the-outer-angles)
$\mu,\nu,\xi$ here. By the [grounded inverse formula](../../../../notes/reviews/2026-12-13-cartan-adjacent.md#a-four-terminal-calculation),
$$
 \tau(\nu-\mu)=bc-eG,\qquad \tau(\xi-\mu)=ad-eG,\qquad
 L=\frac{\nu-\mu}{\xi-\mu}=\frac{bc-eG}{ad-eG}.
 \tag{1}
$$
Indeed for the inverse of the terminal Laplacian grounded at
the fourth terminal, the differences use entries $13-23$ and
$12-23$ respectively. Expanding their cofactors gives (1).
Work away from equal shifts and the other proper algebraic
exceptional sets of the adjacent rule.

Below $J$ denotes the absolute Jacobian for **all seven** exterior
lengths. Scale by setting a positive conductance coordinate of
degree $-1$ to one. In these coordinates contraction of the
volume by the radial field and restriction to the section removes
exactly that differential, leaving the same absolute Jacobian.
In particular the gauge adds no factor involving the other six
coordinates. The five incident and adjacent lengths keep their
ordinary measures.

## Core 1

Use exterior coordinates $f,s,k,m,P,Q,z$. Put
$$
 a+b=f(1+k),\qquad a+mb=s(1+mk),\qquad
 (e,G,c,d)=(Pk,ab/Q,ak,mbk).
$$
Require $k,a,b>0$, $m>1$ and $P>z>Q>0$. Set $Q=1$ on the
section. Thus $a,b$ are affine in $k$. Put
$$
 F=(1+k)(z+f),\qquad M=bk(1+mk)(z+s).
$$
In zero-based edge order the lengths are
$$
 \begin{aligned}
 T_3&=(m-1)bkz/(FM),& T_4&=kz/M,& T_5&=b/M,\\
 T_6&=1/F,& T_9&=z/(aF),\\
 T_8&=1/(k(P-z)),& T_{11}&=Qz/(ab(z-Q)).
 \end{aligned}
$$
The factors and shape are
$$
 \begin{aligned}
 V&=\frac{z^2 Q}{a^2 b k F M(P-z)(z-Q)},\\
 J&=\frac{z^4(1+k)(1+mk)}
 {a^3(m-1)F^3 M^3(P-z)^2(z-Q)^2},&
 L&=\frac{1-P/Q}{m-P/Q}.
 \end{aligned}
 \tag{2}
$$
To verify the chart, eliminate 1 first, giving a triangle on
$4,6,7$. At vertex 4 write each of its four spoke conductances
as $r_i\sum r_j$, so elimination adds $r_i r_j$ between each pair
of terminals. These positive $r_i$ are unique by dividing each
spoke by the square root of the sum of the spokes. The pairs
$23,26,37$ have no direct edges. Hence
$$
 (r_2,r_3,r_6,r_7)=(\sqrt z,a/\sqrt z,b/\sqrt z,k\sqrt z).
$$
The triangle from 1 has conductances $bF/z,kF,(m-1)bk$ in
pair order $46,47,67$. The direct edges $27,36$ have
conductances $k(P-z),ab(1/Q-1/z)$. Positivity gives exactly the
stated inequalities, and the displayed formulas recover all
parameters uniquely.

For a triangle with conductances $h_i$ indexed by the opposite
vertices put $\Delta=\sum_{i<j}h_i h_j$. The inverse star lengths
are $h_i/\Delta$, the absolute Jacobian is $\Delta^{-3}$ and
the product of the three lengths times the star conductance sum
is $1/\Delta$. The Jacobian follows by the rank-one determinant
formula and $\sum h_i\partial_i\Delta=2\Delta$. Here
$\Delta=FM/z$, and the second pivot is $F^2/z$. This proves $V$.
For $J$ the change $(a,b,k,m,z)$ to
$(a/z,b/z,k,m,F)$ contributes $z^{-2}F/z$, followed by
$F^3 bk$ for $(aF/z,bF/z,kF,(m-1)bk,F)$. Include the inverse
star Jacobian, the two reciprocal derivatives $F^{-2},(z/(aF))^2$,
the two derivatives in $P,Q$ of absolute sizes
$1/(k(P-z)^2),z^2/(ab(z-Q)^2)$, and finally
$(1+k)(1+mk)/(m-1)$ for $f,s$ to $a,b$. Their product gives (2).

## Core 2

Use $u,v,p,q,L,G,z$ with $u,v,p,q>0$, $0<z<G$,
$L\ne1$, $p\ne q$. Set $G=1$ on the section. Put
$$
 a=v(1+p)/p,\quad b=ap,\quad c=u(1+q)/q,\quad d=cq,\qquad
 e=\frac{bc-Lad}{G(1-L)}>0 .
$$
Eliminate the two disjoint stars at 1 and 3. The resulting
triangles on $4,6,7$ and $2,4,6$ share only the pair $46$,
splitting its conductance as $z+(G-z)$. The remaining direct
edge $27$ has conductance $e$. Put
$$
 H=(c+d)(u+z),\qquad D=(a+b)(v+G-z).
$$
Then the lengths and factors are
$$
 \begin{aligned}
 (T_3,T_4,T_5)&=(d,c,z)/H,&
 (T_6,T_9,T_{10})&=(G-z,b,a)/D,& T_8&=1/e,\\
 V&=1/(HDe),&
 J&=\frac{a^2 c^2 |bc-ad|}{uvG(1-L)^2 H^3D^3 e^2}.
 \end{aligned}
 \tag{3}
$$
Indeed $u=cd/(c+d)$, $v=ab/(a+b)$, $p=b/a$, $q=d/c$,
and $L$ is (1). This again proves bijectivity off the excluded
sets. The inverse stars give $H^{-3}D^{-3}$ in $J$ and the
reciprocal edge gives $e^{-2}$. The remaining factors are
$a^2/v,c^2/u$ and $|\partial_L e|$.

## The first exterior integral

Call $r=k$ on core 1 and $r=q$ on core 2. At fixed $r$ and
the other four free exterior coordinates, integrate in $z$.
The terminal conductances do not depend on $z$. In each marked
term the numerator is polynomial apart from $\pi\sqrt{T_j}$
for one distinguished edge, with denominator $U^{15/2}$.
Thus after factoring out the normalized five-length integrand
with determinant $U/(V\tau)$, integrate each polynomial
coefficient against
$$
                J\sqrt{T_j}(V\tau)^{-15/2}\,dz.
$$
The only square root needed in $z$ is that of $T_j V$ up to
constant factors. Its branch values on the paths in the
[marked receipt](adjacent5.json) are as follows, with $Q=G=1$
understood in the respective columns.

| Core 1 edge | Branch values | Core 2 edge | Branch values |
|---|---|---|---|
| 4 | $-f,0,P,Q$ | 4 | $G+v,\infty$ |
| 8 | $-f,-s,Q,\infty$ | 5 | $0,G+v$ |
| 9 | $-s,0,P,Q$ | 6 | $-u,G$ |
| 11 | $-f,-s,0,P$ | 8 | $-u,G+v$ |
| | | 9 or 10 | $-u,\infty$ |

All poles are among $0,-f,-s,P,Q,\infty$ or
$0,-u,G,G+v,\infty$ respectively. In particular **none move
with $r$**. Both $z$ endpoints are fixed as well. The result is
a finite sum of algebraic functions of $r$ times fixed integrals
of meromorphic differentials on double covers of genus one
or zero respectively. To construct it take the positive root
along the path, extract every factor independent of $z$, and
integrate the resulting rational powers of the listed linear
factors. One may reduce these by partial fractions on the fixed
curve or keep each as a single Abelian integral.

The coefficient integration is justified even if the expansion
into individual powers creates divergent pieces. For almost every
fixed exterior setting other than $z$, the polynomial in the five
lengths has absolutely integrable values against the displayed
weight at almost every point of the positive orthant in those
lengths, since $U/V$ is independent of $z$. Choose an unisolvent
set of such points for its finite degree bounds, possible because
the determinant for polynomial interpolation is not identically
zero. This proves absolute integrability for every coefficient.
For its partial fractions use common endpoint cutoffs in $z$ and
take constant terms. Terms with divergent powers or logarithms
therefore cancel. This leaves a polynomial numerator with the same
five-length degree bounds, with algebraic coefficients in $r$
times the fixed integrals.

## Transport in the second exterior direction

Apply the [five-length rule](periods.md) with normalized pencils,
dividing the determinant by $V\tau$. The shape $L$ is independent
of $r$ by (2) or (3). All normalized data are rational in $r$.
Apart from coefficients already obtained the result comprises
algebraic functions, logarithmic words of length at most two,
and multiples of the two integrals
$$
 I_j=\int_0^\infty \frac{K_1(y,r)}{(y+\mu)^j S}\,dy,\qquad
 S^2=(y+\mu)(y+\nu)(y+\xi),\qquad j=0,1 .
$$
Here $K_1$ is the [first normalized angle](adjacent.md#isolating-just-three-moving-moments)
and $S>0$. Set $h=\xi-\mu$, use primes for $r$ derivatives and put
$$
 \rho=h'/h,\quad E(y)=\rho(y+\mu)-\mu',\qquad
 W=\partial_r+E(y)\partial_y .
$$
Then $W$ multiplies all three linear factors of $S^2$ by $\rho$
because $\nu-\mu=Lh$. The exact transport equation is
$$
 \frac{d}{dr}\left(|h|^{j+1/2}I_j\right)=
 |h|^{j+1/2}\left(
 \frac{E(0)K_1(0,r)}{\mu^j S(0)}
 +\int_0^\infty\frac{WK_1(y,r)}{(y+\mu)^j S}\,dy
 \right).
 \tag{4}
$$
Indeed the divergence of the density without $K_1$ under $W$
divided by that density equals $-(j+1/2)\rho$.
Integrating the transport derivative gives the displayed lower
boundary. At infinity $E(y)$ grows at most linearly and $K_1$
is bounded by a constant times $1+\log(1+y)$.
The same bound holds for its $r$ derivative and $WK_1$ on compact
regular intervals. To see this use
$K_1=\int_0^\infty p_1\alpha_1\,dx/(\sqrt A(x+b_1))$
with the affine pencils of the adjacent calculation. Each positive
pencil used here has fixed monomial support and positive coefficients
locally bounded away from zero. Its logarithmic derivatives in
$r$ and along $W$ are bounded uniformly for $x,y\ge0$ by comparison
of coefficients. The same holds for $p_1=S/(y+\xi)$ and $x+b_1$.
The angle and its two derivatives are bounded, using
$|w|/(1+w^2)\le1/2$ for the derivative of $\arctan w$.
The integral of the remaining positive kernel is bounded by
splitting at $x=1+y$ as in the five-length rule. This justifies
differentiation and the boundary limit in (4).

The right side of (4) has **no residual elliptic integral in $y$**.
Evaluate $K_1(0,r)$ by [the four-length rule](four_lengths.md).
For $WK_1$ use equation (1) of [the adjacent calculation](adjacent.md#differentiating-while-fixing-the-two-roots)
with every prime there replaced by $W$ on the data, holding $x$
fixed. This follows by the chain rule. Each term contains
$p_1$, so division by $S$ leaves only $1/(y+\xi)$. Thus the
integrand in (4) is a sum of the same two types as in
[the elimination of exact derivatives](periods.md#elimination-of-the-exact-derivatives).
Each is rational times
$$
 \frac{\alpha_1(0)}{\sqrt{A(0)}}\qquad\text{or}\qquad
 \frac1{w}\log\frac{\sqrt{C(0)}+w}{\sqrt{C(0)}-w},
 \qquad w^2=C(-d_i),
$$
where zero and $-d_i$ now denote values of $x$, with
$D_i(-d_i)=0$. The square of $w$ is affine in $y$ up to squares.
Each term therefore rationalizes on its own conic in $y$.
Integrate by partial fractions as there to obtain logarithmic
words of length at most two with algebraic letters in $r$.

To complete the rule use the allowed intervals in $r$ from the
chart inequalities. Split at singularities and collisions of
nonidentical algebraic letters. Each finite algebraic list defines
a finite cover of the $r$ sphere on which its entries are meromorphic.
At a regular interior point initialize $I_j$ by the adjacent formula
of length at most three. On varying $r$, a logarithmic word of
length at most two differentiates to shorter words times meromorphic
differentials by [the moving-letter rule](triangle5.md#last-two-integrations-and-endpoint-constants).
Apply this first to the right side of (4), then integrate (4).
This gives $I_j$ with at most three successive differentials.
Multiplying by the remaining algebraic coefficients and integrating
in $r$ adds at most one further differential. The fixed $z$ integrals
are separate factors. This argument requires no genus bound in $r$.

Use the [common endpoint prescription](adjacent.md#the-alphabet-and-the-genus-bound)
in each physical variable. On a finite cover use a local parameter
at each preimage, converting back to the common cutoff before taking
constants. Algebraic functions have Laurent expansions there and
successive integrations give Laurent series with polynomial log
coefficients. The initial absolute convergence on marked terms,
the bijective charts and Fubini justify all combined endpoint
limits almost everywhere in the four exterior data. In the order
used here these are $f,s,m,P$ or $u,v,p,L$.

## A positive seven-dimensional control

On core 2 put $u=v=L=1/2$, $p=G=1$. Then $0<q<2$, excluding
one point, and $0<z<1$. With derivatives in the original five
lengths, the test density is
$$
 -J T_3^2\sqrt{T_8}\,
 \partial_{t_1}\partial_{t_2}\partial_{t_3}
 \partial_x\partial_y U^{-5/2}.
$$
It has a polynomial numerator over $U^{15/2}$ apart from the
Jacobian and the marked root. Five independent Gaussian copies
on the cycle space represent $U^{-5/2}$, each derivative inserting
a negative sum of squares. Thus the density is positive. Integrate
in the five lengths by their lower boundaries, obtaining
$J T_3^2\sqrt{T_8}V^{-5/2}$, since the constant of $U$ is $V$.
Equation (3) now gives the full integral as
$$
 2\int_0^2\frac{|1-q|}{\sqrt q}\,dq
 \int_0^1\frac{dz}{(1/2+z)^{5/2}(3/2-z)^{1/2}}
 =2\cdot\frac{8-2\sqrt2}{3}\cdot\frac{22}{9\sqrt3}
 =\frac{88(4-\sqrt2)}{27\sqrt3}.
$$
Use $\sqrt q$ for the first integral.
The second becomes $\frac12\int_{1/\sqrt3}^{\sqrt3}(1+w^2)\,dw$
by $w=\sqrt{(3/2-z)/(1/2+z)}$.

The [replay](seven5.py) checks both Jacobians and grounded
eliminations at rational points, tests every multilinear coefficient
of the five-length determinant at these data by 32 values per
core against all 384 and 392 cotrees, verifies the branch lists,
shape identities and transport divergences, and reproduces the
positive control. See the [receipt](seven5.json).

~~~sh
python3 -B seven5.py | cmp - seven5.json
~~~
