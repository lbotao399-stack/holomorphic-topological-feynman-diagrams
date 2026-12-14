# Eight integrations on the two crossed tree cores

The [89 and ten placements](adjacent7test.md) on cores 57 and 65
respectively now give **four sums in dimension six**. We keep the
five lengths meeting vertices 0 and 7. For the exterior integrations
we change the chart, by adding the two tree networks in parallel
using their inverse response matrices. The earlier rank calculation
remains specific to its own chart.

Of the three new integrations, the first is rational. For the second
the curve can be held fixed throughout the third integration. An
exact six-by-six determinant check ensures that the required shape
conditions leave one free variable in addition to the first two.
The last step uses at most eight successive meromorphic differentials
on algebraic curves, counting products by shuffle and allowing fixed
initial values. The six remaining shape integrals are open.

## Two trees and their inverses

Use the [paired networks](adjacent7.md#two-networks-with-two-centers-each).
The table here gives both lists of leaf edges in terminal order
$0,1,2,3$, followed by the corresponding central edge.

| Core | Terminal labels | First tree | Second tree |
|---:|---|---|---|
| 57 | 2, 3, 8, 9 | 7, 10, 4, 5, 3 | 6, 9, 14, 13, 12 |
| 65 | 5, 8, 9, 6 | 11, 12, 5, 4, 3 | 9, 8, 10, 7, 6 |

Ground the fourth terminal, indexing the other three from zero.
For leaf lengths $a_i,b_i$ and central lengths $a_*,b_*$ put
$$
 \begin{aligned}
 A&=\operatorname{diag}(a_0,a_1,a_2)+a_3{\bf1}{\bf1}^{\mathsf T}
          +a_* l l^{\mathsf T},\qquad l=(1,1,0)^{\mathsf T},\\
 B&=\operatorname{diag}(b_0,b_1,b_2)+b_3{\bf1}{\bf1}^{\mathsf T}
          +b_* m m^{\mathsf T},\qquad m=(1,0,1)^{\mathsf T}.
 \end{aligned}
$$
These are the inverse grounded response matrices, by the currents
on each tree. Write $x=(1,-1,0)^{\mathsf T}$,
$y=(0,0,1)^{\mathsf T}$, $u=(1,0,-1)^{\mathsf T}$ and
$v=(0,1,0)^{\mathsf T}$. The defining linear constraints are
$x^{\mathsf T}Ay=0$ and $u^{\mathsf T}Bv=0$.
For example $a_3=A_{02}=A_{12}$, $a_*=A_{01}-A_{02}$,
$a_i=A_{ii}-A_{01}$ for $i=0,1$ and $a_2=A_{22}-A_{02}$.
For $B$ interchange labels 1 and 2.

The combined inverse response and a positive definite difference
are
$$
 H=(A^{-1}+B^{-1})^{-1},\qquad M=A-H,\qquad
 B=H+HM^{-1}H.
$$
Write $V$ for the product of the ten exterior lengths times the
internal Laplacian determinant. A single tree has cotree polynomial
one, so its corresponding factor times the tree sum of its response
equals one by elimination. The internal block for the union is
block diagonal. Thus
$$
       V=\det A\det B=\frac{(\det A)^2\det H}{\det M}.
 \tag{1}
$$
Dividing the full determinant by $V$ leaves a function only of
$H$ and the five lengths.

## A rank-one formula

Put $Z=[x,y,H^{-1}m]$ and $M'=Z^{\mathsf T}MZ$.
Use a symmetric positive definite two-by-two matrix $S$ and write
$K=S^{-1}$, with indices starting at zero. Let $U,W$ be the first
two entries of $Z^{\mathsf T}Hu,Z^{\mathsf T}Hv$ respectively.
The last entries vanish. Solve for $S_{01}$ from
$$
        U^{\mathsf T}SW=-u^{\mathsf T}Hv,\qquad
        \alpha=U_0 W_1+U_1 W_0 .
$$
Here $\alpha$ is the coefficient of $S_{01}$. Set
$c=-x^{\mathsf T}Hy-K_{01}$. With two further variables $q,b$
use
$$
  \boxed{\displaystyle
  M'=\begin{pmatrix}K&0\\0&0\end{pmatrix}
       +\frac cq\, d d^{\mathsf T},\quad
    d=(1,q,b/c)^{\mathsf T},\qquad
   \det M=\frac{b^2\det K}{cq(\det Z)^2}.}
 \tag{2}
$$
Indeed $K$ is the Schur complement of the last entry of $M'$.
Its inverse is the upper block of $(M')^{-1}$, giving the
constraint on $S$ by $u^{\mathsf T}Bv=0$. The other constraint
fixes the off-diagonal entry of the rank-one part to be $c$.
Conversely $b=M'_{12}$ and $q=b/M'_{02}$ recover the parameters.
Require $H,S$ positive definite, $b\ne0$, $cq>0$ and all ten
recovered lengths positive. These conditions describe the image
where the denominators are nonzero, by direct inversion.

Take the six independent entries of $H$, then $S_{00},S_{11},b,q$.
The absolute Jacobian for the ten lengths is
$$
 J=\left(\frac{\det A}{\det M}\right)^4
    \frac{|b|^3(\det K)^3}{|\det Z|^4 c^2 |q|^3 |\alpha|}.
 \tag{3}
$$
To see this use unrestricted symmetric $A,B$, retaining the
two linear constraints as extra coordinates. Their coefficients
and the ten lengths in the displayed inverse formulas give a
linear coordinate change of absolute determinant one. At fixed
$A$, variation of $H$ acts on $B$ by congruence with $BH^{-1}$,
giving determinant $(\det A/\det M)^4$ on symmetric matrices.
At fixed $H$ the congruence from $M'$ to $M$ contributes
$|\det Z|^{-4}$. These congruence powers follow for diagonal
matrices by multiplying the scales of the independent entries
and in general by orthogonal factors. Use first $c$ as a free
variable. The bottom entries $b/q,b,b^2/(cq)$ give absolute
determinant $|b|^3/(c^2|q|^3)$ in $b,q,c$, and inversion of
$S$ gives $(\det K)^3$. The absolute determinant from $c,S_{01}$
to the two linear constraints at fixed remaining data is
$|\alpha|$. Dividing by it proves (3).

## Three quadratic discriminants

Hold $H,S$ fixed and write
$$
       D=q\det A,\qquad E=q a_*,\qquad F=b^2 b_* .
$$
These are polynomials of total degree at most two in $q,b$.
For $qA$ this follows immediately from (2).
For $D$ use the determinant of a rank-one update of
$H+Z^{-\mathsf T}(K\oplus0)Z^{-1}$. For $B$ the inverse
in (2) has upper block $S$, last column above the diagonal
$-cS(1,q)^{\mathsf T}/b$, and last entry
$$
       \frac{cq+c^2(1,q)S(1,q)^{\mathsf T}}{b^2}.
$$
Thus $b^2B$ has the same degree bound.

In $qA$ the quadratic dependence on $b$ is in the central
direction $ll^{\mathsf T}$, since $Z^{-\mathsf T}(0,0,1)^{\mathsf T}$
is a multiple of $l$. Hence the first four leaf inequalities
are affine in $b$ after fixing $q$. In $b^2B$ the constant term
in $b$ is in direction $mm^{\mathsf T}$, since $HZ$ has last
column $m$. The second four leaf inequalities therefore become
affine after dividing by $b$ on each sign interval.
All remaining finite moving endpoints for $b$ are roots of
$E,F$. The sign constraint on $M'$ needs only $b\ne0$.

Up to factors independent of $q,b$, (1)–(3) give
$$
                  JV^{-15/2}=\text{factor}\,
                      \frac{b^{10}|q|^{9/2}}{|D|^{11}} .
$$
The [physical polynomial](poles.md) adds only Laurent powers
of $q,b$. Thus the $b$ integral is rational integration with
finite poles at zero and the roots of $D$. Its primitives require
only rational terms and single logarithms. Endpoint evaluation
uses the three discriminants in $b$ of $D,E,F$, denoted
$d(q),e(q),f(q)$. They have degree at most two in $q$ by total
degree. Including the outside root, each endpoint separately
uses at most
$$
              \sqrt q,\quad\sqrt{d(q)},\quad
                          \sqrt{e(q)}\ \text{or}\ \sqrt{f(q)}.
 \tag{4}
$$
Use a constant phase to obtain the positive root of $|q|$ on a
negative interval. Endpoints at infinity need only the leading
coefficients of the primitives, including logarithmic scales.

## Fix the shapes

Keep $H_{00}$ fixed by homogeneity and use
$$
   L=\frac{H_{02}-H_{12}}{H_{01}-H_{12}} .
$$
The physical adjacent shape is $L$ on 57 and $1-1/L$ on 65 by
[the terminal order](adjacent7.md#two-networks-with-two-centers-each).
For $d=d_0+d_1 q+d_2q^2$ and likewise $e,f$, put $\rho=d_0/d_1$
and $q=\rho t$. The absolute scale $|\rho|$ is included in the
measure. Use the following **six** coordinates, in order
$$
    L,\quad d_2\rho^2/d_0,\quad e_1\rho/e_0,\quad
       e_2\rho^2/e_0,\quad f_1\rho/f_0,\quad f_2\rho^2/f_0.
 \tag{5}
$$
Then $d(\rho t)/d_0$ has linear coefficient one and all three
normalized quadratics are fixed. Trade
$H_{01},H_{02},H_{11},H_{12},H_{22},S_{00}$ for (5) and
retain $s=S_{11}$ as the last integration variable. Use the
reciprocal absolute Jacobian of this trade.

This is a generically finite algebraic change. At the ten
positive lengths $(3,5,8,12,7,4,9,6,2,11)$ in table order the
[replay](paired8.py) verifies the nonzero six-by-six determinant
by exact first derivatives, along with all denominators, (3)
and the two grounded responses. In particular $H_{00}=21842/3031$,
$L=2370/1333$. Under common length scaling $H$ scales as a length,
$S$ as an inverse length and $b,q$ stay fixed, so this test
applies at $H_{00}=1$ as well. The radial contraction then drops
that differential with unit absolute factor.

For clarity, nonzero Jacobian gives an open set of image points
by local invertibility. Thus the seven coordinates (5) and $s$
are algebraically independent on the seven-dimensional chart.
Its finitely generated rational function field is algebraic,
hence finite over the field they generate. Solve the rational
equations retaining every real branch satisfying the original
inequalities, omitting zero denominators. Split the $s$ intervals
at branch points and at changes of the algebraic $t,b$ endpoints
and signs. Such splits are finite by elimination of the roots
and collisions of the polynomial factors, merging identical
branches. Critical loci in the original chart are negligible.

## The fixed curve and moving poles

With (5) fixed, the three radicals in (4) are now fixed functions
of $t$ up to factors algebraic in $s$. Each individual endpoint
field has degree at most eight over the $t$ sphere and at most
six branch points including infinity. The ramification indices
are two, so the genus is at most five. The differentials in
$t$ are meromorphic, possibly times one logarithm of an algebraic
function. Here is an explicit transport rule for that integral.

Expand a meromorphic multiplier in the products of the fixed
roots, rationalizing denominators in the finite extension.
Its differentials have the form $R(t)\,dt/Y(t)$ with $R$
rational and $Y^2=P(t)$ a square-free product up to squares,
of degree at most five. Coefficients can be algebraic functions
of $s$. Reduce by the [pole and polynomial descent](adjacent7.md#reducing-to-the-common-integrals)
using derivatives of $Y$ times rational functions. For positive
degree $n$ the remaining fixed forms are $t^j\,dt/Y$ for
$0\le j\le n-2$, with the list empty for $n=1$. The other forms
are normalized simple poles
$$
 \nu_p=\frac{Y(p)\,dt}{(t-p)Y(t)} .
$$
For the rational case use just simple poles after exact
differentiation. The motion of a normalized pole obeys
$$
 \partial_p\nu_p=d_t\!\left(-\frac{Y(t)}{(t-p)Y(p)}\right)
     +\frac{P(p)-P(t)+(P'(t)+P'(p))(t-p)/2}
       {(t-p)^2 Y(p)}\,\frac{dt}{Y(t)} .
$$
The numerator is divisible by $(t-p)^2$ with quotient of degree
at most $n-2$. This follows by Taylor expansion and also
covers constant $P$ with zero remainder.

A fixed form integrated between moving endpoints has algebraic
derivative in $s$. A normalized pole integral requires only those
fixed integrals and algebraic endpoints in its derivative. Thus
pure meromorphic integrals use at most two successive differentials
in $s$. For a logarithmic multiplier integrate exact terms by parts,
leaving pure meromorphic integrals. Differentiate the other terms
with respect to $s$. A differentiated logarithm is meromorphic on
the fixed curve. A fixed form times a logarithm thus needs at most
three successive differentials in $s$. A moving pole times a
logarithm needs at most four by the displayed identity, again
using integration by parts for its exact term. Initial values at
a regular point use at most a meromorphic differential times one
logarithm on the fixed curve.

## Remaining direction

The five-length factor varies with $s$ but has constant physical
shape. By [the fixed-shape transport](seven5.md#transport-in-the-second-exterior-direction)
its dependence uses at most three successive differentials.
Indeed the terminal response entries are algebraic along any
regular branch, which suffices for the chain rule and conic
integrals there. Taking products and integrating in $s$ gives
at most $4+3+1=8$ successive meromorphic differentials on a
finite algebraic cover. Exactly the six parameters (5) remain.

Use separate polynomial coefficients in the five lengths by the
[fixed-response interpolation argument](seven5.md#the-first-exterior-integral).
For apparent singularities of partial fractions and collisions
use the [common physical endpoint rule](tenth.md#last-transport-and-checks),
including endpoint velocities before taking constants. All
branches are continued along the original real intervals. Local
expansions on finite covers have only powers with bounded
principal part and polynomial log coefficients. The initial
absolute convergence and finite-dimensional interpolation
justify the stated combined limits almost everywhere in (5).

The [receipt](paired8.json) includes the ten-length Jacobian,
six-shape minor, normalized data and checks of pole motion.

~~~sh
python3 -B paired8.py | cmp - paired8.json
~~~
