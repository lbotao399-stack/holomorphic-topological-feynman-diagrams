# All powers at the first length for a single fixed source

Use the $m$ tetrahedra of the [shared dipole product](glue.md)
with exactly the same rational source parameter $i$ in every branch.
Set $x=1+2i$. If $x\notin\{0,1,-1\}$, then **without changing
the source** the rational span at each exact length $d\ge m$ is
$$
             \operatorname{span}_{\mathbb Q}
              \{1,\zeta(3),\ldots,\zeta(3)^m\}.
$$
All shorter words vanish. In particular the single integer choice
$i=1$ works simultaneously for every block count. We prove the
lower inclusion for homogeneous polynomials in two formal variables
before evaluating them at $1,\zeta(3)$. No independence of the
powers as numbers is assumed.

## Reflection and the branch integrals

Write $Y^k$ for current component $k$. Use two linear combinations
of edge readings,
$$
 W^k=Y_{14}^k,\qquad
 Q^k=Y_{01}^k-Y_{02}^k-Y_{14}^k-\tfrac12\delta_{k2}.
$$
The constant is a linear combination of readings by the unit
divergence in direction one. The centered second direction
$\bar 2$ means subtracting $mx/2$ times direction one in the
union, or $x/2$ times in a separate graph.

In each branch of (2) of [the product rule](glue.md#currents),
let $\eta=-\chi^2-x/2$ be the centered terminal contribution,
$h=h_{14}$ and $A=h_{01}-h_{02}-h_{14}$. Put
$B=Z_{01}^2-Z_{02}^2-Z_{14}^2-1/2$.
Suppress the branch index except on the simplex fraction $u_j$.
With $S=\sum_j\eta_j$, the four readings are
$$
 W^1=u_j h,\quad W^{\bar 2}=Z_{14}^2+u_j h S,\quad
 Q^1=u_j A,\quad Q^{\bar 2}=B+u_j A S.                         \tag{1}
$$

Interchange terminals 0 and 3 on the **shape** of a single branch.
The signed shape measure changes sign. Indeed this interchanges
two edge pairs and reverses orientations, with positive edge
permutation sign. The unit through current reverses, contributing
$(-1)^3$ in its three determinant rows. The shorted solution
transforms by relabelling and the cycle orientation enters squared.
One may normalize a shape by the sum of branch resistances, invariant
under this permutation. The two shorted terminal contributions sum
to $-x$, so $\eta$ changes sign. The function $h$ is odd and
$Z_{14}^2$ even. Conservation gives
$$
 A=\tfrac12(h_{01}-h_{02}+h_{13}-h_{23}),\qquad
 B=\tfrac12(Z_{01}^2-Z_{02}^2+Z_{13}^2-Z_{23}^2).
$$
Thus $A$ is even and $B$ odd. An even shape integrand has zero
signed integral.

For a shape integral use angle brackets and record each value by
its two coefficients in the rational and $\zeta(3)$ channels.
Set $H=\langle h\rangle$, $J=\langle B\rangle$,
$D=\langle A\eta\rangle$. The exact rows are
$$
\begin{aligned}
 H&=\left(\frac{171x^2-136}{7560},-\frac{x^2-1}{70}\right),\\
 J&=\left(-\frac{x(263x^2-193)}{10080},\frac{x(x^2-1)}{70}\right),\\
 D&=x(x^2-1)\left(\frac{781}{30240},-\frac3{140}\right).
\end{aligned}
$$
Indeed the three separate-graph integrals of $W^1,Q^2,Q^1Y_{03}^2$
give $H/20,J/12+D/20,D/60$ by the simplex factors and reflection.
The [program](fixed.py) integrates all three by the
[tetrahedron recurrence](../../nonSP/verify/k4_periods/README.md)
at $i=-2,-1,0,1,2$. This suffices since the three second-direction
determinant rows and at most one such insertion give degree at most
four. See also the [angular check](../../../notes/reviews/2026-12-13-fixed-branch.md).
Taking two-row determinants gives
$$
 ([H,J],[H,D])=
       -\frac{x(x^2-1)}{60480}\,(3x^2-1,7x^2-1).                \tag{2}
$$

## Two choices per degree

Treat the three rows as linear forms in the two formal variables.
For $0\le k\le m$ take $k$ branches with $Q^{\bar 2}$ and
$m-k$ with $W^1$. For $1\le k<m$ also use a second choice,
replacing one of the former by $Q^1$ and one of the latter by
$W^{\bar 2}$. Write $N=4m+1$ and
$T_k(z)=\sum_{j=0}^k\binom Nj z^j$.

Suppose $j$ of the $Q$ readings contribute $B$. The other $k-j$
contribute $A$, so each needs at least one factor $\eta$ from $S$.
Exactly $k-j$ such factors are available, even in the second choice.
In that case $W^{\bar 2}$ must supply its $u h S$ term.
Thus there are $(k-j)!$ bijections, and each gives the product
$H^{m-k}J^jD^{k-j}$. The simplex factor is
$2^j6^{m-j}/(N-j)!$. In the first choice the multiplicity of
selecting the $B$ terms is $\binom kj$, and in the second it is
$\binom{k-1}j$. Hence the first polynomial is
$$
   (-1)^{\binom m2}\frac{2^m k!}{N!}
           3^{m-k} H^{m-k}
        \sum_{j=0}^k\binom Nj J^j (3D)^{k-j}.                 \tag{3}
$$
For the second multiply each summand by $(k-j)/k$.

Filter the homogeneous polynomials of degree $m$ by divisibility by
$H^{m-k}$. After removing this factor, evaluate at the pair
$(-H_2,H_1)$ of formal coordinates, so $J,D$ give $[H,J],[H,D]$.
Neither determinant vanishes under the rational hypothesis.
Up to nonzero factors the two tests are
$$
      T_k(z),\qquad kT_k(z)-zT'_k(z),\qquad
                z=\frac{3x^2-1}{21x^2-3}.
$$
They cannot both vanish because $z\ne0$ and
$$
  (1+z)T'_k(z)=N T_k(z)-(N-k)\binom Nk z^k .
$$
For example $m=2,x=1/2,k=1$ requires the second choice.
Degree zero uses only $H^m$. It remains to treat $k=m$.

## The last truncated binomial

A real root must be negative. If $T_m(z)=0$ then $q=-1/z$ is a
positive integer, by the monic reciprocal polynomial. Hence
$x^2=(q+3)/(3q+21)$. For $q\ge21$ divide the magnitude of the
first omitted term at $-1/q$ by the full value $(1-1/q)^N$.
The quotient is bounded by
$$
       \frac{2}{q-1}\left(\frac{16q^3}{(q-1)^4}\right)^m<1,
$$
using $\binom N{m+1}\le2^N$. The remaining terms alternate with
decreasing magnitudes. For $1\le q\le20$, reducing the displayed
fraction for $x^2$ and testing both integers for squares leaves only
$q=9$.

At nine the omitted tail has the sign of $(-1)^{m+1}$, excluding
even $m$. For odd $m$ its ratio to the full value lies between
$2R_m/3$ and $R_m$, since the next ratio is $3m/(9(m+2))<1/3$,
where
$$
            R_m=\binom{4m+1}{m+1}\frac{9^{3m}}{8^{4m+1}}.
$$
Here $R_7>3/2$, and $R_{m+1}>R_m$ for $m\ge7$.
After clearing the ratio the difference
$9^3\prod_{j=2}^5(4m+j)-8^4(m+2)\prod_{j=1}^3(3m+j)$
has strictly positive coefficients in $m-7$.
For $m=1,3,5$ the integers $9^m T_m(-1/9)$ are $4,92,144$.
This proves the last nonvanishing.

Consequently the $m+1$ levels in (3) and its replacements span the
full homogeneous polynomial space. Evaluate the two formal variables
at $1,\zeta(3)$ and pad by unit divergence. The upper inclusion
and the vanishing below $m$ follow from the shared dipole formula
and the transposition of vertices 1 and 2. This proves the theorem.

The [receipt](fixed.json) includes both one-branch calculations
and the integer tests, including the fallback choices at $q=9$
through 100 blocks.

~~~sh
python3 -B fixed.py | cmp - fixed.json
~~~
