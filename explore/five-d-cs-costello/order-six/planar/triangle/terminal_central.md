# The central terminal star

The [mixed placement](marked_four.md) on disk 47 has the mark
at vertex 6 inside the face 345 of an octahedron. Both complete
periods, with insertions $1$ and $S_2$ (sum of squared face areas),
are **strictly positive**. In fact one radial integration suffices
at every interior point of the remaining ten variables. The
following proof also bounds the negative variation of the bare
period by $(2/\pi-1/2)$ times its signed mass. The complete
magnitudes remain open.

## The diagonal extension at a mark without exterior spokes

In the order of [the determinant formula](marked_four.md#a-polynomial-for-each-mark)
the chords are
$$
 03,04,13,15,24,25,34,35,36,45,46,56
$$
with orientation $+1$. Use its $P=P_6$, $U$ and $D_6$.
Again $P$ is a degree-16 integer polynomial. To check the
irreducibility of $U$ here, identify all corners as one ground
vertex. The tree determinant is multiaffine with unit monomial
coefficients, so any factorization would partition the edges.
Homogeneity then requires every spanning tree to take the same
number of edges in each part. Any two edges on one circuit can
be exchanged by extending the circuit minus one edge to a tree.
The interior triangles, triangles through ground and parallel
pairs connect all edges by such exchanges. This proves primitive
irreducibility. The same rank-one pole argument as in the
determinant formula uses at most four singular differential
entries and one extra scalar pole. Changing section removes
the last chord denominator, and Gauss's lemma applies.

The six interior edges together have degree at most ten in $P$.
Scaling them by $L$ gives degree three in $U$. Inverting the
grounded matrix on constants and their complement shows the
inverse is bounded and differences across interior edges cost
$O(1/L)$. Of the five interior columns after section at most two
can be covered by a common covariance pair, hence at least four
powers are lost from the degree 14 of $U^5/t_{56}$.

Take a symmetric $M$ with four free diagonals and off-diagonals
$-h_{ij}$, and the matrix $B$ of exterior lengths. Set
$v=M^{-1}B\mathbf1$, $V=\operatorname{diag}(v)$,
$$
 \widehat P(M,B)=
 \frac{P(VB,(v_i v_j h_{ij})_{ij})}{\prod_i v_i^{w_i}},
 \qquad w=(7,7,7,5).
$$
By [harmonic covariance](marked_four.md#lifting-the-independent-diagonals)
the weights under $M\mapsto RMR$, $B\mapsto RBL$ are $w$
on the four interior scalings $R$ and $(2,2,2)$ on the exterior
scalings $L$. Indeed each unmarked interior has degree five,
the mark degree three, and each corner has two spokes.
No determinant denominator remains, since $16+10-\sum w_i=0$.

For the other possible denominators one needs primitivity of
the linear forms $(\operatorname{adj}(M)B\mathbf1)_i$ in $B$.
For $i=3,4,5$ the principal cofactor is irreducible by the
connected independent-diagonal criterion, and a different
cofactor in those three columns omits a further diagonal.
For $i=6$ the three coefficients are the entries of
$$
 \operatorname{adj}(M_{345})(h_{36},h_{46},h_{56})^{\mathsf T}
$$
where $M_{345}$ is the leading three-row block. These are
themselves primitive linear forms in the three displayed
edge variables by the same cofactor argument. Two are
nonassociate, for instance by dependence on different
diagonals in the coefficient of $h_{36}$. Thus in all cases
the possible factors are irreducible, and none is homogeneous
under independent scalings of the three exterior columns.
A reduced denominator must be homogeneous under those scalings
and all its factors likewise. This proves polynomiality and,
by primitivity, integrality.

## Exact coefficient test

The [interpolation](terminal_central.py) uses
$$
 B=\begin{pmatrix}a&b&0\\1&0&c\\0&1&1\\0&0&0\end{pmatrix},
 \qquad h_{36}=e,\quad h_{46}=f,\quad
 h_{34}=h_{35}=h_{45}=h_{56}=1.
$$
The degrees in the four diagonals are at most $3,3,3,2$,
in $e,f$ at most five each, and in $a,b,c$ at most two each.
The weights recover every omitted exponent. Use the exterior
weights first, then the marked weight to recover the exponent
of $h_{56}$, and finally the three invertible incidence
equations on the remaining triangle.

The [grid kernel](terminal_central.cpp) takes the diagonals
from $12$ through $15$ for the first three, $16$ through $18$
for the last, and consecutive positive integers starting at
one for the other five variables. It evaluates the determinant
formula by complementary minors in one null basis. The pivot
order $0,1,2,3,4,5,8,10,6,7,9$ on the first eleven columns
has negative sign, cancelling the leading minus in that formula.
The deleted row contributes $(-1)^3$. The kernel checks every
pivot and inverse used. The six primes of the determinant
calculation give identical centered coefficient arrays, with
2,961 nonzero entries.

For an integer bound, the diagonal dominance margin is at least
three. The inverse of $M$ is nonnegative with row sums at most
$1/3$, so $v_i\le2$, and the equations give
$v_i\ge2/15$ on the first three rows and $v_6\ge1/45$.
The inverse of $VMV$ has entries between zero and $45^2/3$.
Thus each incidence pairing and single entry in the bracket
of the determinant formula is bounded by $45^2$, using at most
two terms of each sign. The force minors are bounded by $2^8$
by row expansion into the two coordinate blocks and incidence
unimodularity (at most $\binom84$ terms, each bounded by one).
After dividing $U^5$ by the lift weights and last edge, the
remaining powers of $v$ are nonnegative and sum to twelve.
This bounds the absolute grid values by
$$
 \binom{11}{3} 2^8\cdot 5\cdot45^6\cdot18^{20}\cdot2^{12}.
$$
The script adds the candidate coefficient norm times $18^{16}$
and checks the sum is less than the product of primes. Hence
the integer grid values coincide, proving the interpolation
over the rationals. Four further physical samples compare the
original determinant with the recovered polynomial.

## Radial comparison

In the [deletion chart](root_scale.md#removing-the-marked-vertex)
write $N_0$ for the grounded matrix on the nine deleted lengths
$\bar t$, $\bar B$ for their exterior matrix with zero row at
the mark, $D_0=\det N_0$ and $G=N_0^{-1}$. Let $b$ now be
the positive column of three link weights. Expand
$$
 \widehat P\left(\begin{pmatrix}N_0&-b\\-b^{\mathsf T}&d\end{pmatrix},
                         \bar B\right)=d^2X+dY+T ,
 \qquad A=b^{\mathsf T}\operatorname{adj}(N_0)b .
$$
The marked weight makes $X,Y,T$ homogeneous of degrees $1,3,5$
in $b$. Exact integer expansion gives the following [counts](terminal_central.json).

| Polynomial | Terms | Least coefficient | Greatest coefficient |
|---|---:|---:|---:|
| $X$ | 15,573 | 1 | 66 |
| $D_0Y+2AX$ | 241,479 | −108 | 5,136 |
| $D_0Y+3AX$ | 221,100 | 1 | 6,648 |
| $D_0^2T+A(D_0Y+AX)$ | 1,485,654 | 1 | 56,835 |

Put $g=\sum b_i$, $\psi=\mathbf1+Gb$. At
$d=g+b^{\mathsf T}Gb$ the normalizing vector is $(\psi,1)$.
Then $U=gD_0\prod\psi_i^2$, $D_6=D_0\prod\psi_i^2$,
and the product of lengths is $\prod\bar t\prod b_i\prod\psi_i^5$.
The deletion chart preserves log volume. Thus the signed density
against projective log volume is
$$
 \frac{\prod\bar t\prod b_i}{2\pi^2 D_0^{15/2}g^{11/2}\prod\psi_i^3}
                   \widehat P .
$$
Write $b=g\theta$ with $\sum\theta_i=1$, $W_i=(G\theta)_i$,
$W=\sum W_i$, $u_i=W_i/W$ and $\beta=\theta^{\mathsf T}G\theta$.
Evaluate $X,Y,T$ below at $\theta$. The table gives
$$
 g^{-3}\widehat P
   =X+g(Y+2\beta X)+g^2(T+\beta Y+\beta^2 X)
   \ \ge\ (1-g\beta)X\ \ge\ (1-gW)X .
$$
All $W_i$ are strictly positive. Set $y=gW$. Up to a positive
factor independent of $y$, the radial measure is therefore
bounded below by
$$
 X H(y)\frac{(1-y)y^{-1/2}}{(1+y)^3}\,dy,\qquad
 H(y)=\left(\frac{1+y}{\prod_i(1+u_i y)}\right)^3 .
$$
Indeed $g^{3+3-11/2}d\log g=\sqrt{y/W}\,d\log y$.
Since $\sum_i u_i/(1+u_i y)\ge1/(1+y)$, $H$ decreases.
Replacing $H(y)$ by $H(1)$ gives a pointwise lower bound,
valid also after a nonnegative insertion.

Put $q(y)=(y-1)y^{-1/2}/(1+y)^3$ for $y\ge1$. The substitution
$y=\tan^2 t$ gives
$$
 \int_1^\infty q(y)\,dy=\tfrac12-\tfrac\pi8,\qquad
 \int_1^\infty y q(y)\,dy=\tfrac12+\tfrac\pi8 .
$$
Inversion on $(0,1)$ thus gives a lower bound of $\pi/4$
for the signed integral and an upper bound of $1/2-\pi/8$
for its negative part, both in units of $XH(1)$. This proves
the bare assertion. Since $1/9\le S_2\le1$, the inserted
integral divided by the bare one is at most
$1+(8/9)(2/\pi-1/2)$.

## A nine-face estimate

Each normalized face area is of the form
$$
 \Delta_F(y)=\frac{c_F+d_Fy}
 {\prod_{i\in F\cap\{3,4,5\}}(1+u_i y)},\qquad c_F,d_F\ge0.
$$
Indeed the mark is fixed at $Y_6=\sum\theta_iY_i^0$ in terms
of deleted positions. Each other interior position is
$(Y_i^0+u_i y Y_6)/(1+u_i y)$. All terms using $Y_6$ twice
in the barycentric determinant vanish, and positivity for all
$y>0$ gives the coefficient signs.

At $y>1$ let $a_F=\Delta_F(y)$, $b_F=\Delta_F(1/y)$, two
probability vectors of size nine. Then
$$
 a_F\ge R b_F,\qquad R=\left(\frac{1+1/(3y)}{1+y/3}\right)^3 .
$$
The numerator ratio is at least one. For the denominator use
all three factors, since each $(1+u_i/y)/(1+u_i y)$ is at
most one. The log of this ratio is convex as a function of
$u_i$, so Jensen gives the stated lower bound. With
$b_* =\max_F b_F$ one has
$$
 \sum a_F^2\le \max_F a_F\le1-R+R b_*,
 \qquad
 \sum b_F^2\ge \tfrac19+\tfrac98(b_*-\tfrac19)^2 .
$$
Completing the square gives
$$
 y\sum b_F^2-\sum a_F^2
 \ge y/9-1+8R/9-2R^2/(9y)\ge y/9-1+2R/3 .
$$
On $[1,4]$ use $R\ge y^{-2}$ by
$(3y+1)^3-y(3+y)^3=-(y-1)(y+1)(y^2-18y+1)$.
After the same inversion the inserted integral in units
of $XH(1)$ is bounded below by
$$
 \int_1^\infty q(y)(y/9-1)\,dy+
 \int_1^4 \frac{2q(y)}{3y^2}\,dy
 =\frac{10\pi-32}{72}+\frac{1211}{450}
       -\frac{25}{3}\arctan(1/3)>\frac{149}{145800}>0 .
$$
For the second integral put $y=t^2$. A primitive is
$$
 \frac{-75t^6-125t^4-40t^2+4}{9t^3(1+t^2)^2}
          -\frac{25}3\arctan t .
$$
The final strict inequality uses $\pi>157/50$ and
$\arctan(1/3)<1/3-1/81+1/1215$.
Absolute convergence follows from the original marked integral,
so integration in the remaining variables preserves both strict
signs.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B terminal_central.py | cmp - terminal_central.json
~~~
