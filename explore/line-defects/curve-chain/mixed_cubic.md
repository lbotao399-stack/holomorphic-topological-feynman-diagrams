# A three-loop pole from the complete bipartite graph

The [seven-edge replacement](mixed_all.md) leaves a
two-terminal piece in the graph. Here is a second way
to attain its sharp pole order. After identifying the
terminals and suppressing vertices of degree two the
new graph is $K_{3,3}$, which stays connected after
removing any two vertices.

Use the same convention in $\mathbb C^2\times\mathbb R$
with terminals numbered $0,1$, internal order $2,\ldots,8$
and oriented edges indexed from zero
$$
 (1,4),(0,7),(0,6),(2,8),(2,5),(2,6),
 (3,4),(3,5),(3,6),(7,5),(8,4).                              \tag{1}
$$
Use the holomorphic test $X_2^0 X_2^1 X_7^1 X_8^1$,
where superscripts denote the two coordinates.
The **relative** graph uses the unit parabola with curve
parameters $-h/2,h/2$. For the **common** graph change
vertex $1$ to an internal vertex, listed last, append
$(1,9)$ with $9$ the new terminal, multiply the test by
$X_1^1$, and use a tangent mark at $2$ on the straight
line. In each case place $k\ge0$ tangent derivatives
on the first oriented edge.

Both ordered answers are fixed by one strictly positive
period $\mathcal J$ given below. They equal
$$
       \frac{(k+3)!\,\mathcal J}{32\pi^{10} h^{k+4}},
       \qquad
       -\frac{(k+2)!\,\mathcal J}{48\pi^{10} h^{k+3}} .         \tag{2}
$$
In particular these give an exact ratio of signed
coefficients with no remaining period.

## A positive numerator from signed minors

Use the tree polynomials $U,U_0$ and effective resistance
$\mathcal R=U/U_0$ of the [general result](mixed_all.md).
For (1) write
$$
\begin{gathered}
 (a,b,c,d,e,f,g,h')=
 (t_1+t_9,t_2,t_3+t_{10},t_4,t_5,t_6,t_7,t_8),\\
 N=(a+b)de+aeg+bdh'+de(g+h') .
\end{gathered}
$$
Here $h'$ denotes a resistance, distinct from the curve
parameter. In the common case take the polynomials of
the extended graph. The tree polynomial $U_0$ is unchanged,
and $U$ increases by $t_{11}U_0$.

Before multiplying by $2^{-4}\pi^{-10} U^{-5/2}
\exp(-|h|^2/\mathcal R)$, the fixed-time coefficient is
$$
         (-1)^{1-p}\,\bar h^{3+p}
              \left(\frac{\bar h}{\mathcal R}\right)^k
                       \frac{c\,N\,U_0}{4 U^3} ,               \tag{3}
$$
with $p=1,0$ in that order. We first prove the relative
formula with $k=0$.

Write $C$ for a basis of the grounded cycle rows consisting
of the unit current $I^t$ and ordinary cycles $C_*$. The
current is from vertex 0 to vertex 1. This basis change from
a unit path and the same cycles has determinant one.
Write $\psi$ for the anticommuting auxiliary column variables.
Exactly one of the four tangent insertions differentiates
the tangent test factor. Indeed two cannot hit a linear
test, and four endpoint factors vanish by the
[real Wick cancellation](mixed_all.md#2-the-lost-endpoint-power).
All three normal factors hit the normal test factors,
and four real factors give two covariances.

To justify a small interpolation degree, set
$$
 P=C^t(CtC^t)^{-1}C,\qquad
 P_*=C_*^t(C_*tC_*^t)^{-1}C_* .
$$
Orthogonality of the current to the original cycles for
the resistance form gives $P=P_*+I I^t/\mathcal R$.
The three tangent endpoint factors already use three
of the four odd row sums of $C\,\operatorname{diag}(I_e\psi_e)$.
Consequently the rank-one term of $P$ cannot occur in a
real pair, since it would supply two more. With $P_*$
the real pair hitting the first real row requires another
of the same row sums. This exhausts all four. Thus in
each differentiated complex column $p_i-Pt p_i$ one
may also use $P_*$ in place of $P$, where $p_i$ is a
path from ground to the source. The difference would
supply yet another of these row sums. The argument is in
the exterior algebra before extracting coefficients.

The surviving expression has exactly three denominators
$\mathcal R$ from the tangent means. All other denominators
are powers of $U_0$, since $I$ itself uses only the
original tree polynomial. In the original grounded
incidence formula all denominators are powers of $U$
apart from the numerical $4$. The two integer polynomials
are coprime, also checked by the replay. Consequently the
coefficient with the factors $\bar h^4/(4U^3)$ removed
is a polynomial. It has degree seven by homogeneity.
Indeed the three endpoint currents with their denominators
have degree $-3$, the two real covariances $-2$, the
differentiated sources zero and $U^3$ has degree twelve.

Here are the exact steps of the [interpolation](mixed_cubic.py).
Split the eleven rows of edge labels into sets of sizes
$4,3,4$ for the tangent, normal and real insertions.
Use the complementary incidence determinant times
$(-1)^{55+\sum r}$ for the omitted zero-based rows $r$
as in [the two-loop computation](mixed_all.md#the-full-two-form-at-fixed-times).
For the first set sum over the four choices of the source
at vertex 2. For the second set sum over all six assignments
of sources $2,7,8$. For the last set use the three ordinary
Wick pairings with the factor four removed. There are
1,200 nonzero incidence minors out of 11,550 partitions.

Call the cleared polynomial $F$. Evaluate it on
$t=\mathbf1+\alpha$ for every nonnegative integer
$11$-tuple $\alpha$ of sum at most seven. For each
$\nu$ of sum seven recover
$$
        [t^\nu]F
         =\frac1{\nu!}\sum_{\alpha\le\nu}
        (-1)^{7-|\alpha|}\binom{\nu}{\alpha}
                           F(\mathbf1+\alpha) .
$$
This is the product of ordinary forward differences.
All other monomials of total degree seven have some
degree below the order of the corresponding difference.
The 31,824 evaluations give
$$
                       F=c N U_0 .
$$
Its 553 nonzero coefficients have counts
$242,219,42,42,7,1$ for values $1,2,3,4,6,8$.
At unit times the numerator is $1024$.

## The common case and extra derivatives

For the appended graph the new normal source can use
the reverse of the appended edge as its path from ground.
The same exhausted row-sum argument lets us use $P_*$.
Therefore this source has only that one nonzero entry,
equal to $-1$. This forces the real and tangent insertions
off that edge. The unit current on all original edges
is unchanged, as are the cycle terms and the normal
sources taken from vertex $0$. Thus, except for the
three denominators $\mathcal R$ now using the extended
resistance, the original calculation applies. For clarity,
the new edge inserts the negative normal basis vector
in the three-form, leaving the positive product of
tangent and real differentials at the old endpoint.
The old relative normal differential precedes them.
Arranging these three factors in coordinate order gives
the minus sign in (3).

Finally each extra tangent derivative has to take its
mean. Hitting the tangent test instead would again give
four ordinary tangent endpoint insertions. The first
edge has unit current $-1$ in both orientations of the
terminal prescription, giving exactly the factors in (3).


## The remaining period

Put $U_\sharp=U|_{t_0=0}$ in the relative graph.
View it and $U_0$ as functions of the eight lengths
$a,b,c,d,e,f,g,h'$ above. Both reduce to these variables
by the series rule for tree complements on the two
subdivided paths. Let $\Delta_7$ be their positive
simplex of sum one with measure $ds$ in any seven
independent coordinates. Then
$$
     \mathcal J=\int_{\Delta_7}
        \frac{a c^2 N}{U_0^4\sqrt{U_\sharp}}\,ds
               > \frac{16\cdot 6^4\sqrt{24}}{13!}.            \tag{4}
$$
The inequality follows since the two tree polynomials
are sums of distinct square-free monomials of respective
degrees three and four, so on the interior they are
strictly below $1/6$ and $1/24$. The integral of
$a c^2 N$ alone is $16/13!$ by simplex factorials.
Finiteness follows from [general convergence](mixed_all.md#1-wick-pairs-on-an-ordered-sector).

To obtain (4) take the common scale to be the sum of
these eight lengths. Splitting the two subdivided paths
adds a factor $a c$. The positive tail ratios are
unrestricted. After scale integration as in (3) of
the general proof, the factors besides $a c^2N$ and
the overall constants are
$$
 \begin{array}{ll}
  U_0^{-3}(U_\sharp+t_0U_0)^{-3/2} & (p=1),\\[2pt]
  U_0^{-2}(U_\sharp+(t_0+t_{11})U_0)^{-5/2} & (p=0).
 \end{array}
$$
Here the tail variables denote the ratios to the scale.
Integrating over the one or two tails leaves
$U_0^{-4}U_\sharp^{-1/2}$ times $2$ or $4/3$ respectively.
The constants are $(-1)^{1-p}(k+2+p)!/(64\pi^{10})$
and the pole orders $k+3+p$, proving (2).
This computes the sign, order and reduction of all these
coefficients to (4). No evaluation of $\mathcal J$ in
standard transcendental constants is assumed.

~~~sh
python3 -B mixed_cubic.py | cmp - mixed_cubic.json
~~~
