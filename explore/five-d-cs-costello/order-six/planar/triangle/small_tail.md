# Exact signed Hermite tails through three active vertices

For the [signed static mean](hermite.md#formula), keep the terms
with $\max q_{ij}\ge X$ including their signs and average the
positions. We evaluate the [limit](leading_tail.md) after
multiplication by $X^{5/2}$. All numbers in the table have the
common factor $(2/\pi)^{3/2}$ removed. The columns distinguish
[active sizes](split_boundary.md#averaging-the-insertions) after
the large-edge contraction.

| Order | One active vertex | Three active vertices | Sum of these columns |
|---|---:|---:|---:|
| $2$ | $-4/25$ | $0$ | $-4/25$ |
| $4$ | $72/875$ | $-35288/826875+1027\pi^2/89600$ | $32752/826875+1027\pi^2/89600$ |
| $6$ | $-777652/496125+130727\pi^2/846720$ | $3150944809/74493168750-21583\pi^2/2304000$ | $-113613502991/74493168750+49118099\pi^2/338688000$ |

In particular the four-point signed error has a **strictly
positive** leading coefficient. This gives the sharp exponent
$5/2$ even after the cancellations. At six points the displayed
part is strictly negative by $\pi<22/7$. The five-active-vertex
integral remains and the sign of the total is open. These statements
are about the truncation error of the mean. For a truncation of
$A_h$ divide by $2^h h!$.

## One active vertex at all orders

Write $y_0,y_1,y_2$ for the barycentric coordinates of the
merged root. Its three incident shares equal these coordinates,
and its face fractions are the same triple. The star sign is
$-1$. The twice-area in the [finite Pfaffian](tail_pfaffian.md)
is $2\Delta y_0 y_1 y_2$ for exterior area $\Delta$, by taking
the determinant of the first two increments. The empty matrix
contributes 24 times this twice-area. For exponents
$r_0+r_1+r_2=h-2$ the uniform average of $\prod y_i^{1+r_i}$
is $2\prod(1+r_i)!/(h+3)!$. Thus, after removing the common
factor and summing all pairs, the answer from this size is
$$
 -\binom h2\frac{96}{5}\frac{(h-2)!\,2^{h-2}}{(h+3)!}
 [z^{h-2}]\left(\sum_{j\ge0}(2j+1)!\,A_{2j}z^{2j}\right)^3 .
                                                               \tag{1}
$$
Through order six the coefficients extracted here are
$1,18A_2,360A_4+108A_2^2$. We use $A_2=-1/40$ and
$4A_4=T_4(1)+A_2T_2(S_2)$ with the [finite evaluations](low.md).

## Three active vertices in length variables

Use the unit coordinate triangle and interior labels $3,4,5$
with root $3$. For arbitrary positive lengths, let $U$ be the
full grounded determinant and $D=\det M$ the minor on $4,5$.
Use $p=(t_{34},t_{35})^{\mathsf T}$ and $T$ the root total.
A missing edge gives zero. Use the same counterclockwise twice-area
$a$ as in the finite Pfaffian, now formed with **lengths** instead
of shares. Define
$$
 \begin{aligned}
 \mathcal K&=(dM\,\operatorname{adj}(M)\wedge dM)_{12},\\
 R&=D\,dp-dM\,\operatorname{adj}(M)p,\qquad
 B=2a\,dp-p\,da .
 \end{aligned}
$$
The differential $da$ holds positions fixed. The two-form to
integrate before the disk sign, position average and insertions is
$$
 \frac{\sqrt D}{U^3}
 \left(6aU\mathcal K+24aR_1\wedge R_2+
               2D(B_1\wedge R_2+R_1\wedge B_2)\right).        \tag{2}
$$
Indeed normalizing the lengths by $T$ changes the Schur complement
to $U/(DT)$ and the inverse square root to $T/\sqrt D$.
The area becomes $a/T^2$. The three differential entries
$K_{12},U_i,V_i$ of the [Pfaffian formula](tail_pfaffian.md#formula)
become $\mathcal K/(4DT),R_i/(2DT),B_i/(4T^3)$, respectively.
Terms with $dT$ cancel in each by the inverse identity or the
product rule. Substitution gives (2).

Wedge (2) with $dY^1_3\wedge dY^1_4\wedge dY^1_5\wedge
dY^2_3\wedge dY^2_4\wedge dY^2_5$. This is the prescribed
[fiber orientation](chambers.md#the-oriented-fibers). At positive
lengths the position map solves the mean equations. In each
coordinate the three position differentials are obtained by
applying the inverse grounded matrix to the three rows
$$
 \sum_{j}(Y_j-Y_i)\,dt_{ij},\qquad i=3,4,5 .
$$
Hence the two blocks contribute $U^{-2}$ times their row wedges.
Fix the last length, in lexicographic edge order. The radial
vector first gives a positive factor of that last length, which
we divide out. We obtain a projective integral with integrand
$$
                    \sqrt D\,P(t)/U^k,\qquad \deg P=3k-10.     \tag{3}
$$
In the computation use Cramer's rule for $UY_i$. Every triangle
area times $U$ is polynomial, checked by exact division.
Differentiate $a$ only in its length factors before substituting
these areas. The six rows cost at most six further powers of $U$.
This starts (3) at $k=12$ including the two powers from the block
determinants. Cancel common factors exactly. For the weight
$S_2=\sum_f\Delta_f^2$ multiply the resulting $P$ by
$\sum_f(U\Delta_f)^2$ and increase $k$ by two.

There are $13\cdot 6=78$ labelled disks. Group by the six
corner permutations and the two orders of the nonroot labels.
A corner permutation changes the position volume by the cube
of its sign and preserves the polygon area, since a reflection
also reverses the order. Interchanging nonroots changes the sign
of (2). In all 12 transformations per representative the program
checks that the disk sign and edge-order permutation cancel
these two orientation factors. Of the nine orbits, four give
the zero polynomial. In the other five the counts are as follows,
using exterior valencies in the order $3,4,5$ for the representatives
of the [receipt](small_tail.json). The grouped counts are after
the simplex integrations below.

| Exterior valencies | Labelled disks | Bare $k$ | Bare monomials | Grouped | $S_2$ monomials | Grouped |
|---|---:|---:|---:|---:|---:|---:|
| $2,3,1$ | 12 | 8 | 219 | 119 | 12,611 | 1,659 |
| $2,2,2$ | 6 | 8 | 4,549 | 813 | 130,005 | 5,211 |
| $2,2,3$ | 6 | 7 | 1 | 1 | 213 | 31 |
| $2,3,2$ | 6 | 8 | 164 | 24 | 8,162 | 202 |
| $1,3,2$ | 12 | 7 | 5 | 4 | 759 | 220 |

## Evaluation with the root fixed

For a monomial $v\prod t_e^{m_e}$ in (3) identify the three
exterior corners as a single ground vertex. Both determinants
depend only on the sums of parallel lengths. Integrating within
each such simplex gives a power $\alpha-1$ where $\alpha$ is
the sum of $m_e+1$ over that bundle, with multiplier
$\prod m_e!/\Gamma(\alpha)$. This convention also covers
a single edge. Omit missing edges throughout. The sum of
the resulting powers $\alpha$ is $3k-1$.

Now put $q=k-1/2$, fix ground at zero and root at a unit vector
in dimension $2q$, and write $x,y$ for the two other positions.
With $r_e$ the distance at each edge the integral equals
$$
 \frac{v\prod_e m_e!}{\Gamma(k)}
 \int_{\mathbb R^{2q}\times\mathbb R^{2q}}
   \prod_e r_e^{-2\alpha_e}
     \frac{d^{2q}x\,d^{2q}y}{\pi^{2q}} .                       \tag{4}
$$
To see this, use the Gaussian parameter integral for each
distance. At common length scale $\lambda$, the two position
integrals give
$\lambda^{-2q}D^{-q}\exp(-\lambda U/D)$, by grounding
both fixed points and taking the Schur complement at the root.
The remaining scale integral has shape $3k-1-2q=k$.
Thus it contributes $\Gamma(k)D^k/U^k$, leaving precisely the
square root of $D$ in (3).

Let $a,b$ be the two fixed-point powers at $x$, $d,e$ those
at $y$ in the same order, and $c$ the mutual power, with zero
on a missing edge. For every retained group the program checks
$$
 \begin{gathered}
 \max(a,b,c,d,e)<q,\quad
 \max(a+c+d,b+c+e)<2q,\\
 \min(a+b+c,d+e+c)>q,\qquad a+b+c+d+e>2q .
 \end{gathered}
$$
The first line gives local integrability, by radial scaling of
the two vectors near either fixed point and then the three
disjoint coincidence loci on the unit sphere. The second line
is the same test at infinity after inverting both variables in
the unit sphere. The two powers at zero then become
$2q-a-b-c$ and $2q-d-e-c$. Parallel-length integration and exact
grouping can first be done on compact regions of the open
simplex of bundle totals. These tests then justify the separate
uncut integrals.

Apply the [three-point or two-point formula](periods.md#two-independent-vertices)
at $x$, including the three incident gamma factors. For powers
$(a,b,c)$ the result is $\pi^{3/2}$ times the Laurent polynomial
returned by the same panel calculation. For the remaining variable
$y$ use the [terminal moments](../../../../circuit-general/cores/odd_three_point.py).
Relative to the function evaluating the terminal measure, which
divides by $\Gamma(q)$, the multiplier from the first integral
and (4) is
$$
              \pi\,\frac{\Gamma(q)/\sqrt\pi}{\Gamma(k)} .
$$
Here the terminal function retains only the rational part of
the angular normalization. In full the angular factor and
scale division are $1/(\sqrt\pi\Gamma(q-1/2)\Gamma(k))$
before multiplication by $\pi^{3/2}$. Divide out the incident
gamma factors already supplied by the panel. The result lies in
$\pi\mathbb Q+\pi^3\mathbb Q$. For every disk and both weights
the program repeats the integral with $y$ first.

Summing with signs, label counts and the uniform position
density $2^3$, the two integrals of (2) are
$$
 \begin{aligned}
 1:\quad &\frac{4411}{496125}\pi-\frac{1027}{430080}\pi^3,\\
 S_2:\quad &\frac{3150944809}{1072701630000}\pi
                          -\frac{21583}{33177600}\pi^3 .
 \end{aligned}
$$
Use the first at four points, the second multiplied by $48A_2$
at six by the insertion formula. In both cases the remaining
factor after removing $(2/\pi)^{3/2}$ is
$-\binom h2\,4/(5\pi)$ by the [contracted normalization](split_tail.md#the-contracted-integral)
at active size three with $\Delta=1/2$. This yields the table.

## Checks

The [program](small_tail.py) also compares each bare polynomial,
including the four zeros, against the [fixed-position evaluation](tail_pfaffian.py)
at a rational point. It takes the radial direction, the two
independent tangent directions of that evaluation, and six
coordinate directions completing a basis. It solves the mean
equations in the last six directions and compares the resulting
signed determinants. The receipt stores the two rational
coefficients in the indicated order for each pair and hashes
the grouped Gaussian numerators.

~~~sh
python3 -B small_tail.py | cmp - small_tail.json
~~~
