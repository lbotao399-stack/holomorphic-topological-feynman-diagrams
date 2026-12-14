# Individual values in all three intermediate sectors

The [nine-form calculation](theta.md) determines individual seven-,
five- and three-form amplitudes on the following families, with no
additional integrals. On each of the three families the unrooted
two-loop and mixed curvature terms are **linearly independent**.
This distinguishes the strict cochains even after calibration. It
does not assert independence of their cohomology classes.

Keep the [four planar and six transverse momenta](README.md#six-transverse-waves-and-four-planar-labels)
including any transverse balancing shifts on the planar labels.
Use the argument order of planar labels $0,1,2,3$, then transverse
labels $1,\ldots,6$. For $0\le k\le3$ choose any transverse subset
$S=\{s_1<\cdots<s_k\}$. The ten arguments are as follows.

* Planar labels $0$ through $k$ carry vectors
  $u_j=(p_{jy},-p_{jx},0,0,0)$. Each remaining planar label
  carries a form with transverse potential $\alpha_j$.
* For each transverse label $i$ write $q_i\wedge c_i=\iota_{v_i}\omega$.
  The selected labels in $S$ carry the vectors $v_i$, and the
  other transverse labels carry the forms $q_i\wedge c_i$.

These tests are transverse to their momenta. They contain $9-2k$
forms. Replace the determinant $W$ of the nine-form answer by
$$
 W_S=\det_\omega(q_{s_1},\ldots,q_{s_k},
                           \alpha_{k+1},\ldots,\alpha_3).
$$
Compute $U,V$ from **all six** matrices $v_i\otimes q_i$ as before,
including those now used as vectors. For $g\ne0$ the full graph and
mixed curvature terms, in that order, are
$$
 (-1)^{k(k+1)/2} W_S R
 \left(
 -\frac{323g^{5-k}\hbar^2}{1366386278400\,\pi^{10}}V,
 \quad -\frac{3g^{4-k}\lambda^3}{80}U
 \right).                                                 \tag{1}
$$

## A transfer by minors

Take any tensor obeying the [constant two-form equations](../endpoint.md#operators).
Write $C(S)$ for its value on the above arguments. Complete the
three transverse potentials on planar labels $1,2,3$ to a basis
$\alpha_1,\alpha_2,\alpha_3$ by choosing the unused ones. The case
of dependent remaining potentials follows by multilinearity.
Let $b_j$ be the dual basis in the transverse space and set
$f_j=\iota_{b_j}\omega$.

At $k\ge1$, evaluate the equation for $f_k$ on the test list for
$C(S)$ with the vector at planar label $k$ replaced by the form
with potential $\alpha_k$. On a form test $p\wedge\alpha$ this
operator gives the vector $g(f_k\wedge p\wedge\alpha)^\sharp$.
Only planar label $k$ contributes, with value $g u_k$, since
$f_k\wedge\alpha_j=\delta_{kj}\omega$ and four transverse covectors
wedge to zero. On a vector test $u$ it gives the potential
$-\iota_u f_k$. This kills all the planar vectors. At transverse
label $s\in S$ the resulting form is
$$
 q_s\wedge(-\iota_{v_s}\iota_{b_k}\omega)
 =q_s\wedge\iota_{b_k}(q_s\wedge c_s)
 =q_s(b_k)\,q_s\wedge c_s.
$$
The preceding odd arguments number $k$ for planar label $k$ and
$k+t-1$ for transverse label $s_t$. Thus
$$
 0=(-1)^k g C(S)
       +\sum_{t=1}^k (-1)^{k+t-1}q_{s_t}(b_k)
                          C(S\setminus\{s_t\}).
$$
Cofactor expansion along column $k$ gives
$$
 g^k C(S)=(-1)^{k(k+1)/2}
     \det\left(q_{s_t}(b_j)\right)_{1\le t,j\le k} C(\varnothing).
                                                               \tag{2}
$$
Multiplying this determinant by $W$ gives $W_S$. Substitution of
the two known values for $C(\varnothing)$ proves (1).
The [pointwise equations](../pointwise.md) also prove (2) separately
for each graph and position assignment at fixed currents, with
the odd letters always put in the stated external order. No
factorial from identical labels enters the formula.

## Two separating inputs for each count

Take $p_0=(1,0)$, $p_1=(0,1)$, $p_2=(2,3)$ and $p_3=(-3,-4)$
before the transverse correction at label 3. Use $\alpha_1,\alpha_2,
\alpha_3=e^2,e^3,e^4$ in order, so $R=2880$.
For the first test take the six transverse pairs $(q_i,c_i)$ in order
$$
 (e^2,e^4),\ (e^3,e^4),\ (e^2+e^4,e^4),\
 (e^2,e^4),\ (e^3,e^4),\ (e^3,e^4).
$$
The extra $e^4$ in $q_3$ makes the first three momenta independent.
The matrices still have image in the first two transverse directions.
Their weighted sum has zero third trace and second trace
$-2(s_1+s_3+s_4)(s_2+s_5+s_6)$, giving $(U,V)=(-288,0)$.
For the second test take
$$
 (e^2,e^3),\ (e^3,e^4),\ (e^4,e^2)
$$
twice in that order, giving $(U,V)=(0,72)$.
For $S=\{1,\ldots,k\}$ both tests have $W_S=1$ at every $k$.
The first kills the graph term and the second kills the mixed term.
The two surviving entries are

| Forms | Mixed on the first, divided by $\lambda^3$ | Graph on the second, multiplied by $\pi^{10}/\hbar^2$ |
|---:|---:|---:|
| 9 | $31104g^4$ | $-323g^5/6589440$ |
| 7 | $-31104g^3$ | $323g^4/6589440$ |
| 5 | $-31104g^2$ | $323g^3/6589440$ |
| 3 | $31104g$ | $-323g^2/6589440$ |

These evaluations are on wave lists, without a cycle condition.
Equation (2) uses the Ward equations of the two tensors. It makes
no such assertion for the differential of a general primitive.
In particular the [boundaries on nine forms](README.md#explicit-primitives-at-the-two-loop-weight)
cannot be transferred by (2) without checking those additional
equations.

## Replay

The [exact check](minors.py) uses $g=-7/3$, the full
five-dimensional transformations, and both the original balancing
shift and a second shift distributed over all four planar positions.
It computes the two trace polarizations from the 720 orders. In
each test and shift it compares 41 Ward recursions with direct
three-by-three determinants. The [results](minors.json) suppress
the powers of $g$ and the same overall normalization factors as in
the table.

~~~sh
python3 -B minors.py | cmp - minors.json
~~~

The [direct Pfaffian check](../../../../../../notes/reviews/2026-12-13-minors.md)
tests all 41 subsets on all five shapes for each of three choices of
momentum data. The [one-form comparison](one.md) completes the five
separate strict independence statements.
