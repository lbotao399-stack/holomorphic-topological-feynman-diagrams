# Independent check of the eleven parallel closures on core 63

The [replay](2026-12-13-parallel-links.py) obtains the graphs directly
from the original census and compares with the
[parallel calculation](../../explore/five-d-cs-costello/order-six/links/parallel.json).
It checks every signed polynomial, all 264 assignments and both versions
of the rank sum, before and after the divisor 64. The
[receipt](2026-12-13-parallel-links.json) records the exact results.
These eleven graphs give a strictly negative combined coefficient in
this convention. Other cores can still change the sixth-order answer.

## Orientation and local determinants

The census selects 4313 through 4323. The two local tetrahedron label
orders are $(3,4,2,8)$ and $(5,6,1,7)$, each with its last edge removed.
On either side use edges $01,02,03,12,13$ in these local labels, followed
by the leads from global vertices $0,9$ to the local vertices $3,2$.
Call the lead lengths $e,f$. The two internal cycle rows and a path
between the terminals are
$$
 (1,-1,0,1,0),\qquad (-1,0,1,0,-1),\qquad (0,1,-1,0,0).
$$
With the first two rows forming the matrix $C$ and the five lengths
forming the diagonal matrix $T$, write $G=CTC^{\mathsf T}$ and
$B=\det G$. For a path vector $z$ its cleared voltage-free flow is
$$
 Bz-C^{\mathsf T}\operatorname{adj}(G)CTz.
$$
Here the adjugate is the transpose of the cofactor matrix.
Apply this to the through path to obtain the numerator of the
unit through-flow. Its length pairing with the path gives $F$,
and $H=F+B(e+f)$. For each marked edge add its downstream
fraction on the edge and a path from the edge head to local vertex
$2$. On edge $03$ this path goes via $0$. Two marks on one path
retain the directed order and the two distinct downstream fractions.

The script computes the local forms $Q,L$ by six-row determinants,
omitting the last length coordinate. The four holomorphic rows come
from the cleared currents, with the two fraction columns carrying
the actual injections. The last two rows are either the two cycle
rows multiplied entrywise by the cleared through-flow, or the
three pairs of metric differentials weighted by the entries of the
adjugate. Exact polynomial division removes the omitted length and
$B^2$. This gives a second local computation with a different cycle
basis, through path and facet.

On changing back to the census orientation the relative sign is
the parity of the source permutation times $(-1)$ per reversed
**segment**. The number of reversed unsubdivided paths is even.
The minus cases are 4314, 4317 and 4320. The
[full incidence calculation](2026-12-13-towers.py) fixes the global
sign directly and checks all local contractions including the mixed
term, with three nonzero rational charts per graph. All 33 signed
values and all 33 metric determinants agree.

## A single simplex for the two sides

Take the common edge $09$ to have length one by scale invariance.
Subscripts $1,2$ label the two sides. The metric determinant is
$$
 U=H_1 H_2(1+a_1+a_2),\qquad
 a_i=B_i/H_i,\qquad b_i=\frac{a_i}{1+a_1+a_2}.
$$
At each side let $x_i$ be its first source and $P_i$ the negative
of its pair sum. Let $\Delta_i=[x_i,P_i]$, where brackets denote
the two-dimensional determinant. In the frame $(x_i,P_i)$ write
the voltage pair in the local determinant calculation as $(V_i,W_i)$.
Use the three scale-invariant variables
$$
 n_i=-V_i/H_i,\quad w_i=(f_i B_i-W_i)/H_i,\quad q_i=Q_i/H_i
$$
with $Q_i$ evaluated at local frame sources $(1,0),(-1,-1)$.
The physical vector with coordinates $(n_i,w_i)$ is $z_i$.
The current entering the local form is
$Y_i=z_i-b_i(z_1+z_2)$. Thus $L_i$ is evaluated at the two
coordinates $[Y_i,P_i]/\Delta_i,[x_i,Y_i]/\Delta_i$.
For $j\ne i$ form the polynomial
$$
 D_i=\Delta_i\left(n_i\Delta_i^2L_i+
 q_i\Delta_i\big((1-b_i)\Delta_i n_i-2b_i\Delta_j n_j\big)\right).
$$
The scalar contraction after removing $H_1H_2$ is
$$
 D_1D_2+6b_1b_2(\Delta_1\Delta_2)^3 n_1 n_2 q_1 q_2 .
$$
In evaluating $\Delta_i^2 L_i$ the code homogenizes each monomial
directly, so the expression extends to $\Delta_i=0$.
The two free normalized source variables remain formal throughout.

To integrate this expression consider each nine-length side at
scale $H_i/B_i$. After the factor $H_1H_2$ above, the remaining
side weight is $B_i^{-1}H_i^{-5/2}$. Including nine differentials,
its scale degree is $9-2-15/2=-1/2$. This extracts
$a_i^{1/2}d\log a_i$ against the scale-free side density
$B_i^{-3/2}H_i^{-2}$. The common factor
$(1+a_1+a_2)^{-7/2}$ now gives a single Dirichlet integral in
$b_1,b_2,1-b_1-b_2$ with indices $1/2,1/2,5/2$.
The moment of $b_1^p b_2^q$ including the external $1/8$ is
$$
 \frac{\pi}{20}
 \frac{\prod_{j=0}^{p-1}(j+1/2)\prod_{j=0}^{q-1}(j+1/2)}
 {\prod_{j=0}^{p+q-1}(j+7/2)} .
$$

On either side set $x=F/H$ and $y=fB/H$.
Then $x,y>0$, $x+y<1$ and
$H^{-2}de\,df=B^{-2}dx\,dy/x$ with positive Jacobian.
For $n^a w^b q^c$ the script checks $a+c\ge1$.
Selecting $j$ of the $b$ factors from the lead term $y$ gives
$r=a+b+c-j>0$, coefficient
$\binom bj j!(r-1)!/(a+b+c+1)!$, and residual weight
$$
 B^{-7/2}F^{-r}(-V)^a(-W)^{b-j}Q^c .
$$
Complete the missing edge with index $7/2$ and pole $r+7/2$,
dividing out $\mathrm B(7/2,r)$ from its beta integral.
The [position-space evaluator](../../explore/circuit-general/cores/odd_three_point.py)
checks strict convergence and computes 1,331 distinct tetrahedra.
For downstream fractions $z,w$ on one path the integral of
$z^j w^k$ on $0<w<z<1$ is
$((k+1)^{-1}-(j+k+2)^{-1})/(j+1)$. Separate paths give independent
unit intervals. The path Jacobians add one power per mark.
All 97 nonzero source monomials match in the three channels
$\pi^3,\pi^5,\pi^7$.

## Trace and sign checks

The replay computes the defining traces directly from the original
edges and the four marked labels. At each cubic vertex it uses the two
cyclic orderings with opposite signs. It first joins the traces along
a spanning tree. Closing any of the six remaining pairs either joins
two traces or splits a single trace. An empty trace gives the rank $N$.
For four consecutive matrix units only a single nonempty trace in cyclic
order survives. This calculation covers $11\cdot2^{14}=180{,}224$
commutator choices. Graph automorphisms are recounted separately.
The normalized result after division by 64 is in the receipt.

For an exact sign test write the four normalized real coefficients
as $c_0,c_2,c_4,c_6$ in ascending powers of $N$, after cancelling
the common $\pi^3$. Consecutive alternating partial sums in
$\pi=16\arctan(1/5)-4\arctan(1/239)$ give outward rational bounds
on every coefficient. The bounds certify
$$
 c_0,c_2,c_6<0<c_4,\qquad c_4^2<4c_2 c_6.
$$
Thus $c_2+c_4N^2+c_6N^4<0$ at all real $N$, and so is the full
$c_0+N^2(c_2+c_4N^2+c_6N^4)$.

~~~sh
python -B notes/reviews/2026-12-13-parallel-links.py | diff -u notes/reviews/2026-12-13-parallel-links.json -
~~~
