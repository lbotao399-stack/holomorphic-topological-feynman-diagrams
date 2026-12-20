# Independent two-wall calculation

AI review by mixed_review. The lead proposed this graph, its two sign strings and an all-unit value. The calculation below starts with the ordered position-space forms of [§4](../../foundations/text/sections/s04_representation.tex). Both scripts use Python 3.10 or later and python-flint 0.9.0. Run them in this directory in order and compare with [replay.log](replay.log).

~~~sh
python3 -B corners.py
python3 -B orientation.py
~~~

## Data, fields and projection

Number the oriented edges $0,\ldots,10$ in the order

$$
(0,5),(5,1),(5,7),(6,8),(8,7),(6,9),(9,7),(1,6),(2,8),(3,9),(4,5).
$$

Coordinate 1 is full. Coordinates 0 and 2 run on the half-line. Vertex 0 is fixed at the origin in all three coordinates and vertices $1,2,3,4$ are additionally fixed at zero in coordinate 2. The fixed differentials and source momenta vanish. The projected wall signs in edge order are

~~~text
0  -++++--++++
2  -+--+-+----
~~~

For a field on a wall, $+$ denotes a surviving letter. An edge with image sign $\eta_e$ has endpoint signs $-\eta_e$ at its source and $\eta_e$ at its target. This follows by pulling back the direct and image one-forms when one end and its differential vanish. The products of these endpoint signs at vertices $0,\ldots,9$ are

~~~text
0  +---------
2  +++++-----
~~~

Every integrated projected source is one. At a fixed vertex each incident end must separately survive. This holds for both strings. A free abelian Chern–Simons realization uses one hyperbolic pair per edge with pairing one between its two basis letters and zero otherwise. At either wall the surviving letters span an isotropic subspace of half dimension. The two diagonal reflections commute. At each vertex insert the ordered product of its incident letters. These give the indicated ordered Wick contraction. The 22 degree-one entries and 23 descent directions have total degree $-1$ before the heat insertion. Vertex 5 has four incident legs. This construction supplies graded insertions, with no claim about an interacting cubic action or a summed anomaly.

A reflection of an integrated variable changes the top coefficient by $-\chi_v$, where $\chi_v$ is its endpoint product. For a fixed variable the sign is $\chi_v$. This follows by simultaneously switching the incident image choices, multiplying the outgoing rows by $-1$ and reversing the integrated coordinate column if present. Thus every vertex switch preserves the weighted coefficient here. Unfolding costs $2^{-9}$ and $2^{-5}$ on the two walls. The edges other than 4 and 6 form a spanning tree. With vertex 0 unswitched, the $2^9$ vertex switches set all tree signs positive uniquely, leaving the two chord signs free. Each wall therefore has four representatives. Their combined multiplicity is

$$
2^{-9-5}\cdot 2^9\cdot 2^9=16.
$$

## Absolute convergence

For a direction let $B$ have rows $u_{e(0)}-\sigma_e u_{e(1)}$ with fixed columns deleted. There are $9,9,5$ columns, hence $2,2,6$ time slots. Define $m_\alpha(S)$ as the row nullity on edges $S$ in direction $\alpha$. The all-positive signature minimizes rank. Indeed each connected ungrounded component gives at most one constant after transporting along a tree, and grounding or an inconsistent cycle kills this freedom. [orientation.py](orientation.py) checks every proper nonempty subset for the minimizing signatures.

|$\lvert S\rvert-\sum_{\substack{\alpha=0,1,2\\\mathrm{directions}}}m_\alpha(S)$|1|2|3|4|5|
|---|---|---|---|---|---|
|edge subsets|31|117|467|633|798|

Here $t$ in a matrix denotes the diagonal matrix of times, $\Lambda=B^{\mathsf T}t^{-1}B$ and $U=\det\Lambda\prod_j t_j$. The current covariance is $\tfrac12t^{-1}B\Lambda^{-1}B^{\mathsf T}t^{-1}\le t^{-1}/2$ by orthogonal projection. Absolute Gaussian moments therefore cost at most a constant times $t_j^{-1/2}$ per selected time.

Set the largest time equal to one in each ordering sector. The top coefficient is horizontal before taking moments since the radial time column equals a linear combination of the position columns. Scaling the positions by the square root of the time scale preserves the normalized measure. For the ratio of the $k$th to the next time, in increasing order, the Jacobian exponent is $k-1$. Greedily selecting independent rows gives a positive term of $U$ with exponent $m_\alpha(S_k)$ for the first $k$ edges. The exponent in the absolute bound is at least

$$
k-1-\frac{k}2-\frac12
\sum_{\substack{\alpha=0,1,2\\\mathrm{directions}}}m_\alpha(S_k)\ \ge\ -\frac12 .
$$

This justifies changing charts and exchanging the integrations below.

## Direct coefficient

[corners.py](corners.py) selects the time columns in each direction. With $n$ position columns and selected time set $S$, the coefficient before the scalar Gaussian denominator $\sqrt U$ and image weight is

$$
(-1)^{\sum_{\substack{j\in S\\\mathrm{selected\ rows}}}j+
        \sum_{\substack{j=n,\ldots,10\\\mathrm{time\ columns}}}j}
\det B_{S^{\rm c}}\,
\mathbb E\prod_{e\in S}\frac{(Bu)_e}{t_e}.
$$

The slot counts are even. The script evaluates the expectation by successive pair contractions of the position covariance above and restores the full row and column permutations. The edge-major to direction-major shuffle is $(-1)^{\binom{11}2\binom32}=-1$. Moving the position blocks ahead of the times costs $2\cdot9+4\cdot5$ crossings.

At unit times the coefficient of $dt_1\wedge\cdots\wedge dt_{10}$ is exactly

$$
\frac{64}{\sqrt{44}\sqrt{16}}
\left(\frac{64005}{419237632\sqrt{159}}+
      \frac{269}{1760000\sqrt{175}}\right).
$$

**Negative control.** At $(20,20,1,20,1,1,20,1,1,1,20)$ the same coefficient is

$$
-\frac1{\sqrt{4889}\sqrt{1365}}
\left(\frac{1831846831816}{2508756204283820855\sqrt{16654400}}
+\frac{179422531}{231209401146360\sqrt{16691200}}\right).
$$

Positive rescaling to the chart $t_0=1$ preserves its sign. The reduced form uses $du-u\,dt/t$ and the normalized measure $du/\sqrt\pi$. Changing the ten time slots to the closed coefficient $1/2$ with measure unchanged multiplies both answers by $2^{-10}$.

## Tangential signs

Write $a=t_0=1$, $b=t_1+t_7$, $c=t_2$, $d=t_3+t_4$, $e=t_5+t_6$. The chart ordered as $(b,c,d,e,t_1,t_3,t_5,t_8,t_9,t_{10})$ has determinant $+1$. Label the axis-0 chord signs by $(\sigma_4,\sigma_6)$. Axis 1 has signs $++$.

[orientation.py](orientation.py) derives the full two-form polynomial for each signature. For time columns $i<j$, with nine position columns, the coefficient after multiplication by $2U^{3/2}$ is

$$
(-1)^{19+i+j}\det B_{\widehat{i,j}}\!
\sum_{\substack{k\notin\{i,j\}\\\mathrm{omitted\ edge}}}t_k
\det B_{L,i}\det B_{L,j},\qquad
L=\{0,\ldots,10\}\setminus\{i,j,k\}.
$$

Here $L$ is increasing and the displayed last row is appended. This is Cauchy–Binet applied to $B_i\operatorname{adj}(\Lambda) B_j^{\mathsf T}$. Applying it also to $\det\Lambda$ gives

$$
\begin{aligned}
U_{++}&=(b+c)(d+e)+de,&
U_{--}&=U_{++}+4a(d+e),\\
U_{+-}&=U_{++}+4bc+4a(b+c+d),&
U_{-+}&=U_{++}+4bc+4a(b+c+e).
\end{aligned}
$$

The wedge in axis order $0,1$ has only the $\mathrm d b\wedge\mathrm d c\wedge\mathrm d d\wedge\mathrm d e$ component. Its coefficients multiplied by $(U_{\sigma_4\sigma_6}U_{++})^{3/2}$ are

$$
\begin{array}{c|rrrr}
(\sigma_4,\sigma_6)&++&+-&-+&--\\\hline
\text{before image weights}&0&2a(b+c+d)&-2a(b+c+e)&0\\
\text{after the stated axis-0 weights}&0&-2a(b+c+d)&-2a(b+c+e)&0 .
\end{array}
$$

The edge-major shuffle reverses the last two nonzero signs. Both axis-2 chord weights are positive.

## Normal integral

In direction 2 use coordinates $(p,q,r,s,h)$ at vertices $5,\ldots,9$. Put $x=t_1$, $y=t_3$, $z=t_5$, so $t_7=b-x$, $t_4=d-y$, $t_6=e-z$. For chord signs $(\sigma,\tau)$ the eleven differences are

$$
(-p,p,p-r,q-s,s-\sigma r,q-h,h-\tau r,-q,-s,-h,-p).
$$

The remaining column order is $(p,q,r,s,h,x,y,z,t_8,t_9,t_{10})$. Rows $0,2,1,7$ fix the first three position differentials and $dx$. The determinant in this order is

$$
\frac{p}{x}\frac{s}{t_8}\frac{h}{t_9}\frac{p}{t_{10}}
\left(\frac{q-s}y-\frac{s-\sigma r}{d-y}\right)
\left(\frac{q-h}z-\frac{h-\tau r}{e-z}\right).
$$

The forced columns from rows $0,1,2,7$ give four negatives. The row-wise column sequence with the two internal pairs in their local increasing orders is $(0,5,2,3,6,4,7,1,8,9,10)$, an even permutation.

The last three time integrations use $\int_0^\infty u\,t^{-3/2}e^{-u^2/t}dt=\sqrt\pi\,\operatorname{sgn}u$. The two bracketed factors are half logarithmic derivatives of the Gaussian. For the first one,

$$
\begin{aligned}
\frac12\int_{\mathbb R}\operatorname{sgn}(s)\,
\partial_s\exp\left(-\frac{(q-s)^2}{y}-\frac{(s-\sigma r)^2}{d-y}\right)ds
=-\exp\left(-\frac{q^2}y-\frac{r^2}{d-y}\right).
\end{aligned}
$$

The second gives the same minus sign with $h,z,e,\tau$. The two signs cancel. The factor $\pi^{3/2}$ from the times combines with $\pi^{-5/2}$ from the five positions. At fixed $x,y,z$ the remaining normal coefficient is

$$
\frac{1}{\pi x\sqrt{\prod_{j=0}^7t_j}}
\int_{\mathbb R^3}|p|
\exp\left(
-\frac{p^2}{a}-\frac{p^2}{x}-\frac{(p-r)^2}{c}
-\frac{q^2}{b-x}-\frac{q^2}y-\frac{r^2}{d-y}
-\frac{q^2}z-\frac{r^2}{e-z}
\right)\,dp\,dq\,dr>0.
$$

It is independent of the two chord signs. Integrating over $0<x<b$, $0<y<d$, $0<z<e$ preserves positivity and is invariant under exchange of $d,e$. This proves strict positivity of the proposed projective integral.

## All sign pairs on this labelled graph

There are $2^{22}$ input pairs. Of these, 256 pass integrated-vertex projection and 16 additionally pass the fixed-vertex product test. Vertex 1 on wall 2 has two fixed incident ends. The incoming edge requires $\eta_1^{(2)}=+1$ and the outgoing edge requires $\eta_7^{(2)}=-1$ separately. Only eight pairs pass all fixed endpoints.

Here the superscripts in parentheses label walls. By symmetry of the normal integral and the two tangential denominators, a common strictly positive integral multiplies

$$
(\eta_4^{(0)}-\eta_6^{(0)})(1+\eta_4^{(2)})(1+\eta_6^{(2)}).
$$

The first difference includes the edge-major shuffle. The two nonzero pairs in edge order are

~~~text
wall 0        wall 2        sign
-++++--++++   -+--+-+----   positive
-++--++++++   -+--+-+----   negative
~~~
