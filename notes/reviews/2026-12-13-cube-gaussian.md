# The opposite-edge coefficient on cube 298 at level eight

Consider the [entry $D$](../../explore/circuit-general/bulk3-angular/cube_first.md#three-columns)
on the original graph. This checks the orientation, the paired
critical insertion and its reduction without raising the dimension.
Use the twelve compressed edges and dual orientations given in
[the lift](../../explore/circuit-general/bulk3-angular/cube_lift.py).
Write $I(p)$ for the dual position integral on six labels in
dimension sixteen normalized as in the [bare proof](../../explore/circuit-general/bulk3-angular/cube/README.md).
In particular this integral has no gamma factors.

Use $\delta_{ij}$ for the unit change in the exponent of
$d_{ij}=|x_i-x_j|^2$. A term lowering $d_{ii}$ means a zero
integrand. In the source archive, a row tagged D supplies
$p$ in the twelve dual positions and
$z=\sum c\,\beta_{15}\prod_j\Gamma(\beta_j)$ from the
[chain reduction](../../explore/circuit-general/bulk3-angular/cube_first.py)
with $\beta_j$ the sixteen original powers. Fill the three
missing dual powers with zero. The exact result is
$$
 D=\frac{1}{112\Gamma(8)}
 \sum_{p,z}z\sum_{i=0,1,3}p_{4i}
 \left[
       I(p+\delta_{4i}-\delta_{2i})
      +I(p+\delta_{4i}-\delta_{04})
      -I(p+\delta_{4i}-\delta_{24})
      -I(p+\delta_{4i}-\delta_{0i})
 \right].                                                     \tag{1}
$$
Thus the overall denominator is **positive 564480** before
the individual position integrations.

## Signed forest calculation

Let $c_e$ be the oriented dual vector, first coordinate label
minus second, with one ground omitted, and write
$L=\sum_e t_e c_e c_e^{\mathsf T}$. The rows $c_e^{\mathsf T}$
form a cycle basis on the primal cube. Indeed primal incidence
kills this matrix and each invertible five-row minor is
unimodular. A unit routing from $6$ to $7$ uses only primal
edge eleven. After imposing voltage conservation, its readout
on edge zero is
$$
           Y_{01}(6,7)=-t_{11} c_0^{\mathsf T}L^{-1} c_{11}.
$$
Here $c_0=e_2-e_0$ and $c_{11}=e_4-e_5$. In particular both
orientations matter. There is also a direct check that does
not use the voltage solution. For every four-edge set $J$
form $-\det(c_J,c_0)\det(c_J,c_{11})$ in a common ordering.
This is the coefficient at $t_{11}\prod_{j\in J}t_j$ in the
displayed formula multiplied by $\det L$, by Cauchy–Binet
with a rank-one perturbation. Independently cut edge zero in
every primal tree containing it. Give the tree the signed
difference of the indicators that $6$ and $7$ lie on the
side containing $0$. The two polynomials agree, with 34
positive and two negative terms on the 384 trees.
At unit resistance the value is $32/384=1/12$.

## Gaussian and boundary terms

For each fixed positive resistance vector give the five free
dual positions the Gaussian density with exponent
$-\sum t_e d_e$. Its integral with normalized measure
$\prod d^{16}x_i/\pi^8$ is $(\det L)^{-8}$ and the normalized
expectation of $(x_2-x_0)\cdot(x_4-x_5)$ equals
$8c_0^{\mathsf T}L^{-1}c_{11}$. This follows by differentiating
in two linear sources in each of sixteen independent
coordinates, with covariance $L^{-1}/2$.

At the chain step the inserted current has multiplier
$\beta_{15}/7$. Integrating $t_{11}$ with its extra numerator
factor raises $p_{45}=7$ to eight and gives the gamma multiplier
seven. The other gamma factors cancel the chain denominators.
For the projective factor, ground $x_0$, set one Schwinger
parameter to one and use $x_i=r y_i$ with $|y_1|=1$.
Putting $v_e=r^2t_e$ restores the missing integration, with
radial multiplier $1/\Gamma(8)$ since the sphere factor is
$2/\Gamma(8)$ and $\sum p_e=40$. The inserted
$t_{11}(x_2-x_0)\cdot(x_4-x_5)$ is unchanged by the dilation.
Hence the remaining position insertion against the **unshifted**
integrand is
$$
       -\frac{z}{8\Gamma(8)}
                \frac{(x_2-x_0)\cdot(x_4-x_5)}{d_{45}} .
$$
Its absolute value apart from the scalar is bounded by
$\sqrt{d_{02}/d_{45}}$. The corresponding powers with
$+\tfrac12$ on $45$ and $-\tfrac12$ on $02$ pass all strict
cuts as checked below, justifying the Gaussian interchange.

Pin $x_0,x_1$ and integrate by parts in $x_4$ using
$(x_4-x_5)d_{45}^{-8}=-\partial_{x_4}d_{45}^{-7}/14$.
The flux at a puncture $i$ is bounded by a constant times
$r^{15-2p_{4i}}$, and at infinity by a constant times
$R^{15-2\sum_i p_{4i}}$. These tend to zero since every
incident power is at most seven and their sum exceeds eight.
The derivative transfers to the other incident edges. In each
term use
$$
  2(x_2-x_0)\cdot(x_4-x_i)=d_{2i}+d_{04}-d_{24}-d_{0i}.
$$
This supplies the second minus and gives (1).
All expanded terms are separately absolutely convergent.

## Exact checks

The [program](2026-12-13-cube-gaussian.py) reads the D rows of
the original archive. For each power vector and every finite
subset $J$ of two to five dual labels, it checks
$\sum_{i<j\in J}p_{ij}<8(|J|-1)$. These 56 cuts include the
complementary conditions at infinity by the completed
[convergence test](../../explore/circuit-general/bulk3-angular/wagner/README.md#strict-cuts-including-negative-powers).
It applies the check to the 53,134 original rows, their
half-shifted absolute bounds, and all 319,326 distinct tuples
from 584,474 nonzero signed summands, including tuples whose
aggregate cancels. There remain 315,577 nonzero rows. The
two commuting relabelings $(1\ 3)$ and $(0\ 2)(4\ 5)$ reduce
these to 124,100 nonzero sums. The [digests](2026-12-13-cube-gaussian.json)
use the fifteen finite pairs in lexicographic order. The hashes
exclude the common denominator.

After generating the archive with the original first-current
script, run here with

~~~sh
python3 -B 2026-12-13-cube-gaussian.py "$archive" | cmp - 2026-12-13-cube-gaussian.json
~~~
