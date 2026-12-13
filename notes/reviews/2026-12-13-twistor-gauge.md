# Twistor gauge correction by path moments and trace words

I recover the [first gauge correction](../../explore/twistor-type-i/twistor/gauge/README.md)
$\lambda N^2 z^3\det(dz,p,q)^2\kappa(X,[Y,Z])/24$
with $N=1/(8\pi^3)$. I use the [calibrated local conventions](../../explore/physics/anomalies/ks-exchange/README.md)
and [previous disk coefficient](2026-12-13-twistor-type-i.md).
The [independent calculation](2026-12-13-twistor-gauge.py) uses
no repository integrator, colour evaluator or source interpolation.
It works with formal trace words and all coefficients of the normal
$e=a p_0+b p_1+c p_2$ in the frame of the three independent waves.
The determinant of this frame occurs twice, so the identities extend
to singular frames by polynomiality.

## Direct integration

On either theta use path labels $i=0,1,2$ and let $w_i$ be the
conductance divided by the sum of the three conductances. At site $j$
write $s_j$ for the downstream fraction of its path length. Write $k_0$
for the initial hub momentum and $k_j$ for the four site momenta.
By the voltage law and current conservation, the current entering path
$i$ is
$$
 Y_i=w_i P-\sum_{j\text{ on }i}s_j k_j,\qquad
 P=k_0+\sum_{j=1}^4 s_j k_j .
$$
Use the first two path currents as coordinates. The cycle rows are
those paths minus the third path. The replay checks the orientation of
these rows against the grounded incidence matrix and differentiates the
radial-first segment lengths $(s_{\rm before}-s_{\rm after})/w_i$.
Both determinants are nonzero throughout the chart, since the length
map has the stated smooth inverse. Regrouping the two cycle rows in
three holomorphic directions contributes a minus sign.

In the product of the two current volume forms each triple takes
its own $P\,dw_i$ and two of the four columns
$(w_i-{\bf1}_{j\text{ on }i})k_j\,ds_j$. I sum all six choices
of those two columns and expand both copies of $P$.
The simplex moment of $w_0^u w_1^v$ is $u!v!/(u+v+2)!$.
Along a path with $l$ sites in decreasing order of $s$, the moment
of $\prod_j s_j^{m_j}$ is
$\prod_{j=1}^{l}(\sum_{k=j}^l(1+m_k))^{-1}$.
Each theta gives 54 products of source determinants before collecting.

In the box write $A,B,C,D$ for the shifted site momenta in cyclic
order. The first edge current at the four time-simplex corners is
$0,-B,-B-C,A$. I integrate both disk derivatives and the current
jointly by all 64 ordered products of three corner coordinates, with
moments $\prod_i m_i!/6!$ for multiplicities $m_i$.
On all graphs introduce $h_i e$ at every moving vertex, including
both internal theta hubs. Set the fourth physical momentum to
$-p_0-p_1-p_2-(\sum_i h_i)e$ before expanding. The code replaces each $h_i^m$ by the falling
factorial of that vertex's power of $z$. It retains every coefficient
of $a,b,c$ and checks total degree at most two.

## Defining trace calculation

Keep the defining dimension $r$ formal while holding the couplings
at the calibrated $N=2$ values. For skew matrices,
$\operatorname{tr}(X[Y,Z])=2\operatorname{tr}(XYZ)$.
Trace contraction on an internal gauge edge joins its two index pairs
with tensor $(\delta_{il}\delta_{jk}-\delta_{ik}\delta_{jl})/2$.
The replay enumerates both identifications on every open edge.
Each closed empty trace contributes $r$ and each reversed external
letter gives a minus sign. All surviving words are single four-letter
traces or products of two traces of length two. This gives six
coefficients to check after the 24 signed assignments.

Use $T_{133},T_{223},B,D,G$ for the two thetas, box, corrected disk
tree and unit gauge tree respectively, in the original normalizations.
I get the formal identities
$$
\begin{aligned}
 T_{133}&=-\frac{r-4}{8}D+\frac{4r^2-43r+232}{864}G,\\
 T_{223}&=-\frac{r-4}{8}D-\frac{r-8}{32}G,\qquad B=-G/3,\\
 T_{133}+T_{223}+B+D+G/6&=(r-8)\left(-D/4+(2r-19)G/432\right).
\end{aligned}
$$
This factorization is a trace check with frozen couplings.
At $r=8$ the unit gauge tree takes the value $4$ on the four
generators $01,12,23,03$ and $(a,b,c)=(1,1,0)$. Hence the required
coefficient is uniquely $1/6$ in these units. Restoring the common
$(N/2)^2$ gives $N^2/24$. The four field derivatives are tangential.
Under inversion the transformed coefficient, fields, derivatives
and volume contribute $(-z^{-1})^3(-z^2)^3 z^4 z^{-4}=z^3$.

The [receipt](2026-12-13-twistor-gauge.json) records the six trace
identities, 80 direct theta checks and all 18 nonzero archived tests.
This establishes the gauge coefficient in the regular local contact
equation. It does not address a global heat kernel, the auxiliary
scalar gluing, or further counterterms in other theories.

Run from the repository root with Python and python-flint.

~~~sh
python3 -B notes/reviews/2026-12-13-twistor-gauge.py > /tmp/twistor-gauge-review.json
cmp /tmp/twistor-gauge-review.json notes/reviews/2026-12-13-twistor-gauge.json
~~~
