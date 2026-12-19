# Which heat sign enters a composition

The [bracket](../../../../papers/unified/sections/s02_kernel.tex)
uses $\hat{\mathcal K}$, whereas the [source graph weight](../../../../papers/unified/sections/s04_representation.tex)
uses $(-1)^{n(n+1)/2}\mathcal K$. The difference matters in composing
graphs. Here is a derivation from the ordered position forms. Keep
the paper's theory-specific numerical factors separate throughout.

## From the Gaussian to the ordered kernel

Let $N=Dn+1$ be the edge count and $m=N-n$ the integrated vertex
count. Order the edge forms by edge then direction and extract the
integrated differentials by **vertex then direction**, followed by
the time differentials. Use the Gaussian and $dX_e-X_e\,dt_e/t_e$
of [the propagator axiom](../../../../papers/unified/sections/s01_axioms.tex).
In the paper's extraction formula the integrated columns grouped by
direction give sign exponent
$\binom N2\binom D2+nD+mn\binom D2$. Putting the $m$ integrated
columns per direction in vertex order adds $\binom m2\binom D2$.
Consequently the ordered form is

$$
\begin{aligned}
&(-1)^{nD+\left(\binom N2+mn+\binom m2\right)\binom D2}
\mathsf s_\Gamma^D\,\Omega^\kappa_\Gamma
=(-1)^{nD+\binom n2\binom D2}\mathsf s_\Gamma^D\,\Omega^\kappa_\Gamma .
\end{aligned}
$$

Here $\mathsf s_\Gamma$ is the tree incidence sign at $n=0$,
and $1$ otherwise. To see the extraction directly, reorder the
edge factors by direction and apply the determinant-one matrix
with first rows a left inverse of the incidence and remaining
rows the oriented integral cycles. For each direction this leaves
$m$ vertex rows followed by $n$ negative cycle rows. Moving all
the latter to the end gives $mn\binom D2$, with $nD$ explicit
minus signs. The scalar Gaussian and the cycle rows are exactly
the [fixed-vertex theorem](../../../../papers/unified/sections/s04_representation.tex)
with the origin as the single fixed vertex. Its complex moments
are products of currents. An extra holomorphic derivative on an
endpoint gives the corresponding signed current and does not
alter the sign calculation.

For $T=0$ the ordered integral is $(-1)^{nH}\hat{\mathcal K}$.
For $T=1$ the [physical heat calculation](../heat/README.md)
with the real volume and propagator restored gives precisely
$(2^{H+1}\pi^{H+1/2})^{-n}\hat{\mathcal K}$ for even $n$.
For odd $n$ in this case, and all $n>0$ at $T\ge2$, the local
integral vanishes. The upper-cutoff and momentum-dependent
statements are [separate](cutoffs.md).

## Positive propagator contractions at $T=0$

For a direct check take the time component of an edge form to be
$-dt_e\wedge P_e$. Thus $P_e$ is the interior contraction of its
$H$-form by $X_e/t_e$. Fix the heat edge $j$ starting at zero.
Move the other $Hn$ times to the end. There are $Hn$ explicit
minus signs, $H-1$ crossings per time with its own propagator,
$H-1$ per pair of propagators, and $Hj$ with the heat edge. The
exponent is

$$
H(Hn)+(H-1)\binom{Hn}{2}+Hj .
$$

The orientation of the time face contributes $j$ more. Therefore
the sum with one heat edge and **positive** $P_e$ on each other
edge, with the heat-edge sign $(-1)^{(H+1)j}$, gives

$$
\boxed{\displaystyle
(-1)^{(H-1)\binom{Hn}{2}}\hat{\mathcal K}_\Gamma
=\begin{cases}
(-1)^{nH/2}\hat{\mathcal K}_\Gamma & H\text{ even},\\
\hat{\mathcal K}_\Gamma & H\text{ odd}.
\end{cases}}
$$

This is before theory constants and fibre Wick signs. The ratio
to the bracket kernel is multiplicative in $n$. In particular for
$H=2$ this gives exactly the current integral of
[LLC, Eq. (1-7)](../../../../sources/LLC_main.tex). For $H=3$ its
ratio to the oriented cotree integral is $(-1)^n$, as in the
[independent volume calculation](../../../../explore/six-d-Q3/README.md).
Changing an initially interleaved order of vertex volumes and
fields requires the corresponding field permutation as well.

## Source graph weights

For $n>0$ the ratio of the source weight to the bracket weight
with the same numerical factor $c_{H,T}^n$ follows algebraically,

$$
\mathcal F_\Gamma
=(-1)^{n+(1+\binom H2)\binom n2}\,
c_{H,T}^n\hat{\mathcal K}_\Gamma .
$$

It is $(-1)^n$ times the bracket weight at $H=2,3$. At $T=1$
the only nonzero loop orders are even and the ratio is
$(-1)^{(1+\binom H2)n/2}$. Both ratios multiply under composition
on those orders. At $T=0$ and $H\equiv0,1\pmod4$ an extra
$(-1)^{rs}$ occurs for a split into $r,s$ loops. Thus extrapolating
the printed source sign to those dimensions without transforming
the composition law can change a relative sign. The [curvature
proof](README.md) always uses the ordered brackets. No choice of
a numerical coupling or a Wick sign is inferred from this ratio.

## Replay

```sh
python subject/foundations/bv/marked/verify_origin.py
```

The [code](verify_origin.py) computes each contracted exterior
product as a determinant of the grounded incidence rows in vertex
order. At nonzero pivot $y^i$ replace row $j\ne i$ of that edge
by $y^i dX^j-y^j dX^i$ in increasing order. The wedge of the
$H-1$ rows times $(-1)^{i-1}(y^i)^{2-H}$ is the interior product,
as seen by expanding in the omitted differential. The heat edge
retains all its rows. After Gaussian integration the result is
compared face by face with the independently reduced cycle
density. The [log](origin.log) has 286 nonzero faces in
$H=1,\ldots,8$, with permuted vertices, edge orders and orientations.
