# From the heat integral to the cycle kernel at every loop order

**[P+C]** Use the edge and vertex orders of
[the graph conventions](../../../../code/htk/CONVENTIONS.md).
Take $T=1$, $H$ holomorphic directions, $D=H+1$, no topological
momentum, and any connected tight bulk graph $\Gamma$ with $n$ loops.
In the notation of the [representation theorem](../../../../papers/unified/sections/s04_representation.tex)
let $N=|I|=Dn+1$ be the number of edges and $m=|V|-1=N-n$ the number
of non-root vertices. Use the physical heat kernel of
[the nine-dimensional calculation](../../../physics/ninedim/NINEDIM.md)
and $dz^1\cdots dz^H$ at each integrated vertex.

Write $G_\Gamma$ for the ordered heat integral on the ultraviolet faces,
with the physical vertex volumes, before the Lie tensors, field shuffles
and automorphism factors. Write $\mathcal K_\Gamma$ for the cycle kernel
with the positive cycle basis and real Pfaffian first. For even $n$,

$$
\boxed{\displaystyle
G_\Gamma(\lambda)=
\frac{(-1)^{(n/2)\binom H2}}
     {(2^{H+1}\pi^{H+1/2})^n}\,
\mathcal K_\Gamma(\lambda;0).}
$$

The identity holds for each marked face at fixed positive times. For odd
$n$ both sides vanish by the centered real Gaussian. An equality of
integrals presupposes convergence or the same finite cutoffs on both
sides. In particular at $(H,T)=(4,1)$ and $n=4$ the coefficient is
$+1/(2^{20}\pi^{18})$, settling OP-043. This fixes the scalar integral
and leaves the signs from contracting the fields of an interaction to
be included separately.

The applications classify the [two-trace solution in every even $H$](unitary.md)
and the [nine-dimensional semisimple theory without rotation symmetry](semisimple.md).

With [arbitrary trace products](multitrace.md), the obstruction for
$H\ge6$ persists at $N\ge3H/2$. At $H=6$ the full unitary
transgression test has solutions exactly for $N\le4$.

## Differential forms and the volume

For edge $e$ let $t_e>0$ be its time, and $\tau_e,z_e^i,\bar z_e^i$
the coordinate differences from tail to head in the incidence
convention $B$. The ordered closed heat form is

$$
\frac{e^{-(\tau_e^2+|z_e|^2)/(4t_e)}}{v_H(4\pi t_e)^{H+1/2}}
\left(d\tau_e-\frac{\tau_e}{2t_e}dt_e\right)
\wedge\bigwedge_{i=1}^H
\left(d\bar z_e^i-\frac{\bar z_e^i}{t_e}dt_e\right).
$$

Here $v_H$ converts $d^Hz\wedge d\tau\wedge d^H\bar z$ to the
real volume in the order $\tau,\operatorname{Re}z^1,\operatorname{Im}z^1,
\ldots,\operatorname{Re}z^H,\operatorname{Im}z^H$. Consequently

$$
v_H=(-1)^{H+\binom H2}(-2i)^H
=\begin{cases}2^H&H\text{ even},\\i2^H&H\text{ odd}.\end{cases}
$$

The component without $dt_e$ is the heat kernel. With $dt_e$ first
the other component is $-dt_e\wedge D^*K_{t_e}$, with $D^*$ the
gauge-fixing operator of [the local rules](../../../physics/ninedim/NINEDIM.md).
In particular for even $H$ all the propagators have even degree.
Moving the $N-1$ time factors to the front on the face with heat
edge $j$ (starting at zero) gives $(-1)^{N-1-j}=(-1)^j$ from crossing
the heat kernel. This is the omitted-column sign in
$\iota_{\mathcal E}\bigwedge_e dt_e$, with $\mathcal E$ the Euler
vector field of the times. The $N-1$ explicit minus signs multiply to
one. This identifies the positive marked contribution used in the
superfield calculation.

## Sign without enumerating cotrees

Use the reduced incidence matrix $B$, with the column of the root
deleted, and integral cycles $C$ as in the graph conventions.
Thus $CB=0$ and $\det\begin{pmatrix}B^{\mathsf T}\\ C\end{pmatrix}>0$. Choose a spanning tree and
let $R$ be projection onto its rows followed by the inverse tree
incidence matrix. Then

$$
RB=\mathbf1_m,\qquad
\det\begin{pmatrix}R\\ C\end{pmatrix}=1.
$$

Indeed the absolute determinant is one by the tree and complementary
cycle minors. The first $m$ rows differ from
$(B^{\mathsf T}B)^{-1}B^{\mathsf T}$ by combinations of the last $n$
rows, so its sign is positive.

The coefficient matrix of the differentials on a face is square.
Rows are ordered by edge, then direction. Columns are the unmarked
times and then the integrated coordinates in vertex order, real
direction first. The following are all sign changes.

1. Reorder rows by direction and then edge. This gives
   $(-1)^{\binom N2\binom D2}$.
2. Reorder the integrated columns by direction and then vertex.
   This gives $(-1)^{\binom m2\binom D2}$. Moving the $Dn$ time
   columns to the end has even parity. The $H$ holomorphic volume
   factors at a vertex pass $D$ integrated forms per earlier vertex
   with $HD$ even.
3. Apply $\begin{pmatrix}R\\ C\end{pmatrix}$ to each direction block. The $m$ tree rows have
   identity in the integrated columns. The $n$ cycle rows have zero
   there. Moving the cycle rows to the end has parity
   $mn\binom D2$, even. The residual $Dn$ time columns each carry
   one minus sign.

The remaining determinant is precisely the ordered wedge of cycle
currents before taking real moments. For the face with column $j$
removed its coefficient is $(-1)^jt_j$ times the projective density.
The total reordering sign is

$$
(-1)^{(\binom N2+\binom m2)\binom D2}
=(-1)^{(mn+\binom n2)\binom D2}
=(-1)^{(n/2)\binom{H+1}2}.
$$

Equivalently this is the paper's $\varsigma^{\rm ext}$ times
$(-1)^{\binom m2\binom D2}$ from the physical vertex order.

## Gaussian moments and the coefficient

Let $t$ denote the diagonal matrix of times,
$\Lambda=B^{\mathsf T}t^{-1}B$, $M=CtC^{\mathsf T}$, $U=\det M$.
Write $\lambda$ for the holomorphic vertex source and
$y=t^{-1}B\Lambda^{-1}\lambda$. Completing the squares gives

$$
\left\langle\frac{\bar z_e^i}{t_e}\right\rangle=4y_e^i,\qquad
\operatorname{Cov}\!\left(\frac{\tau_e}{2t_e},\frac{\tau_f}{2t_f}\right)
=\frac{1}{2}\big(t^{-1}B\Lambda^{-1}B^{\mathsf T}t^{-1}\big)_{ef}
=\frac{1}{2}\big(t^{-1}-C^{\mathsf T}M^{-1}C\big)_{ef}.
$$

For the last equality the two complementary projectors have images
$t^{-1/2}B$ and $t^{1/2}C^{\mathsf T}$, interpreted as column spaces.
There are no connected $\bar z,\bar z$ moments. Each holomorphic
direction contributes $4^n$. The diagonal real term drops out by
$dt_e\wedge dt_e=0$. Hence the covariance of the real cycle one-forms
is $-\frac{1}{2} dM\,M^{-1}\wedge dM$ and its ordered Gaussian moment is
the Pfaffian of exactly this matrix of two-forms.

Using $\det\Lambda=U/\prod_e t_e$, the real and complex scalar
Gaussian integrals give $U^{-H-1/2}$ and the remaining numerical factor

$$
\begin{aligned}
&(-1)^{(n/2)\binom{H+1}2}
  v_H^{m-N}(4\pi)^{(H+1/2)(m-N)}4^{Hn}\\
&\quad=(-1)^{(n/2)(\binom{H+1}2+H)}
  2^{-Hn-(2H+1)n+2Hn}\pi^{-(H+1/2)n}\\
&\quad=(-1)^{(n/2)\binom H2}(2^{H+1}\pi^{H+1/2})^{-n}.
\end{aligned}
$$

For $H=2$ this proves the sign of the [five-dimensional heat calculation](../../../../papers/unified/sections/s15_five.tex).
For $H=5$ the result has positive sign at every even loop order.
In the paper's S3 convention the factor $(-i)^n$ from the loop
constant cancels $(-1)^{n(n+1)/2}$ from the S3 cycle orientation.

## Two-loop anomaly for even H

For ordinary cubic Chern–Simons the two-loop shapes are theta graphs.
Use the colour tensor $\mathfrak f_\Theta$ of
[the anomaly formula](../../../../papers/unified/sections/s11_quantization.tex).
The superfield Wick permutation is negative for every such graph.
Before subdivision, moving the three paired ends together takes three
transpositions modulo two. Each internal bivalent vertex inserts
an external field followed by an incoming and an outgoing half-edge.
Moving all external fields to the end takes odd parity per field,
since the last junction has three half-edges and the interior pairs
have even length. There are $2H$ such fields. Moving the remaining
two-letter blocks into their paths has even parity. The test with
one top form also passes $2H-1$ odd coefficients through the heat
kernel. The two negative signs cancel. In the dictionary
$\mathbf F[c]\mapsto v_H c$ the paper's normalization is therefore

$$
N_2^{(1)}=\frac{(-1)^{H/2}}{2^{2H+2}\pi^{2H+1}}.
$$

The tree uses just the sign from crossing the heat kernel, giving
$\varsigma_{\rm b}=-1$. For the two vertices of odd arity $H+1$,
contracting slots $s,s'$ (starting at zero) has sign $(-1)^{s+s'}$,
canceled by moving the contracted momenta into the undifferentiated
slots using momentum conservation. Evaluation of the remaining
Berezin determinant gives one for either location of the top form.
These are the signs used in the [all-dimension cancellation](unitary.md).

## Direct verification

From the repository root with SymPy and python-flint installed,

```sh
python subject/foundations/bv/heat/verify_heat.py
```

[The check](verify_heat.py) constructs the full square differential
matrix in its original order. For the two four-loop graphs it takes
$105\times105$ determinants, without a change of cycle basis.
The vertex covariance $2\Lambda^{-1}$ is factored into independent
Gaussian directions. If $P$ is the resulting quartic determinant
as a function of real positions, the coefficient of two copies of
each direction $v,w$ is

$$
\frac{P(v+w)+P(v-w)}2-P(v)-P(w).
$$

The same-direction fourth moment has factor three.
The direct side is compared with [the cycle Pfaffian](../../../../code/htk/brute.py).
All 60 two-loop faces in dimensions $H=1,\ldots,6$ and all 42 faces of
the two [four-loop subdivisions](../../../physics/ninedim/nd_hbar4.log)
have nonzero matching values at their test points. See [heat.log](heat.log).
