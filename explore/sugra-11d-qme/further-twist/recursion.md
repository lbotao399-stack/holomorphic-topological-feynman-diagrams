# A primitive by fluctuation order and its ten-input coefficient

Keep the [tree differential and translation resolution](README.md#1-the-two-gradings-and-the-descent).
Here $f=t\,dz_1\wedge dz_2$ is fixed, $t\ne0$, and $F$ in
this calculation denotes the **fluctuation**, so the total field
strength is $f+F$. Take $g\ne0$. The primitive constructed below
starts in fluctuation order ten and has a forced nonzero component
with eight vectors and two forms.

## 1. Lift after substituting the background

Let $Q_g^f$ denote the shifted differential. Write
$Q_g^f=\delta+R$, where $\delta$ is the linear part. With
$\partial$ the spacetime exterior derivative,
$$
 \delta X=g(f\wedge F)^\sharp,\qquad
 \delta F=-\partial\iota_X f,\qquad
 \delta\nu=D_a X^a.
$$
The remainder $R$ raises the number of fluctuation fields by
at least one. Each density fluctuation is now counted for this
filtration.

Choose $\xi_0$ equal to the shifted graph. At each of the ten
interior vertices there is a momentum factor from its column.
An undifferentiated background alone there gives zero. With
additional density insertions at that site, at least one
fluctuation remains. Thus the first fluctuation order is at
least ten. On the strict locus the background cannot fill a
form slot, so the graph there is exactly its original ten-input
symbol. The same statement follows from
[constant insertion](../collaboration/current_complex/README.md#constant-two-form-background-and-the-further-twist).

Lift recursively to $\Xi=\xi_0+\cdots+\xi_5$ with
$(Q_g^f+d_K)\Xi=0$ as in [the descent](README.md#1-the-two-gradings-and-the-descent),
using the shifted differential this time. Since $d_K$ preserves
fluctuation order, all terms start at order ten. There is a
covariant choice **polynomial** in the background. Indeed use the
coordinate ring of the decomposable cone $f\wedge f=0$ as
coefficients. The Koszul differential acts only on fluctuation
jets, so the same exactness holds over this vector space. At
each order all equations have bounded tensor degrees. Solve on
invariants by complete reducibility. Counting each $f$ as an
undifferentiated form, $\xi_j$ has arity $10+j$ and principal
weight $25-2j$ in addition to its $j$ exterior labels.

Restrict to $F=\nu=0$ and $X$ planar Hamiltonian independent of
transverse position. Denote this map by $\pi$, keeping the
exterior generators. It commutes with total derivatives if
the transverse derivatives on the target are zero. It maps
$\delta$ to zero and $R$ to the planar vector differential.
The [weight test](README.md#3-the-restriction-of-every-descent-term-is-zero)
with the same count of $f$ factors gives
$$
 \pi\Xi=0 .
$$
This tests the lift before applying any inverse of $t$.

## 2. A homotopy on linear jet coordinates

The only cohomology of $\delta$ on linear coordinates is
the dual of the planar Hamiltonian fields. For the vector
equation on inputs, $\partial\iota_X f=0$ makes the two
planar components a Hamiltonian field depending only on those
coordinates. Imposing zero divergence makes the remaining vector
transversely divergence-free. The transverse primitive construction
in [§2](README.md#2-restriction-to-the-rank-two-background) removes
it, including transverse translations. For the even equation,
a closed form in the kernel is the exterior derivative of a
planar one-form after subtraction of an exact potential. The
planar components of $X$ can realize it. One transverse component
then realizes **any** specified remaining divergence. This
last step includes $\nu$ and kills its constant mode as well.

For an explicit splitting take actual Taylor derivatives, with
no factorials. Regard $\delta$ as a map on coordinate functions.
For each order choose independent columns of its matrix whose
images span the outgoing image. Subtract from those columns
representatives of their planar restrictions to put the chosen
preimages in $\ker\pi$. A basis now consists of these pairs
$u,\delta u$ and one representative of each residual planar
coordinate. This construction requires only finite row reduction
at each order. The matrices at $gt\ne0$, $t\ne0$ are obtained by
rescaling the form-to-vector and vector-to-form parts separately.

The [integer splitting](jets.py) at $t=g=1$ uses multi-indices
of five ordinary derivative counts. Group a vector coordinate
$D^\alpha X^i$ by $\alpha-e_i$, where $e_i$ is the unit multi-index.
Group $D^\alpha F_{ij}$ by $\beta=\alpha+e_i+e_j$.
In the latter group write $F_{ij}$ temporarily for the
coordinate with the implied derivatives. For the first occupied
index $k$ of $\beta$, closedness gives $F_{ij}=F_{kj}-F_{ki}$
when $i,j$ differ from $k$. These are independent coordinates
$F_{kj}$ since taking a potential gives all their differences.
The density derivatives of index $\beta-e_1-e_2$, when
nonnegative, belong to this same block. On the planar
restriction take $X^1=\partial_2 h$, $X^2=-\partial_1 h$ for
a Hamiltonian $h$. This gives $j+2$ independent coordinates
at vector order $j$.

At each $j$ put $d_j=\binom{j+4}{4}$, the number of
derivative multi-indices. The dimensions and outgoing ranks are
$$
\begin{array}{c|c|c}
 &\dim&\operatorname{rank}\delta\\ \hline
 X_j &5d_j&3d_j-d_{j-1}\\
 (F_j,\nu_j)&5d_{j+1}-d_{j+2}+d_j&
              5d_{j+1}-d_{j+2}-2d_j+d_{j-1}
\end{array}
$$
with $d_{-1}=0$. The first rank counts transversely
divergence-free vectors, using surjectivity of divergence.
The form dimension follows from potentials modulo exact forms.
The second rank follows by even exactness. The replay checks the
splitting with integral unimodular bases and both adjacent
differentials on 566,951 coordinates through order twenty.

Extend the odd replacement $\delta u\mapsto u$ by the graded
derivation rule, leaving $u$ and the chosen representatives
fixed with derivative zero. On a monomial involving $s>0$ pair
letters divide the output by $s$, and set it to zero for $s=0$.
Call this operator $H$. The graded anticommutator before division
counts exactly those letters. Hence on $\ker\pi$,
$$
 \delta H+H\delta=1,\qquad H^2=0,\qquad \pi H=0 .
$$
This is a homotopy on jet polynomials over the ground field.
It need not commute with total momentum.

## 3. Finite recursion at each order

Put $T=R+d_K$ on the translation resolution. Both summands
preserve $\ker\pi$. In that kernel take
$$
 \boxed{\displaystyle
 P=\sum_{\substack{r\ge0\\\mathrm{perturbation\ orders}}}
 (-HT)^r H\Xi,\qquad B=[P]_{\tau=0}.}
$$
At fluctuation order $l$, at most $l-10$ factors of $R$ and
five of $d_K$ can occur. The formula is finite at each order.
It does not require a momentum-dependent propagator.
Indeed with $E=\Xi-(\delta+T)P$, use $P=H(\Xi-TP)$ to get
$$
 E=H\delta(\Xi-TP)=-HTE .
$$
Here $\delta\Xi=-T\Xi$ and $\delta T+T\delta=-T^2$ by
closedness and nilpotence. The same triangular bound gives
$E=0$. Taking exterior degree zero yields
$Q_g^f B=\xi_0$ modulo total derivatives. Every summand of $B$
has auxiliary degree 34 by construction, so the
[uniform jet bounds](README.md#4-restore-the-density-and-bound-the-cost-in-jets)
apply. Unlike restriction alone, this formula retains the terms
from $d_K$ when $H$ fails to descend through the momentum quotient.

## 4. A coefficient fixed by the graph

On strict inputs denote the ten-field term of $B$ with two
form slots by $B_{10,2}$. Since this primitive has no lower
orders, its entire ten-input equation is the linear one,
$\delta B_{10}=\mathcal O_g$. Use fully polarized arguments
with the odd vectors first, followed by the even form slots,
as in the [constant-form test](../curvature-coupling/third-order/constant-forms/detectors.md).
Take $x=z_1,y=z_2$. The first three vector waves, with momentum
and polarization in each pair, are
$$
 (dx,e_y),\qquad (dy,-e_x),\qquad (a\,dx+m,e_y),
 \qquad m=dz_3-dz_4+dz_5 ,
$$
where $e_x,e_y$ are the coordinate vectors. Keep the six
[transverse waves and 60 integer weights](../collaboration/current_complex/mixed_integration/six_conserving_nodes.py)
in their given order. The last form is $dx\wedge dy$ with
momentum $-(1+a)dx-dy$. Thus the momenta sum to zero.

The form-to-vector variation vanishes since
$f\wedge dx\wedge dy=0$. The vector-to-form variation vanishes
on the six transverse and first two planar vectors. The vector
at position two, starting at zero, gives
$$
 -(a\,dx+m)\wedge\iota_{e_y}f=-t\,dx\wedge m .
$$
The differential crosses eight odd slots, and restoring the
selected vector to position two takes six exchanges. Thus the
additional sign is $(-1)^{8+6}=1$. Move this vector into a form
slot with polarization **$dx\wedge m$**, keeping its momentum.
Use the original signed sum over weights, multiplying the difference
between $a=1$ and $a=0$ by $-60480$. With brackets denoting this
same functional on the converted list,
$$
\begin{aligned}
 -t\,\langle B_{10,2}\rangle
 &=-\frac{g}{4096\pi^{10}}\left(
 \frac{3568529267}{12168702}
 +\frac{390374345071}{1338557220}
 +\frac{130687286941}{514829700}
 +\frac{1673839750871}{20078358300}
 +\frac{344930551643}{4015671660}\right)\\
 &=-\frac{1008g}{4096\pi^{10}},\\
 \boxed{\langle B_{10,2}\rangle}&=\boxed{\frac{63g}{256t\pi^{10}}}.
\end{aligned}
$$
This pole is forced in the normalization starting at ten fields.
It is a coefficient of a counterterm for the further twist.
The characteristic curvature term in the original theory has
a separate normalization.

[Replay](pairing.py) · [log](pairing.log). Run `python pairing.py`
here. It checks all ten positions at both planar momenta for
60 polarizations and three nonzero background amplitudes. It
reconstructs the graph sum from the existing exact partition
ledgers, without redoing the Schwinger integration.
