# Where the magnetic index starts for two positive levels

**[P+C]** Use the $U(N_1)_{k_1}\times U(N_2)_{k_2}$ index with
the same four chirals and trial charge $1/2$ as in [the direct
integral](unequal.md), now with $k_1,k_2>0$. Both topological
charges $T_1,T_2$ are kept. The exponent of $x$ is $\Delta+J_3$.
The statements below hold for the formal signed index.

* At fixed levels and rank difference, every sector with any
  nonzero flux starts at least linearly high in the ranks. This
  includes neutral pairs. At equal ranks $N$ the entire index
  agrees below $x^{N+1}$ with the infinite-rank zero-flux answer.
* At $N_1=N_2=N$, $k_1=k_2=g>0$ and $(T_1,T_2)=(1,-1)$, the
  **first nonzero exponent** is
  $2+3g/2+\max(N,g)$.
  For $N\ge g$ its character is
  $\operatorname{Sym}^{N}\mathbf 2_A\otimes \operatorname{Sym}^{N-g}\mathbf 2_B$.
  Here $\mathbf 2_A,\mathbf 2_B$ are the doublets of the scalar
  arrows with first-node charge $+1,-1$, respectively.
  [The small-rank answer and direct checks](positive.md) include
  the change at $N=g$.

Under the [positive-node change of frame](page.md) these equal
levels give $(3g,-g)$, ranks $(N,N+g)$ and charges $(-1,-3)$.
Here $n_2/n_0=1/2$, forbidden for the [smooth central D2](massive.md).
The index detects a charged sector whose first exponent grows
with rank. No supergravity solution or duality is assumed in
computing the equal-level integral. In fact the [shifted
dictionary](page.md) gives $n_2^2-2n_0n_4=-g^2/3$ for these
particular ranks. They lie outside the smooth branch of
[the period equations](periods.md). For equal ranks in the
$(3g,-g)$ frame this invariant is $11g^2/3$, positive. Their
positive-level frame has ranks $(N+g,N)$ so the uniform bound in
§3 applies.

## 1. Exact replacement of the two zero-block integrals

For a fixed flux let $r_i$ count the nonzero colours of node $i$.
The zero block has rank $N_i-r_i$. For a unitary group $U(R)$
let $I_R$ be normalized Haar integration. Let $I_\infty$ be the
symmetric-function inner product, defined by orthonormal Schur
functions in the positive and inverse holonomies. On a pair
$s_\lambda,s_\mu$ of Schur functions,

$$
 I_R(s_\lambda s_\mu^*)-I_\infty(s_\lambda s_\mu^*)
 =-\mathbf1_{\lambda=\mu}\mathbf1_{\{\ell(\lambda)>R\}} .
$$

Here $\ell(\lambda)$ is the number of rows. The identity follows
by unitary character orthogonality and vanishing of longer
partitions. The integrand is lifted to symmetric functions by the
letter expansion **before** specializing to $R$ variables.
A nonzero difference needs at least $R+1$ fundamental and
$R+1$ antifundamental endpoints. At equality only the single
column is subtracted.

For the two zero blocks, expand each Haar functional as
$I_\infty+(I_R-I_\infty)$. We need the term with two stable
integrals, the two terms with a single difference, and the term
with both differences. The following completion of the square
is the coefficientwise form of [Kim (3.3)–(3.9)](https://arxiv.org/abs/0903.4172)
and [Imamura, Yokoyama and Yokoyama (33)–(43)](https://arxiv.org/abs/1102.0621).
It keeps the finite-rank differences.

For each positive Fourier mode $n$ use $Z_i$ for the $n$th
power sum of the zero-block holonomies of node $i$. Write $S_i$
for the corresponding sum on nonzero colours, weighting a flux
$m$ by $x^{n|m|}$. A star inverts holonomies only. If $a,b$
are the flavour Cartan fugacities, let

$$
 f_+=\frac{x^{n/2}(a^n+a^{-n})-x^{3n/2}(b^n+b^{-n})}{1-x^{2n}},
 \qquad f_-= f_+\big|_{a\leftrightarrow b}.
$$

In the exponent of the multiparticle integrand the terms
involving zero blocks, together with the paths through zero
on nonzero colours, are

$$
 \frac1n\left[
 Z_1Z_1^*+Z_2Z_2^*
 -(Z_1+S_1,\ Z_2+S_2)
 \begin{pmatrix}1&-f_+\\-f_-&1\end{pmatrix}
 \binom{Z_1^*+S_1^*}{Z_2^*+S_2^*}
 \right].
$$

Subtract the added paths through zero from the original charged
factors. Between nonzero fluxes $m,m'$ the remaining exponent
uses $x^{n|m-m'|}-x^{n(|m|+|m'|)}$ for matter. The root term
has the opposite sign with the equal-flux Haar term omitted.
These factors, including the charged Haar measures, separate
positive from negative fluxes.

In a stable integral the $Z_i$ have complex Gaussian moments
with variance $n$. Indeed expanding the Schur Cauchy identity
in power sums gives norm squared
$\prod_n n^{p_n}p_n!$ for multiplicities $p_n$ of the modes,
with distinct lists orthogonal. Thus integrating both stable
blocks removes the whole square and gives

$$
 \prod_{n\ge1}(1-f_+ f_-)^{-1}
$$

with $f_\pm$ evaluated at that mode. The shifts in this formal
Gaussian calculation can also be checked by expanding in the
$S_i$ and contracting the moments. All coefficients at fixed
degree use finitely many modes.

With $m_{i,j}$ the flux at colour $j$ of node $i$, the combined
Gauss law requires $k_1 T_1+k_2 T_2=0$. Write $c$ for the
positive part of this weighted sum before cancellation,

$$
 c=\sum_{\substack{i=1,2,\ j\ \mathrm{at\ node}\ i\\
                       \mathrm{positive\ flux\ colours}}}
     k_i\max(m_{i,j},0)
 =\frac12\sum_{\substack{i=1,2,\ j\ \mathrm{at\ node}\ i\\\mathrm{colours}}}
      k_i|m_{i,j}|.
$$

For any nonzero flux $c>0$. A common rotation of the positive
colours sees the uncompensated charge $c$, so the term with
two stable integrals vanishes. If just node two is integrated
stably, the displayed exponent instead becomes

$$
 \frac1n\left[Z_1Z_1^*
 -(1-f_+f_-)(Z_1+S_1)(Z_1^*+S_1^*)\right].
$$

In particular the **only** remaining sources joining the two
signs are at node one. The exchanged statement holds at node two.

## 2. Bounding each finite-rank term

At thresholds $j\ge1$, $\sigma=\pm1$, use the counts
$u_j^\sigma,v_j^\sigma$ from [the unequal-rank proof](unequal.md)
and put $w_j^\sigma=v_j^\sigma-u_j^\sigma$, $d=N_2-N_1$.
The bare exponent is $\epsilon_0$ below. Define $L$ as the
extra gap cost beyond crossing the first cut on each side,

$$
\begin{aligned}
 \epsilon_0&=
 \sum_{\substack{\sigma=\pm1,\ j\ge1\\\mathrm{signed\ flux\ thresholds}}}
 w_j^\sigma(w_j^\sigma-d),\\
 L&=
 \sum_{\substack{\sigma=\pm1,\ j\ge1\\\mathrm{signed\ flux\ thresholds}}}
 2(j-1)(k_1u_j^\sigma+k_2v_j^\sigma)
 =\sum_{\substack{i=1,2,\ j\ \mathrm{at\ node}\ i\\\mathrm{colours}}}
 k_i|m_{i,j}|(|m_{i,j}|-1).
\end{aligned}
$$

To see the cost, dot the required electric charges $k_i m_{i,j}$
with $\operatorname{sgn}(m_{i,j})$ and with
$m_{i,j}-\operatorname{sgn}(m_{i,j})$. These give $2c$ and $L$.
Both functions are nondecreasing and sum to the flux. A unit
transfer between fluxes therefore costs at least the sum of
their two absolute differences, equal to the flux gap.
Paths routed through zero obey the same bound by splitting at
zero. A mode $n$ counts with multiplicity $n$.

**Both differences.** Every zero endpoint costs at least $1/4$
of an exponent. A zero-to-zero letter costs at least $1/2$.
An edge from zero to a charged colour costs at least one,
leaving $3/4$ for its sign change after the endpoint charge,
and its full cost beyond the first cut. An edge between two
charged colours can pay the full sign change. Thus the total
exponent obeys

$$
 \Delta+J_3\ \ge\
 \frac{N_1+N_2-r_1-r_2+2}{2}
 +\frac32 c+\epsilon_0+L.
 \tag{1}
$$

**Only node one differs.** In the last square of §1 a pair
of zero endpoints costs at least one, since its coefficient
is $f_+ f_-$. Each $S_1$ or $S_1^*$ costs at least one.
For a zero-to-source term assign $1/2$ to the zero endpoint
and $1/2$ to the source. A two-source term has at least the
same allowance per source. The extra gap $L$ remains available.
There must be at least $c$ source units from each sign, since
the charged factors conserve total charge for each sign
separately. Moreover the entire charge on the nonzero colours
of node two has to pass through matter **within each sign**.
This costs at least $k_2/2$ times the sum of absolute fluxes
there, in addition to gaps. With $W_i$ the absolute flux sum
at node $i$, one obtains

$$
 \Delta+J_3\ \ge\
 N_1-r_1+1+c+k_2 W_2/2+\epsilon_0+L .
 \tag{2}
$$

Interchanging the nodes gives the other single difference.

## 3. Uniform vanishing below a rank-dependent degree

Since $r_1+r_2\le2c$, (1) gives the mean rank plus
$1+c/2+\epsilon_0+L$. In (2),

$$
 c/2-r_1+k_2W_2/2
 \ \ge\ (r_1+r_2)/4-r_1+r_2/2
 =3(r_2-r_1)/4.
$$

Use $\lambda=0,3/4,-3/4$ for the double difference, node one
alone and node two alone. Each bound is at least

$$
 \min(N_1,N_2)+1+c/2+\epsilon_0+L+\lambda(r_2-r_1).
$$

Since $r_2-r_1=w_1^++w_1^-$, each cut in the last three terms
contributes at least

$$
 (w_j^\sigma)^2-
 \big(|d-\lambda\mathbf 1_{\{j=1\}}|-2(j-1)\big)|w_j^\sigma|.
$$

At $d=0$ this is nonnegative by integrality. At fixed $d$ the
possible loss is bounded independently of all fluxes by

$$
 \frac12\sum_{\substack{j\ge1\\\mathrm{absolute\ flux\ thresholds}}}
 \max\{0,|d|+\tfrac34\mathbf1_{\{j=1\}}-2(j-1)\}^2 .
$$

This follows by completing the square for the two signs. There
are finitely many nonzero summands. Since $c$ bounds the total
absolute flux, even summing all magnetic sectors preserves the
vanishing at every fixed exponent for sufficiently large ranks.
For the zero sector a finite-rank difference costs at least
$\min(N_1,N_2)+1$ from zero-to-zero letters. This proves the
claimed stable answer by formal character orthogonality,
without a saddle assumption.

There is a conditional consequence for opposite levels
$(k+h,-k)$ with $k,h>0$ and $h$ not dividing $k$.
Write $k=h\ell+r$ with $0<r<h$. Apply the inverse
[rank and level step](page.md) $\ell+1$ times. It dualizes a
strictly negative level at each step and ends at $(r,h-r)$.
All rank shifts are independent of the common large rank at
fixed initial difference. Under the index duality, with its
induced map on topological sources, **no nonzero topological
charge survives at fixed exponent**. Indeed the source map
is unimodular. If $r=0$, the last permitted step instead gives
a zero level. The proof for positive levels then fails precisely
at $c>0$. [The light sector](unequal.md) gives an explicit
nonvanishing answer in that case.

## 4. Sharp result for $k_1=k_2=g$, $T_1=1$, $T_2=-1$

Let $i$ be the absolute negative flux at node one and $j$ the
positive flux at node two. Then

$$
 W_1=1+2i,\quad W_2=1+2j,\quad c=g(1+i+j),\quad
 \epsilon_0\ge |j-i-1|+|j-i+1|=2\max(1,|i-j|).
$$

The last inequality uses $w^2\ge|w|$ on each cut. Formula (1)
and $r_1+r_2\le2+2i+2j$ give

$$
 \Delta+J_3\ge N+3g/2+2+(3g/2-1)(i+j).
$$

For (2) the two signs must both occur at node one, so $i\ge1$.
Using $r_1\le1+2i$ gives

$$
 \Delta+J_3\ge N+3g/2+(g-2)i+2gj+\epsilon_0+L.
$$

The last four terms exceed two. For $g=1$ their sum is at least
$2\max(1,|i-j|)-(i-j)+j+L$. If any flux has magnitude
above one, $L\ge2$, and the first three terms are at least
one. The same conclusion holds for $g\ge2$. Otherwise
$\epsilon_0=2+2(i-j)^2$, so the strict inequality follows
from $2(i-j)^2-(i-j)+j>0$ for $i\ge1$. Exchanging the two
nodes and reversing the flux signs gives the other strict
inequality.

Thus saturation requires $i=j=0$ and **both** differences.
There is one positive unit at node one and one negative unit
at node two, with $N-1$ zero colours at each. Equality in (1)
requires exactly $N$ endpoints of each orientation at each zero
block. Each sign-change unit has to cost $3/4$ beyond its
zero endpoint. Only the broken vector roots to zero can do
this. A direct transfer from positive to negative costs two
for two sign units, strictly above $3/2$. The charges now fix
the complete content,

| factor | multiplicity |
|---|---:|
| vector from the positive unit to the first zero block | $g$ |
| vector from the second zero block to the negative unit | $g$ |
| forward zero-block scalar $A$ | $N$ |
| reversed zero-block scalar $B$ | $N-g$ |

For $N\ge g$ the two missing Schur columns have signs $(-1)^2$.
The two exterior vector factors have signs $(-1)^{2g}$.
Alternation at both ends of a bosonic scalar array leaves
its flavour indices symmetric. The two character factors are
therefore $\operatorname{Sym}^N\mathbf2_A$ and
$\operatorname{Sym}^{N-g}\mathbf2_B$, each once. Explicitly
the sign representation of the permutation group on the
$N$ endpoints restricts to the product of signs on the scalar
and vector subsets. On the vector subset that sign is already
provided. On the scalar subset the two gauge signs multiply to
the trivial representation. This proves the multiplicity,
including the case $g=N$ where the saturated columns occur
only in the subtractions. For $g>N$ use the
[direct minimal-gap calculation](positive.md).
