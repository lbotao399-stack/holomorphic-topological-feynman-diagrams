# Scalar classes, ABJM and the massive IIA deformation

**[P+C]** Two computations meet in the dressed scalar sector.
The perturbative holomorphic–topological differential gives the
matrix F-term ideal exactly. Magnetic sectors require additional
physical input. With the monopole prescription of
[Cremonesi, Mekareeya and Zaffaroni](https://arxiv.org/abs/1607.05728)
(CMZ), one can now evaluate the symmetric-product sum without
assuming their conjecture (4.50). For unequal levels an independent
index computation detects a charged sector even at equal ranks.

## 1. What the graph expansion proves

Use the $H=T=1$ [gauge and matter interaction](../../../papers/unified/sections/s13_three.tex)
with the extra term $-W(\phi)$, where $W$ is invariant and has no
derivatives. In the relative complex take gauge invariants, with
the constant ghosts omitted. For the subalgebra of classes admitting
representatives made entirely of undifferentiated scalars,
the result is

$$
\boxed{\displaystyle
 \mathbb C[\phi]^{G_{\mathbb C}}/
 \left((\partial W)\cap\mathbb C[\phi]^{G_{\mathbb C}}\right)
\, [[\hbar]] .}
$$

Here $G_{\mathbb C}$ is the complexified compact gauge group,
$(\partial W)$ denotes the ideal of all scalar derivatives of
$W$, and $\hbar$ records loop order.

* Give $\mathbf B,\psi$ weight one and ghosts and scalars
  weight zero, including their jets. Each contraction consumes
  one unit and each interaction supplies at most one. The
  [graph bounds](../../foundations/bv/marked/anomalies.md)
  at loop order $n$ are $1-n$ on the curvature, $w-n$ on an
  insertion of weight $w$, and $w_1+w_2-n$ on a marked product.
  Odd loop orders vanish. Thus the gauge-invariant classical
  vertex solves the local quantum equation, scalar invariants
  are closed, and their product is ordinary multiplication.
* Project a boundary onto undifferentiated scalars. Each
  positive loop contributes at least $n$ holomorphic derivatives.
  At tree level the only substitution contributing to this
  projection is $\psi_i\mapsto-\partial W/\partial\phi^i$,
  with $i$ a scalar component label. This proves containment
  in the displayed ideal coefficient by coefficient.
* Conversely write an invariant in the ideal as
  $f^i\,\partial W/\partial\phi^i$. Compact averaging on a
  finite-degree polynomial presentation makes $f^i$ equivariant.
  Then $-f^i\psi_i$ is a primitive. Its gauge terms cancel and
  its weight one excludes every loop correction.

This is a statement about the image of scalar polynomials in
bulk cohomology. It does not construct the magnetic disorder
insertions.

## 2. Opposite levels at finite rank

Take $U(N_1)_{k_1}\times U(N_2)_{k_2}$ and the nonzero conifold
quartic [used in the matrix proof](baryons.md). Use CMZ (4.43)–(4.56).
For each integer flux $m$ let $r_m,\widetilde r_m$ be its two
multiplicities. Only equal-flux blocks of matter are massless.
Opposite arrow weights cancel the one-loop electric shifts.
The character required of the dressing in that block is

$$
  (\det g_L)^{k_1m}(\det g_R)^{k_2m},\qquad
  m(k_1r_m+k_2\widetilde r_m)=0 .
$$

The second equality is the action of the simultaneous centre.
Take both levels nonzero. With scalar trial $R=1/2$, the bare
monopole charge (4.54), grouped by the multiplicities, is

$$
R_{\rm bare}=-\sum_{\substack{m<n\\\mathrm{flux\ values}}}
 (r_m-\widetilde r_m)(r_n-\widetilde r_n)(n-m).
$$

Indeed a pair of distinct fluxes has matter multiplicity
$r_m\widetilde r_n+r_n\widetilde r_m$ and vector multiplicity
$r_mr_n+\widetilde r_m\widetilde r_n$.

For $k_1=-k_2=k$, each $m\ne0$ has equal multiplicities, so
$R_{\rm bare}=0$ even with excess zero-flux colours. The scalar
weight at that block is $km$ per colour. The remaining zero block
contributes its smaller rank by [the trace argument](baryons.md).
Set $N=\min(N_1,N_2)$, and impose the ABJ supersymmetry condition
$|N_1-N_2|\le |k|$ for the physical interpretation.

Let $t$ count $2R$, $x,y$ the two flavour Cartans and $z$
the sum of the paired fluxes. The coefficient of $\nu^N$ in

$$
\begin{aligned}
 &\prod_{m\in\mathbb Z}
 \left(\sum_{\substack{r\ge0\\\mathrm{multiplicity}}}
 (\nu z^m)^r g_r(t,x,y;rkm)\right)\\
 &\qquad=\exp\left(\sum_{\substack{j\ge1\\\mathrm{cycle\ lengths}}}
 \frac{\nu^j}{j}
 \sum_{\substack{m\in\mathbb Z\\\mathrm{fluxes}}}
 z^{jm}g_1(t^j,x^j,y^j;km)\right)
\end{aligned}
$$

is the refined Hilbert series. The term at $r=0$ is one.
The equality follows by the [all-rank baryon theorem](baryons.md).
The inner series at $j=1$ counts exactly the monomials on
$\mathbb C^4/\mathbb Z_{|k|}$ with weights $(1,1,-1,-1)$, graded
also by relative charge divided by $k$. This proves the counting
step of CMZ Appendix A. The formula concerns graded dimensions.
Products of disorder operators require additional information.

## 3. Nonzero level sum

In the $\mathcal N=2$ theory of
[Gaiotto and Tomasiello, (3.10)](https://arxiv.org/abs/0901.0969)
fix a nonzero conifold coupling. Their proposed Romans mass
integer is $k_1+k_2$. If the levels have the same sign, no
nonzero flux block is possible. For opposite signs order the
nodes so $|k_1|>|k_2|$ and write $h=k_1+k_2\ne0$.

By the [rectangular theorem](rectangular.md), a nonzero scalar
block is possible only when

$$
\boxed{\displaystyle
 (k_1,k_2)=h(\ell+1,-\ell),\qquad
 (r_m,\widetilde r_m)=s_m(\ell,\ell+1),\qquad
 \ell,s_m\in\mathbb Z_{>0}.}
$$

Indeed the reduced positive ratio of the two ranks must consist
of consecutive integers. Conversely for every such pair the
block contributes exactly one singlet. It is $\Delta_A^{hm}$
for $hm>0$ and $\Delta_B^{-hm}$ for $hm<0$, of field degree
$|hm|s_m\ell(\ell+1)$. For absent nonzero blocks set $s_m=0$.
The ranks must suffice for all blocks simultaneously. The
zero-flux block is unrestricted.

For example, in $U(2)_2\times U(2)_{-1}$ take flux
$((1,0),(1,1))$. The unbroken groups on the unit flux are
$U(1)\times U(2)$. With $i=1,2$ a right colour label write
$(A_j)_i$ for the surviving row covectors. The dressing is

$$
 (A_1)_1(A_2)_2-(A_1)_2(A_2)_1,\qquad
 R_{\rm bare}=(0+0+1+1)-1-0=1,\qquad
 R_{\rm dressed}=1+2\cdot\frac{1}{2}=2 .
$$

At equal ranks $N\ge2$ the zero block for this flux has ranks
$(N-1,N-2)$. There are $N-2$ mesonic colours left. At $N=1$
there is no such flux. Thus the extrapolation to a purely
mesonic symmetric product in CMZ footnote 13 misses this sector
when applied to the full dressing prescription. The
[localized index](massive.md) checks its leading contribution
without assuming a monopole Hilbert series.

## 4. Closed sum for all multiplicities

Let $s$ be the sum of the $s_m$ over nonzero fluxes. For each
sign $\sigma=\pm1$ let $u_j^\sigma$ count the copies with
$\sigma m\ge j$ for $j\ge1$, so $u_1^++u_1^-=s$. The two
topological charges are $\ell$ and $\ell+1$ times

$$
 \sum_{\substack{m\ne0\\\mathrm{fluxes}}}m s_m
 =\sum_{\substack{j\ge1\\\mathrm{flux\ thresholds}}}
 (u_j^+-u_j^-).
$$

The zero-flux rank difference is $N_1-N_2+s$. The nonzero
differences are $-s_m$. The sum in §2 gives

$$
\begin{aligned}
 R_{\rm bare}
 &=(N_1-N_2+s)\sum_{\substack{m\ne0\\\mathrm{fluxes}}}|m|s_m
 -\sum_{\substack{m<n,\ mn\ne0\\\mathrm{flux\ pairs}}}
    s_m s_n |m-n|\\
 &=\sum_{\substack{\sigma=\pm1,\ j\ge1\\\mathrm{signs,\ thresholds}}}
 u_j^\sigma(u_j^\sigma+N_1-N_2).
\end{aligned}
$$

For the second line use $|m|+|n|-|m-n|=2\min(|m|,|n|)$
for like signs and zero otherwise. Adding the field degree to
$2R_{\rm bare}$ gives the exponent of $t$,

$$
2R_{\rm dressed}=
\sum_{\substack{\sigma=\pm1,\ j\ge1\\\mathrm{signs,\ thresholds}}}
 2u_j^\sigma(u_j^\sigma+D),\qquad
 D=N_1-N_2+\frac{|h|\ell(\ell+1)}{2}.
$$

Let $z$ count the integer in the first display of this section.
A nonincreasing sequence with first entry $a>0$ uses the value
$a$ at least once and each of $1,\ldots,a-1$ any number of times.
The generating function for the positive sequence is therefore

$$
 F_0(t,z)=1,\qquad
 F_a(t,z)=\frac{z^a t^{2a(a+D)}}
 {\displaystyle\prod_{j=1}^a(1-z^j t^{2j(j+D)})}\quad(a>0).
$$

For the negative sequence substitute $z^{-1}$. The full result
of this prescription, for $D\ge0$, is

$$
\boxed{\displaystyle
 \sum_{\substack{a,b\ge0,\ s=a+b\\
       \ell s\le N_1,\ (\ell+1)s\le N_2\\\mathrm{signed\ multiplicities}}}
 F_a(t,z)F_b(t,z^{-1})\,
 g_{\min(N_1-\ell s,N_2-(\ell+1)s)}(t,x,y;0) .}
$$

Here $a,b$ are scalar multiplicities. For $D<0$ and capacity
at least one, the sequence with value one repeated arbitrarily
often gives zero or negative trial degree per step. The same
fluxwise formula then has no ordinary unrefined Hilbert expansion
in this grading. Extra infrared input is required. In all cases
the formula presupposes the CMZ lattice of sectors and residual
superpotential. It does not exclude a dynamical restriction of
that lattice in other theories.

For $(k_1,k_2)=(2,-1)$ the two first examples are

$$
\begin{aligned}
 H_{1,2}&=g_1(t,x,y;0)+
 \frac{zt^2}{1-zt^2}+\frac{z^{-1}t^2}{1-z^{-1}t^2},\\
 H_{2,2}&=g_2(t,x,y;0)+
 \frac{zt^4}{1-zt^4}+\frac{z^{-1}t^4}{1-z^{-1}t^4}.
\end{aligned}
$$

The first agrees with CMZ (4.69)–(4.73), counting the origin
once. The second is tested in the index. The [replay](flux.py)
compares the closed sum with the original pairwise absolute
values and explicitly enumerated fluxes. See [output](flux.log).
