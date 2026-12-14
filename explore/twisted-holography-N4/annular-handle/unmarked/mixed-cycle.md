# Integrating the mixed complex at an acyclic reference

We give an open-string calculation of the
[frame-invariant source](frame-descent.md). It starts with an
invertible constant auxiliary differential. Integrate **all** the
mixed modes, using the Koszul heat operator below while retaining
the D3 fields as backgrounds. The auxiliary self fields can also
propagate. The ultraviolet limit of the resulting connected
cycles is independent of the ratios of the regulating times.
In the infrared limit the very same cycles instead give the
[ordered point determinant](../perpendicular/all_tags.md).
At finite time the difference has a nonzero absolute cohomology
test already on affine tags.

This is an explicit choice of open graph integral and of its
normalization. It changes the order of elimination in the
[local obstruction](local-descent.md). That calculation starts
from the split object and retains mixed point variables until
the final Berezin integral. Here the constant differential pairs
those variables already in the propagator. This distinction will
be visible in the auxiliary block characters. Closed fields are
absent in this calculation. In particular the argument does not
infer a choice of charge or a regulator from the source-free
punctured bulk.

## Acyclic contraction and connected graphs

Use the [transverse sheaves and mixed pairing](../perpendicular/README.md).
Write $E=E_+\oplus E_-$ with both ranks $k$. Take
$\delta:E_-\to E_+$ to be the identity in the chosen bases
and $s:E_+\to E_-$ its reverse. Extend by zero, so
$\delta s+s\delta=1$, $s^2=\delta^2=0$. The auxiliary background
is $\delta+t m(w)$ with $t$ a formal scalar and $m$ another
one-way block. The background squares to zero, and the
perturbation is holomorphic. As usual put
$P(z)=m(-z)^{\mathsf T}$ on scalar arguments $z$. Use full matrix
colors of size $N$.

On a homogeneous column $X$ from the auxiliary object to D3 the
reference differential contains $-(-1)^{|X|}X\delta$. On the
reverse row it contains left multiplication by $\delta$. Use the
following contractions on columns, rows and auxiliary endomorphisms,
respectively, writing $X$ for each argument.
$$
           (-1)^{|X|} Xs,\qquad sX,\qquad
           \frac12\big(sX+(-1)^{|X|} Xs\big).                 \tag{1}
$$
Their anticommutators with the reference differentials equal
one. Indeed in each case the terms acting on other factors
anticommute with the contraction. The terms on the same factor
give $\delta s+s\delta$. The two odd summands in the last
contraction anticommute, so all three square to zero. Cyclicity
of the graded trace gives the adjointness rule
$\langle hX,Y\rangle=(-1)^{|X|}\langle X,hY\rangle$
for these contractions $h$. On a column the product of its
contraction after the tag perturbation is $Xm s$, with positive
sign. This acts on the plus input by $m^{\mathsf T}$ in column
coordinates and vanishes on the minus input.

Use the cyclic kinetic action and cubic. Include the D3
superfield as a background in the mixed differential, as
specified below. Feed only the one-way tags into external
auxiliary slots. Allow arbitrary internal auxiliary self lines
with (1), with any spatial regularization preserving the block
labels. Divide out all graphs with no mixed lines, equivalently
normalize by the contribution at $N=0$ in this integration.
The D3 action itself is held fixed.

**All surviving connected graphs are single mixed cycles.**
For the count let $M$ be the number of vertices with two mixed
inputs, $A$ the number of pure auxiliary vertices and $E_a$
the number of auxiliary self edges. There are $M$ mixed edges
since no mixed argument is external. If $t_0$ is the number of
tag inputs, balance of the two block phases requires
$$
              t_0=M+E_a.                                     \tag{2}
$$
Each contraction supplies exactly one reverse block $s$,
including either summand on an auxiliary edge. Ordinary matrix
contractions and the spatial regulators are neutral. Each tag
must offset one such block. There can be at most one tag at
a cubic vertex because two adjacent one-way blocks multiply
to zero, including cyclic adjacency. Thus $t_0\le M+A$.
If $M_a\le M$ of the mixed vertices have an auxiliary third
slot, counting all such slots gives
$$
       2E_a+t_0=M_a+3A,\qquad
       3t_0=2M+M_a+3A .
$$
Here a possible D3 third slot is included to check that treating
it separately as a vertex would not add terms. In fact each
mixed vertex having a D3 third slot supplies **no tag**, so
$t_0\le M_a+A$. The displayed identities force $M_a=M$ and
$t_0=M+A$. Every mixed vertex carries an external tag. Pure
auxiliary components have no way to connect to such vertices
and cancel by the normalization. The D3 dependence resides in
the background-dependent heat operator. This argument includes
arbitrary auxiliary self contractions without needing a value
for any vacuum diagram in that sector.

For a connected cycle of length $l$ write $C_l$ for the
regulated supertrace of the tag and propagator factors around
it. The normalized generating series is
$$
       Z(t)=\exp\left(\sum_{l\ge1}
                \frac{(-1)^{l+1}}{l}t^l C_l\right).            \tag{3}
$$
To fix signs, on a finite spatial basis a column of even
spatial degree in the plus block has odd coefficient and an
odd integrating partner. Its Gaussian ratio is a determinant
with the [constant mass sign](../perpendicular/README.md#4-auxiliary-tags-and-the-relative-character).
Odd spatial degree gives the inverse determinant in the formal
bosonic Gaussian. Thus the logarithm has the displayed sign,
with a supertrace on the spatial factor. Equivalently expand
the logarithmic derivative of the determinant ratio as a
geometric series and integrate in $t$ from zero. The directed
cycle has divisor $l$, with the two orientations of dual
variables already paired in the bilinear Gaussian.
For infinite spatial modules we define each connected trace by
the convergent diagonal sum below. A common positive time per
propagator gives (3) directly. We also evaluate each labeled
cycle with independent times, to test the limiting prescription.

## Koszul heat operator on the mixed column

Use $x_1,x_2$ for tangent coordinates and $w_1,w_2,w_3$ for
normal ones. The ordinary polynomial column is
$K_x^\vee\otimes K_w$ before the color and auxiliary factors.
On the dual tangent Koszul complex use wedge generators $\eta_a$
and on the normal complex wedge generators $e_i$ with
contractions $\theta_i$. The spatial differential and the
numerator of its Euler contracting homotopy are
$$
 d=\sum_a x_a\eta_a+\sum_i w_i\theta_i,\qquad
 h_0=\sum_a\partial_{x_a}\partial_{\eta_a}
                  +\sum_i e_i\partial_{w_i}.
$$
The dual tangent convention fixes the top constant as the
cohomology generator of degree two. Write $C(x,\theta)$ for
the odd D3 superfield and $Q_0 C=C^2$ for its classical variation.
On the universal module the differential $d+C-Q_0$ squares
to zero by graded multiplication. Adding the reference block
differential on columns preserves this identity. The heat
generator is
$$
                     L=[d+C-Q_0,h_0]
$$
with the graded bracket. The reference block term commutes in
the graded sense with $h_0$. Thus $L$ commutes with the full
reference differential and the algebraic contraction (1).
For a time $u>0$ put $K_u=\exp(-u L)$ on columns and use its
transpose on the dual rows. Smoothing (1) by $K_u$ gives a
propagator whose anticommutator with the reference differential
is exactly the heat edge $K_u$.

The $d$ contribution to $L$ counts the tangent polynomial degree
plus two minus the tangent exterior degree, and adds the normal
polynomial and normal exterior degrees. The remaining terms are
$$
      \sum_i [e_i,C]\partial_{w_i}
               +\sum_a \partial_{\eta_a}(\partial_{x_a}C)
$$
where the last product is operator composition. This follows
from the graded Leibniz rule, using the independence of $C$
from $w$ and $\eta$. Terms with any contraction of an exterior
generator strictly lower exterior degree and cannot occur on a
diagonal because all tag factors preserve it. The surviving
terms involving positive powers of $x$ strictly raise tangent
Taylor order and likewise drop out. This argument works before
taking a trace limit, by triangularity. In particular the
relevant part of $[e_i,C]$ is the scalar matrix $\gamma^i$ at
$x=0$. Write these three matrices as $A,B,C_3$, temporarily
distinguishing the last from the superfield.

The tangent factor on a whole cycle with $q=\exp(-\sum_j u_j)$
has supertrace $(1-q)^2/(1-q)^2=1$. The normal exterior factor
is $(1-q)^3$. On the normal polynomials the remaining operator
on edge $j$ is
$$
 K_j=q_j^{E_w}
          \exp\left(-(1-q_j)\sum_i\gamma^i\partial_{w_i}\right),
 \quad q_j=e^{-u_j},\qquad E_w=\sum_i w_i\partial_{w_i}.        \tag{4}
$$
Differentiate the right side in $u_j$ using
$[E_w,\partial_{w_i}]=-\partial_{w_i}$ to verify the heat
equation and the identity initial condition. No commutativity
of the three matrices is used. The traces of polynomial tags
against these operators converge absolutely at positive total
time. In a diagonal term the total derivative count in (4)
must equal the fixed normal degree contributed by the tags.
The coefficient at a given Taylor order is bounded by a
polynomial in that order times the geometric damping from
$q=\prod_j q_j<1$. Tangent jets may also be treated first at
finite degree since the diagonal uses only their constant term.

## Exact trace at arbitrary times

In (4) replace the three matrices on each edge by a fresh triple
$a_j$ of commuting indeterminates. Let $\mathcal S$ send a product
$\prod_{j=1}^l f_j(a_j)$ to
$$
        \operatorname{Tr}_N\big(
          \operatorname{Sym}f_1(\gamma)\cdots
          \operatorname{Sym}f_l(\gamma)\big)
$$
and extend linearly. Here $\operatorname{Sym}$ replaces a monomial
by the average over all distinct orders of its indicated matrices.
Since only the joint derivatives on a *single* edge were expanded
as a power in (4), this restores exactly the original ordered
color trace.

Define $b_1,\dots,b_l$ by the cyclic equations
$$
            b_{j+1}=q_j b_j+(1-q_j)a_j,\qquad b_{l+1}=b_1 .
$$
For $0\le q_j\le1$ and $q<1$ they have a unique solution,
$$
             b_j=\sum_i r_{ji}a_i,\qquad
 r_{ji}=\frac{(1-q_i)\prod_{i<h<j}^{\rm cyclic}q_h}{1-q}.
                                                               \tag{5}
$$
The cyclic product uses the edges strictly between $i$ and the
next occurrence of $j$, all other edges if $i=j$. The coefficients
are nonnegative and each row sums to one.

**Cycle formula.** For the trace with each tag followed by
the heat of the same index,
$$
                  C_l=\mathcal S\operatorname{Tr}_k
                             (P(b_1)\cdots P(b_l)).             \tag{6}
$$
Indeed with commuting $a_j$ the heat is pullback by
$w\mapsto q_j w-(1-q_j)a_j$. Their composition around the
trace is $w\mapsto qw-(1-q)b_1$ with fixed point $-b_1$.
A product of a polynomial $F(w)$ and pullback by
$w\mapsto qw+(1-q)v$ has ordinary Taylor trace
$F(v)/(1-q)^3$. For $F=w^\alpha$ the monomial diagonal gives
$$
 ((1-q)v)^\alpha
 \sum_{n\ge\alpha}\binom{n}{\alpha}q^{|n|-|\alpha|}
              =\frac{v^\alpha}{(1-q)^3}.
$$
Multi-indices are compared entrywise. This also proves the
fixed-point assertion without any diagonalizability assumption.
The exterior supertrace cancels the denominator. The tag
multipliers along the orbit at that fixed point are precisely
$m(-b_j)^{\mathsf T}=P(b_j)$. Restoring colors gives (6).
The formula extends continuously to zero individual times
provided at least one time remains positive.

## The two limits

In the infrared limit, with each $q_j$ tending to zero,
$b_{j+1}=a_j$ in the limit. In (6) the color factors thus have
a one-step cyclic shift, which does not change the trace.
Summing over the auxiliary indices gives
$$
 C_l^{\rm IR}=\operatorname{Tr}_{kN}
                  ((\operatorname{Sym}P(\gamma))^l),\qquad
 Z^{\rm IR}(t)=\det(I+t\operatorname{Sym}P(\gamma)).            \tag{7}
$$
Symmetrization in (7) is performed entry by entry. The coefficient
of $t^{kN}$ is exactly the ordered mixed point integral.

In the ultraviolet limit take $U=\sum_i u_i$ to zero with
$u_i\ge0$. Every row of (5) tends to a common convex combination
in the following precise sense. Put $v_i=(1-q_i)/\sum_h(1-q_h)$.
The products in (5) are between $e^{-U}$ and $1$. Dividing by
their weighted average, which is $(1-q)/\sum_h(1-q_h)$, gives
$$
                     \sum_i|r_{ji}-v_i|\le e^U-1 .
$$
The polynomial in (6) is uniformly continuous coefficientwise
on the compact set of stochastic matrices. Replacing each row
by $v$ therefore has vanishing error at each fixed $l$. For
any polynomial $f$ the exact identity
$$
       \mathcal S f\left(\sum_i v_i a_i\right)
                        =\operatorname{Tr}_N\operatorname{Sym}f(\gamma)
$$
holds for every such $v$. In fact for a power of a linear form
the ordered product is now a product of powers of the *same*
matrix. Apply the multinomial theorem and $\sum v_i=1$,
then polarize. Hence the limit is independent of all time
ratios, including ratios tending to zero. It equals the answer
at any positive total time placed on one edge only.
We obtain
$$
 \begin{aligned}
 C_l^{\rm UV}&=\operatorname{Tr}_N\operatorname{Sym}
                              \operatorname{Tr}_k(P^l)(\gamma),\\
 Z^{\rm UV}(t)&=\exp\operatorname{Tr}_N\operatorname{Sym}
                           \big(\log\det(I+tP)\big)(\gamma).
 \end{aligned}                                                  \tag{8}
$$
All flavor products and the logarithm in (8) are taken on the
commuting polynomial ring, before the indicated symmetrization.
Both limits hold as formal series in $t$ by the finite number
of partitions of any given order. At finite time and in either
limit the coefficients are cycles. They are invariant polynomials
of the three scalar matrices, on which positive fans vanish
and the classical gauge variation is a simultaneous conjugation.

## Independence of the smooth cutoff profile

Both limits persist if each edge independently uses
$\chi_j(u_j L)$ for a smooth compactly supported function on
the real line with $\chi_j(0)=1$. This gives a finite Taylor sum
for every regulated trace. In particular the ultraviolet
selection does not rely on setting all the time on a single edge.

To see finiteness, first discard the strictly triangular terms
as before. On this diagonal part $L=E+G$ where $E$ is the full
Euler count and $G=\sum_i\gamma^i\partial_{w_i}$. Since
$[G,E]=G$ one has $L=e^G E e^{-G}$ and the exponential of $G$
is finite on each polynomial. Thus applying a cutoff amounts
to two degree-lowering triangular matrices around a diagonal
cutoff on integer counts. On a closed trace of total tag
degree at most $D$, no more than $D$ normal degrees can be
lost in all such triangular matrices together. The entering
Euler count at an edge is therefore at most $D$ plus the
largest count in its cutoff support. This proves the assertion
on the trace. The same argument shows that when the cutoff
kills every positive count the edge gives exactly the
$q_j=0$ result on that trace.

For the ultraviolet limit write
$$
          \chi_j(x)=\int_{\mathbb R}
                    f_j(v)e^{-(1-\mathrm i v)x}\,dv
$$
by Fourier inversion of the smooth compactly supported function
$e^x\chi_j(x)$. The functions $f_j$ decrease faster than every
inverse power and $\int f_j=1$. This formula can also define
the regulator on the full formal column, coefficientwise.
The matrices contributing at fixed input and output orders are
finite triangular blocks by the tangent and exterior bounds.
Complex heat there has at most polynomial growth in the
frequency at fixed real time. For the diagonal sum the preceding
absolute convergence argument applies with
$q_j=e^{-(1-\mathrm i v_j)u_j}$, since $|1-q_j|\le2$ and
$|q_j|=e^{-u_j}$. Consequently (6) can be integrated against
the product of the $f_j$.

The rows of (5) still sum to one. At $0<U\le1$ they satisfy
$$
              |r_{ji}|\le e^U(1+|v_i|)u_i/U .
$$
Indeed $|1-q_i|\le(1+|v_i|)u_i$ and $|1-q|\ge Ue^{-U}$.
At fixed frequencies the numerator products of $q_h$ in
different rows all tend to one, so the row differences tend
to zero. One can replace all rows by the first row with
vanishing error. The common-row polynomial identity holds
over the complex numbers as well. The displayed bound gives
a polynomial majorant in the frequencies for each fixed
cycle, integrable against the absolute Fourier weights.
Dominated convergence therefore gives (8) with no dependence
on the individual profiles.

### Different positive normal rates in the ultraviolet

The ultraviolet conclusion still holds if in one orthonormal
frame we multiply each term $e_i\partial_{w_i}$ of the heat
homotopy by a fixed rate $d_i>0$ on every edge. At unequal
rates one must retain the ordering of noncommuting matrices
within each heat factor. The infrared statement above used the
common rate.

For a complex time $z_j=u_j(1-\mathrm i v_j)$ write the heat
generator on the normal polynomials as
$E_d+G_d=\sum_i d_i(w_i+\gamma^i)\partial_{w_i}$, where
$E_d$ denotes the terms containing $w_i$. Factor out
$e^{-z_j E_d}$ on the left. The remaining time evolution on
$0\le t\le1$ has generator
$-z_j\sum_i d_i e^{-z_j d_i t}\gamma^i\partial_{w_i}$ acting
on the left, by conjugation by $e^{t z_j E_d}$. For an ordered
word of $m$ insertions the coefficient is therefore an integral
of the $m$ scalar factors over a simplex, in the indicated time
order. At fixed frequencies this differs from the coefficient
in the ordinary exponential of the integrated generator by
at most $C u_j^{m+1}$, because replacing each exponential
$e^{-z_j d_i t}$ by one gives the same term on both sides.
Here $C$ may depend on the frequencies and the fixed word.
Both coefficients have absolute value at most
$|z_j|^m\prod_{a=1}^m d_{i_a}/m!$.

To control this replacement in the trace, for total degree $D$
the derivative counts sum to $D$. The mode polynomial in each
direction has degree bounded by the derivative count in that
direction, as in the replay below. After including the exterior
trace, summation costs at most a constant times $U^{-D}$ for
$0<U\le1$. Apply the exact difference formula below before taking absolute
values. Each geometric ratio has absolute value
$e^{-d_i U}$, and the bounded shifts of mode numbers cost only
fixed factors. The displayed word bound therefore gives a
polynomial majorant in the frequencies, and at fixed frequencies
the replacement error tends to zero by its extra power of
$u_j\le U$.

For the ordinary exponential replacement, each coordinate now
uses its own (5), with $u_j$ replaced by $d_i u_j$. At fixed
frequencies the ratio
$(1-e^{-d_i z_j})/(1-e^{-d_i\sum_h z_h})$ differs from
$z_j/\sum_h z_h$ by a quantity tending to zero, by the
exponential Taylor remainder and the lower bound $U$ on the
real part of the sum. Thus the common row works simultaneously
for all coordinates, and dominated convergence gives (8).
The relative rates are fixed from one edge to the next.

## Removing the reference in cohomology

Write $W$ for the [minimum-row Wick coordinates](../perpendicular/ghost_period.md).
Products of the symmetrized traces in (8) go to products of
their simultaneous diagonal values, with no correction. If
$y_i$ is the scalar triple at color $i$, we have
$$
        W(Z^{\rm UV}(t))=\prod_{i=1}^N\det(I+tP(y_i)).          \tag{9}
$$
Thus the ultraviolet class itself is polynomial of degree at most
$kN$ in $t$, even when the chosen cochain exponential is infinite.
For the background $m$ take $[t^{kN}]$ of (8). Equivalently in
cohomology expand at the reference with perturbation $m-I$ and
evaluate the resulting polynomial at one. Both give
$$
                         \prod_i\det P(y_i).
$$
This agrees in relative and hence in absolute cohomology with
the [signed cycle representative](frame-descent.md#selected-class).
It is invariant under arbitrary polynomial special linear changes
of both frames, including on singular tags. Its definition by
polynomial continuation involves no pointwise inverse of $P$.
The starting constant isomorphism may be replaced by any constant
invertible block $B$. Factoring it out gives a factor
$(\det B)^N$ from the normalized constant determinant and
replaces $m$ by $B^{-1}m$. These changes cancel in the top class.
For a formal deformation at the unit, (8) even depends only on
the scalar determinant of the deformed background as a cochain.

This derivation explains the role of the mixed integration order.
Removing the reference **in cohomology** by (9) does not assert
that a singular differential is acyclic or that the unregulated
infinite Gaussian exists. The result is the polynomial extension
of the given regulated expansion.

## A finite-time difference measured in the absolute complex

Use four auxiliary copies. For a scalar parameter $a$ let the
displaced tag be
$$
 P_a=I+M_a,\qquad
 M_a=z_1(E_{12}-E_{34})+z_2(E_{13}+E_{24})+a z_3 E_{41}.
$$
The $E_{ij}$ are auxiliary matrix units. One has $M_0^2=0$ and
$$
          P_a P_0^{-1}=I+a z_3(E_{41}-z_1E_{42}-z_2E_{43}),
$$
a determinant-one frame equal to the identity at the origin.
Use (3) with **perturbation** $M_a$, so the formal background is
$I+tM_a$. The corresponding frame relative to $I+tM_0$ is
obtained by scaling all three scalar arguments by $t$ in the
displayed frame. The reference answer at $a=0$ is one at
every time, by strict triangularity.

The derivative in $a$ at zero comes only from the length-three
cycle. A closed walk in the four indices with a single $41$
entry can only run through $12,24$ or $13,34$. Directly
$$
   \operatorname{Tr}_4\big(M_a(b_1)M_a(b_2)M_a(b_3)\big)
                       =a\det(b_j^i)_{1\le j,i\le3}.
$$
The six permutations in this determinant restore under
$\mathcal S$ to $3\operatorname{Tr}_N(C_3[A,B])$ times
$\det r$. The three cancels the cycle divisor in (3).
The three equations for $b$ have determinant $1-q_1q_2q_3$
when written with rows $b_{j+1}-q_j b_j$ in order. Therefore
$$
 \left.\frac{dZ}{da}\right|_{a=0}
  =t^3\frac{(1-q_1)(1-q_2)(1-q_3)}{1-q_1q_2q_3}
                            \operatorname{Tr}_N(C_3[A,B]).     \tag{10}
$$
Only the three times on this cycle enter. Since this derivative
is polynomial, setting $t=1$ on it needs no convergence assumption.

For the two first ghost jets $X,Y$, the
[direct absolute calculation](auxiliary-frame.md#direct-measurement-in-the-absolute-d3-complex)
replaces the trace in (10) in cohomology by
$$
            4\hbar\big(N\operatorname{Tr}(XY)
                         -\operatorname{Tr}X\operatorname{Tr}Y\big).
$$
Taking $X=x(E_{11}-E_{22})$, $Y=y(E_{11}-E_{22})$ in its class
test yields $8N\hbar xy$ before the time factor for $N\ge2$.
Thus every choice of three strictly positive times gives a
nonzero frame response. At equal $q_j=1/2$ its coefficient is
exactly $1/7$ of the infrared answer. The ultraviolet response
is zero. The two limits cannot be identified by adding an exact
term or transporting the target by a map preserving the unit
class. In particular no family through this prescribed
finite-time integral can be independent of time modulo such
changes.

## A sharp cutoff test

There is a precise limitation to the smooth-profile result.
For three finitely supported sequences $f_j(n)$ of cutoff values
at Euler count $n$, replace the time multiplier in (10) by
$$
              \sum_{n\ge0}\prod_{j=1}^3(f_j(n)-f_j(n+1)).      \tag{11}
$$
Indeed use $L=e^G E e^{-G}$ on the traced part. For each edge
the coefficient of $q_j^n$ selects the count $n$ in the diagonal
Euler basis. Thus one may act on the analytic series (10) by
sending $q_j^n$ to $f_j(n)$, separately on each edge. Expanding
the denominator as a geometric series proves (11).

In particular take a common nonincreasing nonnegative cutoff
$f(0)=1$ with $f(n)=0$ for $n>m$. Its decrements $p_n=f(n)-f(n+1)$
sum to one. The multiplier is exactly $\sum p_n^3$, so
$$
          \frac1{(m+1)^2}\le\sum p_n^3\le1,\qquad
          (\max p_n)^3\le\sum p_n^3\le(\max p_n)^2 .
$$
Convexity gives the sharp lower bound, attained for equal
decrements. A hard cutoff retaining precisely counts zero through
$m$ gives the **entire infrared response for every $m$**, including
in the limit of increasing cutoff. The affine test tends to zero
exactly when the largest decrement tends to zero. The latter
criterion concerns this response, with no assertion of convergence
of arbitrary other cycles under such a general sequence.
The prescribed smooth rescalings provide convergence on all
polynomial tags, as proved above.

## Exact replay

The [program](mixed-cycle.py) checks the three contractions on
matrix units, including their cyclic signs. It exhausts the
integer counts through 25 vertices of each type. On cycles of
length one through five it checks 26,292 coefficients directly
from Taylor modes. In a single normal coordinate fix a derivative
count per edge with total equal to the total monomial degree.
Starting with $w^n$ gives, after extracting $q^n$, a polynomial
$B(n)$ of degree bounded by that total. It comes from the
binomial coefficients on the successive modes. If a derivative
would annihilate an intermediate monomial the first invalid
binomial is zero. The exact sum including the exterior factor is
$$
 (1-q)\sum_{n\ge0}q^n B(n)=
 \sum_{h\ge0}\left(\frac{q}{1-q}\right)^h\Delta^h B(0),
 \qquad \Delta B(n)=B(n+1)-B(n).
$$
This follows by expanding in $\binom{n}{h}$ and the right side
is finite. Each entry is compared to the corresponding term of
(5) before restoring colors. The affine test uses the original
four-dimensional auxiliary matrices with two noncommuting color directions
and a diagonal third direction. The program also constructs
the series on the three edges directly from monomial modes,
including the three exterior supertraces, and verifies (11)
through count nine with hard, linear and three different polynomial
profiles. Reproduce the [record](mixed-cycle.json) here.

~~~sh
python3 -B mixed-cycle.py | cmp - mixed-cycle.json
~~~
