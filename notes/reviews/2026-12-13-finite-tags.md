# Finite-rank tag constraints and explicit Ward terms

I checked the [finite-rank argument](../../explore/twisted-holography-N4/annular-handle/perpendicular/finite_tags.md)
with the [graded mixed modes](../../explore/twisted-holography-N4/annular-handle/perpendicular/README.md)
and the [absolute point equation](../../explore/twisted-holography-N4/annular-handle/perpendicular/tachyon.md).
It passes for the prescribed charged probe. Below I give a second
invariant calculation and determine where the local tests first
permit corrections for cubic matrix tags. The examples concern
local Ward identities. They do not assert a nonzero graph integral.

## The two auxiliary weights

Of $r$ columns let $i$ use $\psi$, and of $r$ rows let $j$ use
$\bar\psi$. A tag has weights $(1,-1)$ under the two auxiliary
scalar rotations. The external arrows have total weights
$(r-j-i,j-r+i)$ because each column uses the dual of its block,
and each row uses the block itself. All internal pairs are neutral.
Thus $r=i+j-t$ for $t$ tags, even allowing arbitrarily many
antifields. In particular at positive tag order we can enumerate
the occupations by
$$
 1\le i,j\le kN,\qquad 1\le t\le\min(i,j).
$$
This gives $\sum_{u=1}^{kN}u^2$ possibilities by counting at fixed
$t$. The tangent and normal weights of a loop with $h\ge1$ require
$r+h-1$ tangent derivatives in each direction and at least this
many powers of each normal coordinate. With $t\le2$ one may choose
a normal line in the common null space of the polarized linear
forms. Hence the loop vanishes, including at every tag order for
$kN\le2$.

With degree at most three, equality is necessary throughout
$3t\ge3(r+h-1)\ge3r\ge3t$. Thus $h=1$, $r=t=i=j$, and all D3
letters are ghost jets. Each tag uses its homogeneous cubic part.
The positive tangent order then implies the ghost-free component
of the integrated source is unchanged. This argument does not use
any putative finite bound on powers of $u,\bar u$.

## Unrestricted polynomial tags with the ghost grading

Use the [point ghost grading](../../explore/twisted-holography-N4/finiteN_k2/quantum-brane/README.md)
and the [letter degrees](../../code/holography/bg_words.py).
Set $d=r+h-1$. The $h$-loop graph contributes $\hbar^{h-1}$
before rescaling, then $\hbar^d$ after the two factors
$\hbar^{1/2}$ per mixed pair. This has degree $-2d$.
The number of even antifields is $2r-i-j=r-t$. Write $a$ for
the sum of $|I|-1$ over the D3 letters with nonempty normal
index set $I$, and $b$ for their total tangent derivative order.
Both are nonnegative. If $g_j$ counts ghost jets of derivative
order $j$, the two sums are
$$
 \sum_{j\ge0}g_j=2d+(r-t)+a,\qquad
 \sum_{j\ge0}j g_j=2d-b .
$$
Subtracting gives the exact budget
$$
 g_0=(r-t)+a+b+\sum_{j\ge2}(j-1)g_j .
$$
There are at most $N^2$ constant ghosts and $2N^2$ first jets.
Thus the total number of ghost jets is bounded by
$2g_0+g_1-(r-t)-a-b$, so
$$
 d\le 2N^2-(r-t)-a-b/2 .
$$
In particular $N=1$ precludes all polynomial corrections because
one would need $d\ge r\ge t\ge3$. At every rank at least one
ghost is necessary. The ghost-free part of the integrated source
is unchanged, since setting the antifields to zero and integrating
the odd endpoints cannot remove a ghost.

For a relative correction $g_0=0$ forces $r=t$, $a=b=0$ and
$g_j=0$ for $j\ge2$. Only first ghost jets, undifferentiated
scalars and odd endpoints can occur, with $d\le N^2$.
The Ward argument below applies to every such equivariant
polynomial. It makes no assertion that every absolute correction
is relative.

## Scalar normal tensors

The nine tangent vectors to changes of variables at
$F_0=x^3+y^3+z^3$ span precisely the cubics other than the $xyz$
monomial. A variation in $xyz$ gives an open family. A swap fixes
every Hesse representative, so all odd weights vanish. A coefficient
of weight two vanishes after evaluation on two cubes by scaling
their common kernel line. The orbit closure of $F_0$ is an
irreducible hypersurface and its homogeneous irreducible equation
is a relative invariant since its principal ideal is stable.
A scalar matrix $sI$ acts on the cubic by $s^3$, hence the
determinant exponent equals the polynomial degree. The quartic
$S$ vanishes on the orbit and has no relative factor of lower
positive degree. Therefore its zero ideal on the orbit closure
is precisely $(S)$. Any relative invariant nonzero at $F_0$
has degree divisible by three by scaling one coordinate by a cube
root of unity. Together with parity this means a multiple of six.
The independent sextic evaluation below supplies the required
nonvanishing at $F_0$. Subtracting a power of this sextic and
dividing by $S$ therefore proves generation. Restriction to the
multiples of $F_0$ and cancellation of successive $S$ factors
give independence.

For the Hesse cubic $aF_0+6bxyz$ expand the mixed term as
$$
 6bxyz=\frac b4\sum_{i,j=\pm1}ij(x+iy+jz)^3 ,
$$
where $i,j$ are signs. Each quartic contribution is a product of
four determinants of triples of linear forms. Repeated forms
give zero. Permuting the four forms preserves the product since
each transposition changes its sign twice. Summing over the
35 choices of four out of seven and multiplying by $24$ gives
$24(b^4-a^3 b)$.

Let $H$ be the determinant of the matrix of second derivatives.
Divide its linearization at the Hesse cubic by $72$. The resulting
operator sends $x^3$ to $3a^2xyz-3b^2x^3$ and $xyz$ to
$3b^2xyz-abF_0$. Thus the two differences of coordinate cubes
have eigenvalue $-3b^2$, and the block on $F_0,xyz$ has zero
trace and zero trace of the cube. On each of the other two
cyclic triples the operator is $b^2+a^2C-2ab C^2$, where $C$
cyclically permutes the three labels in $x^2y,y^2z,z^2x$ or
their oppositely ordered list. Indeed differentiating the
determinant in direction $x^2y$ gives
$72(b^2 x^2y+a^2y^2z-2ab z^2x)$. Hence
$$
 T/72^3=2(-3b^2)^3+6(b^6+a^6-8a^3 b^3-12a^3b^3)
          =6(a^6-20a^3 b^3-8b^6).
$$

As a finite independent dimension test the script counts all
multisets of cubic monomials by their weight. Write $m_r(i,j)$
for the multiplicity at $(i,j,3r-i-j)$ in degree $r$. For
the desired determinant coefficient one gets
$$
 \sum_{\sigma\in S_3}\operatorname{sgn}(\sigma)
             m_r(r+\sigma(0),r+\sigma(1)-1)
$$
using zero-based indices. To see the extraction, average the
character times $\det^{-r}$ on the unitary group. Averaging a
unitary representation gives trace equal to its invariant
dimension by invariance of the measure and identity on fixed
vectors. Diagonalization at distinct eigenvalues $z_i$ gives
weight $\prod_{i<j}|z_i-z_j|^2$ on their uniform phase variables.
Indeed each complex off-diagonal tangent to conjugation is
multiplied by $z_i-z_j$, and the remaining diagonal phase
directions have constant Jacobian. Repeated eigenvalues omit
a measure-zero set. Expanding the two Vandermonde determinants
gives constant term six for normalization. By permutation
symmetry the six choices in the first determinant give equal
contributions. The second determinant then gives the displayed
sum. All 41 degrees through forty agree with the number of
solutions of $4a+6b=r$ in nonnegative integers.

## Nonvanishing at every allowed scalar degree

Let $X=\partial_{z_1}c$ and $Y=\partial_{z_2}c$. Use an
$r$-dimensional block with $r$ even, $4\le r\le N$. Put $m=r-1$,
take an odd row $x=(x_1,\ldots,x_m)$, an odd column $y$ of
length $m$ and two odd variables $a,b$, all independent.
Let $e_1$ be the first basis column of length $m$. Specialize
$$
 X=\begin{pmatrix}0&x\\ae_1&0\end{pmatrix},\qquad
 Y=\begin{pmatrix}0&be_1^{\mathsf T}\\y&0\end{pmatrix}.
$$
With $W=xy$ and $U=-yx$, the ordinary difference $XY-YX$ has
diagonal blocks $W+ab$ and $U+ab E_{11}$. Here $W^r=U^r=0$
and $(U^{r-1})_{11}=x_1y_1 W^{r-2}$, by moving the first odd
factor past the last. Entries of both blocks are even. Trace
cyclicity and $(ab)^2=0$ give
$$
 \operatorname{Tr}((XY-YX)^r)
  =r\,ab\,(W^{r-1}+x_1y_1 W^{r-2})
  =r^2(r-2)!\,ab\prod_{i=1}^{m}x_i y_i .
$$
The independent endpoint factor $(\bar\psi\psi)^r$ has coefficient
$r!$ on the corresponding paired top product. At $r=4$ the order
in the original script is $x_1,x_2,x_3,a,b,y_1,y_2,y_3$, an odd
permutation of the order just used. Thus the trace and the paired
coefficient in that convention are $-32,-768$.

## A three-tag example for two or more auxiliary copies

For $k\ge2,N\ge2$ take the homogeneous cubic at auxiliary address
$(a,b)$ to be $f_{ab}$, with the first index in the plus block.
Define an alternating trilinear form $D$ by
$$
 D(\ell_1^3,\ell_2^3,\ell_3^3)=\det(\ell_1,\ell_2,\ell_3)^3 .
$$
It is a well-defined form on cubics by contracting their symmetric
tensors with three copies of the alternating tensor, each using one
index from each input. Thus its determinant weight is three.
Put $M_{ab}=\sum_i\bar\psi_{bi}\psi_{ai}$ in tag index order.
Use the polynomial
$$
 L=\sum_{a_1,b_1,a_2,b_2,a_3,b_3}
 D(f_{a_1 b_1}, f_{a_2 b_2}, f_{a_3 b_3})
 M_{a_1 b_2} M_{a_2 b_3} M_{a_3 b_1}.
$$
This contracts each plus and minus auxiliary index once against
its dual. The three mesons are even. At
$f_{11}=x^3,f_{12}=y^3,f_{21}=z^3$ with every other entry zero,
the even permutations give $3M_{12}M_{11}M_{21}$ and the odd
permutations give $-3M_{11}^2 M_{22}$. For the ordered product
$$
 \bar\psi_{11}\psi_{11}\bar\psi_{12}\psi_{12}
 \bar\psi_{21}\psi_{21},
$$
the first meson monomial has coefficient $-1$, since it must use
$\bar\psi_{21}\psi_{11}$, $\bar\psi_{12}\psi_{12}$ and
$\bar\psi_{11}\psi_{21}$ in that order. The second has coefficient
two. Therefore the coefficient in $L$ is $-9$.

For the two ghost jets take independent odd triples multiplying
the ordered basis $E_{12},E_{21},E_{11}-E_{22}$ in a two-color
block. Grassmann anticommutation gives
$XY-YX=(x_1y_2+x_2y_1+2x_3y_3)I_2$ there by the ordinary matrix
anticommutators of the basis. The trace of its cube has coefficient
$24$ in order $x_1,x_2,x_3,y_1,y_2,y_3$. The local term
$$
                 \hbar^3 L\operatorname{Tr}((XY-YX)^3)
$$
therefore has a coefficient $-216$ after stripping $\hbar^3$.
Restricting all other entries to zero proves the same nonvanishing
in the larger blocks. The exhibit is an endpoint polynomial,
without any assertion that its integral alone saturates all modes.

Both trace constructions have the required tangent weight since
$XY-YX$ transforms by the determinant of a linear change of the
two jets. The $2r$ jets cancel the ghost grading of $\hbar^r$.
The two jets transform by the graded adjoint action under the
classical differential. Thus the trace is closed under the
classical gauge action, and the mesons are closed under the
simultaneous gauge action. The point Laplacian annihilates the
additional exponential since it contains no antifields. Its
cross term with the point action is exactly the auxiliary gauge
action. Each positive-order physical contact uses two or more
superfield derivatives, each supplying at least two exterior
generators among three when acting on scalar and ghost jets.
Consequently such contacts vanish on every power of the combined
insertion, including the tree mass. These facts verify the
insertion equation with the proposed additions.

## One auxiliary copy and three colors

At $k=1,N=3$ the cubic bound leaves open polynomial tags of higher
degree. A quartic already supplies a relative example. Define $P$
by contracting three copies of the symmetric quartic tensor with
four alternating tensors, one index in each copy per alternating
tensor. Its polarization on fourth powers $\ell_i^4$ is
$\det(\ell_1,\ell_2,\ell_3)^4$. This is symmetric and gives
$P(x^4+y^4+z^4)=6$. At $t=r=3,h=2,d=4$ the term
$$
 \hbar^4 P(f)(\bar\psi\psi)^3\operatorname{Tr}((XY-YX)^4)
$$
has normal and tangent determinant powers four, is ghost neutral
and satisfies the same Ward test. Using zero-based off-diagonal
matrix units with independent odd coefficients in this order,
$$
 X:\ (01,02,10,12),\qquad Y:\ (01,10,20,21),
$$
the trace coefficient is $-44$ by direct exterior multiplication.
The endpoint integral gives $3!$, hence the displayed quartic gives
$-1584$ after removing $\hbar^4$.

Consequently the local character, grading and insertion Ward tests
force absence of extra endpoint terms for **every polynomial tag**
precisely when $N=1$ or $kN\le2$ among positive sizes. For remaining
sizes the three-tag examples cover multiple auxiliary copies, this
quartic covers one copy at rank three, and the scalar cubic invariant
of degree four covers one copy at every higher rank. This is
sharpness for the stated tests, independent of whether the terms
are realized by a specified loop prescription.

## Replay

The [program](2026-12-13-finite-tags.py) uses torus multiplicities
through degree forty, tests the Hesse formulas, and multiplies
the actual matrices over the exterior algebra for even orders
through twelve and for the three-tag example. It also checks
the count of allowed endpoint occupations on all 32 size pairs
of the [original calculation](../../explore/twisted-holography-N4/annular-handle/perpendicular/finite_tags.json).

~~~sh
cd notes/reviews
python3 -B 2026-12-13-finite-tags.py | cmp - 2026-12-13-finite-tags.json
~~~
