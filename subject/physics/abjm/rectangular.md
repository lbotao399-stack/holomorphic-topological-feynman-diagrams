# Unequal ranks and the two baryon branches

**[P]** Use exactly the [conifold F-term ideal](baryons.md).
Let the left and right ranks be $n<m$, both positive. Transpose
the matrices and interchange the vertices for the other ordering.
Fix the character $(\det g_L)^p(\det g_R)^{-q}$ with $p,q>0$.
Simultaneous central transformations force $np=mq$.

**Theorem.** The character space vanishes unless

$$
 (n,m)=s(\ell,\ell+1),\qquad
 (p,q)=d(\ell+1,\ell),\qquad s,\ell,d\in\mathbb Z_{>0}.
$$

If these hold, the space is one-dimensional, spanned by
$\Delta_A^d$. Here $\Delta_A$ is the determinant with $\ell$
block columns, $\ell+1$ block rows, $A_1$ on the diagonal and
$A_2$ immediately below it. Its field degree is $s\ell(\ell+1)$.
It is a flavour singlet. Every positive-degree meson annihilates
it. The inverse character uses the opposite arrows and gives
$\Delta_B^d$, with the transposed block pattern.

In particular the ring of $SL(n)\times SL(m)$ invariants for
$m-n$ dividing $n$ is the coordinate ring of the union of the
mesonic symmetric product and two affine lines with the origins
identified. For other unequal ranks only the mesonic ring occurs.
This assertion is for the polynomial quotient, including tests
for nilpotents. [Dymarsky, Klebanov and Seiberg, §4.2](https://arxiv.org/abs/hep-th/0511254)
give the classical rectangular solutions at these ranks. The
argument below computes the full semi-invariant spaces modulo
the matrix equations.
For the Chern–Simons application see [flux sectors](flux.md).

## 1. Traces annihilate charged sectors

Let $D$ have the specified character. For any scalar weight-zero
polynomial $f$ of zero constant term, the simultaneous change
of bases $g_L=I+tL(f)$, $g_R=I+tR(f)$ fixes all four arrows
by path sorting. These substitutions are valid over
$\mathcal R[[t]]$ by applying the polynomial transformation
identity with determinants inverted. Taking the linear term,

$$
0=(p\operatorname{Tr}L(f)-q\operatorname{Tr}R(f))D
  =(p-q)\operatorname{Tr}L(f)D.
$$

Here $p-q\ne0$. Thus every positive-degree mesonic invariant
annihilates $D$, since traces generate them as an algebra.
The determinant of a normalized unit $L(1+f)$ or $R(1+f)$
therefore acts as one on $D$, also in the completion.

## 2. Open orbit of rectangular pencils

By the contraction argument in [§2](baryons.md), it remains to
evaluate $\det\mathcal X(P)$ for $p$ by $q$ weight-one matrices
$P=a_1 F+a_2 G$. The lifted matrix is square of size $np=mq$.
Here $p>q$. For $j\ge0$ let $D_j,E_j$ be the two inclusions
$\mathbb C^j\to\mathbb C^{j+1}$, leaving respectively the last
or first position empty. Write $q$ as the sum of $p-q$ nonnegative
lengths as equal as possible. Use the direct sum of the pairs
$(D_j,E_j)$ for these lengths, denoted by $(D,E)$.

The derivative of the change of row and column bases is onto.
Indeed, for a source block of length $j$ and a target of length
$i$, the map on off-diagonal as well as diagonal blocks is

$$
 (U,V)\longmapsto (U D_j-D_i V,\ U E_j-E_i V).
$$

The dimension of the source minus that of the target is

$$
 (i+1)(j+1)+ij-2(i+1)j=i-j+1 .
$$

Its kernel has dimension $\max(i-j+1,0)$. To see this,
identify $D_j,E_j$ with multiplication by the two variables
$x,y$ on binary forms of degree $j-1$, using zero for negative
degree. For $j>0$ put $Z_h=V(x^{j-1-h}y^h)$, of degree $i-1$.
The two ways of computing $U(x^{j-1-h}y^{h+1})$ require

$$
 y Z_h=x Z_{h+1},\qquad 0\le h<j-1 .
$$

Therefore $Z_h=x^{j-1-h}y^h Z$ with $Z$ an arbitrary form of
degree $i-j$, and $U$ is forced by the two images. For $j=0$
there are $i+1$ free coefficients in $U$. Since $|i-j|\le1$
for the chosen lengths, every block map is onto. The orbit of
$(D,E)$ contains a complex open set by the submersion theorem.

For constants $(F(0),G(0))$ in that orbit, first use constant
base changes to reach $(D,E)$. Successively remove each
positive degree of the error pair by the displayed surjective
linear map with coefficients in the corresponding homogeneous
piece of $S_0$. Multiplication by the corrections only changes
higher degrees after that step. This gives

$$
 P=M(a_1 D+a_2 E)N^{-1},\qquad
 M\in GL_p(\widehat S_0),\quad N\in GL_q(\widehat S_0).
$$

Lifting left and right separately and taking determinants gives

$$
 \det\mathcal X(P)=
 (\det M(0))^n(\det N(0))^{-m}
 \det\mathcal X(a_1D+a_2 E).
$$

Indeed the two block determinants reduce by Gaussian elimination
as in [§4](baryons.md), and §1 removes all their nonconstant
terms. This equality also identifies the lifted determinant
with the lift of the **linear part** of $P$. That last assertion
is polynomial in all pencil coefficients. It extends to every
pair of constants by the open-set identity theorem in each
finite field degree.

## 3. Which blocks can be square?

A length $j$ produces $(j+1)n$ rows and $jm$ columns. If any
sizes differ, the determinant of the direct sum vanishes since
no permutation can use each row and column. All lengths must
therefore equal

$$
 \ell=\frac{n}{m-n}.
$$

This is integral precisely in the stated case. There are $p-q=d$
copies, so the open orbit gives scalar multiples of $\Delta_A^d$.
Polynomial dependence on coefficients, or projecting modulo this
one-dimensional span, gives the same conclusion everywhere.
Coefficients with independent path variables are included.

To check nonvanishing, set $B_1=B_2=0$. Take $s$ copies of
$A_1=(I_\ell\ 0)$, $A_2=(0\ I_\ell)$. On one copy a kernel
vector has $\ell$ components $v_j\in\mathbb C^{\ell+1}$ with

$$
 A_1v_1=0,\qquad A_1v_{j+1}=-A_2v_j,\qquad A_2v_\ell=0 .
$$

The first $\ell+1-j$ entries of $v_j$ vanish by induction.
The final equation now gives $v_\ell=0$, and the recurrence
backwards gives zero for every component. This is a point of
the F-term scheme with $\Delta_A\ne0$. A one-dimensional module
for the flavour $SL(2)$ factors is trivial. Thus the two $A$
counts in $\Delta_A$ are equal. The same proof gives $\Delta_B$.

Finally $\Delta_A\Delta_B$ is a meson of positive degree, so
$(\Delta_A\Delta_B)^2=0$ by §1. The mesonic ring embeds in a
polynomial ring by [the weight-zero theorem](baryons.md).
Hence $\Delta_A\Delta_B=0$. The weight decomposition leaves no
further relations. This proves the asserted union of branches.

## Direct polynomial checks

Run `python subject/physics/abjm/baryons.py` from the repository
root. [The script](baryons.py) takes the four matrix derivatives
by expanding the two traces. It computes each selected torus
weight space of the ideal in degree $d$ as the row span of their
products by all monomials of degree $d-3$. Elimination uses
primitive integer rows over $\mathbb Q$. For each group it
extracts the constant determinant weight after multiplying by
the Weyl denominator $\prod_{i<j}(1-z_j/z_i)$, using permutation
symmetry to combine terms. It compares all four letter counts
with the two theorems. These are special-linear invariants,
including sectors charged under the centres of the linear groups.

The [replay](baryons.log) also computes actual determinant
differences. The third test takes the part quadratic in $B_1$ of
the lift for

$$
 P=\begin{pmatrix}a_1&a_2\\ a_1^2 b_1&a_1+2a_2 b_1 a_1\end{pmatrix},
 \qquad\det P=a_1^2+a_1^2a_2 b_1 ,
$$

using the path $2A_2 B_1 A_1$ in the bottom-right entry.
At rank three the difference has 8,316 monomials and lies in
the span of 5,463 rows of rank 4,866. A separate rank-two
test uses an identically singular scalar pencil. A final
rectangular test reduces $\Delta_A\operatorname{Tr}(A_1B_1)$
to zero with 204 independent ideal rows.
