# Rectangular and mobile vacua at nonzero level sum

**[P+C]** Consider the D-term mass $\mu>0$ of
[Kwon and Tolla (2.12), (4.32)–(4.33)](https://arxiv.org/abs/1106.3700),
at levels $k_1=k+h$, $k_2=-k$, $k>0$, $h\ge0$.
Use either the conifold superpotential $c_1=-c_2\ne0$
or the $\mathcal N=3$ superpotential $c_i=2\pi/k_i$.
These have the **same** rectangular solutions. The continuous
part differs. We classify constant scalar solutions up to
unitary gauge transformations. Flat spatial connections and
quantization of the residual theories are separate questions.

## Separating the blocks

The two arrows $Z^A$ go from node two to node one and the
two $W_A$ go back, $A=1,2$. Dagger denotes the Hermitian
adjoint. The equations in the two squares of (4.32) are

$$
 \sigma_1 Z^A=Z^A(\sigma_2+\mu),\qquad
 (\sigma_2+\mu)W_A=W_A\sigma_1 .
$$

Split into equal eigenvalues of the two Hermitian matrices
$\sigma_1,\sigma_2+\mu$. Within one such pair of eigenspaces
write $R,S$ for the two dimensions and $\lambda$ for the
common eigenvalue. With the doublet contracted as in (2.12),

$$
\begin{aligned}
 Z^A Z_A^\dagger-W^{\dagger A}W_A
 &=\frac{(k+h)\lambda}{2\pi}I_R,\\
 Z_A^\dagger Z^A-W_A W^{\dagger A}
 &=\frac{k(\lambda-\mu)}{2\pi}I_S .
\end{aligned}
\tag{1}
$$

These retain all mixed terms. Tracing gives, with
$D=(k+h)R-kS$ the diagonal Chern–Simons level,

$$
 D\lambda=-kS\mu,\qquad
 \lambda-\mu=-\frac{(k+h)R\mu}{D}.
 \tag{2}
$$

A nonempty block requires $D\ne0$. A node alone splits
into empty rows or columns. Both signs of the right sides
of (1) are $-\operatorname{sign}D$ when $R,S>0$.

Split further into orthogonally indecomposable blocks.
Every complex endomorphism commuting with the arrows on
one such block is scalar. Indeed, assemble the two endomorphisms
as a block-diagonal matrix $U$ and each arrow as an off-diagonal
matrix $T$ on the direct sum. With the Hilbert–Schmidt norm,

$$
 \sum_{\substack{T\\\mathrm{arrows}}}
 \big(\|[U,T]\|^2-\|[U^\dagger,T]\|^2\big)
 =
 \operatorname{Tr}\left((U^\dagger U-UU^\dagger)
 \sum_{\substack{T\\\mathrm{arrows}}}[T,T^\dagger]\right)=0 .
$$

The last sum is scalar on each node by (1), with the second
node carrying a minus sign. Thus the adjoint also commutes.
Spectral projections of the Hermitian parts give the claim.
This also gives uniqueness of the decomposition up to
permutation and unitary rotations of identical copies.

## F-terms

For the conifold interaction the [path identities](baryons.md)
are

$$
 Z^A W_B Z^C=Z^C W_B Z^A,\qquad
 W_A Z^B W_C=W_C Z^B W_A .
 \tag{3}
$$

For the $\mathcal N=3$ interaction, (4.33) and its adjoint
say that the pair

$$
 \left(\frac{Z^A W_A}{k+h},\frac{W_A Z^A}{k}\right)
$$

is an endomorphism. Its common scalar times $D$ vanishes by
cyclicity of the trace. Thus $Z^A W_A=W_A Z^A=0$.
These two relations imply (3) for a doublet, for instance
$Z^1W_1 Z^2=-Z^2W_2Z^2=Z^2W_1 Z^1$.

In either case $(Z^A W_B,W_B Z^A)$ for each fixed $A,B$
is an endomorphism by (3). If a scalar is nonzero, the
corresponding two arrows are invertible, $R=S$, and every
other arrow is a scalar multiple of the corresponding
isomorphism or its inverse. The endomorphism condition then
forces $R=S=1$. If all scalars vanish, multiply the first
equation of (1) by $W_B$ on the left for $D<0$. Its left side
is $-W_B W^{\dagger A}W_A$ and the right coefficient is
positive. Taking the inner product with $W_B$ gives $W_B=0$.
For $D>0$ multiply by $Z^B$ on the right to obtain $Z^B=0$.

## The two rectangular families

For a pair of arrows in one direction the complex orbit has
dimension $R^2+S^2-1\le2RS$. Thus $|R-S|\le1$. When $R=S$
the endomorphism space has dimension at least $R$. On the
dense set with first arrow invertible and the ratio of the
two diagonalizable with distinct eigenvalues, its dimension
is $R$, and kernel dimension cannot decrease upon specialization.
This leaves $R=S=1$ in the square case.

For $|R-S|=1$ the orbit is open, hence unique in the irreducible
space of pairs. Two representatives of the same complex orbit
satisfying (1) are unitarily equivalent. Remove the unitary part
of a change of bases by polar decomposition. For the remaining
positive part $e^H$, $H$ Hermitian and block diagonal, put

$$
 f(t)=\sum_{\substack{T\\\mathrm{arrows}}}
 \|e^{tH}Te^{-tH}\|^2 .
$$

Equation (1) gives $f'(0)=f'(1)$ by tracing the two moment
maps against $2H$. But $f''(t)$ is four times the sum of
$\|[H,e^{tH}Te^{-tH}]\|^2$, so the positive change fixes
the arrows.

For $R=j$, $S=j+1$, $j\ge1$, take the two unscaled matrices
of (4.39). Their only nonzero entries in row $i=1,\ldots,j$
are $\sqrt{j+1-i}$ in column $i$ of the first and
$\sqrt i$ in column $i+1$ of the second. For $(j+1,j)$
transpose both. The left and right quadratic sums are
$S I_R$ and $R I_S$. These pairs have only scalar
endomorphisms. For example the left products of the arrows
and their adjoints include a diagonal with simple spectrum
and a weighted shift with every link nonzero, and the same
holds on the right.

Multiply both matrices by

$$
 \boxed{\displaystyle
 \left(\frac{k(k+h)\mu}{2\pi|D|}\right)^{1/2}.}
$$

Insert them in $Z^A$ when $D<0$, in $W^{\dagger A}$ when
$D>0$. This solves (1)–(3). Identical copies of multiplicity
$l$ leave $U(l)_D$ at the classical level by the two trace
factors $R,S$ in the Chern–Simons action.

| $(R,S)$ | $D$ | occupied arrows |
|---|---|---|
| $(j+1,j)$ | $k+(j+1)h$ | $W^{\dagger A}$ |
| $(j,j+1)$, $jh<k$ | $jh-k$ | $Z^A$ |
| $(j,j+1)$, $jh=k$ | $0$ | impossible |
| $(j,j+1)$, $jh>k$ | $jh-k$ | $W^{\dagger A}$ |

The last row matters. For $t=k/(k+h)$ the squared denominator
$(j+1)t-j$ of (4.39) becomes negative. The same **shape**
now satisfies the opposite equation of (4.35) with squared
denominator $j-(j+1)t$. For $k=1,h=2,j=1$, take the two
$1$ by $2$ row basis vectors times $\sqrt{3\mu/(2\pi)}$
in $W^{\dagger A}$. Then $\sigma_1=-2\mu$, $\sigma_2=-3\mu I_2$,
and $D=1$. A phase on the old $Z$ block cannot change its
quadratic sums.

For either interaction these blocks also have no infinitesimal
scalar moduli. On a fixed rectangular shape the linearized
F-terms force the reverse arrows to vanish. Indeed their
products with the background arrows are endomorphisms by
linearizing (3) at zero reverse arrows. For $\mathcal N=3$
first linearize the contracted endomorphism and apply the
trace argument. Unequal ranks force every such scalar product
to vanish. The two quadratic sums have full rank, so the
reverse variations vanish. The other variations are complex
changes of bases by openness, and (1) removes the Hermitian
part by the same second derivative test. This applies entry by
entry on identical copies. To justify holding the moment maps
fixed, diagonalize their first variations inside the original
eigenspaces. The intertwining equation makes these variations
endomorphisms, and (2) forces their eigenvalue variations to
vanish. Between different eigenvalues remove the off-diagonal
matrix variations by unitary conjugation. The remaining arrow
variations between them vanish by the eigenvalue difference.
Distinct rectangular shapes have different $\lambda$ by (2).

## The mobile block

For $R=S=1$ the level is $h$. Thus $h=0$ excludes this block.
For $h>0$ one has

$$
 |W_1|^2+|W_2|^2-|Z^1|^2-|Z^2|^2
 =\frac{k(k+h)\mu}{2\pi h}.
$$

Quotient by the relative phase. Equivalently, $W\ne0$
and divide by the complex scaling of weights $(1,-1)$
on $(W,Z)$. Every complex orbit has exactly one positive
rescaling satisfying the displayed equation. In the conifold
case all scalar F-terms vanish. In the $\mathcal N=3$ case
impose also $Z^1W_1+Z^2W_2=0$. The spaces are respectively

$$
 \boxed{\displaystyle
 \operatorname{Tot}\big(\mathcal O(-1)\oplus\mathcal O(-1)
             \to\mathbb{CP}^1\big),
 \qquad T^*\mathbb{CP}^1.}
$$

Here the base is $[W_1:W_2]$. The contracted equation cuts
out the kernel of the evaluation map from the two tautological
lines to the trivial line, which is $\mathcal O(-2)$.
The sphere with $Z=0$ before phase quotient in (4.37) is
the zero section after quotient. Nonzero $Z$ on the full
mixed equations is essential for the fibres.

At any fixed ranks take the direct sums compatible with the
two dimensions. For $l$ mobile blocks this puts their positions
in the $l$th symmetric product of the indicated space. At
coincident points the unbroken group on $l$ identical copies
is $U(l)_h$. The two flavour-fixed points of the resolved
conifold each permit such coincidences.

The rectangular levels coincide with the exponents of the
[odd intervals](vacua.md) in absolute value. For the
[one-abelian-node count](branches.md), the extra contribution
$2h\binom{k}{n-1}$ has two choices of fixed point and $h$
centre roots per mobile block. This is a comparison of counts.
An identification of the quantum theory at coincident mobile
blocks needs additional input.

Run `python subject/physics/abjm/mass_vacua.py` with SymPy.

[Direct checks](mass_vacua.py) · [Results](mass_vacua.log)
