# Determinant clusters at zero bulk noncommutativity

Take $K\ge2$ colours and the exterior branch of the
[collision calculation](fusion.md) with
$$
 j=K,\qquad \epsilon_2=-K\epsilon_1\ne0,\qquad
 \epsilon_3=e=0,\qquad \alpha=-K\epsilon_1/4 .
$$
Use the [physical modes](../regular.md) in the specified
polynomial representation. In particular the central generators
$e\,t_{k,l}$ specialize to zero **in this representation**.
The abstract algebra still has all of them.

The [ambient chain](layers.md) changes. Each determinant
cluster supplies a freely moving position invisible to the
physical modes. Below we determine all invariant linear
subspaces, even ones that mix polynomial degrees.

## Removing the forced zeros

Write $N=mK+n$. Use $u_1,\ldots,u_m$ for the determinant
centres and $x_1,\ldots,x_n$ for the singleton positions.
Let $R_m=\mathbb C[u_1,\ldots,u_m]^{S_m}$, with $R_0=\mathbb C$.
Write $V=\mathbb C^K$. Let $W_n$ denote the spin polynomials
on $n$ sites which change sign under simultaneous exchange
of coordinates and spin factors, $W_0=\mathbb C$. Equivalently
$W_n=\bigwedge^n(V\otimes\mathbb C[x])$.

Each marked cluster carries $\bigwedge^K V=\det V$. In the
[pair table](pairs.md), the row count of the transposed
partition is $K+b-l$. Thus only $l=b$ survives, for $b=K,1$.
The forced factor on the component is
$$
 D_m(u;x)=
 \prod_{\substack{1\le i<h\le m\\\mathrm{centre\ pairs}}}(u_i-u_h)^K
 \prod_{\substack{1\le i\le m,\ 1\le s\le n\\\mathrm{mixed\ pairs}}}
        (u_i-x_s).                                                \tag{1}
$$
Distinct linear factors are coprime. Division by $D_m$ removes
all pair conditions involving a determinant. The exchange sign
of two size-$K$ groups is $(-1)^{K^2}=(-1)^K$, exactly that of
(1). Fix the same ordered generator of $\det V$ in each block,
suppressing these one-dimensional factors for now.
The image after division, denoted by $\widehat F_m$, lies in
$R_m\otimes W_n$.

For $n\ge K$ define the map $\pi_n:W_n\to\mathbb C[z]\otimes W_{n-K}$
by evaluating the first $K$ positions at $z$, taking their
determinant coefficient and dividing by
$\prod_{s>K}(z-x_s)$ over the remaining singletons. This is
polynomial by the same mixed pair test. For $n<K$ take the
map to zero. Write $L_n=\ker\pi_n$. Equivalently $L_n$ consists
of states vanishing whenever $K$ positions agree. The simultaneous
exchange symmetry means one need only test the first $K$.

On setting the first $K$ singletons equal to $z$, (1) times
the divisor in $\pi_n$ becomes precisely $D_{m+1}(u,z;x_{>K})$.
Consequently $1\otimes\pi_n$ on $\widehat F_m$ is the next
restriction in the [chain](layers.md), in the new frames.
For $n\ge K$ one has
$$
 \widehat F_m=
 \{f\in R_m\otimes W_n:
    (1\otimes\pi_n)f\in\widehat F_{m+1}\},\qquad
 0\longrightarrow R_m\otimes L_n
 \longrightarrow\widehat F_m\longrightarrow\widehat F_{m+1}
 \longrightarrow0.                                              \tag{2}
$$
Here $R_{m+1}$ sits in $R_m\otimes\mathbb C[z]$ by distinguishing
its last centre. Indeed the [extra value condition](global.md)
is exactly symmetry of the new coefficient in all $m+1$ centres,
by the sign cancellation just proved. For the converse in (2)
this symmetry suffices. For necessity and surjectivity use
restriction of the original spin polynomials and exact averaging.
At $n<K$ simply $\widehat F_m=R_m\otimes L_n=R_m\otimes W_n$.

## All physical generators ignore the marked coordinates

In potential gauge, (4) of [the local calculation](fusion.md)
has no pole involving a determinant, since for such a block $A$
$$
 \Omega_{AB}+\epsilon_1 K n_B/\epsilon_2=n_B-n_B=0.
$$
The remaining gauge factor after (1) involves only the
singletons. Undo that part. In the resulting polynomial frame
the ambient $t_{2,0}$ acts by
$$
      -\epsilon_1\sum_{\substack{i\\\mathrm{determinant\ centres}}}
                    \partial_{u_i}^2+t_{2,0}^{W_n}.
$$
The traceless multiplication modes $T_{0,l}(X)$ have only
their $W_n$ contributions, by $\operatorname{tr}X=0$. Since
the displayed centre derivatives commute with those, iteration
of (A2) gives
$$
                 T_{k,l}(X)=1\otimes T_{k,l}^{W_n}(X)
           \qquad (X\in\mathfrak{sl}_K).
$$
The calculation on distinct positions proves the polynomial
identity by density. This use of the ambient derivation does
not insert a new physical generator. In particular $\pi_n$
intertwines the physical actions with $z$ a spectator.

## Simplicity of the remaining kernel

We show that $L_n$ is simple for the traceless modes alone.
For $n=0$ this is immediate. Let $n>0$ and put
$\Delta_n=\prod_{i<h}(x_h-x_i)$ over singleton pairs.

**Scalar multipliers from traceless inputs.** Choose a diagonal
matrix $A$ whose entries are all the $K$th roots of unity, once
each. Then $\operatorname{tr}A=0$ and $A^K=1$. Let $A_s$ act in
spin slot $s$. For strictly increasing nonnegative integers
$d_1,\ldots,d_n$, take the determinant of commuting modes
$$
 \det\big(T_{0,i-1+d_h}(A)\big)_{1\le i,h\le n}
   =\Delta_n\det(x_s^{d_h})_{1\le s,h\le n}
                     \prod_{\substack{s\\\mathrm{sites}}} A_s .
$$
This factors the matrix into a Vandermonde, a diagonal spin
matrix and the matrix of chosen powers. Taking $d_h=h-1$ gives
$\Delta_n^2\prod_s A_s$. Multiply $K-1$ copies of this last
operator by the general determinant. The alternant formula
for Schur polynomials gives all multipliers
$$
                 \Delta_n^{2K}\,\mathbb C[x_1,\ldots,x_n]^{S_n}.
                                                                  \tag{3}
$$
This recovers enough scalars for localization even though the
physical identity modes act by zero.

**Intersection.** Any two nonzero subspaces of $W_n$ invariant
under the traceless multiplication modes intersect nontrivially.
They are modules over the unital ring obtained by adjoining
constants to (3). Its fraction field is the full symmetric
rational function field. After localization and extension
to the ordered rational function field, the ambient space is
the entire spin tensor. This follows by descent for the finite
permutation group, or by interpolation at a distinct orbit.
The modes with $0\le l<n$ separate all $\mathfrak{sl}_K$
actions by the invertible Vandermonde matrix. They generate
the full matrix algebra on the tensor. Thus each nonzero
localized subspace is the whole space, by faithful field
extension. Clearing denominators gives the intersection claim.
Polynomial tensors have no torsion here.

**Adjoints.** For $n\ge K$, the scalar polynomial ideal of
vanishing on one $K$-block is the irreducible minimal ideal
at parameter $1/K$. Its intrinsic contravariant Hermitian
form is positive by [Etingof–Stoica, Theorems 5.10 and 5.14](https://arxiv.org/abs/0901.4595v3).
The ambient polynomial form would be degenerate there.
For $2\le n<K$ use their Corollary 4.2 and $1/K<1/n$, with
the free centre restored. For $n=1$ use the ordinary oscillator.
The forms make different degrees orthogonal and give
$x_s^\dagger=y_s/\epsilon_2$ for the unsigned Dunkl action.
Tensor with the defining spin inner products and restrict to
simultaneous sign invariants. This gives a positive graded
form on $L_n$ with
$$
       T_{0,l}(X)^\dagger=\epsilon_2^{-l}T_{l,0}(X^\dagger).
$$
This is a mathematical contravariant form. The bulk parameters
need not be real. The adjoints in the reverse direction use
$\overline{\epsilon_2}^{\,l}$.

If a graded subspace of $L_n$ is invariant under these two
families of modes, so is its degreewise orthogonal complement.
Each homogeneous piece is finite dimensional. Two nonzero
complementary spaces contradict the intersection claim.
For any invariant subspace, take highest polynomial degree
terms with the degree filtration. They span a graded subspace
stable under both families since each mode has a single degree
shift. If it is nonzero it is all of $L_n$. Subtraction of
leading terms and induction on degree give the same for the
original subspace. This proves simplicity for every $n$.

## The complete list

Put $h=\lfloor N/K\rfloor$. Choose arbitrary complex vector
subspaces
$$
 U_r\subseteq R_r,\qquad m\le r\le h,\qquad
 \boxed{\quad U_{r+1}\subseteq U_r\otimes\mathbb C[z]\quad}
              \quad(m\le r<h).                                    \tag{4}
$$
Equivalently, each coefficient in the last centre of every
polynomial in $U_{r+1}$ must lie in $U_r$.
At $r=h$ take $U_h\otimes W_{N-hK}$. For descending $r$,
retain from $U_r\otimes W_{N-rK}$ all vectors whose image
under $1\otimes\pi_{N-rK}$ belongs to the space just taken
at $r+1$. These are exactly the physical submodules of
$\widehat F_m$, with a unique choice (4) for each.

To prove this, let $M$ be a submodule at stage $m$. Its
intersection with the kernel in (2) is $U_m\otimes L_n$
for a unique $U_m$. Indeed $L_n$ is simple with scalar
endomorphisms. For $n>0$ any endomorphism commutes with (3)
and extends to the symmetric fraction field. By the same
interpolation on the ordered cover it is multiplication by a
symmetric rational function $f$. Commutation with $T_{1,0}(X)$
gives
$$
     \epsilon_2\sum_{\substack{s\\\mathrm{sites}}}
                   X_s\partial_{x_s}f=0
$$
for every traceless $X$, since the swap terms commute with $f$.
Taking the partial trace over all but one spin forces every
derivative to vanish. For $n=0$ the claim is immediate.
Thus a direct sum of copies of $L_n$ is semisimple with
submodules indexed by subspaces of the multiplicity space.
Multiplication by $\Delta_n^{2K}$ sends $M$ into this kernel
and is injective. Passing to $R_m/U_m$ shows
$M\subseteq U_m\otimes W_n$. For $n<K$ the kernel is already
everything. Otherwise the next image lies in
$U_m\otimes\mathbb C[z]\otimes W_{n-K}$, giving (4) on its
intersection with the next kernel. Any lift in $U_m\otimes W_n$
of an element of the image belongs to $M$, since two such lifts
differ by $U_m\otimes L_n$.

Conversely all the indicated lifts exist for any (4).
Indeed the next space lies by (2) in $R_m\otimes\operatorname{im}\pi_n$
and by (4) in $U_m\otimes\mathbb C[z]\otimes W_{n-K}$.
Their intersection is $U_m\otimes\operatorname{im}\pi_n$,
by splitting vector spaces over $\mathbb C$. The lifts are
in $\widehat F_m$ by (2). Equivariance proves stability.

For example at $N=K$ the original module has a simple kernel
$L_K$ and trivial quotient action on $\mathbb C[z]$. Every
nonzero submodule contains $L_K$ and is the inverse image
of a vector subspace of $\mathbb C[z]$. At $N=mK$ after
all $m$ restrictions the entire physical action of the
generators is zero. The opposite commutative branch with
dual sites follows by [GRZ (2.30)](https://arxiv.org/abs/2309.16929v3),
which preserves $t$ and sends traceless input to negative
transpose while switching $\epsilon_2,\epsilon_3$.

[Graded multiplicities](count.md).
