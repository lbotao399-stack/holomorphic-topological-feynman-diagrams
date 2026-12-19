# Conifold baryons before taking the radical

**[P]** The fixed-charge formula (4.50) of
[Cremonesi, Mekareeya and Zaffaroni](https://arxiv.org/abs/1607.05728)
(CMZ), used as a conjecture in their Appendix A, holds for the
quotient by the matrix F-terms at every rank. There is a stronger
statement about the multiplication of the operators.

Take the two $A_i:V_R\to V_L$ and two $B_j:V_L\to V_R$, with
$i,j=1,2$. Use the superpotential in
[ABJM, (2.5)](https://arxiv.org/abs/0806.1218),

$$
W=\frac{4\pi}{k}\operatorname{Tr}
 (A_1 B_1 A_2 B_2-A_1 B_2 A_2 B_1),\qquad k\ne0.
$$

Only nonvanishing of the coefficient is needed. Let $\mathcal R$ be
the complex polynomial ring on the entries divided by the ideal
of **all entries** of

$$
A_iB_jA_l-A_lB_jA_i,\qquad
B_iA_jB_l-B_lA_jB_i,\qquad 1\le i,j,l\le2 .
$$

These are exactly the four cyclic derivatives up to sign and the
common coefficient. Put $\dim V_L=\dim V_R=r\ge1$. Write
$\mathcal R_B$ for the polynomials transforming under
$A_i\mapsto g_L A_i g_R^{-1}$, $B_j\mapsto g_R B_j g_L^{-1}$
by $(\det g_L/\det g_R)^B$. Their total baryonic charge is $rB$.
At one colour write $S=\mathbb C[a_1,a_2,b_1,b_2]$, with $S_B$
the subspace of $A$-degree minus $B$-field degree equal to $B$.
Here $a_i,b_j$ denote scalar entries.

**Theorem.** Restriction to diagonal matrices is an isomorphism

$$
\boxed{\displaystyle
 \mathcal R_B\ \longrightarrow\ (S_B^{\otimes r})^{\mathfrak S_r},
 \qquad B\in\mathbb Z .}
$$

The symmetric group permutes the $r$ colours. The map preserves
each of the four letter counts and multiplication across charges.
The weight-zero case at unequal ranks holds with $r$ the smaller
rank and zero padding. At positive $B$, products of $B$ unit
baryons span the entire sector. At negative $B$ use $|B|$
anti-baryons. No restriction on the number of inverse letters in
a rational presentation is required.

## 1. Paths and traces

Adjacent $A$ labels can be switched across the intervening $B$,
and adjacent $B$ labels across the intervening $A$. Hence every
alternating path is determined by its scalar monomial and its
endpoints. Lift a weight-zero monomial to a loop at the left or
right vertex, writing $L(f)$ or $R(f)$. Lift a weight-one monomial
to $X(p):V_R\to V_L$. Extend linearly, with constants acting by
the identity times the constant. Path concatenation gives

$$
\begin{aligned}
L(fg)&=L(f)L(g),& R(fg)&=R(f)R(g),\\
X(fp)&=L(f)X(p)=X(p)R(f),&
\operatorname{Tr} L(f)&=\operatorname{Tr} R(f).
\end{aligned}
$$

The trace equality follows by cycling one arrow. For unequal
ranks it holds for zero constant term. In particular

$$
\det L(1+f)=\det R(1+f)\qquad(f(0)=0)
$$

even at unequal ranks, by taking the trace of the formal logarithm.
All formal series below are completed in field degree. The ideal
is homogeneous, so equality there implies equality of every
homogeneous component in $\mathcal R$, including nilpotents.

In weight zero the first fundamental theorem for linear groups
gives products of traces of loops. Indeed polarization pairs each
fundamental with a dual at its own vertex, yielding cycles.
Averaging over the compact groups lifts invariants through the
quotient in each finite degree. Choose the smaller vertex for all
traces. On it $f\mapsto\det L(f)$ is a homogeneous polynomial of
degree $r$ in $f$ (use $R$ instead if smaller). It defines a
linear map on symmetric tensors by polarization. On $f^{\otimes r}$
diagonal restriction returns exactly $f^{\otimes r}$. These
tensors span in characteristic zero, by extracting the coefficient
of $t_1\cdots t_r$ in a power of a linear combination.

For any list $f_1,\ldots,f_d$ in $S_0$, the coefficient of
$t_1\cdots t_d$ in

$$
\det L\left(\exp\left(\sum_{\substack{i=1\\\mathrm{insertions}}}^d
 t_i f_i\right)\right)
=
\exp\left(\sum_{\substack{i=1\\\mathrm{insertions}}}^d
 t_i\operatorname{Tr}L(f_i)\right)
$$

is the product of the $d$ traces. Only a finite Taylor polynomial
is needed for this coefficient. Thus the polarized map is onto
and diagonal restriction is its inverse. If either rank is zero
the invariant space consists of constants.

## 2. Every contraction is a block determinant coefficient

It suffices to take $B>0$ by exchanging arrows and vertices.
Use the first fundamental theorem for special linear groups in
the same polarized tensor space. For clarity, determinant tensors
also follow by tensoring with copies of the inverse determinant
character and antisymmetrizing the added slots in the linear-group
theorem. Opposite alternating tensors at a vertex contract to a
signed sum of products of identity tensors. Thus we need only $B$
alternating tensors at each end, joined by $rB$ paths of weight
one, and possibly closed cycles. This argument applies to the
quotient by the same averaging, with the character removed.

Give each path $e$ its own variable $t_e$ and scalar monomial $p_e$.
Number the alternating tensors at each end. In a $B$ by $B$ matrix
$P$ put

$$
P_{ij}=\sum_{\substack{e:\ j\to i\\\mathrm{paths}}}t_e p_e,\qquad
\mathcal X(P)=(X(P_{ij}))_{i,j=1}^B .
$$

The coefficient of the product of all $t_e$ in $\det\mathcal X(P)$
is the desired contraction up to the ordering sign. Indeed each
path must choose one row and one column within its blocks. The
choices are bijections at each tensor. The sign of the resulting
permutation is the product of the two sets of alternating signs
times the fixed sign of regrouping the paths. No factorial
remains for distinctly labelled paths. A trace $\operatorname{Tr}L(f)$
is inserted by multiplying the first block row by $1+t f$
before the lift and extracting $[t]$ after taking the determinant.
This multiplies the lifted determinant by $\det(I+t L(f))$.
Repeat for every trace.

## 3. A polynomial lift of a scalar determinant

Split each $f\in S_B$ linearly as

$$
 f=\sum_{\substack{j=1\\\mathrm{columns}}}^B
    a_1^{B-j}a_2^{j-1}p_j,\qquad p_j\in S_1 .
$$

For each monomial take the smallest possible $j$ for which the
displayed power divides it. In the first $B-1$ rows of $C(f)$
put $a_2$ on the diagonal, $-a_1$ just above it, and zero
elsewhere. Put $(p_1,\ldots,p_B)$ in the last row. Cofactor
expansion gives $\det C(f)=f$. Define

$$
 N_B(f)=\det\mathcal X(C(f)).
$$

Only the final $r$ rows depend on $f$. The degree in $f$ is $r$,
and diagonal restriction gives $f^{\otimes r}$ by the same
permutation of block rows and columns. The required identity is

$$
\boxed{\displaystyle \det\mathcal X(P)=N_B(\det P).}
$$

It is essential to prove this inside the F-term quotient. Merely
checking diagonal matrices would prove surjectivity of restriction
and leave injectivity open.

## 4. Proof of the identity

Write $P=a_1 F+a_2 G$ by removing one positive arrow from each
monomial. Both $F,G$ have entries in $S_0$. First suppose

$$
 \det F(0)\ne0,\qquad F(0)^{-1}G(0)
 \ \text{has distinct eigenvalues}.
$$

Only the scalar coefficients of the **linear part** are being
restricted. Over the completion $\widehat S_0$, consisting of
weight-zero formal series, $F$ is invertible. There is an
invertible $U$ over this ring with

$$
 U^{-1} F^{-1} G U=\operatorname{diag}(\mu_1,\ldots,\mu_B).
$$

Indeed first conjugate the constant matrix to a diagonal one with
entries $\lambda_i$. If the first remaining off-diagonal terms
are $E_{ij}$ in degree $d$, conjugate by $I+T$ with
$T_{ij}=-E_{ij}/(\lambda_i-\lambda_j)$ for $i\ne j$, $T_{ii}=0$.
This removes degree $d$ and changes no lower degree. The product
of these matrices converges degree by degree.

For a unit matrix $M$ over $\widehat S_0$, write $L(M)$ for its
entrywise block lift. Then

$$
 \det L(M)=\det L(\det M).
$$

Use Gaussian elimination over the local ring, choosing a pivot
with nonzero constant in each invertible stage. Elementary
additions lift to determinant one, diagonal entries give the
formula by multiplicativity, and a block swap gives $(-1)^r$.
The same holds for $R$. At equal ranks
$\det L(\det U)=\det R(\det U)$, including the constant factor.

Put $\ell_i=a_1+a_2\mu_i$. The two path actions give

$$
\begin{aligned}
P&=F U\operatorname{diag}(\ell_i)U^{-1},\\
\mathcal X(P)&=L(FU)\operatorname{diag}(X(\ell_i))R(U^{-1}),\\
\det P&=\det F\prod_{i=1}^B\ell_i,\qquad
\det\mathcal X(P)=\det L(\det F)\prod_{i=1}^B\det X(\ell_i).
\end{aligned}
$$

Each $\ell_i$ generates a prime ideal of the **scalar** formal
power series ring $\mathbb C[[a_1,a_2,b_1,b_2]]$. Replacing
$a_1$ by $\ell_i$ and leaving the other three coordinates fixed
has invertible linear part, hence a formal inverse obtained
successively by degree. The quotient is a power series ring in
three variables. Distinct linear parts with coefficient one on
$a_1$ make these primes pairwise nonassociate.

Thus two such factorizations of the same scalar $\det P$ agree
up to permutation and units. If $\ell_i'=v_i\ell_i$, the unit
$v_i$ has weight zero by applying the charge action and cancelling
$\ell_i$ in the scalar domain. It lies in $\widehat S_0$. Consequently

$$
 \det X(\ell_i')=\det L(v_i)\det X(\ell_i),\qquad
 \det F'=\det F\left(\prod_{i=1}^B v_i\right)^{-1}.
$$

The lifted determinant is unchanged. The degree-$B$ part of
$\det C(\det P)=\det P$ has nonzero coefficient of $a_1^B$ and
distinct projective roots. This is exactly the same genericity
test for the companion matrix. Comparing the two factorizations
proves the boxed identity.

Finally replace $P$ by
$P+u(a_1 I+a_2\operatorname{diag}(1,2,\ldots,B))$.
The determinant and discriminant tests pass outside a finite set
of complex $u$, since their leading coefficients are those of the
added pencil. Both sides of the identity are polynomials in $u$
with coefficients in $\mathcal R$. Interpolation gives the
identity at $u=0$. No colour matrix was inverted and no
cancellation took place in $\mathcal R$.

## 5. Consequences

Polarizing $N_B$ gives a linear map from symmetric tensors to
$\mathcal R_B$. Restriction composed with it is the identity
on pure powers. Sections 2–4 show that its image contains every
contraction coefficient, proving the theorem. Restriction is
evaluation, hence respects products. For generic $P$, the last
product formula in §4 also expresses the lifted determinant as a
product of $B$ unit determinants, absorbing $\det L(\det F)$ in
the first one. Each component in fixed field degree is a finite
sum of such products by truncation and polarization. Interpolate
in $u$ as above and extract the variables of §2. This proves the
unit-baryon assertion, including the $d<r$ inverse-letter case
in the notation of [Choi, Choi and Kim, §4.2.1](https://arxiv.org/abs/2609.19297).
Here the assertion concerns scalar polynomials.

With $t$ counting letters and $x,y$ the Cartan fugacities of
the two flavour $SU(2)$ groups, write $[n]_x$ for the character
$x^n+x^{n-2}+\cdots+x^{-n}$. Taking characters for $B\ge0$ gives

$$
\begin{aligned}
g_1(t,x,y;B)
 &=\sum_{\substack{l\ge0\\B\text{-field degree}}}
     t^{B+2l}[B+l]_x[l]_y,\\
g_r(t,x,y;rB)
 &=[\nu^r]\exp\left(
 \sum_{\substack{j\ge1\\\mathrm{cycle\ lengths}}}
 \frac{\nu^j}{j}g_1(t^j,x^j,y^j;B)\right).
\end{aligned}
$$

Here $[\nu^r]$ extracts the coefficient of the indicated power.
Exchange $x,y$ for negative charge. This gives CMZ (4.50) with
the brane counting of
[Forcella, Hanany and Zaffaroni](https://arxiv.org/abs/hep-th/0701236).
The [unequal-rank calculation](rectangular.md) handles nonzero
charges on rectangular blocks. See [the flux application](flux.md)
for the physical input needed to use these identities in three
dimensions and [the exact tests](baryons.py) for a check inside
the polynomial ideal.
