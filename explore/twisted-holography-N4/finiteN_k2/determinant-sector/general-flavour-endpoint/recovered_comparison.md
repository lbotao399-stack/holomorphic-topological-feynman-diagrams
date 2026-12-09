# The full original relative comparison, reconstructed from the operators

9 December 2026. This proof is reconstructed from the original operators
and the cited primary theorems. A historical score, a missing commit, or
a finite-dimensional example is not a premise. The freshly reconstructed
operator checks in this directory are independent controls.

The physical rank is \(N\geq0\), the auxiliary flavour number is
\(k\geq1\), and the two external spaces have dimension \(q\). The matrix
entries \(X_{ij}\), endpoints \(b_{ia},c_{dj}\), and empty mesons
\(m_{ad}\) commute. The endpoints \(\beta_{id},\alpha_{aj}\) anticommute.
Indices \(i,j\) range from \(1\) to \(q\), and \(a,d\) from \(1\) to
\(k\). Exterior derivatives act from the left.

## 1. The original relative space and its positive adjoint

The two even character equations, including every off-diagonal equation,
are

\[
\left(\sum_j\alpha_{aj}\partial_{\alpha_{bj}}
 -\sum_i b_{ib}\partial_{b_{ia}}
 +\sum_d m_{ad}\partial_{m_{bd}}\right)f=N\delta_{ab}f,
\]

\[
\left(\sum_i\beta_{ic}\partial_{\beta_{id}}
 -\sum_j c_{dj}\partial_{c_{cj}}
 +\sum_a m_{ac}\partial_{m_{ad}}\right)f=N\delta_{cd}f.
\]

The original odd relations are the images of

\[
R_{ad}=\sum_i b_{ia}\partial_{\beta_{id}}
       +\sum_j c_{dj}\partial_{\alpha_{aj}}.
\]

Take the quotient by all these images in the prescribed even character.
Set the squared norm of an even monomial to the product of the
factorials of its exponents, and set the squared norm of an ordered
exterior monomial to one. The dual of the quotient
is then the actual joint kernel of

\[
T_{ad}=R_{ad}^{\dagger}
 =\sum_i\beta_{id}\partial_{b_{ia}}
  +\sum_j\alpha_{aj}\partial_{c_{dj}},
\]

with the same even equations. This positive pairing is nondegenerate
in every fixed polynomial degree.

The differential and endpoint adjoint are

\[
\Delta=\Delta_0+\Delta_1,
\qquad
\Delta_0=\sum_{i,j,a}X_{ij}
 (\partial_{\alpha_{aj}}\partial_{b_{ia}}
  +\partial_{\beta_{ia}}\partial_{c_{aj}}),
\]

\[
\Delta_1=\sum_{a,d}\partial_{m_{ad}}
 \left(\sum_i\beta_{id}\partial_{b_{ia}}
       -\sum_j\alpha_{aj}\partial_{c_{dj}}\right),
\]

\[
h=\Delta_1^{\dagger}
 =\sum_{a,d}m_{ad}
 \left(\sum_i b_{ia}\partial_{\beta_{id}}
       -\sum_jc_{dj}\partial_{\alpha_{aj}}\right).
\]

Both endpoint operators preserve the original relative space. In
particular, using the two even equations gives

\[
\{T_{ad},h\}
 =-\sum_{c,e}m_{ac}m_{ed}\partial_{m_{ec}}
   +\sum_{b,e}m_{bd}m_{ae}\partial_{m_{be}}=0.
\]

The last two sums agree after renaming their indices. Also
\(\{T_{ad},\Delta_1\}=0\).

Fix the common left and right endpoint number \(L\). Let \(\lambda\)
and \(\mu\) be the external Schur partitions of \((b,\beta)\) and
\((c,\alpha)\), respectively, so that \(|\lambda|=|\mu|=L\).
For a partition, put

\[
\kappa(\lambda)=\sum_i\lambda_i(\lambda_i+1-2i).
\]

The complete endpoint Laplacian on this original relative space is

\[
\boxed{\quad
\Delta_1h+h\Delta_1
 =\bigl(\kappa(\lambda)+\kappa(\mu)+2NL\bigr)\,1.
\quad}                                                     \tag{1}
\]

Here are oscillator identities verifying its normalization. For each
flavour family \(v\), let \(E^v_{ab}\) be its flavour matrix units and
let \(C_v=\sum_{a,b}E^v_{ab}E^v_{ba}\). Direct differentiation gives

\[
2\sum_{a,d}
 \left(\sum_i b_{ia}\partial_{\beta_{id}}\right)
 \left(\sum_i\beta_{id}\partial_{b_{ia}}\right)
 =C_b-C_\beta+kL-\kappa(\lambda),
\]

\[
2\sum_{a,d}
 \left(\sum_j c_{dj}\partial_{\alpha_{aj}}\right)
 \left(\sum_j\alpha_{aj}\partial_{c_{dj}}\right)
 =C_c-C_\alpha+kL-\kappa(\mu).
\]

Using (T=0), the part of the anticommutator without an \(m\)-derivative
is

\[
\kappa(\lambda)+\kappa(\mu)-C_b-C_c+C_\alpha+C_\beta.
\]

The two parts with an \(m\)-derivative are, using the original even
equations,

\[
C_b-C_\alpha+2N\deg\alpha+N\deg m-kN^2,
\]

\[
C_c-C_\beta+2N\deg\beta+N\deg m-kN^2.
\]

Finally their trace equations give

\[
\deg\alpha+\deg\beta+\deg m=L+Nk,
\]

which proves (1). This calculation takes place on the full original
relative space, rather than a replacement ambient complex.

If the scalar in (1) is nonzero, division of \(h\) by that numerical
scalar contracts the endpoint complex. If it is zero, positivity gives

\[
\|\Delta_1f\|^2+\|hf\|^2=0,
\qquad \Delta_1f=hf=0.
\]

Thus endpoint cohomology in the zero-scalar case is exactly the actual
relative multiplicity space. Determining its dimension still requires
the relative calculation below; a Casimir equality alone is insufficient.

## 2. The exact relative Hom space, before any use of a resolution

For this calculation, use the standard superspace with even coordinates
\(b_a\) and odd coordinates \(\beta_d\), denoted
\(V=\mathbb Q^{k|k}\). Its positive and negative odd matrix units on the
left endpoints are \(b_a\partial_{\beta_d}\) and
\(\beta_d\partial_{b_a}\). On the right endpoints the corresponding
contragredient, parity-shifted actions are
\(c_d\partial_{\alpha_a}\) and
\(-\alpha_a\partial_{c_d}\). Consequently the genuine total positive
odd action is \(R_{ad}\), and the genuine negative odd action is the
coefficient of \(\partial_{m_{ad}}\) in \(\Delta_1\).

The external multiplicity spaces are therefore

\[
S_\lambda(V),\qquad
\Pi^L S_{\mu'}(V^*),
\]

where a prime transposes the partition and \(\Pi\) reverses parity.
The right formula is the ordinary identity obtained by parity shifting
the dual superspace; it also fixes the relative minus sign above.
These covariant tensor modules are simple whenever their hook
condition holds, by Cheng–Kwon–Lam, Section 2.3. A failed hook condition
means that the original endpoint summand is absent.

Write \(\mathfrak g=\mathfrak{gl}(k|k)\), with its two even diagonal
blocks \(\mathfrak g_0\), positive odd block \(\mathfrak g_{+1}\),
negative odd block \(\mathfrak g_{-1}\), and
\(\mathfrak p=\mathfrak g_0+\mathfrak g_{+1}\). The empty variables
transform as \(\mathfrak g_{-1}\) under the even blocks. The positive
odd action on this factor is zero, precisely as on
\(\mathfrak g/\mathfrak p\). The two original character equations
become the character with weights \((-N^k;N^k)\), namely
\(\operatorname{Ber}^{-N}\); the Berezinian character has weights
\((1^k;-1^k)\).

At empty degree \(r=\deg m\), the algebraic dual of the original
relative multiplicity space is exactly

\[
\operatorname{Hom}_{\mathfrak p}
 \left(\operatorname{Sym}^{r}(\mathfrak g_{-1})
            \otimes S_\lambda(V),
       \operatorname{Ber}^{-N}S_{\mu'}(V)\right).             \tag{2}
\]

Indeed the even part of this Hom condition is exactly the pair of
determinant-character equations. Its positive odd part is exactly
annihilation of all original \(R_{ad}\)-images. Nothing else has been
imposed. The displayed Hom is the underlying multiplicity space,
including both parities, rather than only even intertwiners. The
cochain convention contributes the overall parity \(\Pi^{L+r}\).

Let \(U(\mathfrak g)\) denote the universal enveloping algebra. Define
the literal induced term used by Cheng–Kwon–Lam, equations (4.1)–(4.2),

\[
Y_r=
 \left(U(\mathfrak g)\otimes_{U(\mathfrak p)}
       \operatorname{Sym}^{r}(\mathfrak g/\mathfrak p)\right)
       \otimes S_\lambda(V).
\]

The super exterior power in that source is the symmetric power in this
formula because \(\mathfrak g/\mathfrak p\) is purely odd; its parity
is \(r\). The tensor identity and Frobenius reciprocity identify (2)
with

\[
\operatorname{Hom}_{\mathfrak g}
       (Y_r,\operatorname{Ber}^{-N}S_{\mu'}(V)).             \tag{3}
\]

This also identifies the actual differential and its dual, with their
arrows fixed. The source has the induced Koszul arrow
\(Y_r\longrightarrow Y_{r-1}\). Precomposition therefore gives
the cochain arrow
\[
\operatorname{Hom}_{\mathfrak g}(Y_{r-1},\operatorname{Ber}^{-N}S_{\mu'}(V))
\longrightarrow
\operatorname{Hom}_{\mathfrak g}(Y_r,\operatorname{Ber}^{-N}S_{\mu'}(V)).
\]
It increases \(r\) and is the algebraic dual of the original
\(\Delta_1\); under the positive pairing it is its adjoint \(h\).
The original arrow itself decreases \(r\). To calculate that arrow,
the induced Koszul differential multiplies once by a negative odd
matrix unit and removes its corresponding symmetric factor.
Under tensor identity the negative odd action is

\[
\sum_i\beta_{id}\partial_{b_{ia}}
 -\sum_j\alpha_{aj}\partial_{c_{dj}}.
\]

Removal of the symmetric factor is \(\partial_{m_{ad}}\), with its
ordinary polynomial multiplicity. The chain transpose of the Hom
cochain arrow is therefore exactly the displayed original
\(\Delta_1\), including its relative minus sign. For a product of
\(r\) empty variables the sum has
exactly \(r\) summands, one for each removed factor; there is no
alternating sign between these commuting factors. The parity
\(\Pi^{L+r}\) accounts for their super exterior origin.

In particular, the next step does not replace the original complex by
an arbitrary resolution before applying a non-exact Hom functor.
It calculates the very terms \(Y_r\) in (3).

## 3. The actual Casimir block of the induced term

Use Cheng–Kwon–Lam's Casimir normalization from Section 3. On the source
simple tensor module its value is

\[
\kappa(\lambda)+(2k+1)L.
\]

On the target \(\operatorname{Ber}^{-N}S_{\mu'}(V)\) it is

\[
-\kappa(\mu)+(2k+1)L-2NL.                                \tag{4}
\]

For completeness, its highest weight is

\[
(\mu'_1-N,\ldots,\mu'_k-N;
 N+\max(\mu_1-k,0),\ldots,N+\max(\mu_k-k,0)).
\]

In the Casimir formula, the \(N^2\) terms from the two blocks cancel;
the \(N\rho\) terms cancel; the remaining change from the untwisted
module is (-2NL). Since
\(\kappa(\mu')=-\kappa(\mu)\), this proves (4).
The two values agree exactly when (1) has scalar zero.

The precise input from Cheng–Kwon–Lam is the following property of
their actual induced terms. Proposition 4.1 and equations (4.2)–(4.3)
identify the generalized source-Casimir block of \(Y_r\) as a module
with a Kac flag. Its factors are the Kac modules of highest weights
\((w\circ\lambda)^{\natural}\), once each, where \(w\) is a minimal
shuffle of the two even blocks of length \(r\). Their Theorem 5.1 is
proved by splitting this same flag: these length-\(r\) highest weights
are pairwise incomparable, and Lemma 5.4 makes their extensions vanish.
It follows that this actual block is a direct sum of the stated Kac
modules as \(\mathfrak g\)-modules. Here \(w\circ\lambda\) is the
ordinary shifted permutation of the weight, and \(\natural\)
transposes only its odd tail as in their equation (2.2).

Their proof initially uses infinitely many odd indices. Its truncation
applies to the actual terms here. As an even-block vector space the
induced term is

\[
\Lambda(\mathfrak g_{-1})\otimes
\operatorname{Sym}^{r}(\mathfrak g_{-1})\otimes S_\lambda(V).
\]

Every omitted odd diagonal weight is nonnegative in every factor.
Requiring those weights to be zero therefore removes the omitted
indices from each factor individually and gives exactly the finite
\(Y_r\), with its actual Koszul differential. This operation is exact
on weight spaces. It also preserves the Casimir eigenvalue formula:
omitted coordinates are zero in that formula. The surviving Kac
factors are precisely the finite Kac modules in Corollary 4.1; the
same extension-vanishing proof splits their flag. Thus no additional
finite-rank Casimir collision is being inferred from characters.

A homomorphism from a generalized Casimir block to the simple target
in (3) is zero unless the eigenvalues agree. In the equal-eigenvalue
block, a Kac module has a unique simple highest-weight quotient.
Its Hom to that simple target consequently has dimension one exactly
when their highest weights agree, and otherwise dimension zero.
This is an evaluation of the actual Hom space (3).

## 4. Every endpoint strand and its multiplicity

Undoing \(\natural\) in the target weight gives the ordinary Levi
weight

\[
(\mu'_1-N,\ldots,\mu'_k-N;
 \underbrace{k,\ldots,k}_{N\text{ entries}},
 \mu'_{k+1},\mu'_{k+2},\ldots).
\]

Subtract the consecutive row indices. Its full shifted multiset is

\[
\{\mu'_i-i-N:i\geq1\}\ \cup\ \{-1,-2,\ldots,-N\}.       \tag{5}
\]

For a partition, the nonnegative entries in its shifted sequence are
its diagonal arm lengths; the missing negative integers are minus one
minus its diagonal leg lengths. The multiset (5) is repetition-free
exactly when every nonnegative \(\mu'_i-i\) is at least \(N\).
Matching (5) to the source sequence \(\{\lambda_i-i:i\geq1\}\)
therefore gives, with common diagonal size \(s\),

\[
\lambda_i-i=\mu'_i-i-N,
\qquad
\lambda'_i-i=\mu_i-i+N\qquad(1\leq i\leq s).             \tag{6}
\]

These conditions determine the matching shuffle uniquely. Among the
first \(k\) entries of (5), its first \(s\) entries are nonnegative
and cross none of the inserted \(-1,\ldots,-N\). Every other one
crosses all \(N\) inserted entries. Entries from the original
\(\mu'\)-sequence retain their mutual order. Its length is exactly

\[
r=N(k-s).                                                  \tag{7}
\]

To write all solutions, let \(\alpha\) have at most \(s\) rows and
let \(\beta\) have at most \(s\) columns. Equation (6) is equivalent to

\[
\boxed{
\begin{aligned}
\lambda&=(s+\alpha_1,\ldots,s+\alpha_s,s^N,\beta),\\
\mu&=(s+\beta'_1,\ldots,s+\beta'_s,s^N,\alpha'),\\
L&=Ns+s^2+|\alpha|+|\beta|,\\
r&=N(k-s),\\
g&=-s^2-|\alpha|-|\beta|.
\end{aligned}}                                             \tag{8}
\]

Here \(s^N\) means \(N\) rows of length \(s\). The allowed range is
\(1\leq s\leq\min(k,q-N)\), together with
\(\alpha_1,\beta'_1\leq q-N-s\). Each pair occurs once. At (L=0)
there is only the determinant vacuum \((\det m)^N\), with
(r=Nk) and (g=0). There are no other endpoint groups.

The ghost number in (8) follows directly from the original charge,

\[
g=-\deg b-\deg c=Nk-L-r.
\]

The complete derivation is: the positive Laplacian makes the
zero-scalar relative space equal its cohomology; (2)–(3) identify that
actual space; the split flag of the very same induced term evaluates
its Hom; and (5)–(7) calculate the unique allowed weight and degree.
No Euler-characteristic argument enters this list.

## 5. The one-sided calculation, with all weights and shuffle degrees

The one-sided complex consists of polynomials without \(c\), satisfying
the same two even character equations. Its endpoint differential and
positive adjoint are

\[
\sum_{a,d,i}\partial_{m_{ad}}\beta_{id}\partial_{b_{ia}},
\qquad
\sum_{a,d,i} b_{ia}m_{ad}\partial_{\beta_{id}}.              \tag{9}
\]

Extract the right determinant character first. The polynomial module
in \(m,\beta\) is exactly

\[
S_{(N^k)}(\mathbb Q^{k|q}),
\]

with even coordinates \(m_a\) and odd coordinates \(\beta_i\).
The commuting \(b_{ia}\) are the cochain coordinates dual to its
positive odd block. Hence the second operator in (9) is literally
the positive-odd cochain differential used by Cheng–Kwon–Lam,
Corollary 5.1. Tensoring the spectator exterior algebra in \(\alpha\)
and taking the left determinant character are exact operations for
the reductive even group.

In external right type \(\mu\), the \(\alpha\)-factor is
\(S_{\mu'}(\mathbb Q^k)\). It exists exactly when \(\mu_1\leq k\).
The required even-block highest weight of that cohomology is

\[
(N-\mu'_k,\ldots,N-\mu'_1;\lambda_1,\lambda_2,\ldots).
\]

Undoing the odd-tail transpose and adding the common constant \(k\)
to the shifted sequences gives source and target multisets

\[
\{N,N+1,\ldots,N+k-1\}\ \cup\ \{-1,-2,\ldots\},         \tag{10}
\]

\[
\{N+j-1-\mu'_j:1\leq j\leq k\}
 \ \cup\ \{\lambda'_j-j:j\geq1\}.                         \tag{11}
\]

Matching (10) and (11) gives exactly (6), with multiplicity one. One
way to check the equivalence without guessing a character is to use
the partition identity

\[
\{j-1-\mu'_j:j\geq1\}
 =\mathbb Z\setminus\{\mu_i-i:i\geq1\}.
\]

The first set in (11) must avoid the gap \(0,\ldots,N-1\) of (10).
That is precisely the condition that every nonnegative
\(\mu'_j-j\) is at least \(N\). Its complement then gives the two
arm/leg equations (6).

The cochain degree can also be computed exactly. For
\(N+j-1-\mu'_j<0\), its position in the decreasing source sequence
(10) is \(k-N-j+1+\mu'_j\); otherwise its position is
\(k-j+1+\mu'_j\). There are exactly \(s\) negative cases. Summing
these positions and subtracting (k(k+1)/2) gives the shuffle length

\[
\deg b=|\mu|-Ns=L-Ns.                                    \tag{12}
\]

Therefore \(\deg\beta=Ns\) and \(\deg m=Nk-Ns\). This is the
same \(r\) and \(g\) as in (8). The one-sided endpoint groups are
exactly the full list (8) subject to \(\mu_1\leq k\), once each.
This calculation concerns the actual differential (9).

Direct differentiation, with the same even equations, gives its
positive Laplacian

\[
\frac{\kappa(\lambda)+\kappa(\mu)+2NL}{2}\,1.             \tag{13}
\]

To check (13), the oscillator calculation first gives one half of
\[
\kappa(\lambda)+kL+C_m-C_\alpha-C_\beta-kN^2
                   +2N(\deg\alpha+\deg\beta).
\]
The left and right quadratic Casimirs of the square matrix \(m\)
coincide; denote their common operator by \(C_m\). The right
character equation gives
\[
C_m=C_\beta-2N\deg\beta+kN^2.
\]
In the one-sided right type \(\mu\), one has
\(\deg\alpha=L\) and
\(C_\alpha=\kappa(\mu')+kL=-\kappa(\mu)+kL\).
Substitution yields exactly (13).

Thus at scalar zero both one-sided endpoint operators vanish on
their actual multiplicity spaces, just as for the full endpoint.

## 6. Why the actual one-sided inclusion is an isomorphism in width

Suppose \(\mu_1\leq k\). The right endpoint simple covariant
supermodule, viewed now with even coordinates \(c\) and odd
coordinates \(\alpha\), has a nonzero degree-zero part in \(c\):

\[
S_\mu(\mathbb Q^{k|k})\big|_{\deg c=0}
 =S_{\mu'}(\mathbb Q^k)\neq0.
\]

The common kernel of all \(\alpha_a\partial_{c_d}\) in this simple
module is exactly that degree-zero part. Indeed, suppose a nonzero
vector of positive \(c\)-degree belonged to this kernel. Its even
span remains in the kernel and the same positive degree. Order the
odd blocks in the Poincaré–Birkhoff–Witt basis so that
\(\alpha\partial_c\) acts first. These operators kill the vector;
the opposite odd operators \(c\partial_\alpha\) can only increase
its \(c\)-degree, and even operators preserve the degree. The
generated submodule would therefore miss the nonzero degree-zero
part. That contradicts simplicity.

Now let a full relative representative \(f\in\bigcap\ker T_{ad}\)
have zero restriction at (c=0). Take its least nonzero \(c\)-degree,
which is positive. The equation \(T_{ad}f=0\) at one degree lower
says that every \(\alpha_a\partial_{c_d}\) kills that component:
the \(\beta\partial_b\) part preserves \(c\)-degree. In each
coefficient of the other variables this contradicts the preceding
simple-module statement. Therefore

\[
f\longmapsto f\big|_{c=0}
\quad\hbox{is injective on the full relative space of right width}
\quad\mu_1\leq k.                                        \tag{14}
\]

This restriction is the positive adjoint of the literal one-sided
inclusion into the original quotient: for a one-sided polynomial \(u\),

\[
\langle [u],f\rangle_{\mathrm{relative}}
 =\langle u,f\big|_{c=0}\rangle_{\mathrm{one\ sided}}.     \tag{15}
\]

There is no arbitrary choice of a map between equal characters.
The map in (15) is the original inclusion followed by the original
odd quotient.

It induces an isomorphism of endpoint cohomology. At nonzero scalar,
both endpoint complexes are acyclic by (1) and (13). At scalar zero,
the full endpoint cohomology equals its actual multiplicity space,
and its restriction is injective by (14). The restriction lands in
one-sided harmonic space: restriction intertwines \(h\) with the
second operator in (9), and on \(\ker T\) the first full endpoint
operator is

\[
\Delta_1=2\sum_{a,d,i}\partial_{m_{ad}}
                    \beta_{id}\partial_{b_{ia}}.
\]

Equations (8) and (10)–(12) give equal dimensions at each \(r\), with
all multiplicities included. The injective restriction is therefore
an isomorphism. The positive nondegenerate cohomology pairings in
(15) imply that its adjoint, the original one-sided inclusion, is
also an isomorphism. In particular the map on every listed
multiplicity-one summand is nonzero.

Restore \(\Delta_0\) by the filtration in matrix degree. In a fixed
total letter degree this is a finite filtration. If a total right
partition has first row at most \(k\), every endpoint right partition
appearing in its tensor product with a polynomial matrix factor is
contained in it by the Littlewood–Richardson rule, and has the same
width bound. The just-proved endpoint isomorphism therefore holds
on every first-page term in this sector. Finite filtered comparison
proves that the actual one-sided inclusion is an isomorphism for the
full original \(\Delta_0+\Delta_1\) cohomology in this sector.

## 7. The polynomial width comparison with Berezin integration

The one-sided polynomial homotopy in
`../../stable-proof/stable_proof.tex`, also written in Paper III,
Supplement S.3, extends from the bound \(k\geq\text{letter number}\)
to the bound on either external first row. Here is the precise change
in its hypotheses.

For an active subset of labels, every Specht constituent occurring
inside a fixed total right type \(\mu\) has partition contained in
\(\mu\). Every branching content therefore satisfies

\[
-(|\mu|-1)\leq c(\square)\leq\mu_1-1\leq k-1,
\qquad k-c(\square)\geq1.                                \tag{16}
\]

The actual flavour relations in the diagram presentation are precisely
the constituents with first row greater than \(k\); none occurs in
this sector. The original Jucys–Murphy factors \(k-J_i^A\) are
invertible on every active branching constituent. An inverse that
is a polynomial operator, with numerical rational denominators only,
is obtained from

\[
p(t)=\prod_{v=-(|\mu|-1)}^{k-1}(t-v),
\qquad
(k-J_i^A)^{-1}
 =\left.\frac{p(k)-p(t)}{(k-t)p(k)}\right|_{t=J_i^A}.       \tag{17}
\]

Here \(J_i^A=\sum_{j\in A}(ij)\) is the original sum of label
transpositions, and the content bounds imply \(p(J_i^A)=0\).
Also \(p(k)\neq0\), including the boundary case \(\mu_1=k\).

In the existing homotopy, changing an \(X\)-edge into an antifield
edge is the original polynomial operator

\[
\sum_{j,a}b_{ia}\alpha_{aj}\partial_{X_{ij}}.
\]

Its composition with the original row contraction realizes
\(k-J_i^A\). Formula (17) therefore makes every inverse step an
actual polynomial differential operator on the original one-sided
polynomials. It introduces no inverse empty meson. Apply these steps
successively to the homogeneous pieces with a fixed number of
meson-type edges, in increasing order, exactly as in that proof.
The finite elimination makes every cycle of positive antifield
number a boundary. The final antifield-free terms have identical
external partitions, at most \(N\) rows, and at most \(k\) columns;
this follows directly by the ordinary and exterior Cauchy
decompositions of the terminal polynomial semi-invariants. In the
present sector the last width condition is already satisfied.

The original vacuum normalization is

\[
\int(\det m)^N=\prod_{j=0}^{k-1}\frac{(N+j)!}{j!}\neq0.
\]

Consequently the original one-sided Berezin map has multiplicity
one precisely for identical partitions with at most \(N\) rows, in
ghost degree zero, and zero in every other ghost degree. Combining
this with Section 6 proves, for the full original relative complex,

\[
\boxed{
\dim H^g_{\lambda,\mu}=
\begin{cases}
1,&g=0,\quad\lambda=\mu,\quad\lambda_{N+1}=0,\\
0,&\text{otherwise},
\end{cases}
\qquad\text{if }\mu_1\leq k.}                            \tag{18}
\]

The isomorphism in degree zero is the original Berezin map.
The literal substitution

\[
X\mapsto X^{\mathsf T},\quad b\leftrightarrow c^{\mathsf T},
\quad\alpha\leftrightarrow\beta^{\mathsf T},
\quad m\mapsto-m^{\mathsf T}
\]

preserves the original equations and differential, and exchanges
the external sides. It proves (18) also when \(\lambda_1\leq k\).

Thus a negative cohomology class can occur only when both external
first rows exceed \(k\). This is an all-degree statement, and its
proof includes the actual comparison map.

## 8. The actual odd action and the physical linear differential

Assume \(N>0\). On the actual relative complex with differential \(h\),
consider multiplication by

\[
O_{ij}=\sum_a(b_{ia}\alpha_{aj}+\beta_{ia}c_{aj})
\]

and the original symmetry contraction

\[
\sum_a(\partial_{\alpha_{aj}}\partial_{b_{ia}}
             -\partial_{\beta_{ia}}\partial_{c_{aj}}).       \tag{19}
\]

Both supercommute with every \(T_{ad}\) and with \(h\). For
multiplication, the two relevant identities are

\[
T_{ad}O_{ij}=\beta_{id}\alpha_{aj}
                    +\alpha_{aj}\beta_{id}=0,
\qquad hO_{ij}=0.
\]

In the anticommutator of (19) with \(T\), its two contributions are
\(\partial_b\partial_c\) with opposite signs. In its anticommutator
with \(h\), they are \(m\partial_\alpha\partial_\beta\) with opposite
signs, after matching the original indices. The even characters are
also preserved.

The full mixed anticommutator is

\[
\begin{aligned}
\left\{\sum_a(\partial_{\alpha_{aj}}\partial_{b_{ia}}
                  -\partial_{\beta_{ia}}\partial_{c_{aj}}),
                 O_{\ell m}\right\}
={}&\delta_{jm}\sum_a
       (b_{\ell a}\partial_{b_{ia}}
                  +\beta_{\ell a}\partial_{\beta_{ia}})\\
 &-\delta_{i\ell}\sum_a
       (c_{am}\partial_{c_{aj}}
                  +\alpha_{am}\partial_{\alpha_{aj}}).
\end{aligned}                                               \tag{20}
\]

The two constant terms \(k\delta_{i\ell}\delta_{jm}\) cancel.
Each odd family anticommutes internally. These are the exact
\(\mathfrak{gl}(q|q)\) relations when the upper odd block acts by
(19), the lower odd block acts by \(-O\), the first even block acts
by the negative transpose of the left external action, and the
second even block acts by the right external action.

This constructs a genuine superalgebra action on the actual
\(H(h)\). It does not say that \(O\) preserves the polynomials
annihilated by both \(h\) and \(\Delta_1\): indeed
\[
\{\Delta_1,O_{ij}\}
 =2\sum_{a,d}\beta_{id}\alpha_{aj}\partial_{m_{ad}}
\]
can be nonzero. The action is well defined on \(h\)-cohomology because
it supercommutes with \(h\); the preceding commutator causes no
replacement of the physical differential.

For \(N>0\), the fixed empty degrees \(r=N(k-s)\) distinguish the
strands (8). Each fixed-\(r\) \(H(h)\) is therefore a finite actual
\(\mathfrak{gl}(q|q)\)-module. Its displayed even character is exactly
the one in Akin–Weyman, equation (4'), with their parameters
\(p=N+1\) and strand number \(s\). Their notation \(L_\gamma\) uses
exterior Schur convention: in ordinary Schur notation it is
\(S_{\gamma'}\). Transposing their two partitions and interchanging
their decoration partitions gives precisely (8). The first external
factor has the dual action just fixed in (20), as in their
\(F^*\otimes G\) convention. The supertrace character in their
Remark 3.5 is fixed by this displayed even character. Changing that
twist changes no odd operator.

Here is why this comparison of characters identifies an actual module
in this situation. The published module is simple by Akin–Weyman,
Theorem 4.4. Choose their highest weight and Borel in the actual
module constructed in (20). The highest weight occurs once and
there is no higher weight in the common character, so its vector
is killed by all positive root operators. The submodule it generates
has the unique simple highest-weight quotient with that highest
weight, namely the published simple module. That quotient already
has the dimension of the entire actual module, by the common full
character. Hence the generated submodule is the whole module and
its quotient has zero kernel. This argument uses the previously
constructed odd action; the character alone would not suffice.

The physical coefficient of \(X_{ij}\) in \(\Delta_0\) is

\[
\sum_a(\partial_{\alpha_{aj}}\partial_{b_{ia}}
             +\partial_{\beta_{ia}}\partial_{c_{aj}}),        \tag{21}
\]

with a plus sign. Its positive adjoint is multiplication by \(O_{ij}\).
The nondegenerate pairing between the original endpoint cohomology
and \(H(h)\) therefore makes its first induced differential exactly
the linear polynomial complex dual to the actual \(O\)-action.

One can track the published duality sign explicitly. The parity of
the summand with \(i=|\alpha|+|\beta|\) is \(s^2+i\). In the
supertranspose duality of Akin–Weyman, equations (47)–(48), the
upper odd block has action \((-1)^{s^2+i}\) times the transpose
of \(O\), with the conventions in (20). Their Corollary 4.2
identifies the resulting module with the same simple module.
Multiplying decoration degree \(i\) by

\[
(-1)^{\,is^2+i(i+1)/2}                                    \tag{22}
\]

removes this sign: the ratio in consecutive degrees is exactly
\((-1)^{s^2+i}\). By their equation (50), or the linear Koszul
duality construction of Section 2, this is the published linear
complex

\[
\mathrm X^{(N+s)\times s}_\bullet,
\qquad \text{its degree }i\text{ lies in ghost degree }-s^2-i.
                                                                  \tag{23}
\]

Thus (23) identifies the actual linear maps of the original
plus-sign differential (21), not only its generator list.

## 9. Polynomial elimination and every nonlinear connecting map

At fixed endpoint degree all spaces are finite. Eliminate each
nonzero endpoint differential pair over \(\mathbb Q\), retaining the
external actions. Restore \(\Delta_0\) during this elimination.
Every additional matrix contraction reduces the endpoint degree by
one, so the resulting series of substitutions terminates on each
generator. This is polynomial Gaussian elimination of the original
complex. Its remaining free generators are exactly (8) and the
vacuum. There are finitely many because both partitions have at most
\(q\) rows.

Denote this minimal polynomial free model by \(P\), over
\(\mathbb Q[X]\). It retains the original normalized Berezin
augmentation to
\[
\mathbb Q[X]/I_{(N+1)\times1}.
\]
Here \(I_{(N+1)\times1}\) is the ideal generated by the
\((N+1)\)-row minors. The vacuum is normalized by the nonzero
integral in Section 7.

Let \(F\) be the full minimal Lascoux free resolution of this matrix
rank ring. Raicu–Weyman, Section 2.3 and Theorem 3.1 specialized to
the minor ideal, give exactly the same strand generators, with
all \(1\leq s\leq q-N\), and the linear maps (23). Its polynomial
term is the vacuum strand \(s=0\). As a resolution, \(F\) is exact
in negative ghost degrees.

Exactness of \(F\) constructs a homogeneous equivariant chain map
\[
P\longrightarrow F
\]
lifting the normalized original Berezin augmentation. Start with
the identity on the degree-zero polynomial term and descend through
the ghost degrees. Freeness of each source term and exactness of
the next target kernel give the lift. The spaces of a fixed
internal degree are finite-dimensional semisimple external
representations, so the lift can be chosen equivariantly in each
degree.

For a generator in strand \(s\), (8) gives the identity
\[
L+g=Ns.
\]
Consequently a comparison component from strand \(s\) to strand
\(t\), and a differential component from \(s\) to \(t\), have
polynomial coefficient degrees
\[
\boxed{\quad
\deg_X(P\longrightarrow F)=N(s-t),\qquad
\deg_X(\text{differential})=1+N(s-t).
\quad}                                                     \tag{24}
\]

Neither map increases strand number. For the differential the only
possible zero-degree exception would be \(N=1,t=s+1\); minimality
excludes this constant differential. Thus \(F\)'s first \(k\)
strands form a subcomplex and the comparison lands there.

The constant comparison on each fixed strand intertwines its full
linear complex (23). Raicu–Weyman, Lemma 3.3, makes it a scalar
multiple of the identity on that entire strand.

Every such scalar is nonzero. To prove this, consider the mapping
cone of \(P\longrightarrow F\). By (18) the normalized Berezin
augmentation is an isomorphism on every external type of width at
most \(k\). The resolution augmentation of \(F\) is also an
isomorphism there. The cone consequently has zero cohomology on
all those types.

The vacuum comparison scalar is one. Suppose inductively that the
scalars of strands below \(s\) are nonzero, and cancel their unit
blocks in the cone by polynomial row and column operations. The
smallest remaining internal degree is \(s(N+s)\). In that degree
there are exactly two copies of
\[
S_{(s^{N+s})}\mathbb Q^q\otimes
S_{(s^{N+s})}\mathbb Q^q,
\]
one from each side of the comparison. Every other generator has
larger internal degree. If the strand-\(s\) scalar were zero, the
differential between these two copies would be zero. Cancellation
through a lower strand cannot create a constant term: every
off-diagonal passage has positive polynomial degree by (24),
and the intervening unit inverse has degree zero. There are no
remaining generators of smaller internal degree to receive a
differential, and no larger-degree generator has an element in
this degree. Both copies would therefore give nonzero cone
cohomology. Their width is \(s\leq k\), contradicting (18).
This proves the induction.

The comparison onto the first \(k\) strands is now a lower triangular
polynomial matrix with invertible constant diagonal blocks.
Its strictly decreasing-strand part is nilpotent; the geometric
series for its inverse is finite. Therefore it is a polynomial
chain isomorphism:

\[
\boxed{\quad
P\ \cong\ F_{\leq k}\qquad(N>0).
\quad}                                                     \tag{25}
\]

This conclusion includes every nonlinear connecting map, up to
that explicit type of polynomial change of free basis. It is not
an assertion that uncomputed nonlinear maps vanish or that their
coefficients can be read off from characters.

## 10. Exact onset, all-degree boundary case, and physical range

The quotient \(F/F_{\leq k}\) consists of the strands
\(s\geq k+1\). Its minimum internal degree is

\[
(k+1)(N+k+1).
\]

There is exactly one generator type in that degree:

\[
\lambda=\mu=((k+1)^{N+k+1}),\qquad
g=-(k+1)^2.
\]

Its quotient differential is zero in that internal degree and
there is no possible boundary there. The long exact sequence of
\(0\longrightarrow F_{\leq k}\longrightarrow F
\longrightarrow F/F_{\leq k}\longrightarrow0\)
raises its ghost degree by one in the original complex. Thus the
original first Berezin kernel is exactly

\[
\boxed{\quad
L=(k+1)(N+k+1),\qquad
g=1-(k+1)^2,\qquad
\lambda=\mu=((k+1)^{N+k+1}).
\quad}                                                     \tag{26}
\]

All negative groups vanish at smaller letter number. At every
letter number one also obtains

\[
H^0=\mathbb Q[X]/I_{(N+1)\times1},\qquad
H^g=0\quad\bigl(1-(k+1)^2<g<0\bigr).
\]

If \(q\leq N+k\), the quotient has no strands, so the auxiliary
comparison is an isomorphism in every degree. If \(q=N+k+1\), its
only strand is the single free rectangle with no decorations.
Hence the entire negative cohomology is

\[
H^{1-(k+1)^2}=(\det X)^{k+1}\mathbb Q[X],\qquad
H^g=0\quad(g<0,\ g\neq1-(k+1)^2).                           \tag{27}
\]

The first polarized class (26) is present exactly when
\(q\geq N+k+1\).

For the multilinear sector, let \(V_\lambda\) denote the symmetric
group representation of the indicated partition. The complete
kernel at onset is \(V_\lambda\otimes V_\lambda\). The hook product
of this rectangle gives its exact dimension

\[
\left(
 ((k+1)(N+k+1))!
 \prod_{j=0}^{N+k}\frac{j!}{(k+1+j)!}
\right)^2.                                                 \tag{28}
\]

Its one-matrix multiplicity is one, by taking the diagonal
symmetric-group invariants.

The zero-rank case has a separate exact calculation. In (8),
\(N=0\) forces \(r=0\) and \(\mu=\lambda'\), with at most \(k\)
diagonal boxes. Products of the original \(O_{ij}\) give the
coevaluation tensor in each such summand of the exterior algebra
on the \(q^2\) matrix slots. The tensor is nonzero exactly when
\(S_\lambda(\mathbb Q^{k|k})\neq0\), equivalently
\(\lambda_{k+1}\leq k\). It obeys the original equations:
\[
T_{ad}O_{ij}
 =\beta_{id}\alpha_{aj}+\alpha_{aj}\beta_{id}=0,
\qquad b_{ia}c_{dj}-c_{dj}b_{ia}=0.
\]
The second equality is the coefficient of \(m_{ad}\) in \(hO=0\).
Consequently these products give every endpoint summand, including
their actual exterior multiplication.

If \(f^\lambda=\dim V_\lambda\) and \(L=|\lambda|\), their positive
Gram scalar is
\[
\frac{L!}{f^\lambda}\,
     \dim S_\lambda(\mathbb Q^{k|k}).                        \tag{29}
\]
Indeed a cycle of length \(a\) has trace
\(k(1+(-1)^{a-1})\) on the graded tensor permutation. The
symmetric-group character formula for its total contraction
gives (29). The scalar is positive on exactly the listed
summands. Conjugating the positive adjoint of exterior
multiplication by these scalars identifies the original
plus-sign linear differential with the ordinary Koszul
differential restricted to these summands.

A higher elimination term with \(v\) matrix contractions has
\(v-1\) endpoint inverses, so increases the empty degree by
\(v-1\). For \(v\geq2\) it cannot land in the \(r=0\) endpoint
cohomology. Thus there is no higher term at \(N=0\).
Removing a box cannot increase diagonal size, so the allowed
summands form a subcomplex of the full Koszul resolution.
Its quotient begins with the unique square
\(((k+1)^{k+1})\) in internal and exterior degree
\((k+1)^2\). The same long exact sequence proves (26) and (28)
at \(N=0\). If \(q\leq k\), no summand is omitted and the full
Koszul resolution remains. If \(q=k+1\), the only omitted
partition is the top square \(((k+1)^{k+1})\); its exterior
component is one-dimensional and its free polynomial module
has character \((\det X)^{k+1}\). Thus (27) holds also at
\(N=0\).

Finally consider the original physical differential
\(Q_0+\Delta\) in a fixed charge sector whose maximum letter
number is strictly below (26). The auxiliary differential
preserves letter number and \(Q_0\) raises it. The bounded
letter filtration has the just-proved auxiliary Berezin
isomorphism on its first page. Substitution of graded
physical letters takes signed finite permutation invariants,
an exact operation over \(\mathbb Q\). Finite filtered
comparison therefore proves the original full classical
quasi-isomorphism in every such charge sector. This does not
assert that a negative auxiliary class survives a nonzero
physical differential at or beyond onset.

## 11. The original inter-flavour stabilization

There is a useful canonical presentation of the original relative
quotient. Take all polynomials modulo the images of both even
operators in Section 1 minus their specified characters
\(N\delta\), together with all original \(R_{ad}\)-images.
At every fixed polynomial degree the even representation is
semisimple and the odd-image subspace is stable under it.
Every even irreducible other than the required character is
generated by the even-character relation operators; on that
character these operators vanish. The inclusion of the original
character subspace consequently gives a canonical isomorphism
with this full coinvariant presentation.

In this presentation adjoining one flavour defines the actual map
\[
f\longmapsto m_{k+1,k+1}^{\,N}f.                            \tag{30}
\]
Every old even and odd relation commutes with this multiplication,
so its image is a corresponding new relation. The target's new
off-diagonal even equations are imposed by the target quotient;
they need not hold on the displayed raw polynomial.

The original differential commutes with (30). Old-flavour terms
give \(m_{k+1,k+1}^{\,N}\Delta f\). Mixed empty derivatives kill
the polynomial because it has no mixed new empty variable.
The new diagonal empty derivative is followed by a new-flavour
endpoint operator, which kills \(f\). New terms in \(\Delta_0\)
differentiate absent endpoints. This proves the chain identity
on actual polynomials before taking the quotient.

Berezin integration of the new flavour gives \(N!\). Relative
to the two determinant vacua the exact scalar is

\[
N!\,
\frac{\displaystyle\prod_{j=0}^{k-1}(N+j)!/j!}
     {\displaystyle\prod_{j=0}^{k}(N+j)!/j!}
=\frac{N!\,k!}{(N+k)!}\neq0.                               \tag{31}
\]

For \(N>0\), transfer this actual map to the two minimal polynomial
models. Its coefficient degrees are again \(N(s-t)\), and its
constant part on each retained strand is a scalar by the actual
linear-complex identification and Raicu–Weyman, Lemma 3.3.
The two Berezin maps are isomorphisms on widths at most \(k\),
and stabilization intertwines them by the nonzero factor \(N!\).
Its cone is therefore acyclic on these widths. Starting from
(31), the same minimum-rectangle induction in Section 9 proves
that every retained-strand scalar is nonzero.

The constant part is the original endpoint stabilization, so
(30) is nonzero on every already present endpoint Schur
summand when \(N>0\).

At \(N=0\), (30) is the raw inclusion. Use the coevaluation
polynomial of Section 10 in any retained external summand.
The same polynomial constructed with \(k+1\) flavours
restricts to the original \(k\)-flavour polynomial when
all new endpoints are set to zero. Its pairing with the
raw inclusion of the old polynomial is therefore the
strictly positive old norm given by (29). The target
coevaluation is in the actual relative harmonic space,
so this pairing proves that the induced quotient class
is nonzero. This proves endpoint nonvanishing also at
zero rank.

These arguments establish the nonvanishing without choosing
representatives by a character rule. They do not imply
injectivity on negative full cohomology: the added strand can
make an old class a boundary.

## 12. Scope of the reconstruction and exact controls

Sections 1–11 give the full endpoint list, the actual one-sided
comparison in width, the actual positive-rank linear maps,
the full polynomial nonlinear comparison, the exact onset for
all \(N\geq0,k\geq1\), the boundary formula (27), and the
original stabilization nonvanishing. The separate fresh exact
checks validate the recovered operators and finite examples;
they are not used as premises of these arbitrary-parameter
arguments.

In particular, the recovered nonlinear calculation at
\(N=1,k=2,q=3\) is an adjoint calculation in the actual
\(\ker R^\dagger\), with coefficient \(-36\). It validates one
original nonlinear connecting map. The forward differential
descends to the odd quotient and need not preserve those same
dual-kernel representatives; no unsupported forward
polynomial identity is asserted.

A closed ideal-by-ideal formula for all later negative groups
at unrestricted external dimension, their survival under
nonzero \(Q_0\), a complete expanded level-36 representative
at small flavour number, quantum brane corrections and the
normalized punctured-bulk comparison remain separate
calculations.

## Primary sources

- Shun-Jen Cheng, Jae-Hoon Kwon and Ngau Lam, *A BGG-type resolution
  for tensor modules over general linear superalgebra*,
  [arXiv:0801.0914](https://arxiv.org/pdf/0801.0914):
  Section 2.3, equation (2.2), Proposition 3.2, equations
  (4.1)–(4.3), Proposition 4.1 and its proof, Corollary 4.1,
  Theorem 5.1 and its proof, and Corollary 5.1. The proof above
  uses the actual induced terms and their split Casimir block.
- The existing original polynomial one-sided construction:
  `../../stable-proof/stable_proof.tex` and
  `../../../../../papers/III_holography/supplement.tex`, Section S.3.
  The only sharpened hypothesis is the exact bound (16), whose
  polynomial inverse is (17).
- Kaan Akin and Jerzy Weyman, *Minimal Free Resolutions of
  Determinantal Ideals and Irreducible Representations of the Lie
  Superalgebra gl(m|n)*, Journal of Algebra **197** (1997),
  559–583, DOI
  [10.1006/jabr.1997.7101](https://doi.org/10.1006/jabr.1997.7101):
  equation (4'), Section 2, Remark 3.5, equations (47)–(48),
  Corollary 4.2, Theorem 4.4 and equation (50). An
  [author-uploaded full text](https://www.academia.edu/76954083/Minimal_Free_Resolutions_of_Determinantal_Ideals_and_Irreducible_Representations_of_the_Lie_Superalgebra_gl_m_n_)
  was consulted in this reconstruction.
- Claudiu Raicu and Jerzy Weyman, *The syzygies of some thickenings
  of determinantal varieties*,
  [arXiv:1411.0151v2](https://arxiv.org/html/1411.0151v2):
  Section 2.3, equation (2.3), the minimal resolution in the
  minor case of Theorem 3.1, and Lemma 3.3 on equivariant
  endomorphisms of the entire linear complex.
