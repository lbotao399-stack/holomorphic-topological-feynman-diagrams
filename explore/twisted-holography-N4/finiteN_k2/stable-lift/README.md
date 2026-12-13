# Finite-flavour brane lifts of higher fortuitous primaries

At tree level let $N$ be the physical colour rank and $L$ the maximum number of superfield letters in a fixed charge sector. For every $k\ge L$, the relative Berezin map with $k$ auxiliary flavours is **surjective on cohomology**. A finite homotopy constructs a lift using traces and the mesons $M,P$ alone. At rank two it gives the level-36 primary $O_1$ for $k\ge18$ and the primary $O_n$ at level $24+12n$ for $k\ge12+6n$. The argument determines the image. The kernel of the full relative complex, which also contains $MM,R$, is open. [Berezin map and large-flavour conjecture, §4.5](https://arxiv.org/html/2611.18539v1#S4.SS5) · [Boundary primaries, §3.1](https://arxiv.org/html/2304.10155v3#S3.SS1)

## The level-36 calculation

Use Choi et al. (3.30) with the repository's ordered coefficients of $QC=C^2$. In the $\sigma_i/2$ Pauli basis the scalar matrices have components $\phi^m$. The cyclic two-index matrices $\beta_m$ have components $\mathrm i\psi_m$. The three-index matrix has components $f$, since its variation is $-\sum_m[\phi^m,\beta_m]$ over the three flavours. The two- and three-matrix traces give the dot and triple products with coefficients $1/2$ and $\mathrm i/4$. For general two-by-two inputs, centre each matrix by subtracting half its trace times the identity.

The singlet representative (3.19) obeys $[O_0]=-10[O'_0]$ by (3.17), where $O'_0$ is the operator used in the earlier [threshold lift](../threshold/README.md). In the source notation $O_1=(f\cdot f)O_0+f\cdot\xi+\chi$. The [ordered trace construction](primary.py) gives 33, 60 and 12 terms for $O_0,f\cdot\xi,\chi$. On traceless matrices their counts are 117, 54 and 1. The coefficient of the product of all nine independent fermion entries in $\chi$ is $-7680=-120\cdot4^3$. Here each three-component Pauli fermion volume gives four times the ordered matrix-entry volume, including the stored sign at subset $13$. Since every classical variation contains a scalar, this coefficient survives every boundary.

For the $SU(2)$ boundary at charge $(6,6,6;0,0)$ and length nine, exact rational elimination gives

| Subspace | Rank |
|---|---:|
| Boundaries | 62 |
| Boundaries plus every product of positive-length classes | 65 |
| After adjoining $O_1$ | **66** |

Lengths one, three and five have zero cohomology. Thus only a split into lengths two and seven can contribute. Quadratic and cubic fundamental traces generate the traceless colour invariants, with at most one cubic after reducing a pair of alternating tensors. Four quadratic factors span the length-eight domain of the boundary. At length seven use one cubic and two quadratic factors. In every complementary charge the [rank replay](products.py) computes the kernel of the actual matrix differential and multiplies it by the closed quadratic factors. There are 94 candidate products. Setting the central colour to zero also detects indecomposability of the centred class for $U(2)$. [Lower-length ranks](../supertranslations/README.md#boundary-classes-and-products)

The traceless $O_1$ has 289 component terms. At $U(2)$ its centred representative has 633 trace products and 3,908 component terms. Before colour evaluation its differential has **7,222 nonzero trace products**. Evaluating all of them on the four independent entries per matrix gives zero. This is the rank identity used in the first step of the lift below. [Full matrix evaluation](matrix_check.py)

For every $n\ge1$ the source primary is

$$
O_n=(f\cdot f)^n O_0+n(f\cdot f)^{n-1} f\cdot\xi
       +\frac{2n^2+n}{3}(f\cdot f)^{n-1}\chi .
$$

The matrix-entry calculation gives four exact identities,

$$
QO_0=0,\quad QO_1=0,\quad Q(f\cdot f)\,\chi=0,\quad
3Q(f\cdot f)(f\cdot\xi)+2(f\cdot f)Q\chi=0 .
$$

The product rule gives $QO_n=0$. Its scalar-free term is $(2n^2+n)(f\cdot f)^{n-1}\chi/3\ne0$. Its three odd-coordinate charges are all $4+2n$. The input has $7+2n$ letters, and each letter in this derivative-free sector consumes at least one unit of charge. Hence $L=12+6n$ suffices.

## Polarizing the one-sided differential

Work first with $s$ distinct even matrix slots. Replace the matrix in slot $i$ by a dyad $v_i\bar v_i$, where $v_i$ is a colour vector and $\bar v_i$ an independent covector. A multilinear trace word now connects rows to columns by a permutation $\sigma$ of the slots. Its cycles recover the traces. For an odd slot attach an independent exterior marker, place these markers on the right in slot order, and use their Koszul signs on relabeling. Multilinearity of rank-one matrices and graded polarization recover physical repeated letters in characteristic zero.

In the formal meson algebra put $m=\bar\psi\psi$, the $k\times k$ matrix of empty $M$ mesons. Work with its determinant vacuum $(\det m)^N$. Three possible connections from row $i$ to column $j$ suffice,

$$
x_{ij}=\bar v_i v_j,\qquad
y_{ij}=(\bar v_i\psi)m^{-1}(\bar\psi v_j),\qquad
h_{ij}=(\bar v_i u)(\bar\psi v_j).
$$

Here the indices $i,j$ label physical slots, and the displayed matrix products contract the auxiliary flavours. Only $h$ is odd and contains an antifield. Write connections in increasing row order. Localization at $\det m$ is a calculation in the formal polynomial algebra. Regularity before Berezin integration is proved below. Each regular term reconstructs a product of traces, $M$ and $P$ by following its connections; the only empty meson is $m$. These chains transform by the two determinant characters of the relative complex.

For a direct calculation put $\alpha=\bar\psi v$, $\beta=\bar v\psi$, $b=\bar v u$ with their indicated spectator and flavour slots. The one-sided BV contraction is the sum of $x_{ij}\partial_{\alpha_{rj}}\partial_{b_{ir}}$ and $\beta_{it}\partial_{m_{rt}}\partial_{b_{ir}}$ over the displayed component labels. The first preserves the number of $y$ connections, the second raises it by one. Call them $\Delta_1,\Delta_2$. Differentiate a selected $h$ at row $i$, with sign $(-1)^{\#\{j<i:\,j\text{ carries }h\}}$. The resulting two rows of the differential are

| Contraction | New mark at $i$ | Right action on $\sigma$ |
|---|---|---|
| $\Delta_1$ | $x$ | $k-\sum_{\substack{j\ne i\\j\text{ marked }y,h}}(ij)$ |
| $\Delta_2$ | $y$ | $N+\sum_{\substack{j\\j\text{ marked }y}}(ij)$ |

The transposition $(ij)$ exchanges the two target columns. Contracting the $\alpha$ of the same $h$ gives $k$, and differentiating the determinant gives $N$. For the first line, differentiation of another $h$ crosses the first odd $\alpha$; for another $y$, moving its odd $\beta m^{-1}$ back to the left gives the same minus sign. For the second line, $d(m^{-1})=-m^{-1}(dm)m^{-1}$ and exchanging the two odd endpoints gives the plus sign. Reordering the remaining $h$ factors leaves just the displayed row sign. [Permutation operator](polarized.py) · [Direct expansions in the repository's meson differential](endpoint_check.py)

## A finite inverse

Let $A$ be the rows marked $y$ or $h$. For either choice of sign, use the group-algebra elements

$$
G_A^-(k)=\sum_{\substack{\pi\in S_A\\\text{permutations}}}
 \operatorname{sgn}(\pi)k^{\#\mathrm{cycles}(\pi)}\pi,\qquad
G_A^+(N)=\sum_{\substack{\pi\in S_A\\\text{permutations}}}
 N^{\#\mathrm{cycles}(\pi)}\pi .
$$

The empty-set value is one. Set $J_i=\sum_{j\in A}(ij)$ over the active rows when $i\notin A$. Inserting $i$ as a singleton or after one element of an existing cycle gives

$$
G_{A\cup\{i\}}^-(k)=G_A^-(k)(k-J_i),\qquad
G_{A\cup\{i\}}^+(N)=G_A^+(N)(N+J_i).
$$

For $r=|A|$ one has $\|J_i\|\le r$ on the permutation basis. Hence $k-J_i$ is invertible if $k\ge s$, since $r\le s-1$. Its exact inverse is a polynomial. The sum of all transpositions on a label set is central and has integer eigenvalues: on any irreducible its scalar is the class size times the character of an involution divided by the dimension, hence rational, and it is an algebraic integer by the integral regular representation. The two nested central sums commute and their difference is $J_i$. With $p_r(t)=\prod_{v=-r}^{r}(t-v)$ this gives

$$
(k-J_i)^{-1}=
 \left.\frac{p_r(k)-p_r(t)}{(k-t)p_r(k)}\right|_{t=J_i}.
$$

Let $d$ turn one $h$ into $x$ with its row sign. The first recursion gives $\Delta_1=(G^-)^{-1}dG^-$, where each diagram uses its own active set. The ordinary contraction of $d$ turns each $x$ into $h$ with its row sign and divides by the number of $x$ and $h$ rows. Indeed the mixed changes on different rows anticommute and each such row contributes one diagonal identity. Conjugating the contraction gives $S$: on each $x$ at $i$ make that same change and act by $(k-J_i)^{-1}$ on its targets. Set $S=0$ on all-$y$ diagrams. Then

$$
\Delta_1S+S\Delta_1=1-\operatorname{pr}_{\mathrm{all}\ y}.
$$

This inverse preserves regular polynomial chains. On a selected $x$ row the bare change to $h$ is multiplication by $h_{ij}$ followed by differentiation in $x_{ij}$, summed over its target column. On the resulting $h$ row, its fixed-row $\Delta_1$ followed by this reverse change acts by $k-J_i$. Both are polynomial operations on $m,x,\alpha,\beta,b$. Their finite inverse polynomial therefore preserves regularity. Row marks are selected by the degrees in the independent spectator rows $x$, $\beta$, $b$. The original two-flavour-group character also survives every contraction and change. Thus all expressions can be evaluated in the original relative quotient.

## The terminal term and the lift

For a $\Delta=\Delta_1+\Delta_2$ cycle, start at its lowest $y$ degree. Subtract $\Delta S$ of that homogeneous part and repeat in increasing $y$ degree. The lowest part is $\Delta_1$-closed, so each step removes it until only all-$y$ terms can survive. Denote the sum of the corrections by $H$. The construction takes at most $s$ steps and is equivariant under relabeling. At positive antifield degree an all-$y$ term is impossible.

For a pure-$x$ input at antifield degree zero, each elimination changes one of the remaining $x$ rows to $y$ with the factor $-(N+J_i)(k-J_i)^{-1}$, averaged over those rows. Along each order of elimination the two central products telescope. Nested central elements commute, so every order gives the same terminal action,

$$
(-1)^s G_{\{1,\ldots,s\}}^+(N)\bigl(G_{\{1,\ldots,s\}}^-(k)\bigr)^{-1}.
$$

In the physical colour space let $P_\pi$ permute factors of $(\mathbb C^N)^{\otimes s}$. Its trace pairing is
$\operatorname{Tr}(P_\sigma^*P_\pi)=N^{\#\mathrm{cycles}(\sigma^{-1}\pi)}$.
This is the matrix of $G^+(N)$, so its kernel is exactly the physical multilinear trace identities. The dyad evaluation tests all matrix coefficients of these permutation tensors. Graded polarization gives the same kernel criterion for each physical multiset. Hence a physically zero pure-$x$ residual also satisfies $\Delta H v=v$.

Choose a trace representative of a physical $Q$-cycle and multiply it by the determinant vacuum to give $C_0$. At positive antifield degree define

$$
C_{j+1}=-H Q C_j,\qquad
\Delta C_{j+1}=-QC_j .
$$

For $j=0$ the second equality follows from the physical Gram kernel. Thereafter $\Delta Q C_j=-Q\Delta C_j=0$, and positive antifield degree eliminates the terminal term. The differential $Q$ raises letter length by one, while $H$ preserves it. In a sector of maximum length $L$, a homogeneous seed of length $s_0$ therefore gives the closed finite representative

$$
\sum_{\substack{0\le j\le L-s_0\\\text{antifield degrees}}}(-HQ)^j C_0 .
$$

The charge bound is finite because the empty constant ghost is removed and every remaining letter has positive total charge. Berezin integration kills the positive-antifield columns. In the repository convention $\int e^{\bar\psi B\psi}=(\det B)^N$ for a flavour matrix $B$. Applying $\det(\partial_B)^N$ gives $\int(\det m)^N=\prod_{j=0}^{k-1}(N+j)!/j!$. Indeed $\det(\partial_B)(\det B)^t/ (\det B)^{t-1}$ is constant by covariance. At the identity its determinant expansion counts permutations with $t$ choices per cycle, giving $t(t+1)\cdots(t+k-1)$. The vacuum factor is nonzero. This proves surjectivity for every $k\ge L$.

For $O_1$ the seed is the [633-term centred polynomial](primary.py). Its brane representative above has columns $j=0,\ldots,9$ at $k=18$, and its integral is $18!\,19!\,O_1$. This is a finite operator formula. The [descent implementation](descent.py) expands small representatives and retains all slot and endpoint signs. The [certificate](checks.json) checks the 7,222-term input identity in full rank-two matrices and every inverse denominator at $k=18$. It expands two lower-charge lifts through their final columns and compares forty individual operator actions with the native meson differential. The [eighteen-flavour archive](level36-explicit/coherent-lift.md) supplies all ten columns in factored form, checks their endpoints and reproduces the normalized primary.

Run `python3 verify.py` in this directory. The replay uses standard-library rational arithmetic.
