# What the six-field equation forces

Consider the local heat equation on flat $\mathbb C^5$ with odd primary fields $A,\mu,\eta$ of [Costello–Williams, (37)–(43)](https://arxiv.org/pdf/2110.14616v1#page=12). A constant top polyvector can be present. It has no internal propagator. Use the adjoint gauge cubic, the standard Lie action of divergence-free vector fields and the closed divergence kernel. Take a finite-dimensional ordinary complex gauge algebra with invariant **nondegenerate** symmetric kinetic form, also used in $\mu AA/2$. Allow invariant local interactions in the [primary length and weight grading](../../taxonomy/10d-order-three/exchange/primary/recursion.md#order-of-a-contact). Test all six-input projections with only $A$ and $\mu$ external.

Necessary and sufficient for this projection, with a choice of compatible kinetic form and local couplings, are
$$
 \dim\mathfrak g=496,\qquad
 C_6=\frac{C_2 C_4}{48}-\frac{C_2^3}{14400},\qquad
 \text{kinetic form a common nonzero multiple of the Killing form}.
$$
Here $C_j=\operatorname{Tr}_{\mathrm{ad}}((\operatorname{ad}X)^j)$ as in the [wheel calculation](README.md). These conditions select
$$
           \mathfrak{so}_{32},\qquad \mathfrak e_8\oplus\mathfrak e_8 .
$$
This tests local Lie algebras. It gives no global form of the gauge group. The abelian alternatives to the index factorization fail the specific nondegenerate Beltrami coupling imposed here.

## Graphs and local vertices

At order $n$ the interaction has length $2n+3$ and weight $5n$. The contributions (length, weight) before derivatives are $(1,0)$ for $A$, $(3,4)$ for $\mu$ and $(1,2)$ for $\eta$. Each derivative adds one to weight. Each vertex has odd valence, at least three. A one-field integrated derivative vanishes, and no undifferentiated linear density occurs in this grading. For $L$ loops the minimum number of external fields is
$$
                  3(4L+2)-2(5L+1)=2L+4 .
$$
Thus only a cubic hexagon and a tree with a cubic and a quintic occur. A bridge gives zero in the hexagon, hence all vertices have two internal flags.

For a cubic with $u$ vectors and $v$ three-vectors the derivative count is $u-2v$. The only cubic with $\eta$ is $\eta\mu^2$. With no external $\eta$ each of these uses one internal $\mu$ and one internal $\eta$. This exhausts the possible internal closed lines. Thus a wheel is entirely open or entirely closed. In the former the allowed vertices are the gauge cubic and $\mu AA$. In the latter all are $\eta\mu^2$.

A quintic with no $\eta$ and $u$ vectors has $5+u$ derivatives. Contraction with the vectors leaves at least one determinant of five momenta. There are only four independent momenta, so this vertex vanishes identically modulo derivatives. Consequently the sole trees have one $\eta$ in the quintic paired with the differentiated $\mu$ slot of a cubic. Here differentiation of the cubic means variation in that field. The cubic yielding two vectors is unique up to scale. On three conserved waves the diagonal pairings vanish and the other two entries in each vector row sum to zero. All products of three pairings are therefore equal up to sign. The alternating cubic is nonzero by the [polarization check](wick.log). For even vector count the other cubic is $\mu AA$. A cubic $\mu^2 A$ would require an invariant linear gauge form. Its two vector slots contract two momenta, and conservation with transversality leaves just the product $p_1(v_0)p_0(v_1)$. This is symmetric in the two odd vector slots, hence the cubic is zero.

## Two tests insensitive to the quintic

Use the ordered six momenta of the [dimension test](README.md#six-conserved-waves). Write $a_{ij}=p_j(v_i)$. Each vector row is arbitrary subject to $a_{ii}=0$ and zero row sum. Insert a pair $i,j$ through closed divergence. Both cubics supply the three-vector dual to $p_i\wedge p_j$ with incoming momentum $p_i+p_j$ at the quintic. In the gauge case this follows from the two derivative choices in $\mu AA/2$. For equal gauge colours $X$, the multiplier is the kinetic quadratic $B(X,X)$. In the vector case the multiplier is $\rho\, a_{ij}a_{ji}$ with $\rho=6b_2$ in the [source cubic convention](wick.md#type-i-comparison). Both use the same remaining kernel and degree-five vertex. The choice of a simultaneous sign for both multipliers is immaterial.

1. With $a_{i,i+1}=1$, $a_{i,i+2}=-1$ and all other entries zero modulo six, there is no reciprocal pair. Every tree is zero. The heat coefficient $(496-\dim\mathfrak g)/60480$ must vanish.
2. Put $+1,-1$ in the following two columns of each successive row, all other entries zero.
$$
       (1,2),\quad(0,2),\quad(3,4),\quad(4,0),\quad(5,0),\quad(2,0).
$$
Only $0,1$ are reciprocal. The symmetric fourth trace on $2,3,4,5$ is $1/6$. With all six vectors the measured heat value is $(-15/4)/(15\cdot6)=-1/24$. With the first two vectors replaced by colour $X$ the value is $C_2/(16\cdot15\cdot6)=C_2/1440$. The remaining quintic sees exactly the same four labels and the same internal three-vector in these experiments. Thus $\rho\ne0$ and
$$
                    B(X,X)=-\frac{\rho}{60}C_2 .
$$
This argument does not divide by $C_2$. Nondegeneracy now forces semisimplicity by Cartan's criterion. In particular the potential linear invariant is absent. For the defining trace of $\mathfrak{so}_{32}$ one has $C_2=30B(X,X)$ and $\rho=-2$.

## Testing arbitrary quintics

In each even channel take all gauge colours equal to $X$. On the four remaining slots of a quintic let $r$ be the number of vector slots. There are $3+r$ derivatives. Move derivatives on $\eta$ to the other four fields. By invariant theory with the same number of vector and covector indices, every tensor is a linear combination of pairings. A pair of volume tensors expands in these pairings. Three distinct momenta contract with $\eta$. On the closed line this produces the common five-momentum determinant with the sign of the omission and permutation. The external alternation cancels the sign when relabelling. What remains is a row-multilinear polynomial on the four slots, symmetric under permutations of the vector slots and of the gauge slots separately. For each vector row $i$ it chooses a column $j\ne i$ in the same four slots. This description allows arbitrary numbers of derivatives on any individual field.

Thus one can overestimate the available symbols by the orbit sums of the monomials with one such arrow from each vector. There are $1,4,6$ orbits at $r=0,2,4$. The tree map sums over unordered pairs, inserts $B(X,X)$ at a gauge pair or $\rho a_{ij}a_{ji}$ at a vector pair and places the four-slot polynomial on the complement. The signs agree because bringing a two-letter block through any slots is even and the determinant changes by the exterior assignment sign.

At a generic $X$, $B(X,X)\rho\ne0$. The map has blocks from $r$ to $r$ and $r+2$. Invertible row and column rescalings remove the two nonzero factors successively along this sequence. Eliminate column 5 in each six-label vector row except the last, where column 4 is eliminated. For the rescaled matrix [shuffle.py](shuffle.py) obtains

| Numbers of external vectors retained | Rank |
|---|---:|
| 6 | 5 |
| 6, 4 | 9 |
| 6, 4, 2 | 10 |
| 6, 4, 2, 0 | 10 |

A ten-row minor has determinant $-24$. In lexicographic orbit order, grouped by increasing $r$, the sole kernel vector is
$$
                    (0,\ 1,1,0,0,\ 0,0,1,2,0,0).
$$
See [pivot rows and exact kernel](shuffle.log). In particular a combination vanishing in the positive vector channels cannot change the pure gauge channel. The conclusion extends by polynomiality. The [quartic change of fields](exchange.md) realizes the kernel freedom.

Divide the measured polynomial by $C_2-60\operatorname{tr}R^2$ as a polynomial in $\operatorname{tr}R^2$. The quotient is
$$
 \frac{C_4}{96}-\frac{C_2^2}{28800}
 -\frac{C_2\operatorname{tr}R^2}{480}
 +\frac{(\operatorname{tr}R^2)^2}{32}
 +\frac{\operatorname{tr}R^4}{16}.
$$
Each term of this quotient is realized by the polarized quintic construction below. The remainder is purely gauge. By the rank calculation it cannot be altered while retaining all positive vector channels. Twice the remainder is
$$
                   C_6-\frac{C_2 C_4}{48}+\frac{C_2^3}{14400}.
$$
This proves necessity without assuming the quintic is built from characteristic traces.

## Sufficiency and the four couplings

For each symmetric invariant quartic in the two arguments $X,R$, use the corresponding cyclic expression with $\eta$ and four entries $A,\partial\mu$. Here $\partial\mu$ means the Jacobian with components $\partial_j\mu^i$. Apply one further incoming derivative to each of the last three entries in the three antisymmetric slots of $\eta$. Average over placements with the prescribed symmetric tensor. On a sewn pair this gives the common determinant times the quartic polarization. Summing the pair placements gives the polarization of the product with the quadratic. Fix the common multiplier by the [pure gauge exchange](../README.md#the-closed-exchange). This cancels the full polynomial when the displayed remainder vanishes. It works for different gauge colours by polarization, since the wheel symmetrizes their order. The action is invariant under constant gauge transformations and is local. This proves sufficiency for the stated projection.

More explicitly, in the ordering of [Costello–Williams, (53), (57)](https://arxiv.org/pdf/2110.14616v1#page=18), let $b_1$ be the coefficient of $\eta A(\partial A)^3$ with the three antisymmetric indices contracted as there. For the defining orthogonal form the required ratios in that trace ansatz are
$$
                 b_2=-\frac13,\qquad
   \frac{b_3}{b_1}=-\frac14,\qquad
   \frac{b_4}{b_1}=\frac14,\qquad
   \frac{b_5}{b_1}=\frac18 .
$$
They are unique within the ansatz by the four-column restriction in [shuffle.py](shuffle.py). In the source matching equations with $b_1=1/24$, this gives $(-1/3,-1/96,1/96,1/192)$. The repository heat scheme fixes the product of the two disk factors and the closed kernel. These ratios do not replace that product by an independently chosen propagator normalization. The [heterotic test](wick.md) detects the sign change relative to (56) and (61) of v1.

For a direct check [sew.py](sew.py) uses distinct skew matrices supported in a five-dimensional block of the vector representation. The adjoint action restricts to the exterior square of this block, 27 copies of the block and a trivial summand. The open moment integral has the same value in every relative cyclic gauge order by [waves.py](waves.py). For the tree, the code enumerates the unordered pair, then all 24 orders of the remaining four slots. It checks every even channel, including the constrained closed loop. In the first test the four reduced wheel coefficients are
$$
           -135,\quad 41/6,\quad 1/3,\quad -3/8 .
$$
The four tree contributions have the opposite signs. [Three sets of waves](sew.log) give rank five when fitting the pure gauge coefficient, the ratio $6b_2$ and the three relative quartic coefficients in the trace ansatz. The nonlinear products in the last channels use the already measured $6b_2$.

## Ordinary gauge algebras

Three or more simple factors give an uncancelled product of three distinct quadratic traces in the remainder. For two factors, comparing bidegrees $(4,2)$ and $(2,4)$ forces $C_4=C_2^2/100$ on each. Using the complex simple dimensions, the possibilities of total dimension 496 are
$$
 D_{16},\quad A_{18}\oplus B_8,\quad A_{18}\oplus C_8,\quad
 B_9\oplus D_{13},\quad C_9\oplus D_{13},\quad E_8\oplus E_8.
$$
On the first two opposite diagonal entries of $A_{18}$ with values $1,-1$, the quartic ratio is $25/1444$. On the first Cartan coordinate of $D_{13}$ it is $1/48$. This excludes the four classical pairs. The orthogonal identities above verify $D_{16}$.

Use the $E_8$ roots $\pm e_i\pm e_j$ for $i<j$ and the half-integer sign vectors with an even number of minus signs. With the standard orthonormal coordinate metric, [gauge.py](gauge.py) contracts all 240 roots on every symmetric component. On an argument of squared length $a$ the traces are $60a,36a^2,30a^3$. For two independent arguments of squared lengths $a,b$ the gauge part of the quartic quotient is $(a^2-ab+b^2)/4$, and the remainder is zero. [Dimension and trace checks](gauge.log).
