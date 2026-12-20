# Braid matrices from the screened unit step

Keep $N,M\ge2$ coprime and $q=N+M$, $t=N/q$. We calculate the exchanges of any number of highest-root lines on every output multiplicity space, up to a simultaneous change of basis. The inputs are the line fusion rule and two single-step three-point values. No identification with a quantum group category is required.

Use the simple relative algebra of [the charge calculation](fusion.md). It is rational and $C_2$-cofinite by [Arakawa–van Ekeren, Theorem 8.2](https://arxiv.org/abs/1612.09100v2). Its vacuum is of conformal field theory type, with zero space at weight one by its generators. Its contragredient has the same vacuum top and is simple, hence isomorphic to it. Thus [Huang, Section 1 and Theorems 4.1 and 4.6](https://arxiv.org/abs/math/0502533v2) give semisimple braided fusion, the positive half turn on a chiral vertex, and the twist $\exp(2\pi\mathrm i L_0)$ with $L_0$ the conformal zero mode. We give matrices on multiplicities in the tensor product. Precomposing intertwiners gives the corresponding right action.

## One box at a time

Take the simple object $X$ with charge representative $p\omega_1$, where $p=-c'$ and $\omega_1$ is the first fundamental weight. This representative is auxiliary. The physical sector is the unique neutral cyclic rotation of its affine labels. For a weakly decreasing integral row list $l_1,\ldots,l_N$ of sum $s$ and spread at most $M$, write
$$
 \mu^i=l_i-s/N,\qquad
 a_i=l_i-l_{i+1}\quad(1\le i<N),\qquad a_0=M-l_1+l_N.
$$
The cyclic choice exists and is unique since rotating the list of affine labels changes the residue $\sum_{\substack{1\le i<N\\\mathrm{finite\ labels}}}i a_i=s\bmod N$ by $M$ up to sign. At fixed $s$ the cyclic orbit specifies at most one row list. [The shifted roots](walls.md#the-affine-relation-and-the-full-rank-of-the-outgoing-tests) show that the different representatives give the very same highest character, including the exact conformal weight.

Fusion with $X$ adds one box to any allowed row, once each. To see this directly take the spectator set [of the fusion calculation](fusion.md#identification-and-the-sheet-polynomial). On that set use the character determinant with exponents $l_i+N-i$. Shifting all exponents by an integer does nothing, since the product of the spectator entries is one. Cyclically permuting the affine labels rotates the list of exponents up to a common shift and individual multiples of $q$. The latter have no effect on the entries. There is a **row sign** for the rotation, so it must be tracked when the representative is nonneutral.

Indeed let $C_s$ be the sign of the rotation to the neutral choice for a list of sum $s$. It depends only on $s$ modulo $N$ and $C_s C_1=C_{s+1}$ since rotations add. The unrotated determinant ratio times $C_s$ thus equals the fusion eigenvalue for the neutral representative. Multiplication by the signed sum of spectator entries increases one exponent by one. A forbidden move repeats a residue and gives zero. All other terms have sign $C_{s+1}$ and give precisely the stated sectors, by invertibility of the modular matrix. The dual $X^*$ removes one box by reversing the transitions. In particular $X\otimes X^*=\mathbf 1\oplus\theta$, writing a weight for its simple object and $\mathbf 1$ for the vacuum.

There are explicit three-point blocks for the whole rule. Adding to row $j$ changes the weight by $e_j-\frac1N\sum_{\substack{1\le i\le N\\\mathrm{sheets}}} e_i$. For $j=1$ the unscreened top is one. For $j>1$ the incoming charges $p\mu,p\omega_1$ need the screenings $-p\alpha_1,\ldots,-p\alpha_{j-1}$ in order $1>u_1>\cdots>u_{j-1}>0$. The first root sees the endpoint at one. The terminal label $a_{j-1}$ is positive. With the [interval weights](valleys.md#the-determinant-before-the-current-test) the top is
$$
 \prod_{\substack{1\le i<j\\\mathrm{chain}}}\mathrm B(X_{i,j-1},1-t).
$$
The ratios $u_i/u_{i-1}$ with $u_0=1$ give the product. The first beta arguments and the sums of the arguments have nonintegral parts from multiples of $t$ between one and $M+N-1$ in absolute multiplier. The same endpoint continuation as in [the root-step calculation](valleys.md#every-nonzero-root-step) works through chain length $N-1$. This is nonzero. The [finite bound](bound.md#a-dual-verma-test) is one since the defining representation has unit weight multiplicities, so these blocks descend to the simple modules.

## Two boxes and the quadratic relation

For $X\otimes X$ the row and column outputs are $2\omega_1$ and $\omega_2$ with $\omega_2=0$ when $N=2$. The two top amplitudes are $1$ and $\mathrm B(1-t,1-t)$. The exponents of the separation are
$$
 h_{2\omega_1}-2h_{\omega_1}=t(1-1/N),
 \qquad h_{\omega_2}-2h_{\omega_1}=1-t(1+1/N).
$$
Write $\sigma_i$ for positive exchange at positions $i,i+1$ in a string of $X$'s. To display its entries use the Hecke generator $T_i=\exp(\pi\mathrm i/q)\sigma_i$ and root $v=\exp(\pi\mathrm i t)$. Then
$$
 (T_i-v)(T_i+v^{-1})=0 .
$$
This is just the two measured phases, with the common scalar restored on every physical crossing below. Distant commutativity and the braid relation are unchanged.

## Paths and the local matrix

In $X^{\otimes s}$ grow $s$ boxes from zero, always keeping the row order and spread. Fusion with $X$ is multiplicity free, so a full path to a given output specifies a one-dimensional multiplicity line. For a box in row $i$ and column $j$ its content is $j-i$. Define the commuting double crossings
$$
 J_1=1,\qquad J_{r+1}=T_r J_r T_r .
$$
Here the $J_r$ are braid operators. On each path they have eigenvalues $v^{2c_r}$ for the content $c_r$ of box $r$. Indeed at the next box $(i,j)$ after $r$ boxes, with old weight $\mu$ and new weight $\nu$, the stress tensor gives
$$
 h_\nu-h_\mu-h_{\omega_1}
 =t(j-1-r/N)+(1-t)(i-1).
$$
Double braiding with the preceding $r$ objects gives the exponential of $2\pi\mathrm i$ times this difference by balancing. The $2r$ common scalar factors from the $T$'s cancel the term $-tr/N$. The contents of the available next boxes are pairwise distinct modulo $q$, since their differences in absolute value run from one to at most $M+N-1$. The joint spectrum therefore distinguishes all paths. Intermediate fusion projectors are recovered by ordinary interpolation.

Fix neighboring boxes $r,r+1$. Only the intermediate label can change, by naturality. At most one other path is possible, namely the path interchanging these two boxes. Put $x=v^{2c_r}$ and $y=v^{2c_{r+1}}$. They differ even if the alternative order is forbidden. For distinct rows the two contents are those of the next boxes of those rows just before the pair. For one row they differ by one. From $T_r J_r=J_{r+1}(T_r-v+v^{-1})$ its diagonal entry on this path is
$$
 A(x,y)=\frac{(v-v^{-1})y}{y-x}.
$$
If the two orders occur, the product of the two off-diagonal entries is fixed by the quadratic relation as
$$
 1+(v-v^{-1})A-A^2
 =\frac{(y-v^2 x)(y-v^{-2}x)}{(y-x)^2}.
$$
It is nonzero. A content separation of one between different rows would require adjacent equal rows, so the lower one could not go first. A separation of $q-1$ would require the first and last rows at maximal spread, so the first one could not go first.

For explicit matrices let $e_P$ denote the coordinate vector of a path $P$. If $P'$ has the exchanged order, the following choice gives the whole representation up to diagonal similarity,
$$
 \boxed{\displaystyle
 \sigma_r e_P=e^{-\pi\mathrm i/q}
 \left(A(x,y)e_P+\big(v^{-1}+A(x,y)\big)e_{P'}\right).}
$$
Omit the second term when $P'$ is forbidden. This coordinate choice makes no assertion about the leading constants of iterated screenings.

To verify compatibility, order boxes by the row and column requirements and impose the extra precedence
$$
 (N,j-M)\ \text{before}\ (1,j)\quad(j>M).
$$
Exactly the linear extensions of this partial order are allowed paths to the shape. Across an edge of the graph of extensions, divide the actual off-diagonal coefficient by the displayed one. The two ratios on opposite directions multiply to one by the product formula. Products agree around a commuting square by distant commutativity, and around a hexagon by the braid relation. For a hexagon the three boxes are incomparable. The completely reversed order requires all three swaps, so only the off-diagonal products contribute. The proposed coefficients match since each pair is used once on both routes.

Sort any extension toward a fixed extension by removing adjacent inversions. Each inversion is incomparable, hence can be swapped. Two possible next steps either commute or start the two length-three orders for three mutually inverted boxes. Induction on inversion count gives the same ratio along all descending routes. Thus all ratios come from a single diagonal basis change. In particular there is no problem at a zero quantum integer of higher order, even for $s\ge q$.

## Projection onto a physical line

In $N$ copies of $X$ project to the path that first adds the column of height $N-1$, then a box in row one. Its last weight is $\theta$. The intermediate column is $X^*$ by the single-step rule. In each consecutive block of $N$ strands form a fresh sequence $J_r$ starting at that block. At step $r$, with $c$ the required content and $b$ ranging over the other available contents from the required prefix, multiply the projector by
$$
 \prod_{\substack{b\ne c\\\mathrm{allowed\ next\ contents}}}
 \frac{J_r-v^{2b}}{v^{2c}-v^{2b}} .
$$
The product over the block is the identity on the chosen copy and zero on all the others. This follows first in the standalone block, then in any tensor product by functoriality.

For $d$ highest-root insertions with neutral output $\mu$, work at $s=dN$ and final row lengths $d+\mu^i$. If these are inadmissible the space is zero. Take the simultaneous image of the $d$ block projectors. Exchange neighboring blocks by passing each strand of the right block to the left in order, over all $N$ strands of the first block by positive crossings. In terms of $T$'s the overall scalar for this word is
$$
 e^{-\pi\mathrm i N^2/q}=v^{-N}.
$$
By naturality the resulting map preserves the image, and by the two braided tensor identities it is the physical exchange on $\theta^{\otimes d}$. For distinct simple sectors one uses different paths, possibly of different lengths, and a crossing maps to the image with the two paths interchanged. Such paths always exist by [generation from $\theta$](exchange.md#first-appearance-of-each-sector).

## At first appearance

For the two partitions $P,Q$ of common size $D$ in [the first-appearance calculation](exchange.md#first-appearance-of-each-sector), there is a smaller answer. The entire braid on the shortest trees is the tensor product of the two content matrices $T_r$ for $P$ and $Q$, with **no scalar left**.

To show this, write each copy of $\theta$ inside $X\otimes X^*$. The omitted vacuum in any pair cannot occur at the required output since $D-1$ insertions do not suffice. Regroup by a positive shuffle into $D$ copies of $X$ followed by $D$ copies of $X^*$. The first $D$ steps can only add the boxes of $P$, since any cancellation with a later removal would give a positive sum smaller than $D$. The same argument with the groups interchanged forces $Q$ on the dual side. The multiplicities $f^P f^Q$ exhaust the output with a single coupling of the two grouped sectors. Dual paths have the same matrices by the identical contents, quadratic phases and weight differences after reversing and negating the sheets. Both shapes have fewer than $N$ rows and fewer than $M$ columns for $D>0$, so the ordinary tableau paths suffice.

In any mixed order, positive crossing of an adjacent $X^*,X$ is absorbed in the shuffle. The opposite ordered pair contributes the double crossing, because both shuffles use positive crossings. This double crossing is scalar $\exp(2\pi\mathrm i t/N)$ by $h_\theta-h_{\omega_1}-h_{\omega_{N-1}}=t/N$. The vacuum alternative is again impossible after deleting the pair. Equal-type crossings pass through the shuffle by the braid relation. In exchanging two consecutive pairs there is one crossing of each mixed type and one of each equal type. The double-crossing scalar cancels the two factors $\exp(-\pi\mathrm i/q)$ exactly. This proves the tensor product assertion up to the change of basis induced by the shuffle.

## Exact matrices

Run `python3 -IB braid.py 3 4 4` for four highest roots on three sheets at $M=4$ with vacuum output. The arguments are $N,M$, the number of highest roots and optionally the $N-1$ output segment counts. The [program](braid.py) prints sparse columns in powers of $x=\exp(\pi\mathrm i/q)$ modulo its cyclotomic polynomial. It reduces each projected single block to a basis with identity on its pivot rows. To cross two blocks it expands only those two factors, applies the $N^2$ crossings, takes the new pivot coordinates and compares the reconstructed column to the full expansion. Each boundary weight serves as the initial list of row lengths of that block up to a common shift, which cancels from all content differences.

Run `python3 -IB braid.py | cmp - braid.log`. The [checks](braid.log) compare each projected rank with the [two-step rule](fusion.md#a-segment-on-every-adjacent-pair), verify the measured [two-line spectrum](exchange.md), the braid relations, the full twist and the [vacuum overlap](infinite.md#vacuum-overlap). For example the four-point space has dimension eight at $(3,4)$ and $(4,3)$. In both cases the first two highest-root exchanges give
$$
 \mathrm{tr}(\sigma_1\sigma_2^{-1})
 =-6x^5+3x^4-3x^3+6x^2+9.
$$
At two sheets the [direct contour connection](recouple.md) computes the four-point amplitudes with their leading coefficients.
