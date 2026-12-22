# The octics and the mixed tetrahedron on nineteen letters

Consider a relation on the 101 ordinary colour types left by the [first-bracket test](../first19/). At cyclic degree sixteen the **only** possible ambiguity in the mixed tetrahedron is the [substituted seventeen-letter relation](../descents/). After subtracting that relation, the double-octic coefficient and mixed tetrahedron vanish and the formal skew-trace expansion is zero. This step leaves the lower cyclic projections to be checked separately.

## Joint rank

For free Lie $L$ write $M_\lambda=(S_\lambda L)_L$ and $C_r=M_{(r)}$. Restrict to sixteen-dimensional rotations, average over reflection and lift the product of the octics from $\operatorname{Sym}^2 C_8$ to
$$
 D=(\operatorname{Sym}^2(\operatorname{Sym}^8 L))_L,\qquad
 P=\ker(D\longrightarrow\operatorname{Sym}^2 C_8).
$$
The formal skew-trace expansion of a relation belongs to the [orthogonal kernel](../kernel/) $K$. Its total cyclic degree is at most sixteen, by the first-bracket test and evenness of each cyclic degree. At degree sixteen every term except the lifted double octic and $M_{(8,4,4)}$ has an external metric. Use the following simultaneous tests on the formal expansion and these two coefficients.

* At total cyclic degree eighteen require zero.
* At degree sixteen take $(8,8),(10,6)$ and **one** of $(8,4,4),(6,6,4)$ for each ordinary type. Require equality with the expansion of the lifted double octic and mixed tetrahedron on those signatures. These tests exclude all metric blocks. The two-block signatures vanish on the tetrahedron since its initial shape has three rows.

The [character count](check.py) and [fixed ranks](replay.log) are
$$
\begin{array}{c|rrrrr|r}
 &K&D&M_{(8,4,4)}&P&M_{(7,5,5)}&\text{joint rank}\\ \hline
 \text{copies}&715&743&308&278&5&1483 .
\end{array}
$$
The rank is a lower bound over characteristic zero. The kernel has at most
$$
 715+743+308-1483=283=278+5
$$
copies. Changing the lift by $P$ gives 278 independent solutions, detected by the lift itself. The five [relation descendants](../descents/README.md#ranks-after-substitution) give independent solutions modulo these by projection to $M_{(8,4,4)}$. This exhausts the kernel, type by type. Subtract these descendants and change the lift to obtain the stated vanishing. In particular the argument does not require an a priori description of all degree-sixteen descendants in $K$.

## Cyclic functionals

Each [record](columns.txt) gives the three-block choice, a number $m=2$ or $3$, the shape, the multiplicities of $K,M_{(8,4,4)},D$, the required rank and the columns. The choice **joint** uses $(8,4,4)$ and **six** uses $(6,6,4)$. Use [the earlier column convention](../old18/README.md#the-spin-tests), with one extension. In a block specified by $r,f$ of length $r+f$, all entries are passive when $f=0$. Otherwise keep the first $f+\min(m,r)$ entries in their cyclic order and insert the other entries in all orders. Sum with the Young alternations. For $m=3$ a block with $r\ge4$ now keeps one extra active entry.

The functional kills cyclic degrees below $r$. Indeed every passive entry must be a singleton. For $m=3$ at degree $r-2$ the $r-3$ passive entries leave only one Lie slot for all active entries. The trace of a single commutator vanishes after making the passive entries scalar. With $m=2$ or $r=2$ there would be no slot left. This verifies the degree separation even on the extended columns.

On $K$ take the [signed matching tests](../virtual/) through degree two in the parameter of $J\oplus tJ\oplus tJ$. A surviving matching shape has vanishing order at least $19-16=3$. On degree-sixteen signatures all raw lengths are at least four, so the matching norms are common. Include **one minus sign per cycle**. On degree-eighteen tests the other two coefficient rows vanish, allowing a common column scaling.

For the other rows transpose the three bracket substitutions, summing adjacent oriented merges as in the [earlier spin tests](../old18/README.md#the-spin-tests). Assign independent skew labels at the successive merges. The sum ends with $m$ active labels in each originally active block. On an averaged symmetric trace the scale is
$$
                    \frac{2}{(m-1)!}
$$
per such block. Indeed the specified active cycle occurs in a fraction $1/(m-1)!$ of the orders, and the opposite orientation contributes equally. For two remaining labels both orientations give the same order with multiplicity two. A wholly passive block instead gives $2r$. Use the [tetrahedron contractions](../bracket18/README.md#the-second-tetrahedron-signature) unchanged. A single nonzero scale is sufficient since each ordinary type uses just one three-block signature.

## Relative octic coefficients

For each remaining label $i$ let $a_i,b_i$ be the two coordinates on the original octic rows. Use
$$
 E_j(X)=[t^j]\prod_{i\in X}(a_i t+b_i)
$$
on a group $X$ of labelled entries, writing the other groups as $Y,Z$ in order of decreasing size. On unmerged ordinary labels above two set both coordinates to zero. Merged labels have their own coordinates. Write $p=20160^2$ for the square of the Pfaffian coefficient. After omitting a common $(8!)^2$ the four tests are
$$
\begin{aligned}
 (8,8)\quad&
 32400\big(E_8(X)E_0(Y)+E_0(X)E_8(Y)\big)
 +\frac{2p}{128\cdot70^2}E_4(X)E_4(Y),\\
 (10,6)\quad&
 \frac{p}{60\cdot56^2}E_5(X)E_3(Y),\\
 (6,6,4)\quad&
 -\frac{2p}{288\cdot560^2}E_3(X)E_3(Y)E_2(Z),\\
 (8,4,4)\quad&
 -\frac{2\cdot9450}{70}
 \big(E_8(X)E_0(Y)E_0(Z)+E_0(X)E_4(Y)E_4(Z)\big)\\
 &-\frac{2p}{256\cdot420^2}E_4(X)E_2(Y)E_2(Z).
\end{aligned}
$$
For the even part use [the coefficients](../../../../type-i/exceptional/pair104.md) $-180$ and $105/2$ of a single eighth trace and two fourth traces. The Pfaffian square gives the elementary symmetric polynomial of degree eight in the products of the rotation coordinates. Each power sum is half the corresponding averaged vector trace. As in [the two-block calculation](../sixteen/README.md#products-and-two-row-projections) and [the two sixes](../two18/README.md#a-third-signature-for-the-two-octics), the partitions $(4,4),(5,3),(3,3,2),(4,2,2)$ contribute respectively
$$
 \frac1{128},\qquad \frac1{60},\qquad -\frac1{288},\qquad
 -\frac1{4\cdot2^2\cdot2!\cdot2^3}=-\frac1{256}.
$$
Assign both orders to the two equal blocks. Polarization of a row of eight split into groups of sizes $j_1,j_2,\ldots$ gives $\prod j_i!/8!$ for each assignment. Thus the denominators per split row are $70,56,560,420$, respectively. In the even $(8,4,4)$ term only one row splits.

Run `bash replay.sh | cmp - replay.log` with Python 3 and C++17. The [rank calculation](replay.cpp) uses arithmetic modulo $1009$.
