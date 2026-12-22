# One vector slot in the exceptional evaluation kernel

Use the [order-seven colour model](../support/README.md) at eighteen gauge letters. Write $K_{18}$ for the kernel of evaluation into actual $E_8$ colours. With positive integrated jets, $35+h$ derivatives at vector degree $h$ and the transport differential $d_X$,
$$
                          H^1(K_{18},d_X)=0 .
$$
The exactness of projection to each colour type follows by splitting the ordinary permutation representation before jet substitution. The assertion also holds after quotienting the model by the descendants of the seventeen-letter $(7,5,5)$ relation. In fact evaluation is injective on every colour type that can support the one-vector cohomology after the tests below. Quotienting by any subspace of the kernel before jet substitution preserves this property.

Thus suppose a lifted identity has $d_X U_{18}+d_g U_{17}$ in this kernel and $d_g d_X U_{17}=0$. Its left side is $d_X$-closed. There is a zero-vector $B$ in the kernel such that replacing $U_{18}$ by $U_{18}-B$ makes this identity exact before evaluation. Then $d_g U_{18}$ is strictly invariant under transport. The [nineteen-letter comparison](../support/README.md) can be applied to that coefficient if its actual evaluation is zero.

## The one-vector test

Work on ordinary colour shape $\lambda$ with transposed kinematic type. For each corner deletion $\rho$ of $\lambda$, the [integrated-to-point comparison](../scalar-one.md#reduction-to-the-stabilizer) applies whenever $\rho$ fails the [seventeen-letter scalar test](../straighten.md). Indeed the possible kernel of allowing the last scalar arbitrary jets comes from the integrated degree-zero cohomology on the first seventeen scalars, which then vanishes. Branching requires every corner deletion to survive, so one exclusion suffices.

Use the first four scalar functions as a unit-volume coordinate frame, with multiplicities $a$ given by the first four rows of $\rho^\top$, padded with zeros. Put
$$
 m=17-|a|,\qquad d=m-1,\qquad
 \sigma=(7-a_4,7-a_3,7-a_2,7-a_1).
$$
There is no term if $m=0$ or $\sigma$ has a negative entry. In the first case there is no residual scalar to supply the required vertical degree eight. Otherwise eliminate the linear shears as in the same comparison. The linear ghost Laplacian is positive since the vertical degree eight exceeds the maximum content of a box in $\sigma$. Work first over the rational function field of the vertical momenta. The slot space has dimension $d$ with the generically nondegenerate quadratic shear metric. The combined horizontal shape of momenta and ghosts is $\sigma$.

For a partition $\tau$ define
$$
 c(\tau)=\sum_{(i,j)\in\tau}(j-i),\qquad
 b_d(\tau)=2c(\tau)+(d-1)|\tau|
          =\sum_{\text{rows }i}\tau_i(\tau_i+d-2i).
$$
The two-column bound in dimension $d$ means that the sum of the heights of the first two columns is at most $d$. A nonzero class requires at least one of the following alternatives for this deletion.

1. The full $\sigma$ satisfies the two-column bound in dimension $d$.
2. Removing a horizontal strip of size two from $\sigma$ gives a shape $\tau$ with at most $d$ rows. It contains a subdiagram $\xi$ with $|\tau|-|\xi|$ even satisfying the two-column bound in dimension $d$ and $b_d(\xi)=b_d(\sigma)$.
3. Removing a horizontal strip of size at least three gives a shape satisfying the two-column bound in dimension $d$.
4. Removing a horizontal strip of any size, including zero, gives a shape satisfying the two-column bound in dimension $d-1$.

To prove the quadratic test in the second alternative, use an orthonormal slot basis after scalar extension. Write $u_{ij}$ for slot $i$ and horizontal coordinate $j$. With $\Delta_{jk}$ the quadratic derivative and $g_{jk}$ its multiplication adjoint, the [quadratic ghost Laplacian](../descendant.md#the-quadratic-part) on a momentum summand $\tau$ is
$$
   \sum_{\text{horizontal }j,k}g_{jk}\Delta_{jk}
       +2\big(d+c(\sigma)-c(\tau)-1\big).
$$
In particular the ghost is symmetric in its two indices, giving precisely horizontal two-strips. For the slot operators
$$
 F_{rs}=\sum_{\text{horizontal }j}u_{rj}\partial_{u_{sj}},
 \qquad \mathcal C=-\sum_{\text{slot pairs }r<s}(F_{rs}-F_{sr})^2
$$
one has
$$
 \begin{aligned}
 \sum_{\text{horizontal }j,k}g_{jk}\Delta_{jk}
   &=\sum_{\text{slots }r,s} F_{rs}F_{rs}-|\tau|\\
   &=\sum_{\text{slots }r,s} F_{rs}F_{sr}-|\tau|-\mathcal C
     =b_d(\tau)-\mathcal C .
 \end{aligned}
$$
The last equality uses the same slot and horizontal shapes by the Cauchy decomposition. On a slot tensor the general linear Casimir acts by $d$ per index plus twice the sum of transpositions. Thus the Laplacian is $b_d(\sigma)-\mathcal C$.

For a nonzero vector in its kernel, take successive slot contractions until reaching a nonzero traceless tensor, allowing zero contractions. Each contraction intertwines $\mathcal C$. Each remaining permutation type $\xi$ is a subdiagram of $\tau$ by branching. On the traceless tensor the orthogonal Casimir is $b_d(\xi)$. Indeed on general slot tensors it gives $d-1$ per index plus twice the sum of transpositions minus twice the sum of the metric insertion after contraction on each pair, by expanding the infinitesimal rotations. Tracelessness also gives the two-column bound by [the symplectic lowering argument](../straighten.md#linear-and-quadratic-shears). This proves the second alternative if the quadratic cohomology is nonzero. The Laplacian argument can be made over ordinary real orthonormal coordinates, since the split calculation after changing the basis is a fixed constant matrix.

If the first two alternatives fail, a quadratic cocycle has a unique degree-zero primitive over the generic field. Existence follows from the quadratic calculation. Uniqueness follows from the first test since a difference would be traceless. The primitive descends by uniqueness. At a divisor the metric loses at most one rank by the [vertical momentum calculation](../scalar-one.md#polynomiality). A leading pole coefficient would be linear and quadratic invariant. With a radical of dimension one, splitting off that coordinate removes a horizontal strip, giving the fourth alternative. A nondegenerate specialization would give the first. If neither is possible the primitive is polynomial and has the required vertical degree. Subtract its full shear boundary. The remaining nonlinear ghosts are of degrees at least three, and cocycle compatibility with the quadratic shears makes each coefficient traceless. This gives the third alternative. The projection to positive scalars and the required label symmetry is exact as in the seventeen-letter proof.

The [enumeration](check.py) leaves 49 shapes. The [sixteen cubic exclusions](../descendant.md) and [seven scalar-support comparisons](../support/README.md) leave 26 further shapes to test for injective colour evaluation. The [receipt](replay.log) lists them by their successive row lengths in base 36.

## Removing the orthogonal relations

Use $L$ for the free Lie algebra on the ordinary letters, $C_r=(\operatorname{Sym}^r L)_L$ for its cyclic pieces and $M_\lambda=(S_\lambda L)_L$ for the other diagonal adjoint coinvariants. On the 26 types, neither the $(5,5,5)$ nor the $(8,4,4)$ generator contributes, even with metric factors. The same holds for the $(7,5,5)$ descendants and for the new generators at eighteen. Indeed the [character check](check.py) excludes even their unquotiented Schur functors on all subshapes that can contribute. At length seventeen no additional metric of length one exists.

Suppose a relation in the remaining model evaluates to zero. Its double-octic component at length eighteen without a metric has a lift to
$$
 D=(\operatorname{Sym}^2(\operatorname{Sym}^8 L))_L,
 \qquad P=\ker(D\longrightarrow\operatorname{Sym}^2 C_8).
$$
Restrict the relation to $\mathfrak{so}_{16}$, average over reflection and expand in **formal** vector traces, using this lift as in [the preceding comparison](../seventeen/octics.md). The result lies in the [orthogonal trace kernel](../kernel/README.md), which is distinct from $K_{18}$. The four three-row generators of that kernel at seventeen have no descendants on these types, again by the unquotiented character check. Thus the only possible terms in the orthogonal kernel are the image of $P$ and the four commuting copies of shapes
$$
 (14,4),\quad(14,2,2),\quad(12,6),\quad(10,8).
$$

For these four shapes first evaluate the original relation on commuting $E_8$ Cartan elements. Only terms with no Lie bracket survive. Their multiplicities and joint evaluation ranks are as follows. The columns are the high factors before multiplying by the required number of unbracketed metrics. The first column of numbers is for metrics alone.

| Shape | Metrics | $C_8$ | $C_{12}$ | $C_{14}$ | $M_{(6,6)}$ | $M_{(10,4)}$ | Two octics | Rank |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $(14,4)$ | 1 | 3 | 2 | 1 | 0 | 1 | 2 | 10 |
| $(14,2,2)$ | 1 | 2 | 2 | 1 | 0 | 0 | 1 | 7 |
| $(12,6)$ | 1 | 3 | 1 | 0 | 1 | 2 | 2 | 10 |
| $(10,8)$ | 1 | 2 | 0 | 0 | 1 | 1 | 2 | 7 |

For the counts use the even-row decomposition of the symmetric algebra on the symmetric square, tensored with the initial shape of the high factor. Two octics give the symmetric square of the eighth symmetric power. The [fixed Cartan columns](cartan.txt) use the order of the seven numeric families in the table, starting at zero. The [evaluation](cartan.py) uses the doubled 240 roots and the root-pair coefficients $n(r,s)$ of the [fourth-order calculation](../../../../type-i/exceptional/fourth.md#two-cartan-tests). Common nonzero factors on an entire generator are immaterial. For $M_{(6,6)}$ take the weighted sixth power of the binary determinant of $r,s$ with coefficients $n(r,s)$. For $M_{(10,4)}$ use the [octic gradient pairing](../../../../type-i/exceptional/pair104.md), so the weight on a root pair is its inner product. Take four skew pairs between the two rows of seven and symmetrize the remaining six arguments. This selects exactly the $(10,4)$ summand, since on a two-dimensional label space the four determinant factors leave a sixth symmetric power. That power is evaluated on $j$ second letters by taking the coefficient of $t^j$ in
$$
                 r(X+tY)^3 s(X+tY)^3
$$
and dividing by $\binom6j$. The two-row factors are needed only on binary shapes. The other generators are direct polarizations of the root power sums.

Full rank forces the unbracketed coefficients to vanish on the four shapes. Thus the formal orthogonal relation on each of them vanishes on the nine doubled rotations used to detect the commuting copies, since each remaining term contains a bracket of commuting rotations. This argument applies to the formal rotations regardless of the number of axes. The image of $P$ also vanishes on those rotations by its generation by row actions. Consequently only the image of $P$ remains on all 26 types.

On $P$ the even-even octic product vanishes formally by independent cyclic invariance. The odd-odd product is the determinant expansion of two volume contractions, multiplied by the nonzero square of the Pfaffian coefficient. This is exactly the map from $P$ in the [orthogonal kernel comparison](../kernel/README.md#the-comparison-complex) up to that scalar. Adjust the lift in $D$ by an element of $P$ to make the entire formal trace relation zero. This preserves its image in the independent-row quotient.

## The formal cyclic projections

Proceed in descending total cyclic degree as in [the seventeen-letter calculation](../seventeen/README.md#order-of-the-cyclic-projections). Polarization is performed before substituting Lie words, so the substitution preserves cyclic degrees. Products have independent factors in the formal symmetric algebra of cyclic words.

First at degree eighteen separate the product of two octics with a metric by the signatures $(8,8,2)$ and $(10,6,2)$. The only bracket-free case of two octics here has this one extra metric. The [degree-sixteen calculation](../sixteen/README.md#products-and-two-row-projections) gives the injection before multiplication by that metric. Next separate the fourteenth power with metrics by its highest single trace, then $M_{(10,4)}$ with metrics, then the twelfth power and $M_{(6,6)}$ with metrics, then the octic with metrics and finally pure metrics. The single-trace coefficients in degrees $14,12,8,2$ are [nonzero](../../../../type-i/exceptional/fourth.md#restriction-to-sixteen-dimensional-rotations). Products with higher starting degree have already been removed, and the Schur factors have no single-trace term of their own starting degree since they are nonsymmetric.

At total degree sixteen project the adjusted lift in $D$ to $(8,8)$ and $(10,6)$. All other products of this degree contain at least one explicit metric. For two rows of eight, write $t_{k,j}$ for the average symmetric vector trace on $k-j$ first and $j$ second inputs. The joint tests use
$$
 32400\,t_{8,0}t_{8,8}+\frac{20160^2}{128}t_{8,4}^2,\qquad
 t_{10,5}t_{6,3}.
$$
The second projection absorbs its nonzero scale. These formulas are the [two projections at sixteen](../sixteen/README.md#products-and-two-row-projections). Polarize the two rows separately. For the mixed square average over choices of four entries in each row, giving denominator $\binom84^2$. For the second projection take five entries of each row, omitting the common denominator. The [cyclic ranks](replay.log) give injectivity on $D$ itself on the required types. Thus the adjusted double-octic coefficient vanishes, as does its class in the independent quotient.

At degree sixteen after that projection, and at every lower degree, take single high traces and Schur factors with the same ordering as above. The following joint projections suffice for the Schur factors, with the indicated metric factors retained throughout.

* For $M_{(10,4)}$ take $(10,4)$ and $(8,6)$. For the second, move any two entries of the ten-row to the four-row and sum over choices, as at [sixteen](../sixteen/README.md#products-and-two-row-projections).
* For $M_{(6,6)}$ take $(6,6)$. At $(9,8,1)$ of length eighteen add $(4,4,4)$ by moving two entries from each row to a third block. This is the [nonzero triple projection](../../../../type-i/exceptional/fifth.md) up to scale. Indeed the two-row type occurs once in the three fourth powers, with two binary determinants between each pair of blocks, and is symmetric in the blocks. Write $[X,Y]$ here for the two-by-two determinant of binary labels. The coefficient of $t^2s^2$ in $[X+tZ,Y+sZ]^6$ is $90[X,Y]^2[Z,Y]^2[X,Z]^2$, proving the nonzero symmetric image.

None of these high signatures contains a metric block. Thus multiplication by the external symmetric algebra of metrics is injective on their images. The projections separate different numbers of metric factors by block count and different high-factor lengths by the number of letters on the high blocks. The tests include all possible internal colour subshapes by branching, even if multiplication by the particular metric product would not produce the required external shape. This proves the asserted injection.

## Replay

Run `bash replay.sh | cmp - replay.log` with Python 3, NumPy and C++17. For the upper counts use the [kernel characters](../kernel/characters.py) and [action injections](../action/) through eighteen. In the diagonal octic sector the symmetric square decomposes into the row of length sixteen and the four two-row shapes $(16-j,j)$ for $j=2,4,6,8$ with their respective diagonal adjoint quotients.

| Initial slots | Types, counted separately at each length | Independent copies |
|---:|---:|---:|
| 12 | 25 | 144 |
| 14 | 43 | 195 |
| 16 | 21 | 57 |

The [column file](columns.txt) gives initial slot count, shape, multiplicity and that many columns. The digits before a slash are lengths of right-nested brackets, with one for a singleton. The permutation after it uses zero-based positions down consecutive columns of the Young shape. Place the row labels in each column and alternate independently there, also for the Cartan tests. At initial lengths twelve and fourteen, use six and four consecutive skew pairs respectively, placing all additional slots in the longer row. At sixteen use two consecutive rows of eight. The [matrix program](cyclic.cpp) evaluates cyclic functionals by symmetrized traces of arbitrary four-by-four matrices, with a different assignment on each block. Such traces are cyclic and annihilate the individual diagonal relations. The unnormalized permutation sums on symmetric blocks only supply common factorials in each projection. All ranks use the prime $1009$, with each pivot giving a lower bound in characteristic zero.
