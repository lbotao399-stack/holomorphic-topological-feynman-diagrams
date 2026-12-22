# A lower cyclic projection for the two sixes

For the [degree-twelve invariant](../../../../type-i/exceptional/fourth.md#two-cartan-tests)
$$
 F(X,Y)=\operatorname{Tr}_{\rm ad\otimes ad}
 \left[(\operatorname{ad}_X\otimes\operatorname{ad}_Y-
 \operatorname{ad}_Y\otimes\operatorname{ad}_X)^6\Omega_B^2\right]
$$
the reflection-even restriction has a nonzero projection on cyclic degrees $(6,4)$. Here $\Omega_B$ is the inverse invariant pairing in the two adjoint actions. This projection has total cyclic degree ten. Its value cannot be obtained from commuting arguments alone.

## Separating the two traces

Use the isotropic splitting of the sixteen-dimensional vector representation, with $\mathfrak{gl}_8$ acting by $D,-D^{\mathsf T}$. Take the root $\alpha=e_1-e_2$ and let $E_+,E_-$ be the off-diagonal matrix units in positions $(1,2),(2,1)$ of $D$. Write $H=[E_+,E_-]$ and $U=E_++E_-$. The Cartan entries of $X$ are supported on the first five axes and those of $Y$ on the next two. Impose
$$
       \operatorname{tr}(X^2)=\operatorname{tr}(X^4)=
       \operatorname{tr}(X^6)=\operatorname{tr}(Y^2)=0,\qquad
       \operatorname{tr}(Y^4)=4 ,
$$
where $\operatorname{tr}$ denotes vector trace. Reflection of the last axis fixes these arguments including $U$.

In $[t^2]F(X,Y+tU)$ every trace containing $Y$ and one of $X,U$ vanishes. Thus the four $Y$ entries occur together. A trace with a single $U$ vanishes, and a separate trace of $X$ vanishes. By the [independence of polarized traces](../../../../type-i/exceptional/three.md#injectivity), we are testing precisely the coefficients $c_k$ of the four **raw** products
$$
       \operatorname{tr}(X^{6-k}U X^k U)\operatorname{tr}(Y^4),
                    \qquad k=0,1,2,3.
$$
For the first two Cartan entries $r,s$ of $X$ their values are $8(r^{6-k}s^k+r^ks^{6-k})$. Each $c_k$ also counts the corresponding raw product with $U$ replaced by the second argument of $F$. No binomial factor enters, as the entire shorter trace must receive the unperturbed second argument.

## Noncommuting root calculation

Restrict the adjoint to the root $\mathfrak{sl}_2$ for $\alpha$. The root strings consist of 126 singlets, 56 doublets and one triplet, with $H$ in the middle of the triplet. The seven additional Cartan singlets are killed by $X,Y,U$. Both factors in the sixth power preserve each string. Hence only the diagonal block of $4\Omega_B^2$ on each ordered pair of strings contributes. The triplet paired with itself gives zero because the $Y$ action vanishes there and only two powers of $t$ are taken.

Write $n,m$ for the two highest weights. The other pairs have at most two irreducible constituents, without multiplicities. The block commutes with the diagonal action, so it is a linear combination of the identity and
$$
           H\otimes H+2(E_+\otimes E_-+E_-\otimes E_+)
$$
in these representations. Indeed the cross term of the quadratic Casimir separates the two summands. When one factor is trivial only the identity is needed. On roots with inner product $-2,-1,0,1,2$ the [diagonal entries](../../../../type-i/exceptional/fourth.md#two-cartan-tests) are $64,32,12,2,4$. For $nm>0$ use the highest-highest and highest-lowest entries. The difference of the two displayed operator entries is $2nm$. This determines the entire block, including the off-diagonal part and the zero weight of the triplet.

Use the ordinary polynomial realization of highest weight $n$ on monomials of degree $n$. In descending weight order the superdiagonal of $E_+$ is $1,\ldots,n$ and the subdiagonal of $E_-$ is $n,\ldots,1$. In each block multiply by the two-term matrix inside the sixth power six times, retaining the coefficients of $1,t,t^2$. Divide the trace by four. As an independent check, replacing $U$ by $H$ agrees with direct summation on the 240 roots in each factor.

At the prime 1009 use $Y$ with nonzero entries $1,469$, where $469^2=-1$ in the field. The [calculation](check.py) gives

| First five entries of $X$ | $[t^2]F(X,Y+tU)$ | $[t^2]F(X,Y+tH)$ |
|---|---:|---:|
| $1,0,469,192,247$ | 399 | 972 |
| $1,20,274,163,273$ | 547 | 550 |
| $1,130,427,175,305$ | 95 | 460 |
| $1,159,463,369,462$ | 357 | 321 |

The first four rows are invertible as a system for the $c_k$. They give
$$
                    (c_0,c_1,c_2,c_3)=(176,28,668,137)
                     \pmod {1009}.
$$
The [replay](replay.log) checks four more rows. The trace coefficients are integral at this prime. In the Chevalley basis the root form uses only the factor two and the unimodular Cartan matrix of $E_8$. The orthogonal matrix units in an isotropic basis use root vectors and Cartan elements over the integers localized at two. Polarization up to twelve slots and the disjoint-cycle coefficient extraction divide only by units at this prime.

## Cyclic degrees

In the eight-letter trace replace $X$ by $1+uA$ and $U$ by $uB$ formally. In degree four in $u$ apply the [functional](../h119/README.md#the-lower-projection-of-the-octic-gradient-pairing) giving $1,-2$ on $AABB,ABAB$ up to cyclic order. This kills cyclic degree eight by full symmetry. Each of the four scalar entries must be a Lie singleton, so a nonzero result needs cyclic degree greater than four. Signed reversal leaves only even degrees. The four-letter block is tested on four equal inputs, so its cyclic degree is four. Counting the choices of $A$ on opposite sides of the two $B$ entries gives
$$
 \sum_{\substack{0\le k\le3\\\text{cyclic separations}}}
       \left(\binom62-3k(6-k)\right)c_k
       =15\cdot176-9\cdot668-12\cdot137
       =-5016=29\pmod {1009}.
$$
Thus the projection is nonzero.

On the original twelve letters the type $(6,6)$ occurs exactly once in $C_6 C_4$, where $C_r$ denotes degree $r$ cyclic coinvariants. With one bracket in each factor a three-row hook occurs, impossible for a two-row shape. With both excess letters in the four-block it would have to contain the fully symmetric six, which every bracket kills. With both in the six-block the required shape there is $(6,2)$ by Pieri. The eight-letter binary space of weight $(6,2)$ has the four raw classes above. The cyclic degree-six multiplicity is one. Indeed two excess letters give either two brackets or a nested bracket, with a single binary highest vector of weight $(6,2)$ for each choice before coinvariants. The twice differentiated conjugation identity relates them, and the nonzero test proves that one survives. Equivalently the [character formula](../kernel/characters.py) gives multiplicity one.

The resulting map selects two of the six second-row entries for the two brackets against the first row. The four others form the four-block. As in the [octic pairing](../h119/README.md#the-lower-projection-of-the-octic-gradient-pairing), one may instead sum the double bracket in one first-row slot. The two formulas differ by a common nonzero scalar. Lie substitution preserves both cyclic degrees.

Run `python3 -IB check.py | cmp - replay.log` with Python 3, NumPy and python-flint.

## All top coefficients

For total cyclic degree twelve the [Cartan calculation](../../../../type-i/exceptional/fifth.md#the-three-projections-of-the-two-row-tensor) suffices. The [full table](top.txt) uses the [same format](../cartan18/) and includes all metric blocks. Divide each power-sum coefficient by $2^s$ for $s$ traces. In the partition $(4,4,2,2)$ several pair distributions can contribute, so the table keeps all polarizations. Run `python3 -IB top.py | cmp - top.txt` to reproduce the coefficients.
