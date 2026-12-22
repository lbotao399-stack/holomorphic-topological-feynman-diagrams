# One intact fourth trace over a two-form of rank four

Use the [coupled equation](README.md) at $(h,s,r)=(4,5,2)$. After one variation there are five copies of $D$, one fourth trace $C_4=\iota_Y\Omega$ and a point exterior test $U$ of rank $p=0,1,2,3$. The point cohomology at $45+j$ lower indices vanishes for $j\le3$ on the rank-four open of $D(0)$. On polynomial jets the conclusion holds through degree two. A possible degree-three class is supported on the rank-two stratum away from the origin. The [angular symmetry argument](two.md) removes this last possibility for $p=2,3$.

## Stabilizer weights

Use the [single spectator comparison](../marked-four-form.md#one-spectator) at weight nine. In the frame of constant $D$, let $E$ be the horizontal symplectic space of dimension four. The stabilizer consists of Hamiltonian fields in the horizontal coordinates and vertical fields with horizontal coefficient, both fixing the origin. Write $h$ for the number of Hamiltonians and $v$ for the number of vertical fields in the stabilizer cochain. The remaining factors from functions of $D(0)$ are de Rham factors. Their weight must be zero by Euler contraction. In particular the number of vertical indices of $C_4,U$ and their derivatives must be $9+v$.

Convert $C_4$ to its vector $Y$. Take the top Taylor order of $Y$ first, retaining the linear action on that order, and then filter by the number of vertical ghosts. The preserving action on the tensor coefficient is just the horizontal linear one. The other part raises the vertical count, including the vertical linear shears. The surviving differential on the vector arguments retains the brackets of Hamiltonians and their action on the vertical fields. This order of filtrations is finite at the fixed weights. The divergence condition on $Y$ is split on the resulting linear representations.

Let $m$ and $t$ count horizontal and vertical derivatives on $Y$, and let $u=0,1$ record a vertical output of $Y$. Suppose $U$ has $r$ horizontal indices. Write $s'$ for the sum of polynomial degrees of the Hamiltonian functions and the coefficients of the vertical fields. Each Hamiltonian contributes one fewer derivative than its function degree. After the volume conversion,
$$
 \begin{aligned}
   t-u+p-r&=8+v,\\
   10+p+m+t+s'-h&=41+h+v,\\
   m+s'&=23+2h-r-u.
 \end{aligned}
$$
The coefficient representations are therefore contained in
$$
           \operatorname{Sym}^m E\otimes\Lambda^r E
                     \otimes \Lambda^{1-u} E .
$$
The symplectic form identifies $E$ with its dual here. We include all $0\le r\le3$, $u=0,1$. In degree zero, $s'=0$ gives $m\ge19$ and no invariant, since no two indices of the symmetric power can be paired. This also rules out the linear-field cohomology in degree three. The first two positive linear degrees vanish by semisimplicity. Thus it suffices to compute relative to $\mathfrak{sp}_4$.

## The relative ranks

In the relative complex the Hamiltonian functions have degree at least three, the vertical coefficients degree at least one. At fixed $v$ the outgoing differential increases $h$ by one and $s'$ by two. For the first torus coordinate pair use symplectic weights $1,-1$ and for the second use $1,-1$ in the other component. The multiplicity of $(i,j)$ in $\operatorname{Sym}^b E$ is zero unless $b-|i|-|j|$ is nonnegative and even. Otherwise it equals $1+(b-|i|-|j|)/2$. The [dimension calculation](open.py) uses Newton's identities on the exterior powers of the two graded sums of symmetric powers. For a dominant weight $(a,b)$ the Weyl denominator with $\rho=(2,1)$ gives the multiplicity after alternating the eight shifts by $\rho-w\rho$. The same character formula gives all the required coefficient types by multiplication by the two exterior characters.

For each such type take highest polynomials in the momenta, alternating separately in the two sets of slots. The columns use $a-b$ first coordinates, $b$ leading two-row minors and $(s'-a-b)/2$ symplectic pairings, with the indicated order bounds. Use the first two rows of a symplectic basis with rows one and three paired and rows two and four paired. These are highest polynomials since the first two rows span an isotropic flag. Spanning is unnecessary since the dimensions have already been computed.

For momenta $p_i,p_j$ of two Hamiltonians, or of a Hamiltonian and a vertical coefficient, replace the two slots by the sum and multiply by their symplectic pairing. Label the target slots from zero with all Hamiltonians first. For $i<j$ the sign after removing slot $i$ and keeping the merged slot at $j$ is $(-1)^i$ up to a common sign. There is no bracket of two vertical fields. In the merged momentum substitute $x p_i+y p_j$ and call the resulting polynomial $F(x,y)$. The pairing supplies one order in each argument. Subtract $F(0,1)+\partial_x F(0,1)$ from $F(1,1)$, and for two Hamiltonians also subtract $F(1,0)+\partial_y F(1,0)$. The retained degree of the merged slot must be at least two or four respectively, so the discarded terms do not overlap.

The [bracket test](open.cpp) evaluates these polynomials on integer frames modulo 1009 and 1013. The resulting [ranks](open.log) give lower bounds over the rationals. Each tested middle dimension is the sum of the bounds on incoming and outgoing ranks, forcing equality by the complex identity. For each degree the totals over different weights are

| $h+v$ | Sectors | Dimension | Incoming | Outgoing |
|---:|---:|---:|---:|---:|
| 1 | 8 | 8 | 0 | 8 |
| 2 | 297 | 1207 | 8 | 1199 |
| 3 | 422 | 79304 | 1199 | 78105 |

This proves the assertion on the open. The [point support argument](../marked-three/#the-invariant-on-the-rank-two-stratum) now leaves only sections of the third local cohomology sheaf on the rank-two locus, invariant under the origin-fixing jet action. The rank-zero locus has codimension ten and cannot contribute here.

Run `python3 -IB open.py | cmp - open.log`. The evaluation matrix has fewer than 2000 columns. Before reducing a column accumulated on elimination, the bound is $1012+1999\cdot1012^2<2^{31}$. The polynomial evaluations reduce after every first-jet product.
