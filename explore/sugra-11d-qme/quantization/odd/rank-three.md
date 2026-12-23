# The relative group supported on the transverse-rank-three stratum at weight twenty

Use the [relative supported calculation](support.md) for the coefficient of auxiliary power seven. On the first-jet open obtained by excluding the three-space component and all common-factor pencils of transverse rank at most two, let $Y$ be the common-factor pencils of transverse rank exactly three. With $f=F_0$ the constant form and $A=F_1$ its first Taylor coefficient,
$$
 H^{15}_{f=0,\,A\in Y}\big(E(5|10),\mathfrak{sl}_5\big)_{20}=0
$$
on this open. Both possible map ranks occur. The calculation is for the full supported differential. In particular translations acting on the coefficient of the transverse Hessian are included.

## Taking the relative frame before separating the translations

Use the [rank-three chart](../../curvature-coupling/fourth-order/pencils/RANK3.md#degrees-and-frames) with coordinates $(x^1,x^2,x^3,y,z)$. Write $q$ for half the sum of the three $x$ squares. The first jet on the common-factor slice is
$$
 dz\wedge d(q+lzy+ty^2/2).
$$
Use polynomial $l$, with support at $t=0$. The rotations and the determinant-one scaling of weights $P=(1,-1,-2)$ on $(x,y,z)$ form $K=SO_3\times\mathbb G_m$. The other compensated weights are $S=(2,3,1)$. A two-form weight uses half-volume subtraction. In these coordinates $(S,P)$ on $l,t$ are $(0,-5),(2,-4)$, respectively. The required totals are $(20,0)$.

Take the [absolute moving frame](../mixed-support.md#a-moving-frame-for-absolute-cochains) with this $K$ and with the full $l$-line in place of a single orbit. Take basic cochains for the left $SL_5$ action, meaning invariant and annihilated by all its insertions. In moving coordinates the combined linear ghost of the jets is left horizontal, since insertion on the frame connection cancels insertion on the transported linear ghost. The left action on the frame itself is transitive before division by $K$. Thus left basic cochains omit the frame Maurer–Cartan forms. Right basicness now requires precisely $K$-basic cochains on the completed jets.

For the comparison with derived sections one can start with the [affine resolutions](../hessian-transgression.md#an-equivariant-model-on-the-open) on the open and its complement of $Y$ and take the shifted cone. Use both auxiliary bundles over the smaller open. At fixed Laurent excess in $f$ plus missing translation count, the affine de Rham resolution computes the same relative groups as ordinary derived sections. The terms differentiating $A$ and the linear curvature in the horizontal projection decrease that filtration. The formal frame comparison on the preserving differential is exactly the [affine-four fibre calculation](../../curvature-coupling/fourth-order/pencils/RANK3.md#why-the-formal-calculation-computes-supported-cohomology). It applies over the entire $l$-line. Indeed after the three-square reduction there are three free shifts of $y$ by the $x$ coordinates and one by $z$, even at $l=0$. The comparison on the full differential follows by bounded filtration, using the positive excess of all higher jets and the finite exterior degrees. Equivalently take the pullback of the affine-bundle and frame resolutions to their product to perform this comparison.

Use the chart
$$
 A=\exp(\xi)\big(dz\wedge d(q+lzy+ty^2/2)+n\big)
$$
with sixteen orbit parameters $\xi$ and twenty-two independent normal coordinates $n$. The tangent and normal blocks can be split $K$-equivariantly at $l=t=0$. Their required determinants remain units along the $l$-line since a semi-invariant polynomial of the one variable $l$ with nonzero constant term is constant. Transport the other jets by $\exp(-\xi)$ and include the Maurer–Cartan term in the linear ghost, as in [the tangent elimination](../mixed-support.md#the-supported-pairs-at-the-fixed-representative). The sixteen tangent equations determine the complementary linear ghosts. The formal de Rham factor in $\xi,D\xi$ contracts even on basic cochains, because its Euler contraction is invariant and anticommutes with infinitesimal insertions. Here $D$ denotes the differential. This change takes place before inverting any transverse coordinate.

## The supported pairs and the curvature term

Take the remaining $\mathfrak k$-component of the linear ghost as a connection and write $D_{\rm hor}$ for the horizontal differential. On a horizontal coordinate its square is the infinitesimal action of the curvature, up to the connection sign. Only on the invariant subcomplex is the square required to vanish.

Use the following changes in the horizontal variables.

* Pair the three $dz\wedge dx^i$ components of $f$ with their horizontal differentials, replacing the three $x$ translations.
* Pair the three shear ghosts of $x^i\partial_y-lz\partial_{x^i}$ with their horizontal differentials, replacing the three $dx^i\wedge dx^j$ components of $f$.
* Pair the twenty-two selected quadratic vector ghosts with their horizontal differentials, replacing $n$.

The first linear map is the three-square gradient. For the second, wedging the horizontal $x$ pairs with the displayed pencil and using the inverse volume gives the three shears. The third uses precisely the regular normal equations of the rank-three chart. These are invertible blocks at the base. The term $(f\wedge F_2)^\sharp$ in the third block is retained. Modulo the exterior variables the even support ideal is generated by the new even variables, the remaining four components of $f$, and $t$. Indeed the first two sets and the remaining components generate the constant-form ideal. Modulo that ideal the last block consists of equations vanishing at $n=0$ and invertible to first order in $n$. The exterior corrections are nilpotent at each finite order. These changes therefore give the same support and use only finite pole orders on any individual supported coefficient.

For a collection of such pairs write $u$ for the first coordinate and $v=D_{\rm hor}u$ for its mate. Assign signed count one to each, with negative powers of the even coordinates on the all-negative Laurent row. The total count is at most zero. The preserving differential on $u,v$ sends $u$ to $v$ and $v$ to the curvature action on $u$, evaluated with the pairs zero in the curvature coefficient. On the remaining coordinates it is independent of the pairs. The contraction sending $v$ to $u$ and killing $u$ has graded commutator with this preserving differential equal to the count operator. In particular the curvature term contributes zero to the commutator. This contraction preserves invariants and acts on the Laurent quotient by the differentiation rule. All negative counts contract. At zero count one has the product of the odd coordinates divided by the product of the even coordinates. Its line is invariant since the two determinant factors cancel. Multiplication by any pair coordinate kills this element, so the residual differential is obtained by setting all pairs to zero. The filtration terminates from the lowest count present in each cochain.

In ordinary degree minus principal weight the first three residues contribute $3\cdot2=6$. The other twenty-five contribute zero, with the support degree included in both calculations. Three components of $f$ in $dx^i\wedge dy$ remain. They would pair with the rotations in an absolute frame. Here their Laurent row must be kept.
## The first two differentials

Filter by signed length in the remaining variables, including $l$ and the negative powers. The linear operator is the adjoint differential at $dz\wedge dq$ after the indicated projections. Its homology in the higher orders is the [scalar list](../../curvature-coupling/fourth-order/pencils/RANK3.md#linear-homology-at-lt0). The low orders add the $y,z$ translations, the shear $z\partial_y$, the $dz\wedge dy$ constant, $l,t$ and the three remaining $dx^i\wedge dy$ components. Indeed the only other linear image of a constant-form direction here lies in the omitted rotations. The three-square adjoint calculation uses exactly the quotient by the removed normal directions in quadratic vector order. The indicated lowest scalar form coordinates have zero linear differential.

More explicitly, let $E_x$ be the radial Euler field. With $v,w$ nonnegative integers the scalar tests are
$$
 \begin{aligned}
 A_{v,w}&=z^v q^w\partial_z
 -\frac{v z^{v-1}q^w}{2(w+1)}(E_x-y\partial_y),\qquad (v,w)\ne(1,0),\\
 D_{v,w}&=z^v q^w\partial_y,\\
 Y_{v,w}&=dz\wedge d(z^v y^w),\qquad w\ge1 .
 \end{aligned}
$$
The term with coefficient $v$ is zero for $v=0$. The missing $A_{1,0}$ generates the torus. The dual vector letters are exterior and the dual form letters commute. The coefficients of $Y_{0,1},Y_{0,2}$ have strictly negative exponents and that of $Y_{1,1}$ has nonnegative exponent. These coefficients are the constant $dz\wedge dy$ component, $t/2$ and $l$. Use the ordinary Taylor coefficients of the potentials on every row.

Let $e$ be principal weight minus ordinary degree of a letter, before support shifts. For the two compensated weights and $e$ the table is
$$
 \begin{array}{c|rrr}
   &e&S&P\\\hline
 A_{v,w}&2v+4w-3&v+4w-1&-2v+2w+2\\
 D_{v,w}&2v+4w-3&v+4w-3&-2v+2w+1\\
 Y_{v,w}&2v+2w-4&v+3w-4&-2v-w-2 .
 \end{array}
$$
The remaining three $dx^i\wedge dy$ letters have $e=-2$, $S=P=0$. Denote their pole order by $3+b$. The invariant subspace on this triple has multiplicity one at even $b$ and zero at odd $b$, by the symmetric powers of the ordinary rotation vector. Its contribution to degree minus weight after support is $-3-2b$. Adding the two other support degrees to the pair contribution gives $6-3-2b+2=5-2b$. Therefore at ordinary degree $d$ the totals on just the scalar letters, with signed exponents, are
$$
                 \sum e=25-d-2b,\qquad \sum S=20,\qquad \sum P=0 .
$$
These conditions are finite before taking linear homology as well. The two translations and the shear are the only negative-excess exterior letters and have total excess $-7$. The excess bounds all higher orders and the poles in the constant form. The only remaining zero-excess variables are $l,t$, whose exponents the two weights determine. Thus the signed length filtration used above is bounded. At $d=14,15,16$ the [enumeration](rank-three.py) has only $b=0$.

On the scalar letters the length-increasing-by-one differential is dual to
$$
 \begin{aligned}
 [A_{v,w},A_{i,h}]&=(w+h+1)
          \left(\frac{i}{h+1}-\frac{v}{w+1}\right) A_{v+i-1,w+h},\\
 [A_{v,w},D_{i,h}]&=\left(i-\frac{v(2h+1)}{2(w+1)}\right)D_{v+i-1,w+h},\\
 [A_{v,0},Y_{i,h}]&=(i+v+vh/2)Y_{v+i-1,h},\\
 [D_{v,0},Y_{i,h}]&=hY_{v+i,h-1}.
 \end{aligned}
$$
Discard the torus generator, zero coefficients and potentials independent of $y$. All other brackets vanish or follow by skew symmetry. For the last two formulas take the Lie derivative and then restrict the remaining potential to $x=0$. For $w>0$ all terms in the potential for the two actions have a factor of $q$ after removal of the horizontal form, so have zero projection. The vector brackets follow by differentiating the displayed lifts. In particular the two translations are among the vector arguments. A $y$ translation acting on the coefficient of $Y_{0,2}$ uses three times the coefficient of $Y_{0,3}$, with the sign from the cochain differential. Its derivative on an inverse power cannot be dropped.

To see that these are the induced brackets, use the linear representatives above in the quadratic term. All discarded tangent and pair variables vanish on them to first order. Substituting higher corrections into the linear term gives adjoint boundaries. This includes compensation for a first jet moving along the removed orbit. The supported factors left after the pairs are exactly the Laurent variables just described. On the simple pole of the three rotation components only the trace of a variation linear in that triple could act in the $b=0$ projection. Their variation by the linear shear $z\partial_y$ has no $dx^i\wedge dy$ component. Higher vectors have zero linear part, and the translations on a scalar first jet do not give this triple. There is no trace term. The invariant spaces with $b>0$ in the three degrees are zero, so this verifies the entire required differential.

## Ranks over the rationals

Split by exterior count and signed form exponent in the scalar letters. Each column differentiates one letter by the negative bracket, with the exterior sign of all preceding vector letters. On powers the multiplier is the signed exponent. Discard nonnegative powers in either supported scalar coordinate. The [exact replay](rank-three.log) checks every endpoint and both successive matrices by their product. The full dimensions are $699,120,23$. Here are the blocks meeting the middle degree.

| Exterior | Signed form | Source | Middle | Target | Incoming rank | Outgoing rank |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0 | 0 | 8 | 15 | 0 | 8 |
| 2 | 1 | 0 | 1 | 5 | 0 | 1 |
| 6 | 0 | 307 | 23 | 0 | 23 | 0 |
| 6 | 1 | 287 | 60 | 2 | 58 | 2 |
| 6 | 2 | 73 | 27 | 1 | 26 | 1 |
| 6 | 3 | 2 | 1 | 0 | 1 | 0 |

The middle dimension is exhausted on this page. No assumption about subsequent higher brackets is required. The result removes this stratum from the relative supported calculation once the restriction to the preceding open has vanished. It does not by itself settle the class on the nondegenerate open or on transverse ranks at most two.

Run `python3 -IB rank-three.py | cmp - rank-three.log` here.
