# Tangent-conic projection through length four

In the [three-normal calculation](one-depth.md) the degree-fifteen projection through $\sigma=4$ vanishes. The support is on the original tangent conic, at weight twenty and $s-d=-6$, keeping all six mixed coefficients regular.

## Fibre tests for longer complexes

Keep the notation $\mathcal R,\mathcal P,D^\bullet$ of [the normal-pole duality](one-depth.md#duality-in-the-three-normal-directions). Write $\mathfrak m$ for the ideal of the three transverse parameters $a_0,b_0,c_0$ and $M^j=H^j(D^\bullet)$. The Čech double complex in these parameters has two filtrations. Taking the Čech differential first leaves the all-negative Laurent row in degree three, since every term of $D^\bullet$ is finite free. Taking the positive-field differential first gives
$$
     H^i_{\mathfrak m}(M^j)
       \quad\Longrightarrow\quad
     H^{i+j-3}(D^\bullet\otimes\mathcal P).
 \tag{1}
$$
This comparison can be made equivariantly in each torus weight, or first with algebraic homogeneous coordinates and then completed. A finite module supported in dimension less than $i$ has zero $i$th local cohomology. For the dimension estimates it suffices to show exactness of the fibre complex at the corresponding points. Indeed at any such point the incoming and outgoing unit-rank blocks split off over its local ring.

Use $c$ for the sum of the slot costs $c_i$ of (2) in [the preceding calculation](one-depth.md#length-with-the-mixed-coefficients-fixed), and $q$ for the positive-field degree after the last translation. At $2\le\sigma\le4$, only the following new profiles occur.
$$
 \begin{array}{c|c|r}
        k&\text{range of }c&\text{number}\\ \hline
        3&3\text{ through }7&21\\
        4&4\text{ through }6&7\\
        5&5&1
 \end{array}
$$
Here $k$ includes the positive fields in place of the corresponding ordinary slots. No first-page assertion at a larger length is needed.

In the smooth fibre there cannot be two positive fields since their costs are at least two and five, leaving no cost for the remaining slots. If one field of cost $e$ is present it is the only possible species. Its weight is $-1$. With all remaining ordinary tests at their maximum $z$ weights, their total is at most
$$
                            c-e+2(k-1)<11 .
$$
The same bound holds in the active-test quotient. Indeed for $r$ remaining active slots the raising operator $\sum x_i\partial_{u_i}$ with the six mixed coefficients $x_i$ and active tests $u_i$ has cokernel only in mixed degree at most $r$. To see this, use the three operators given by this one, its reverse and their commutator. On each finite total polynomial degree, ordinary $\mathfrak{sl}_2$ decomposition puts every positive weight (mixed degree minus active degree) in the image. One can then take the quotient by the translation relation. Each active slot has $z$ weight at most one, and the possible mixed powers add at most two per such slot, still within its bound $e+2$. This proves $M^1$ is supported in dimension at most two.

At the generic nodal fibre there are again no two positive fields by the [node calculation](one-depth.md#the-height-one-test) at zero mixed coefficients. Splitting all nonexceptional columns there persists by triangularity in the mixed $z$ weights. Thus $M^2$ is supported in dimension at most one. For $q=1,2$ these two modules give zero in (1).

## Higher field counts

We give the tests for $M^3,M^4,M^5$. At the tangent centre use the [two rows of fields (4)](one-tangent.md#slice-and-linear-coefficients) with the translation and $U$ omitted. At most two fields have cost one. No five fields fit a profile above. A four-field term must have $k=4$ and costs $(1,1,2,2)$. It uses both cost-one fields $Z_{0,2}$ and $Y_{0,1}$. At zero mixed coefficients split the nonexceptional columns first. On the remaining fields take the linear part of the variation in $N,M$. This linear part is computed on the chosen representatives modulo ordinary adjoint boundaries. It suffices to work with the lowest mixed degree and then subtract boundaries of increasing mixed degree. The mixed powers are bounded by the fixed $z$ weight. The translation relation is homogeneous in mixed degree.

For the $Z_{0,2}$ column the six mixed variations are nonzero multiples of the mixed coordinates in independent ordinary directions. Indeed the [reparametrization formula](one-cusp.md#replacing-the-two-normal-poles) on $z^i P$ has coefficient $i+2(1-D)$ acting on $P$. In degrees one and two on $w^j,vw^{j-1},uw^{j-1}$ the eigenvalues of $1-D$ are $1+j/3,1/2+j/3,j/3$ respectively. Projection modulo the gradient ideal retains all six monomials with their indicated $z$ powers. The accompanying $Y_{0,1}$ field is already present, so a contribution to its column in the same incoming test vanishes by alternation. Hence each mixed coefficient kills every four-field term on this initial calculation. Without a mixed factor its $z$ weight is at most six, below ten. This proves $M^4=M^5=0$.

At the cusp the possible fields are [the Hamiltonians (2)](one-cusp.md#supported-slice-and-vector-fields). Three fields at these costs must contain some $Z_{0,l}$ with $2\le l\le5$. Choose such a slot with every slot of that degree already occupied by a field. This is automatic for $k=3$. For $k=4$ the only case is $(1,1,2,2)$ with fields of costs $1,2,2$ and the choice is $Z_{0,3}$. There is no such term for $k=5$. The six linear mixed variations of $Z_{0,l}$ are again independent. In the cusp bases $w^2,vw,uv$ and $w,v,u$ the factors $1-D$ are $5/3,4/3,-1/6$ and $5/3,2/3,1/6$. Thus the factors $1+l(1-D)$ and $2+l(1-D)$ are nonzero in the stated range. The basis elements survive modulo the gradient ideal. Any other column at the same cost with positive $R$ power has $z$ weight at least three lower, so cannot enter those rows at linear mixed degree. This removes all terms with a mixed factor. The largest remaining $z$ weight is at most $c+2(k-3)<10$. Consequently $M^3$ has no component at the generic cusp.

## The transverse conic

The only other possible curve of support for $M^3$ is the transverse conic. In the tangent normal parameters it is the line $a_0=b_0=0$. In fact a line factor near $u=0$ reduces on $w=0$ to the factor $u$ of $uv^2$, so it is $u+\lambda w$. Substitution first forces $\lambda=0$ by the $wv^2$ coefficient and then forces $a_0=b_0=0$. At the tangent conic this is its unique line component, so the description suffices locally. For $c_0\ne0$ a linear substitution gives
$$
                        F=u(vw+u^2)
$$
up to rescaling. One may extend the coefficient field to make this substitution. Write $R_*=x^2/2+F$, $S=v\partial_v-w\partial_w$.

The horizontal gradient syzygies modulo Koszul relations are generated by $S$ over $\mathbb C[v,w]/(vw)$. Indeed remove $x$. In a syzygy of $vw+3u^2,uw,uv$ the first component must be divisible by $u$, with quotient in $(v,w)$ by the equation. Remove this component by Koszul relations. The remaining multiples of $S$ are taken modulo $uS,(vw+3u^2)S$. Divergence of $v^i S$ or $w^i S$ for $i>0$ is detected on one of the two singular lines, unlike a Koszul divergence. Only the constant multiple of $S$ remains closed at this step. Descending as in [the tangent calculation](one-tangent.md#slice-and-linear-coefficients) lifts it by the powers $R_*^m S$. Use the horizontal Euler field divided by six in that descent. Its divergence is $3/2$ and it commutes with $S$, giving the same nonzero factor $m+1/2$.

Likewise in the [scalar quotient argument at the node](one-depth.md#the-height-one-test), multiplication by $R_*$ preserves nonvanishing for classes vanishing on both singular lines, and for constants. The possible extra constant multiple of $S$ has zero divergence and so causes no change in that argument. In particular all powers of $R_*$ survive and the only remaining positive fields are
$$
 \begin{array}{c|rr}
       &\text{cost}& z\text{ weight}\\\hline
       R_*^p\partial_z,\ p\ge1&3p-1&-1\\
       R_*^m z^l S,\ m,l\ge0,\ m+l>0&3m+l&l .
 \end{array}
$$
Call the second row currents. Every triple in the given range has at least one current with $m=0$. No four fit. At $k=4$ the only triple consists of $zS,z^2S,R_*\partial_z$, and the ordinary slot has cost one.

Work over the field of Laurent series in $c_0$ and use the ideal generated by $a_0,b_0,N,M$. At its origin split the nonexceptional columns. The linear variations of $z^l S$ in the first two normal directions give two independent entries since, in the displayed transverse frame, these directions are the two cubics $v^3,w^3$ of opposite nonzero $S$ weights. The four mixed directions $v^2,w^2,v,w$ likewise give four independent entries. They all survive modulo the horizontal gradient ideal. A current with $m>0$ at the same cost has $z$ weight lower by at least three and cannot affect these six rows to first order. A vertical field at the same cost has weight $-1$, with zero pure-cubic variation. Its mixed rows have $z$ exponents zero and one, strictly below $l$ since the vertical field costs at least two.

Conversely, if a vertical field occurs, its variations along $N=n u^2,M=m' u$ give two further independent entries by the scalar quotient injection for $R_*^p u^2,R_*^p u$. These are neutral under $S$. They cannot be affected by the same-cost current, since its action on neutral inputs is zero and its other inputs have nonzero $S$ weight. In the $k=4$ case take both cost-two columns, with no ordinary slot at their degree. Their linear variations thus already remove every normal and mixed coefficient. Again the remaining $z$ weight is insufficient.

These statements also control the localized **module**, not just its reduced fibre. For $k=3$ the three-field group is a cokernel. It is supported on the indicated line, so after inverting $c_0$ it has finite length over the two remaining normal variables. The mixed degrees are bounded. In the associated graded by the indicated ideal the incoming linear equations therefore suffice to bound its generators. They kill both transverse parameters and the four nonneutral mixed directions on every triple. If a vertical field occurs they kill the other two as well. The same argument applies for the $k=4$ triple after the nonexceptional splits, since there is no four-field term there. By lifting successively in the finite filtration, $M^3[1/c_0]$ is thus spanned over $\mathbb C((c_0))$ by three-current terms for $k=3$, using only neutral mixed coordinates, the low Laurent excesses and the translation quotient. This description allows an upper bound even when these generators satisfy additional relations.

## The remaining pole

By (1) only $H^1_{\mathfrak m}(M^3)$ for $q=1$ could remain. Since $M^3$ is supported on the indicated line and possibly the origin, this is
$$
                              M^3[1/c_0]\big/M^3 .
$$
In the denominator the image is understood. The following weight check is important because $q=1$ also requires the affine-line frame letter $U$.

Return to the original $u,v,w$ of the tangent slice. Along the line the stabilizer current generator can be chosen as
$$
                  S_{c_0}=(u+2c_0 w)\partial_v-2v\partial_w .
$$
The neutral mixed directions can be taken as $uw,u$. Indeed upon completing $w$ to $w+u/(2c_0)$ and factoring the resulting binary quadratic, the class of $uw$ modulo gradients is a nonzero multiple of $u^2$ in the transverse frame. The current vectors $R_*^m z^l S_{c_0}$ here use the original potential along the line. They specialize to the independent current classes at the tangent centre. To check independence there, the $m=0$ class is nonzero in the Koszul quotient. The descent map taking $d_h R_*\wedge\alpha$ to $d_h\alpha$ modulo wedge boundaries is well-defined by division in degree two and sends the $m$th class to $(m+1/2)$ times the preceding one. The $z$ components separate all Hamiltonian fields. Consequently one may choose dual tests for these currents in the original regular vector bundles, equivariantly for the tangent torus, without dividing by $c_0$. Their specializations on the line paired with the indicated fields can be normalized over the regular formal ring, since the required minor is a unit at the centre. They give lifts of the preceding spanning terms to the original three-field cokernel, as do the two displayed mixed coordinates. Thus one only needs **strictly negative** powers of $c_0$ on these generators for the last quotient.

For a letter of tangent torus weight $e$, $z$ weight $h$ and cost $d_0$, use the additive number
$$
                             (e+4h+2d_0)/3 .
$$
The nine passive simple poles have torus weight $69$ and the last translation has weight $6$. After them the required cost and $z$ weight are ten each, so the number on all remaining letters must sum to $(-75+40+20)/3=-5$. The frame letter has number one and the required pole contributes at least two. Each current contributes $4m+1$, each neutral mixed coordinate $-2$. Each low excess contributes at least two. If $t$ excesses have $z$ weight $-1$ and the sum of the three current indices $m$ is $p$, the required mixed $z$ weight is $10-c+3p+t$. Each mixed coordinate uses at least one unit. The total number is therefore at least
$$
                 1+2+4p+3+2t-2(10-c+3p+t)
                     =2c-14-2p .
$$
The three-current triples have $6\le c\le7$ and $p\le1$, so this is at least $-4$. There is no invariant of the required weight. This eliminates the last possible term of (1) and proves the stated projection.

The [enumeration](one-fourth.py) checks the profiles, the field-count tests and all five transverse current triples. Run `python3 -IB one-fourth.py | cmp - one-fourth.log` here.
