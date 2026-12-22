# The cubic shear on eight, nine and ten slots

For harmonic horizontal momentum polynomials in $d$ slots the [normalized cubic](cubic.md#normalized-equations) with generic weights is injective in each of the following shapes and every shape containing one of them in the same dimension.
$$
 \begin{array}{c|c}
 d & \sigma\\ \hline
 8 &(7,6,6)\\
 9 &(5,5,5,5)\\
 10&(6,6,6,6)
 \end{array}
$$
In particular at determinant order eight and twenty gauge letters this excludes all ordinary two-row types $(a,b)$ with $b\ge4$ from the strictly transport-invariant scalar coefficient. Deleting a corner outside the first four columns gives $d=10$ and $\sigma=(6,6,6,6)$.

## No common plane

Write $V$ for the slot space with quadratic form $\sum_i x_i^2$ and $C$ for the cubic $\sum_i b_i x_i^3$, with sums over slots. Let $r$ be the number of rows of $\sigma$. We first show that for generic $b$ no totally isotropic $r$-plane in $V$ lies in $C=0$.

Consider $(r,d)=(3,8),(4,10)$. Restrict the coordinates to such a plane, giving forms $\ell_i$. The map from the $d$-dimensional coordinate space taking the $i$th basis vector to $\ell_i^2$ has the all-ones vector in its kernel. It also kills all $(b_i\ell_i(u))_i$ for vectors $u$ on the plane, by polarization of the cubic. These give $r+1$ independent relations, since $\sum_i b_i^{-2}\ne0$ forbids the all-ones vector in the latter image. The rank is at most $r+1$.

Choose $r$ independent $\ell_i$ as a basis. Modulo the squares of that basis, all remaining squares thus span at most one line. If a form has at least three nonzero entries, every form with at least two nonzero entries is parallel to it. Indeed all corresponding pairwise products are proportional, fixing the support and the ratios. In this case the squares of the distinct directions are independent, as they also are if there are no mixed forms. So are the cubes, by differentiation in a generic direction. Each direction must then have at least three representatives. Two nonzero parallel forms cancelling in the quadratic have ratio $\pm\mathrm i$, incompatible with their cubic relation at generic weights. But $3r>d$.

Otherwise every mixed form is in one fixed coordinate pair. The $r-2$ remaining directions require at least three representatives each. This leaves at most five slots for the coordinate pair. In those slots there would be a totally isotropic two-plane on which the cubic vanishes. Pad by zero coordinates to five slots as needed. With any basis of that plane as the two columns of $W$, the harmonic polynomial $\det(xW,yW)^5$ would be killed by all cubic shears. Indeed the shifted determinant is affine in a slot shift, with the vector of its linear coefficients in the plane. This contradicts the [five-slot injectivity](descendant.md#the-three-taller-colour-shapes). There are only finitely many choices of the slots, so all generic conditions hold simultaneously. The case $(4,9)$ follows by inclusion as a coordinate hyperplane in ten slots.

## Restriction to the isotropic Grassmannian

Let $Y$ be the Grassmannian of totally isotropic $r$-planes in $V$ and $U$ its tautological bundle. Write $S_\lambda$ for the Schur functor, allowing a determinant twist for negative entries. Consider the Koszul complex of the section $C|_U$ of $\operatorname{Sym}^3 U^*$ with terms
$$
 F_j=S_\sigma U^*\otimes\Lambda^j(\operatorname{Sym}^3 U)
$$
in degrees $-j$. It is exact by the preceding calculation.

The desired cubic injectivity follows from surjectivity of $H^0(F_1)\to H^0(F_0)$. Here is the comparison. Use $r$ horizontal labels, enough to detect shape $\sigma$. On any fixed plane, restriction of polynomials in these labels gives the Cauchy summands $S_\lambda U^*$ with their horizontal factor $S_\lambda\mathbb C^r$. A polynomial in the slot coordinates restricts to a section, and restriction kills every quadratic pairing between labels. In the types used at $F_0,F_1$, Borel–Weil identifies the section space with the irreducible orthogonal representation of highest weight $\lambda$ padded by zeros. Here $2r<d$, so there is no splitting into two middle-dimensional types. The restriction is nonzero by evaluating nested minors on a frame. Thus its dual is the full traceless slot space of that shape, by the orthogonal tensor decomposition.

Multiplication by the polarized cubic on the labels is dual to the normalized cubic derivative. On a plane the degree-one domain for this multiplication in horizontal type $\sigma$ is
$$
 \operatorname{Hom}_{GL_r}
 \left(S_\sigma\mathbb C^r,\,
      \operatorname{Sym}(U^*\otimes\mathbb C^r)
         \otimes\operatorname{Sym}^3\mathbb C^r\right)
     =S_\sigma U^*\otimes\operatorname{Sym}^3 U .
$$
This identity follows by evaluating the horizontal covariant on an invertible frame. The inverse frame in the last factor has pole of order at most three in the determinant, cancelled since $\sigma_r\ge3$. Equivalently both sides use all three-strip removals by Pieri. Under this identification the map to the degree-zero term contracts against $C|_U$. Thus the maps on sections give precisely the required multiplication modulo quadratic pairings.

## The possible higher differential

The hypercohomology spectral sequence with first terms $H^i(F_j)$ in bidegree $(-j,i)$ converges to zero. A higher differential entering the degree-zero cokernel can only start at $H^{j-1}(F_j)$ for $j\ge2$.

The [weight enumeration](planes.py) expands $\prod_{\nu}(1+t e^\nu)$ over the cubic monomial weights, multiplies by the Weyl denominator and takes the dominant coefficients. For a rectangular shape $(a^r)$ subtract the reversed exterior weight from $(a^r)$. For $(7,6,6)$ additionally add one box by Pieri. For each resulting highest weight $\lambda$ pad with zeros to length $\lfloor d/2\rfloor$ and set
$$
 z_i=2\lambda_i+d-2i .
$$
Borel–Weil–Bott gives zero at repeated absolute entries and, for odd $d$, at a zero entry. Otherwise the degree counts negative differences $z_i-z_j$ and negative sums $z_i+z_j$ for $i<j$, also negative single entries for odd $d$. Sort absolute values in decreasing order, preserving sign parity on the last entry for even $d$, then subtract the shift and divide by two for the resulting representation.

The [output](planes.log) gives no such higher source in dimensions eight and nine. In dimension ten the only possible source occurs once at $H^9(F_{10})$, from weight
$$
 \mu=(6,-4,-4,-4),\qquad H^9(S_\mu U^*)=[6].
$$
Brackets denote the traceless orthogonal type. At $H^9(F_{11})$ use two summands of multiplicity one,
$$
 \begin{array}{c|c}
 \lambda & H^9(S_\lambda U^*)\\ \hline
 (3,-4,-4,-4)&[3]\\
 (5,-4,-4,-6)&[5,2].
 \end{array}
$$

## Nonzero couplings on cohomology

First check the exterior multiplication dual to the two bundle components of the differential. On a four-dimensional space $W$ with basis $x,y,z,w$ the exterior weight for $\mu$ is $(10,10,10,0)$. Take the wedge $u$ of all ten cubic monomials in $x,y,z$. Wedging it with $x^2w$ gives a highest vector of weight $(12,10,10,1)$, as every raising operator either kills the added monomial or produces a repetition. This is the second component.

For the first, the span of the translates of $u$ is $\det(W)^{10}\otimes\operatorname{Sym}^{10} W^*$, with $u$ corresponding to $(w^*)^{10}$ after fixing the determinant factor. In its tensor product with $\operatorname{Sym}^3 W$ the vector of weight $(10,10,10,3)$ to test is
$$
 (w^*)^7(x^* x+y^* y+z^* z+w^* w)^3 .
$$
Here the dual variables and ordinary variables are in separate symmetric powers. It is highest by invariance of the pairing tensor. Its wedge has nonzero coefficient at $u\wedge w^3$. Indeed the pure term contributes one. To compute mixed terms vary the covector to $w^*+t_1x^*+t_2y^*+t_3z^*$, replacing $x,y,z$ in $u$ by $x-t_1w,y-t_2w,z-t_3w$. No added monomial with one or two copies of $w$ can contribute to the required coefficient. When the added monomial is a cubic in $x,y,z$, replace that very monomial inside $u$ by its $w^3$ term. Its minus sign cancels the sign of exchanging it with the added factor. All multinomial coefficients and their inverse normalization factors are positive. This proves nonvanishing.

For either $\lambda$ tensor $S_\lambda U^*$ with the constant representation $[3]$ of harmonic cubics. The quotient to $S_\lambda U^*\otimes\operatorname{Sym}^3 U^*$ is restriction to $U$. Project to $S_\mu U^*$ by the verified Pieri component. The kernel has no cohomology of type $[6]$ in any degree. To see this, filter the constant factor by the isotropic flag $U\subset U^\perp\subset V$. Every resulting Levi highest weight is $\lambda$ plus a weight of the cubic representation, by the tensor product highest-weight rule. In particular the shift has absolute sum at most three. With the half-sum of positive roots added, the two starting weights are
$$
 (7,-1,-2,-3,0),\qquad(9,-1,-2,-5,0).
$$
To reach any signed permutation of $(10,3,2,1,0)$ within this bound requires precisely $(10,-1,-2,-3,0)$. These shifts add three boxes in the first four entries and use only the quotient $\operatorname{Sym}^3 U^*$. There the required type occurs once by Pieri. Hence the induced maps
$$
 [3]\otimes[3]\longrightarrow[6],\qquad
 [5,2]\otimes[3]\longrightarrow[6]
$$
are onto, with the second tensor factor the varying cubic.

## The rank for a fixed cubic

Each of these orthogonal couplings is unique up to a scalar. In the dual maps from $[6]\otimes[3]$ there must be respectively three contractions or one contraction between the two groups, since internal traces vanish. The remaining projection to $[3]$ or $[5,2]$ has multiplicity one by Pieri. An oriented volume cannot occur since there are at most four symmetric rows.

Use a split metric of signs $(+,+,+,+,+,-,-,-,-,-)$ and take $C(x)=\sum_{i=1}^{10} i x_i^3$ in this basis. The signs and the cubic coefficients can be chosen independently by the [normalized specialization](shear8.md#restrictions-on-a-scalar-symbol). For an isotropic vector $u$ use the column $(u,x)^6$ of $[6]$. For an isotropic orthogonal pair $x,y$ set $B=(u,x)y-(u,y)x$. On that column the two projections, up to nonzero constants, evaluate to
$$
                   (u,x)^3 C(u,u,u),\qquad (u,x)^3 C(u,B,B)
$$
with the cubic polarized. The second formula alternates each of two columns and symmetrizes the rows of lengths five and two. Traces of the cubic give zero since $u,B$ are orthogonal and isotropic.

The [integer calculation](couplings.cpp) uses pairs in the isotropic frame with blocks $I+A,I-A$ for a skew five-by-five matrix $A$. Modulo $127$ the [joint rank](couplings.log) is
$$
 \binom{15}{6}-\binom{13}{4}=4290 .
$$
All frames lift over the integers and the rank certifies injectivity for a generic diagonal cubic. Compile with C++17. Thus the two incoming maps exhaust $[6]$ already on the first page. The only possible higher source disappears, proving the scalar exclusion. The extension to larger diagrams is by [corner separation](descendant.md#harmonics-and-a-pencil-of-vertical-momenta).
