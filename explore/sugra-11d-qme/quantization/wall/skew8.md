# The cubic cocycle on eight slots

Consider the [one-vector comparison at determinant order eight](shear8.md#one-vector) on a nineteen-letter colour type $(a,b,1)$ with $a+b=18$ and $a\ge b\ge4$. Deleting a corner outside the first four columns gives $d=8$ and $\sigma=(6,6,6,5)$. The resulting eighteen-letter scalar type fails the scalar test. Work first over the generic vertical field. The quadratic ghost is exact since $d+c(\sigma)-c(\tau)-1>0$ for every two-strip removal $\tau$.

After removing the quadratic term, let $D_k$ be the degree-$k$ shears on horizontal momenta and $A_k$ the corresponding components of the cocycle. They satisfy
$$
                  D_l A_k=D_k A_l,\qquad D_2 A_k=0 .
$$
The cubic component has a unique primitive among harmonic polynomials of shape $\sigma$. In particular one may impose $A_2=A_3=0$ over the field. We first prove this assertion, which concerns only the cubic complex on harmonic tensors. For this it suffices to work in the [normalized limit](cubic.md#normalized-equations) since the ranks of the individual arrows can only decrease under specialization, their consecutive compositions vanish identically and the harmonic spaces have constant dimensions for nondegenerate metrics.

## Two components and the common three-row type

Use the [isotropic-plane model](planes.md#restriction-to-the-isotropic-grassmannian) for $r=4,d=8$ on both components $Y_+,Y_-$ of the maximal isotropic Grassmannian. The cubic is nowhere zero as a section on either component, by the ten-slot calculation restricted to eight coordinates. The Koszul complex
$$
              F_j=(\det U^*)^6\otimes U\otimes
                     \Lambda^j\operatorname{Sym}^3 U
$$
is therefore exact. Here $U$ is the tautological bundle on the component in question. The [weight check](skew8.py) with the [Bott algorithm](planes.md#the-possible-higher-differential) gives
$$
 H^{j-1}(F_j)=0\quad(j\ge2),\qquad
 H^{j-2}(F_j)=0\quad(j\ge3)
$$
on each component. The two computations differ only by the outer automorphism. Thus the sequence of sections is exact at $F_0$ and $F_1$, since no higher differential can enter or leave these two groups on the bottom row.

The fibre shapes through degree two are
$$
 \begin{array}{c|l}
 0 &(6,6,6,5)\\
 1 &(6,6,6,2),(6,6,5,3)\\
 2 &(6,6,3,2),(6,5,3,3),(6,6,4,1),(6,5,5,1),(6,6,5,0).
 \end{array}
$$
All are polynomial, so the frame comparison with cubic multiplication holds here. Indeed even at two cubics the largest first row of $U\otimes\Lambda^2\operatorname{Sym}^3 U$ is six. Thus in the Cauchy decomposition all terms of the fibre representation already occur in the polynomial covariants, by tensor adjunction.

A four-row traceless orthogonal representation splits into the two irreducible special orthogonal representations of opposite last weight. Evaluation on the two components gives the two projections. This follows from Borel–Weil and nonzero restriction of nested minors to a frame on each component. A three-row type occurs just once before restriction, with coincident restrictions under the canonical identification by that type. Consequently the actual dual multiplication complex agrees with the direct sum through degree one. At degree two the only difference is the diagonal identification of the two copies of $(6,6,5)$.

For a cubic cocycle evaluate the transpose of the section differential from $F_2$ separately on its two parts. The outputs must vanish except for a pair $T,-T$ of traceless tensors of shape $(6,6,5)$. Each annihilates the image of the section map from $F_3$ to that summand, since consecutive differentials compose to zero. It suffices to prove $T=0$.

## Four projections of the next differential

On a four-dimensional space $W$ use the exterior weights of $W\otimes\Lambda^j\operatorname{Sym}^3 W$, before reversing and subtracting from the determinant power. The common type at $j=2$ has exterior weight $(6,1)$. The indicated components at $j=3$ are
$$
 \begin{array}{c|c}
 \text{exterior weight}&\text{weight of the bundle}\\ \hline
 (6,4)&(6,6,2,0)\\
 (6,3,1)&(6,5,3,0)\\
 (7,3)&(6,6,3,-1)\\
 (7,2,1)&(6,5,4,-1).
 \end{array}
$$
For each the wedge from the common type is nonzero. In basis variables $x,y,z,w$ wedge the highest vector $x\otimes(x^3\wedge x^2y)$ with $y^3,y^2z,xy^2,xyz$ respectively. In the given weight space quotient by the images of the simple lowering operators. This leaves the highest multiplicity by complete reducibility. The dimensions of the four weight spaces are $2,7,1,3$ and the highest multiplicities are $1,2,1,1$ by the exterior character and Pieri. The [integer check](skew8.log) reaches the complementary ranks by lowering modulo $1009$ and increases each rank by one on adjoining the displayed vector. The fourth variable has weight zero throughout.

All four weights in the second column are dominant for the corresponding special orthogonal group after padding, with the last sign switched on the opposite component. Their section spaces generate the fibres by homogeneity and irreducibility of the fibre. Restriction of harmonic cubics to any plane is onto as well. Hence each nonzero Pieri component induces a nonzero map on sections with a varying cubic.

Write $C$ for the cubic tensor and use the slot metric to identify vectors and covectors. Applied dually to $T$, the first two components therefore give
$$
                                  D_3 T=0 .
$$
Indeed these are exactly the two possible shapes after separating a symmetric triple. For the other two components contract any two indices of $T$ against two indices of $C$, leaving one new index on $C$. Call the resulting tensor $B$. All traces of $B$ vanish, since the only new trace is a cubic contraction of $T$. The remaining old indices have shapes $(6,6,3)$ or $(6,5,4)$ by two-strip removal. The four-row projections after appending the new index thus have shapes $(6,6,3,1)$ and $(6,5,4,1)$. The two components of the Grassmannian give both signs of the last weight. It follows that every antisymmetrization of $B$ on the new and any three old indices vanishes.

For clarity, the identifications of these couplings use only multiplicity one. For the ordinary orthogonal group the contractions from the traceless $(6,6,5)$ and traceless cubic to each listed type are unique up to a scalar. The invariant tensor theorem requires three or two mutual contractions respectively, and separating the contracted symmetric indices and reattaching the surviving one have the stated unique Pieri paths. On restriction to the connected group a four-row output gives one copy of each sign. For the three-row outputs a volume contraction would require eight distinct symmetric rows across the three factors, whereas there are at most seven. For the four-row projection the trace part of $C$ is immaterial. It either contracts two indices on $T$ or returns one of them, which cannot give four rows.

## Descent of the antisymmetry condition

Use the normalized cubic in $d=8$ and then in $d=7$ with one slot concentrated. Denote its unit direction by $e$, write $X$ for a derivative in this slot, and scale the cubic to $e^3+\delta R$ with the remaining cubic $R$ generic and diagonal. A nonzero solution can be expanded as $T_0+\delta T_1+\cdots$ with $T_0\ne0$. In all arguments the tensor indices used for derivatives are polarized independently. The equation $X^3 T_0=0$ gives degree at most two in the first slot.

The new-index tensor in the limit is $e\otimes X^2 T_0$. Its remaining indices are perpendicular to $e$ since the degree is at most two. If nonzero they retain at least three rows since the original third row has length at least four. Antisymmetrizing three of those indices and the new one would give a nonzero tensor, a contradiction. Thus the first-slot degree $j$ of $T_0$ is at most one. In particular $T_0$ is harmonic on the remaining slots.

For $d=8$ the third row has length five. We also need the residual cubic equation in dimension seven. At first order we have
$$
 X^3 T_1=-D_R T_0,\qquad
 e\otimes X^2 T_1+B_R(T_0)
       \ \text{has zero four-index antisymmetrizations}.
$$
Here $D_R$ and $B_R$ denote the three- and two-index contractions with $R$. The degree of $T_1$ in slot one is at most four. If its highest degree were three or four, the first term in the second equation would have total first-slot degree at least two, counting the new index, and could not cancel with the second term. Fix that highest part and all occurrences of $e$ among its old indices outside the antisymmetrization. In total at most four old indices have been removed from the original shape. The remaining perpendicular tensor thus still has at least three rows. The same four-index argument gives a contradiction. Therefore $X^3T_1=0$ and $D_R T_0=0$.

In both dimensions the residual two-index condition follows by taking the first-order equation on four perpendicular test directions. First extract any fixed first-slot factors of $T_0$ outside these four positions. The term with $e$ as the new index contributes zero. The remaining conditions are preserved under projection onto the residual horizontal types, by horizontal covariance. Hence in seven slots we have the same cubic and antisymmetry conditions, and in six slots at least the antisymmetry condition. Each step removed at most one box, so every possible six-slot shape contains $(5,4,3)$.

## The final six slots

The two-index contraction followed by four-index antisymmetrization is injective on harmonic type $(5,4,3)$ in six slots for a generic diagonal cubic. The condition is inherited by separation of an index, so this excludes all larger shapes. Here is a [finite check](skew6.cpp) in the split metric with the same isotropic nested-minor columns as [before](shear8.md#restrictions-on-a-scalar-symbol).

Use rows $x,y,z$ and columns $W$ of an isotropic frame, with polynomial $P=L_1^{a-b}L_2^{b-c}L_3^c$ in the nested minors. The determinant of the three derivatives in those rows, alternating over any three ambient slots, gives the corresponding three-row minor of $W$ times
$$
                    (a+2)(b+1)c\, L_1^{a-b}L_2^{b-c}L_3^{c-1}.
$$
The minor factor follows by the chain rule. For the scalar factor, differentiating in the three-by-three matrix gives another highest vector with one fewer full column. Evaluation at the identity by the six terms of the determinant gives $(a+2)(b+1)c$.

Now alternate one more ambient slot over these three and the new index. For the slot reserved as new take the coefficient of the second power of a shift in an arbitrary horizontal direction in that slot of the reduced polynomial. Sum with alternating signs times the other three-slot minor and the diagonal coefficient for the chosen slot. In split coordinates the coefficients include the sign of raising the new index, and we specialize these resulting coefficients to $1,\ldots,6$. This is a necessary test of the antisymmetry condition and uses no restriction on the other entries of a cubic besides diagonality. The [rank](skew6.log) modulo $127$ is $2560$, the full harmonic dimension. Compile with C++17. This proves $T=0$, as required.

## The quartic component

With $A_3=0$ we have $D_3 A_4=0$. The momentum shapes are $(6,6,5,2)$ and $(6,6,6,1)$. First, cubic injectivity in seven slots holds on $(5,5,5)$ by the [same plane argument](planes.md) with $r=3$, using restriction from eight slots and the [additional Bott check](skew8.log). It holds on $(5,5,3,1)$ by [concentrating one cubic](shear8.md#concentrating-one-cubic). Indeed the possible remaining six-slot harmonics are $(5,5,3)$ at degree one and $(5,5,2),(5,4,3)$ at degree two. The first transposition expectation there is at most $-7/2$ and the second at least $-2$.

Apply the same one-cubic argument to $(6,6,5,2)$ in eight slots. At first-slot degree zero the seven-slot harmonic is impossible. At degree one the only shape is $(6,6,5,1)$ and at degree two they are $(6,6,5),(6,6,4,1),(6,5,5,1)$. The first transposition expectation is $-5$ or at most $-5/2$ respectively. The second is at least $-2$ by the possible three-strips. This forces the residual cubic equation, excluding all these shapes by the preceding seven-slot tests.

Only $(6,6,6,1)$ remains. In the [exchange test](shear8.md#one-vector) its four-strip from $\sigma$ has content $-2$, and a second four-strip has content at least three. Their difference is at most $-5<-4$, so $D_4 A_4=0$. In the [joint cubic and quartic test](shear8.md#higher-shear-tests) the residual seven-slot shapes at degree one or two are $(6,6,6),(6,6,5,1),(6,6,5),(6,6,4,1)$, all excluded by the cubic. At degree zero we need the doubled cubic on seven-slot $(6,6,6,1)$. Its single cubic output in $(6,6,3,1)$ is already killed by the second cubic, hence zero. Apply Hodge star on the first column, of height four, to replace the source by $(6,6,6)$ and this output by $(6,6,3)$. The cubic can be taken on the last three columns, leaving the first column untouched. Equivalently these contraction maps correspond under the determinant twist by the unique three-strip rule. The cubic on $(6,6,6)$ is injective and has only this output. Thus the doubled test excludes degree zero too. This gives $A_4=0$.

## A polynomial primitive through the cubic

Before considering degrees five and six the primitive for the quadratic and cubic already has no poles. On a generic divisor $v_i=0$ or $\sum_i v_i=0$ the [radical argument](shear8.md#one-vector) leaves seven-slot shapes containing $(6,6,5)$, hence excluded by the cubic alone. At any other generic divisor the metric on
$$
 E=\left\{c\in\mathbb C^9:\sum_i v_i c_i=0\right\}
$$
is nondegenerate. If an isotropic four-plane were contained in the cubic, let $\ell_i$ be its nine coordinate forms. The vector $(v_i)_i$ and the vectors $(v_i\ell_i(u))_i$ as $u$ varies on that plane give five independent relations on the squares $\ell_i^2$, by the quadratic and cubic equations and $\sum_i v_i\ne0$. Four independent coordinate forms give four independent squares. Every other form is therefore zero or a multiple of one of these four, by comparison of mixed coefficients. Each direction needs at least two forms by the linear equation, so at least three directions have exactly two forms. Each such pair satisfies $v_i+v_j=0$ by the linear and quadratic equations. Three disjoint pairs cannot occur at a generic divisor. This proves the required nonvanishing of the cubic on both isotropic Grassmannians. The section argument at $F_0$ thus excludes a leading pole here as well.

Uniqueness gives vertical homogeneity eight. Project the primitive to positive arguments, which commute with the origin-fixing action. After subtraction the residual components are polynomial with vertical degree nine and with positive combined degree in each slot. The momentum types of $A_5$ are $(6,6,6)$ and $(6,6,5,1)$. After its vanishing, $A_6$ has type $(6,6,5)$. In each step the coefficient under consideration is killed by the first four shears. Projections on horizontal types preserve positivity and the equations.

## Two small momenta

Let $P$ be a nonzero such polynomial of one of the three types. Assign weight one to horizontal momenta and three to vertical momenta. Choose a pair of slots minimizing the sum of their weights over all monomials and pairs. Denote this minimum by $e$. In these slots substitute
$$
 (u_1,u_2)=t(x,y),\qquad (v_1,v_2)=t^3(p,q)
$$
and retain the nonzero coefficient $P'$ of $t^e$, with $p,q$ indeterminates. Write $X,Y$ for directional derivatives in $x,y$ and $R_i$ for the original, unnormalized degree-$i$ shear in the remaining seven slots. The leading equations are
$$
 R_1 P'=R_2 P'=0,\qquad
 (pX^3+qY^3+R_3)P'=0,\qquad (pX^4+qY^4)P'=0.
$$
All directions can be chosen independently. Write $j$ for the **least** plane degree in $P'$, and $P_j$ for that component. This component satisfies both plane equations with $R_3$ omitted. The [plane calculation](cubic.md#a-two-plane-test) still applies since $pX^3+qY^3$ and $pX^4+qY^4$ for a common direction are coprime for generic $p,q$. Thus $j\le5$. At $j=5$ the plane indices are fully symmetric, since a mixed product has at least three equal slot labels and the plane cubic permits interchanging their directions with the other label.

Any seven plane derivatives on $P'$ give zero. Indeed a mixed product has at least four equal slot labels, so the quartic makes all seven directions symmetric. Pure products are already symmetric. The width of each original type is six. Consequently $R_3^2 P_j=0$ for $j\ge1$, and $R_3P_j=0$ for $j\ge4$, by taking $j$ plane derivatives at the origin and replacing each $R_3$ by $-pX^3-qY^3$. At $j=3$ the latter single-cubic conclusion also holds on the nonsymmetric plane part. An antisymmetrized cross-pair times either cubic is zero by the same quartic interchange.

For $j=0$ the remaining shape $(6,6,5,1)$ fails the two-column test in dimension six. In types $(6,6,6)$ and $(6,6,5)$ the remaining vertical degree $b$ is at most seven, since both missing slots must have positive vertical degree. Take a nonzero real coefficient tensor of the residual shape $\tau$ in column realization, taking real or imaginary parts if necessary. Contract against itself with the slot form $\sum_i v_i c_i d_i$ on the linear kernel. This gives a nonzero polynomial of degree $2b+|\tau|$, by positivity for real positive $v_i$.

There are eight distinct simple degeneracy divisors, the seven coordinate hyperplanes and the hyperplane of vanishing sum. At each, in a local basis the form is diagonal with five units and one entry a unit times a uniformizer $z$. Indeed after eliminating a coordinate of unit weight the determinant is the product of all seven weights times their sum divided by the square of that unit. Let $c$ count the columns of height three. For a tensor coefficient with the radical direction occurring in $\ell$ such columns, replace two missing occurrences at a time by [complementary columns](cubic.md#complementary-columns). In orthonormal coordinates each occurrence supplies a factor $\sqrt z$ up to units. Thus in the local basis the coefficient is divisible by $z^{\lfloor(c-\ell)/2\rfloor}$. Its squared contribution has valuation at least $c-1$. Therefore the norm degree is at least $8(c-1)$. For $(6,6,6)$ this gives $32\ge40$, and for $(6,6,5)$ it gives $31\ge32$, both impossible.

For $j>0$ take residual types by removing two horizontal strips of total size $j$, retaining only six-dimensional harmonics. At $j=5$ use one strip. The table writes successive row lengths as digits.

| Original | $j=1$ | $j=2$ | $j=3$ | $j=4$ | $j=5$ |
|---|---|---|---|---|---|
| 666 | 665 | 664,655 | 663,654 | 662,653,644 | 661 |
| 6651 | 665 | 664,655 | 663,654,555 | 662,6611,653,644,554 | 661,652,6511 |
| 665 | 664,655 | 663,654,555 | 662,653,644,554 | 661,652,643,553,544 | 66,651 |

Use the [six-slot tests](shear8.md#restrictions-on-a-scalar-symbol) for the doubled cubic on types containing $554$ and the single cubic on those containing $543$ or $552$. At $j=3$ the $644$ entry requires the nonsymmetric plane part since no horizontal three-strip gives it. The additional tests below give the doubled cubic exclusion for $663,653,662$ and the single cubic for $661,6511$ including the larger $6611$. In the pencil tests the polynomial dependence on the remaining seven vertical variables is essential.

For the last entry, type $665$ at $j=5$, the total weight is $17+3\cdot9=44$, so $e\le\lfloor 88/9\rfloor=9$ and $e=5$ or $8$. Denote by $F_a$ the fully symmetric coefficient obtained with $a$ derivatives in $x$ and $5-a$ in $y$. The two plane equations give
$$
 pF_{i+3}+qF_i=0\quad(0\le i\le2),\qquad
 pF_{i+4}+qF_i=0\quad(0\le i\le1).
$$
Thus $F_0=F_1=F_2=pT$ and $F_3=F_4=F_5=-qT$ for a polynomial $T$. This excludes $e=5$. At $e=8$ the nonzero $F_0$ has pair weights $3,5$. By minimality every other slot has weight at least five. The remaining weight is 36, so six slots have weight five and one has weight six. Their vertical degree is eight, forcing six slots of bidegree $(2,1)$ and one of bidegree $(0,2)$. In $R_1F_0$ the differentiated slot is identified by its unique horizontal degree one. Its contribution must vanish separately, contradicting nonzero horizontal degree in the six slots. This proves vanishing of both remaining components.

## Six-dimensional rank tests with vertical degree at most nine

The [C++17 calculation](order8.cpp) uses the prime $127$ and [isotropic frames on the hyperplane](descendant.md#harmonics-and-a-pencil-of-vertical-momenta). For $6511$ use nested minors $L_1L_2^4L_4$ from two mutually orthogonal isotropic vectors completed to a basis of their perpendicular space. These are harmonic since all pairs from distinct columns are orthogonal. A simultaneous shift of each horizontal row in one slot by a multiple of a parameter gives the single cubic as the weighted sum of its third coefficients. The [rank](order8.log) is $5376$, the full dimension by duality on the first column with $65$. There is also a redundant doubled test for $654$ in normalized split coordinates, with shifts in row one and in the sum of rows one and two.

For the four pencil tests take $v_i(t)=1+t\,2^i$ for slots $0\le i\le6$ modulo $127$. The element $2$ has order seven. Use the seven cyclic rotations of the point $t=1$ and four rotations of $t=5$. For shape $(6,b,c)$ use $L_1^{6-b}L_2^{b-c}L_3^c$. For $661$ use the single cubic. For the other three shapes shift row one in slot $i$ by $r$, row two in slot $j$ by $s$ and take the coefficient of $r^3s^3$ summed with weights $v_i v_j$. The shifted second and third minors are bilinear polynomials in $r,s$. The code first takes degree three in $s$ by the binomial formula, then pairs the two remaining cubics in $r$ at degree three.

| Shape | Harmonic dimension | Rank at 1 | Rank at 5 | Joint dimension and rank |
|---|---:|---:|---:|---:|
| 661 | 7560 | 7554 | 7559 | 46 |
| 663 | 5500 | 5493 | 5493 | 77 |
| 653 | 6930 | 6854 | 6854 | 836 |
| 662 | 6750 | 6554 | 6555 | 2152 |

At each point the rank $r$ of these rows plus the rank on their nullspace of common ordinary evaluations equals the full harmonic dimension $n$. Thus the sampled frame columns span. Retain $n$ basis columns and $r$ independent rows. Their kernel of dimension $n-r$ contains the kernel of the full polarized system. The last column records the rank on common evaluations of the sum over the eleven points, equal in every case to the sum of the eleven dimensions. For example for $662$ it is $7\cdot196+4\cdot195=2152$.

All minors lift to characteristic zero. Lift the line and the eleven parameters, then lift the split orthonormal bases at the eleven points independently by orthogonalization over the $127$-adic integers. Cyclic identities are needed only modulo $127$. The same nonvanishing minors hold on an open set of lines with chosen lifted frames, hence on generic lines by smoothness of the frame spaces. Along such a line the values of any polynomial solution of vertical degree at most nine satisfy one linear dependence with all coefficients nonzero, by Vandermonde interpolation. They belong to the eleven independent subspaces just computed. Hence each value is zero, so the polynomial vanishes along the whole line and therefore identically. This completes the one-vector exclusion.
