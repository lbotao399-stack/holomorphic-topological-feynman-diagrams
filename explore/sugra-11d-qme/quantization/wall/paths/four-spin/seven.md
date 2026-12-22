# Completing the four-spinor cone calculation

Use [the passive coefficient](transport.md#the-passive-coefficient) of the comparison cone at determinant nine, $h$ vector fields and effective gauge degree $q=18-h$. For $h\ge5$ the degree-$h$ transport cohomology of the degree-$q$ gauge cohomology is zero in the alternating component. Only $h=7$ needs spinor exchange.

## Gauge support

Use the [two row comparisons](transport.md#the-two-row-comparisons). In the excessive row
$$
                  2\le M\le7-h-q_c .
$$
Only $h=5,q_c=0$ is possible. The two-line comparison leaves width at most four before two momentum strips, hence $\mu_3\le4$. On family $A$ the extra one-row test would require $2\le M\le6-h-q_c$, impossible. Families $B,C$ are absent.

For $A$ the true excess is $b+2-h-q_c\ge0$. The [first-head count](finite.md#the-first-relation) gives
$$
      18\le10+(17-u)+(v+1)+b+2-h-q_c
          =30-b-h-q_c .
$$
Thus $h+q_c\le7$, proving the result for $h\ge8$. The same inequality is valid if there are no vector arguments of the required Taylor degree. The count uses only open paths, after separating the currents.

Apply the [extended binary tests](transport.md#the-higher-families) to the following componentwise lower bounds.
$$
\begin{array}{c|c|c}
 h&q&\mu\text{ at least}\\ \hline
 5&13&(8,7,5,0,0)\\
 6&12&(5,5,0,0,0)\\
 7&11&(5,0,0,0,0)
\end{array}                                                       \tag{1}
$$
As before $\mu_1\le9+h$ by the determinant rectangle, hence paired lengths at most sixteen suffice. At $h=5,q_c=0$ use the projective-line test. Every fiber at $q=13$ and the generic fiber at $q=14$ are empty. The negative-row excess at $q=15$ is $u-j-a-1$ in first-head homology degree $u$, where $b=-a<0$. It forces $u\ge a+1$, incompatible with $u(19+t+u)\le18+2a+t$. The [other tests](seven.log) use the pure columns directly. They are empty except at $h=7,q_c=0$.

## Exchange on a single axis

Use the [determinant-positive signed permutations](descent.md#lifting-the-transport-equation-on-the-gauge-page). On the graded passive coefficient, replacing the eliminated momentum by a vector momentum strictly lowers passive degree. On the gauge filtration, replacing it by an old skew momentum strictly lowers relative order. The leading three momenta therefore carry the ordinary permutation complement.

All three profiles have a single active momentum axis $i$, no pure singleton and odd cochain degree zero. Here $i$ labels one of the [three orthogonal axes](tail.md#three-independent-momentum-directions). The other spatial factors have width at most three. In (1) the momentum on this axis consequently has positive order. On a polynomial of positive order with no pure singletons the operator $X_i\cdot\partial_{p_i}$ is injective. The binary part of a closed coefficient therefore lies in
$$
                         \ker F_i(\partial_z)
                    \quad\text{in degree }2b .
$$
In coordinates in which $F_i$ is the mixed monomial this is spanned by the two pure powers. A rotation through angle $\theta$ about axis $i$ has eigenvalues $\exp(\pm\mathrm i b\theta)$ on the two lines.

The profiles have $b=3,4,5$. At odd $b$ take multiplication by the corresponding quaternionic unit on the side acting on the binary variable. This is a determinant-positive signed permutation of the four quaternionic basis elements. It induces a double transposition, rotating only the binary three-space by $\pi$ about $i$. It fixes the momentum $p_i$, whose equal-sign pairs it exchanges internally. It acts by $-1$ on both binary lines, whereas the double transposition has sign $+1$. Thus neither odd case survives.

For $b=4$ the nonpure middle labels have spin at most one. Indeed [shifting the balanced weight](seven.py) by $(2,-2)$ gives no profile. Every spin at least two of this even total degree contains that weight. Now take a quarter-turn in one of the two coordinate planes of the equal-sign pairs. It induces a transposition and keeps $p_i$ fixed. On both rotation three-spaces it acts by quarter-turns about axis $i$, with the orientations allowed to differ. This follows also by applying the plane rotation to the self-dual and anti-self-dual bases of two-forms. Both binary lines have eigenvalue one. The nonpure spin contributes only $1,\mathrm i,-\mathrm i$, excluding the transposition sign $-1$. There are no pure singleton indices or other momentum axes to supply a further sign. The same argument on each axis excludes the full alternating component.

## Seven momentum rows

For $h=5$ and $\mu_1\le7$, use the [five-row transport theorem](../spin-ten/transport.md#five-rows). For $h=5$ and $\mu_2\le6$ one may extract the first row as a passive symmetric power and use the [six-row theorem](../spin-ten/transport.md#six-rows). Otherwise the exclusion of (1) gives $\mu_3\le4$. At $h=6,7$ it gives $\mu_2\le4,\mu_1\le4$ respectively. In all remaining cases extract the first $7-h$ rows of $\mu$ as passive symmetric powers. There are now seven momentum rows with zero, one or two passive rows. The remaining determinant test has
$$
              5\le n=9-\mu_{8-h}\le\lambda_1\le9 ,
$$
where $\lambda$ is the complementary weight of the remaining tensor in width nine. These passive summands are taken by linear projections that commute with the bracket differential.

Here are the details extending the [seven-vector proof](../seven-transport/) to these passive rows. Linear cohomology of positive degree needs at least three linear arguments and would leave at most four momentum strips. It is absent since $n>0$. Four quadratics leave three momentum strips with at most eight lower labels in the two missing directions, fewer than $2n$. Thus the fourfold restriction vanishes. Use the same triple, double and single restriction equations. A passive argument has neither a polarization nor a Lie action.

For the triple restriction apply the [two-moving-row proof](../seven-transport/two.md). Write its determinant exponent as five, retaining any additional determinant in the auxiliary tensor. Four ordinary rows remain, at least two of them active. Choose two active rows as the moving rows in that calculation. The two spectators now have at most two polarizations. Their active $GL_2$ types with the auxiliary tensor are still in its rank range, with second weight at least five and first weight at most $9+2=11$. No spectator row action enters the leading equations. An action on such a row preserves the total order of the two moving rows and hence would use a strictly lower order of the coefficients already removed. The completing-row shears still hold with passive rows as the two horizontal spectator directions when present. Concretely the only discarded terms in the shear equations change a horizontal spectator into a vertical one, already killed by the vertical-weight-one rank. The same leading ranks and the same cubic and quadratic primitive therefore apply. Its ordinary rows have order at least five, so there is no ambiguity about the low vector arguments. Alternate just the vector slots and keep the given passive homogeneous degrees.

For the [double restriction](../seven-transport/#removing-the-double-contraction) use the five ordinary rows with an active vector in row five. The leading equation is unchanged. Its ordinary fifth weight belongs to $[5,13]$. The two incoming types with one quadratic or one cubic are polynomial, of ordinary orders at least $n-2$ and $n-3$ respectively. The first therefore specifies a primitive with a distinguished quadratic. The two bracket tests enforcing alternation in the cubic primitive concern only the inserted vector slots. This removes the double restriction, also after the passive projections.

For the [single restriction](../seven-transport/#removing-the-single-contraction) freeze a passive row at its given degree if one is present. If none is present use the original proof. The five remaining rows have four or five active vectors. Again put an active vector in row five. Since the restriction is zero on further quadratics, its fifth order is at least three. The leading ordinary weight is at least two by the inserted quadratic weight, and at most $9+4=13$ since the frozen passive row adds no vector label. The single-restriction test thus gives the Lie action on an ordered array of fifth order at least four.

In the determinant pole calculation with frame rows $p_j$ and relation coefficients $c_j$, the leading pole now contains the covector
$$
                   \sum_{j\text{ active}} c_j^2 p_j .
$$
For four active rows it is generically nonzero by independence, and for five by the original proof. The incidence product with a passive covector space remains normal, with the same irreducible determinant divisor and the zero passive row of codimension five. Thus the array is polynomial. Apply the [constant-field test](../eight-transport/descent.md#the-last-contraction) before vector alternation. At lowest nonzero fifth order only row five contributes and the passive factors are spectators. Linearity in the constant field gives vanishing. After alternation the equation on constants, linear fields and quadratics successively removes linear, quadratic and cubic values of the primitive. Its boundary removes the single restriction. Generation proves exactness.

Combining these tests with [two through four vectors](transport.md), the [quadratic test](quadratic.md) and the [scalar comparison](bundle.md) gives zero cohomology in total degree eighteen of the physical cone. At one vector the linear cohomology in degree one is zero. On the graded passive coefficient a relative one-cocycle factors through the quadratic abelianization, where the alternating calculation applies. All filtrations are finite at fixed determinant degree. Thus evaluation from the derived sections is surjective on total gauge and vector cohomology in this degree. This statement does not evaluate that cohomology or the image of a specified inhomogeneous source.

Run
~~~sh
python3 -IB seven.py | cmp - seven.log
~~~
