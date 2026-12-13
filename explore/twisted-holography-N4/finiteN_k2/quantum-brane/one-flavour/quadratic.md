# Free quadratic cycles at every jet order

Take the relative alphabet of the [Taylor superfield](../../../../../code/holography/bg_words.py), with the bare ghost deleted. In the free cyclic trace space, the quadratic $Q_0$-cycles are spanned by the coefficients of
$$
 \operatorname{tr}\big((\partial_i C)(\partial_j C)\big),
$$
where both derivatives act at the same superpoint. They are **exactly closed under the full fan**, without corrections. Here the derivatives are left derivatives in any of the three odd and two even coordinates. Centering both letters preserves the conclusion. This statement concerns a single quadratic trace, with products of two one-letter traces separately closed.

## Polarization and the cyclic signs

Let $R$ be the polynomial algebra in the two even coordinates tensored with the exterior algebra on the three odd coordinates. For monomials $A,B,D$ write $a,b,d$ for their respective parities. The relative field is $C=\sum_{A\ne1}A X_A$ with $|X_A|=1+a$. For a quadratic trace $\sum_{A,B}c_{AB}\operatorname{tr}(X_A X_B)$ put
$$
 F(A,B)=(-1)^{a+ab}
 \big(c_{AB}+(-1)^{(1+a)(1+b)}c_{BA}\big).
$$
This is graded antisymmetric, $F(A,B)=-(-1)^{ab}F(B,A)$. Extend it bilinearly with $F(1,B)=0$. The assignment is invertible on cyclic words since the two terms are related by graded cyclicity and the ground field has characteristic zero.

From $Q_0 C=C^2$, the ordered split into $X_A X_B$ in the coefficient with coordinate monomial $AB$ has sign $(-1)^{a+ab}$. The ordinary exterior sorting sign is included in the product $AB$. Applying this split and taking the cyclic coefficient with successive labels $A,B,D$ gives
$$
 F(AB,D)+(-1)^{a(b+d)}F(BD,A)
             +(-1)^{d(a+b)}F(DA,B)=0.                  \tag{1}
$$
In detail, with the polarized coefficient convention above, the three signs have exponents
$$
 b+ab+ad+bd,\qquad b+bd,\qquad b+ab .
$$
They come from the ordered splits followed by cyclic rotation of the output letters. Dividing by the first sign gives (1). One may polarize repeated slots first, or use the cyclic sum with all three rotations, including any repetitions. Equation (1) is the full vanishing condition. It continues to hold when any argument is the unit by antisymmetry.

## Differential forms and the derivative generators

Use forms on $R$ with exterior derivative $\mathrm d$ of internal parity zero and form degree one. Thus $\mathrm dA\,\mathrm dB=-(-1)^{ab}\mathrm dB\,\mathrm dA$. Equation (1) is precisely the relation
$$
 F(A,BD)=F(AB,D)+(-1)^{bd}F(AD,B).
$$
Consequently $A\,\mathrm dB\mapsto F(A,B)$ defines a linear functional on one-forms. It vanishes on exact forms because $F(1,B)=0$. Conversely such a functional satisfies antisymmetry by applying it to $\mathrm d(AB)$, and satisfies (1) by the product rule.

Give every coordinate and its differential degree one for the Euler grading. On any positive homogeneous degree $h$, the contraction by the Euler vector field obeys
$$
 \mathrm d\,\iota_E+\iota_E\mathrm d=h.
$$
Indeed this holds on each coordinate and its differential, and the left side is a derivation. A closed one-form is therefore exact. The map from one-forms modulo exact forms to two-forms, given by $\mathrm d$, is injective. Each graded piece is finite, so every functional above has the form
$$
 F(A,B)=\lambda(\mathrm dA\,\mathrm dB)
$$
for a linear functional on two-forms.

For an explicit comparison let $x_i,x_j$ be coordinates of parities $u,v$. Write $\mathrm d A=\sum_i\mathrm d x_i\,\partial_i A$ and move both differentials to the left. The coefficient of $\mathrm d x_i\,\mathrm d x_j$ in $\mathrm dA\,\mathrm dB$, for $i<j$, is
$$
 (-1)^{(a+u)v}\partial_i A\,\partial_j B
 -(-1)^{au}\partial_j A\,\partial_i B.
$$
In the derivative trace, the ordered pair coefficient is
$(-1)^{(1+a)(b+v)}\partial_i A\,\partial_j B$.
Its polarization above thus equals the displayed two-form coefficient times $(-1)^{a+b+v+uv}$. This factor is constant at fixed total charge. For $i=j$ odd the coefficient comparison also gives a factor of two because both ordered terms contribute. For $i=j$ even both sides vanish. This proves the spanning claim.

In particular if no odd-coordinate count exceeds one and the charge is nonzero, the dimension is the number of positive entries among the five counts minus one. Each positive entry supplies one coordinate differential, and exactly one dimension is exact. If one odd count is two and the other two are at most one, the dimension is one, from the differential in the doubled direction. All other charges have dimension zero.

## Full quantum closure

Classically $Q_0(\partial_i C)=[C,\partial_i C]$ with the graded commutator. The trace kills the combined commutator. At first order the two fan spokes must hit the two different linear fields. In the [left-derivative convention](../../threshold-quantum/su2lib.py) their individual odd kernels on an undifferentiated field are
$$
 \sum_{S\subset\{1,2,3\}}(-1)^{3-|S|}\epsilon(S,S^c)
     \eta^S\theta^{S^c}
 =\prod_{i=1}^3(\eta_i-\theta_i),
$$
where $\eta$ belongs to the insertion and $\theta$ is the common fan coordinate. Here $\epsilon$ sorts the two subsets in succession. One can temporarily restore the bare ghost since every input derivative kills it. Each left derivative lowers the degree in the three differences by at most one. Thus the pair of kernels is in degree at least four in three odd differences and vanishes before any even displacement moments or colour sums. Every higher fan requires at least three spokes. The centering subtraction is a product of single traces on which every positive fan has a central spoke and the classical variation vanishes by cyclicity. This proves closure at all orders.
