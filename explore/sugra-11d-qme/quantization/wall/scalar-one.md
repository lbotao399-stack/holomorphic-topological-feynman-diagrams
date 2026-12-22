# One vector slot on the first descendants of $(8,4,4)$

Take integrated positive scalar and vector jets, divided by total derivatives as in wall/isotropy.md. At vector degree $j$ use $35+j$ derivatives. The differential $d_X$ is the Chevalley–Eilenberg differential of divergence-free vectors acting on the scalar slots by transport. At seventeen labelled scalar slots its degree-one cohomology vanishes in the kinematic transposes of the nine colour types in the first column below.

| Colour | After removing a corner | Remaining scalar slots $m$ in the frame | Horizontal shape $\sigma$ |
|---|---|---:|---|
| $(9,5,3)$ | $(9,4,3)$ | 5 | $(5,4,4,4)$ |
| $(9,4,3,1)$ | $(8,4,3,1)$ | 4 | $(5,4,4,3)$ |
| $(8,5,4)$ | $(8,4,4)$ | 4 | $(4,4,4,4)$ |
| $(8,5,3,1)$ | $(8,4,3,1)$ | 4 | $(5,4,4,3)$ |
| $(8,4,4,1)$ | $(7,4,4,1)$ | 3 | $(4,4,4,3)$ |
| $(8,4,3,1,1)$ | $(7,4,3,1,1)$ | 3 | $(5,4,4,2)$ |
| $(7,5,5)$ | $(7,5,4)$ | 4 | $(4,4,4,4)$ |
| $(7,5,4,1)$ | $(7,4,4,1)$ | 3 | $(4,4,4,3)$ |
| $(7,4,4,1,1)$ | $(7,4,4,1)$ | 3 | $(4,4,4,3)$ |

## Reduction to the stabilizer

Restrict a hypothetical nonzero irreducible cohomology copy to permutations of the first sixteen scalar slots. Use the branching summand in the second column. One may allow the last scalar unrestricted derivatives. Indeed the possible kernel comes from degree-zero integrated cohomology at the sixteen-letter type selected, by the scalar exact sequence and the positive translation bound. Every second-column type fails the quadratic shear test of wall/straighten.md. Indeed remove one box from the first row of the selected colour shape when passing to the point scalar test. This leaves at most four slots beyond the first four functions and a horizontal shape with at least two full columns. The two-column test precludes a harmonic tensor there.

Integrate by parts off the unrestricted scalar. This leaves point cochains for the fields fixing the origin. In the transpose of the second-column shape take a highest polynomial on scalar functions, writing $a$ for the first four row lengths. Polarize the remaining $m=16-|a|$ slots. On the open where the four gradients are independent use those functions as coordinates $x_1,\ldots,x_4$ and complete by a coordinate $z$ to a unit-volume frame. The excluded rank locus has codimension two. Support cohomology there starts in degree two, since the cochain terms are free over the four sets of gradient coordinates. Degree-one polynomial cohomology therefore injects into open-set hypercohomology.

The moving-frame comparison is the one of wall/isotropy.md with scalar coordinates in place of a closed two-form. For explicit details, on a gradient chart add a linear fifth coordinate with unit determinant. At every higher order straighten the four functions and correct the remaining Jacobian by integrating in the fifth coordinate from $z=0$. These algebraic formal operations give a local section of the determinant-one formal coordinate group acting transitively on the four functions. In the resulting frame the infinitesimal action complex is the base de Rham complex times the cochain complex of its stabilizer with the other scalar functions as coefficients. Indeed decomposing a vector by differentiating this local section leaves the vector in the stabilizer, and the chain rule gives the differential on the remaining scalar jets. Equivalently the first four components of a homogeneous vector fixing the origin are arbitrary, with the divergence corrected by integrating its negative in $z$. These four components pair with the corresponding base scalar jets. At fixed weight only finitely many positive-order jet coordinates enter, so this comparison also holds on intersections. Changes of section lie in the additive shear group
$$
 (x,z)\longmapsto(x,z+\psi(x)),\qquad \psi(0)=0 .
$$
Their action on stabilizer cohomology is trivial by the insertion homotopy. Thus the degree-one comparison uses stabilizer cohomology and degree-one base de Rham cohomology. The latter vanishes. The higher scalar jets are affine fibers, and the space of four independent gradients is $\mathrm{SL}_5$ modulo a vector subgroup, with zero first de Rham cohomology by the affine fibration and simple connectivity of $\mathrm{SU}_5$. These arguments apply equivariantly for the first four function labels.

Let $u_i$ be the four horizontal momenta in residual scalar slot $i$ and $v_i$ its vertical momentum. The shear corresponding to a monomial $x^\alpha$ acts by
$$
 L_\alpha=\sum_{i=1}^m v_i\partial_{u_i}^{\alpha},\qquad |\alpha|\ge1 .
$$
One can allow constant as well as positive scalar slots, since these split for fields fixing the point. At stabilizer degree $j$, vertical scalar homogeneity is $7+j$ and the combined horizontal shape of the momentum and ghost indices must be
$$
 \sigma=(7-a_4,7-a_3,7-a_2,7-a_1).
$$
Indeed under $(x,z)\mapsto(Cx,(\det C)^{-1}z)$ use inverse pullback on the residual arguments. A vertical scalar derivative contributes $\det C$ and a shear ghost contributes $(\det C)^{-1}$. Horizontal indices are dualized. Comparison under scalar $C$ and the total derivative count fixes the determinant exponent to seven. Comparison under arbitrary $C$ gives the stated complement.

## Linear shear reduction

Filter by the number of nonlinear shears and compute linear shear cohomology first. Let $\eta_a$ denote the linear shear generators, and $\iota_a$ the exterior contractions. For $1\le a,b\le5$ put $E_{ab}=\sum_i p_{ia}\partial_{p_{ib}}$ on the momentum array $p_i=(u_i,v_i)$. In the factorial monomial pairing the linear differential and its adjoint have anticommutator
$$
 \left\{\sum_{a=1}^4\eta_a E_{5a},\sum_{b=1}^4\iota_b E_{b5}\right\}
 =\sum_{a=1}^4 E_{a5}E_{5a}
  +\sum_{a,b=1}^4\eta_a\iota_b(\delta_{ab}E_{55}-E_{ba}).
$$
At degree one with one linear ghost the last coupling $\sum\eta_a\iota_b E_{ba}$ has eigenvalue the content of the box added to the horizontal momentum shape. This follows by writing $E_{ba}$ as the sum of matrix units on its tensor factors. The coupling sums the transpositions with the last factor, which is the difference of the two central transposition sums. The eigenvalue is at most $\sigma_1-1$, whereas $E_{55}=8$. The first term is positive semidefinite. Thus the degree-one cohomology is represented by nonlinear shears on the linear-shear invariants. The linear and nonlinear shear operators commute.

Work first over the fraction field of the $v_i$. The invariant horizontal momenta have slot space
$$
 E=\{c:\ \sum_i v_i c_i=0\},\quad \dim E=m-1,
 \qquad (c,d)=\sum_i v_i c_i d_i .
$$
The last form is the quadratic shear and is generically nondegenerate. Over an extension make it the identity. A shear ghost of degree $k$ is a single symmetric $k$-row. Its residual momentum shapes are obtained by removing a horizontal strip of $k$ boxes from $\sigma$.

For $m=3$ the remaining shape has height at least three, impossible on $E$. For $m=4$ a quadratic ghost leaves height four, so it cannot occur. Closure against a quadratic shear then forces every other coefficient to be traceless in its momentum positions. All remaining shapes have at least three rows each of length at least three by interlacing. The first two columns exceed dimension three, precluding such harmonic tensors by the contraction argument of wall/straighten.md. In these cases the nonlinear degree-one coefficient vanishes identically, so no rational primitive is needed.

## The five-slot case

Here $\sigma=(5,4,4,4)$ and $\dim E=4$. Write $U$ for the four-by-four matrix of horizontal momenta after choosing an orthonormal slot basis. Test the quadratic shear with horizontal direction $a$ twice. A cochain in this type has the covariant form
$$
 P(U,a)=\det(U)^4 U C(U^{-1}a,U^{-1}a)
$$
where $C$ is a vector-valued symmetric bilinear map on the four slot coordinates. This follows by sending $U$ to the identity by the horizontal group on its invertible locus. The displayed expression is polynomial. In degree zero the covariant has the same form with a constant vector in place of $C$.

Write $\Delta_b$ for the sum over columns of the second derivative in the direction $b$ in that column. The cocycle equation on two quadratic shears is $\Delta_bP(U,a)=\Delta_aP(U,b)$. At $U=I$ the left side divided by two is
$$
 6(b,b)C(a,a)-6(a,b)C(a,b)+(a,a)C(b,b)
 +b\left(4(b,C(a,a))-2(a,C(a,b))\right).
$$
Indeed the column perturbation $U=I+t b e_i^{\mathsf T}$ has determinant $1+t b_i$ and sends $U^{-1}a$ to $a-t b a_i/(1+t b_i)$. Subtract the equation with $a,b$ exchanged. On unit vectors it gives $C(a,a)-C(b,b)\in\mathrm{span}(a,b)$.

For each coordinate $i$, the $i$th component of $C(a,a)$ is therefore constant on unit vectors with $a_i=0$. Hence
$$
 C_i(a,a)=c_i\,(a,a)+a_i\ell_i(a)
$$
for linear forms $\ell_i$. Apply the same assertion to coordinates $e_i+e_j$ and $e_i-e_j$, using a unit vector with both entries zero to fix the constants. The difference $\ell_i-\ell_j$ vanishes on both hyperplanes $a_i+a_j=0$ and $a_i-a_j=0$, and is zero. Call the common form $\ell$. Substitution on orthogonal unit vectors gives $6\ell(b)=4(c,b)$. Consequently
$$
 P(U,b)=\tfrac1{12}\Delta_b\big(\det(U)^4 U c\big).
$$
The identity holds at $U=I$ by the same expansion and everywhere by covariance. Subtract the full nonlinear shear boundary of this primitive. Closure against the quadratic operator forces all residual components harmonic. Pieri leaves three rows of length at least four, contradicting the two-column bound in dimension four.

## Polynomiality

The degree-zero primitive over the generic field is unique by this same two-column criterion for the full shape. It therefore descends to the rational function field. View its coefficients in the original horizontal momenta as rational functions of $v$. At any irreducible divisor the vector $v$ is generically nonzero. The restricted form on $E$ has rank at least three. For a generic single zero $v_i$ the radical is one-dimensional, and with all entries nonzero it can drop rank only when $\sum_i v_i=0$, again by one. A leading pole would be an invariant of the linear and quadratic shears. Separating the possible radical leaves shapes obtained from $(5,4,4,4)$ by at most one horizontal strip. They have three rows of length at least four and are harmonic on a space of dimension at most four, which is impossible. Thus there are no poles. Homogeneity of the primitive follows by uniqueness. Projecting back to positive scalars and to the required label symmetry is exact. This proves the integrated assertion.
