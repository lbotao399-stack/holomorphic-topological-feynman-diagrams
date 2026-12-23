# Which supported classes can come from polynomial jets?

Keep the [regular quadratic pencil](comparison.md) and the supported groups at $f=A=0$. Consider the restriction
$$
 H^d_{f,A}(E(5|10))_P
   \longrightarrow H^d_{f,A}(P_0(F_2)\ne0)_P .                   \tag{1}
$$
The source has polynomial higher jets before taking cohomology. The target permits denominators in $P_0$. We give a polynomial necessary condition for the image. This concerns restriction with support retained. Forgetting the support globally is a further map.

## The polynomial test

Use two scalar Taylor series $U,V$, taken modulo constants, with linear coefficients $u,v$ and quadratic coefficients $Q,R$ respectively. Denote their order-$j$ coefficients by $U_j,V_j$. Regard $Q,R$ as symmetric matrices of second derivatives. Write $r,s$ for the two dual vectors to the linear coefficients in the Laurent pairing. The following polynomial ring carries the diagonal $SL_5$ action and the area-preserving $SL_2$ action on the pair:
$$
 \mathcal D=
 \mathbb C[Q,R,r,s,(U_j,V_j)_{j\ge3}]/(Qr+Rs) .                  \tag{2}
$$
The denominator in (2) means the ideal of the five entries of the column. Take $T=2k-3\ge11$, $P=5T$, $d=T+12$. After a finite filtration, the image of (1) embeds in a sum of the following spaces:
$$
    H^l(\mathfrak{sl}_5)\otimes
        \left(\mathcal D_{q,a,(n_j)}\right)^{SL_5\times SL_2}.     \tag{3}
$$
Here $l$ counts the degree in the linear-field primitives and the subscripts are polynomial degrees in $(Q,R)$, $(r,s)$ and the successive higher pairs $(U_j,V_j)$. They satisfy
$$
 \begin{aligned}
 l&\in\{3,5,7,9,15,17,19,21\},\\
 a&=T+(3l-1)/2-\sum_{j\ge3}(j-2)n_j\ge0,\\
 q&=3T+(7-l)/2-\sum_{j\ge3}(j-1)n_j\ge0 .
 \end{aligned}                                                  \tag{4}
$$
The sums count Taylor orders. This is a test on the associated graded. For fixed $l$ take the terms of greatest $q$ first. The inclusions in (3) do not assert that a polynomial invariant in (2) lifts to an absolute supported class.

## Why the test uses polynomials

Keep the translations $\tau$ and the linear vector fields $\omega$. Map the original fields to
$$
                   X(Z)=\tau+\omega Z,\qquad F=dU\wedge dV .
$$
Use the affine Lie algebra differential and let it act on the Taylor series by minus the Lie derivative, modulo constants. These formulas commute with the full differential by the same calculation as [the affine substitution](comparison.md#a-nonlinear-map). Assign ordinary degree $1/2$ and principal weight $2j-5/2$ to each scalar coefficient of order $j$, so the two-form has its original degrees. The scalar $SL_2$ fixes the substitution.

Delete from the space of $(Q,R)$ the locus where some nontrivial pencil combination has rank at most one. Its codimension is at least nine. At a prescribed projective combination the condition has codimension $15-5=10$, and the parameter has dimension one. On the remaining open the simultaneous support pulls back exactly to $u=v=0$. Indeed $u\wedge v=0$ forces proportionality. If one is nonzero, the first form equation then requires the differential of a pencil combination to be pointwise proportional to that fixed covector. This makes the combination rank at most one. The argument concerns supports, so equality of reduced sets suffices. The pulled-back complex can therefore use the ten-coordinate Laurent row.

First omit $\omega$. The differential on this row uses just the five translations, raising translation count by one. At translation count five and below, derived sections on the open use the ordinary polynomial coefficients in the Hessians. In fact the Laurent row is free over the Hessian polynomial ring, allowing arbitrary direct sums, and its higher sheaf cohomology on this open vanishes through degree seven by the codimension bound in a polynomial ring. Its sections there extend uniquely over the deleted locus. Apply the finite Čech spectral sequence with the translation count. In the total count five, and on every possible incoming differential, only ordinary sections contribute.

For clarity the linear ghosts can be separated while making this argument on the nonaffine open. Use the [affine-space resolution](../hessian-transgression.md#an-equivariant-model-on-the-open) for a finite covariant list $p(Q,R)$ cutting out the deleted locus. Add $y$ with $py=1$ and its horizontal differential $\theta$ with
$$
               p\theta=-(D_\tau p)y,\qquad
               Dy=\theta,\qquad D\theta=0 .
$$
Here $D_\tau$ is translation on the original letters, and $D$ denotes the horizontal differential in the extended algebra. The horizontal square is zero because translations commute. Give the paired $y$ variables opposite degrees to the equations and count $\theta$ one degree higher. The full differential adds the diagonal linear Lie algebra differential, including its action on $y,\theta$. On each original chart elimination of one $y$ and its differential gives the ordinary polynomial de Rham comparison in the other $y$ variables. Filtering by translation count thus recovers the same derived sections, with horizontal degree the sum of translation count and fibre or Čech degree. The complex on the affine resolution is rational. The linear Lie algebra cohomology splits as the scalar primitive algebra times the invariant horizontal cohomology. Indeed the rational complex splits into its linear isotypic components, and the nontrivial simple components have acyclic Lie algebra complexes. This is natural for restriction to the simple-root open by retaining the auxiliary variables there, where the same fibre comparison applies. The affine model also preserves the action on the scalar pair.

For the horizontal calculation the five-variable translation sequence in (2) is regular. At a fixed nonzero pair $(r,s)$ the column $Qr+Rs$ has rank five as a linear function of $Q,R$, since a symmetric matrix can send one prescribed nonzero vector to any vector. The common zero set there is a vector bundle over the punctured ten-space. At $r=s=0$ the codimension is ten. Thus the equations have height five, their quotient is a complete intersection with one irreducible component, and it is generically smooth. Having no embedded components it is reduced, hence a domain. Adjoining the independent higher jets preserves this property.

Use the signed count $N$ of [the filtered comparison](comparison.md#filtered-comparison) on the scalar model, counting each scalar coefficient except $Q,R$ once and each ghost once. In the translation differential the part preserving $N$ takes $u,v$ to the derivatives of $Q,R$ along $\tau$. With inverse coordinates paired by differentiation this is the Koszul differential for $Qr+Rs$. All other translations increase $N$. The sequence is regular both globally and upon inverting the discriminant of the pencil, so the horizontal cohomology is concentrated in translation degree five on either affine calculation and its associated graded is (2) times the translation volume and the simple Laurent line. Both determinant characters are trivial for the two special linear groups. At fixed degree and weight the filtration is finite by the same $P-3d$ bound, since the scalar costs are $2j-4$, with the negative cost of linear coefficients reversed by support.

Consequently passage from the polynomial calculation to the one with discriminant inverted is injective on this associated graded, by the domain property. In particular this map is strict for the finite filtrations. Horizontal degrees other than five on the larger open have zero restriction to the simple-root open. At degree five the restrictions all come from the polynomial calculation just given. The larger open therefore cannot supply additional meromorphic terms.

## Why the scalar restriction detects the image

On the regular pencil, the map from the [absolute supported calculation](comparison.md) to this scalar calculation is injective on the associated graded after the linear Lie algebra differential. To verify this, use the comparison there with the same filtration by $N+d$. In the scalar model $F_0$ starts at count two and $F_1$ is linear in $u,v$ at count one. Its ten independent linear directions are exactly $K_1$. At $u=v=0$ the second form is $dQ\wedge dR$. The forty-coordinate Čech descent is therefore the same linear pairing as in the comparison. At the remaining steps the map on the base is pullback from $\mathcal R$ to the space of ordered generating pairs, which is surjective onto $\mathcal R$. The first-order coefficient space is unchanged after that pullback, including its quotient by translations. At order $j\ge3$ the map
$$
               (U_j,V_j)\longmapsto dU_j\wedge dR+dQ\wedge dV_j
                               \pmod{\mathcal L_{V_{j-1}}H}
$$
is surjective onto $S_j$ by [division](adjoint.md#division-and-potentials). In this formula the subscript on the Lie derivative denotes the space of divergence-free vector tests, distinct from the scalar coefficient $V_j$. Taking functions is injective. The ten linear scalar variables have full rank on the regular pencil, so the five translation equations on their Laurent dual are precisely the dual of the translation quotient just used.

These injections persist on taking linear invariants and tensoring with the primitive algebra. No later differential in the scalar comparison can modify this page. The translation volume annihilates the other translation terms, and representatives of arbitrary invariant quotient coefficients can be chosen invariant by reductivity. The original comparison has the same property on its model. In making the map on the regular chart, $P_0(F_2)$ is invertible after completion in the ten supported linear variables, because its restriction at zero is the nonzero discriminant power. The Laurent row and the induced map from the polynomial source are unchanged by this completion. In particular the two ways of pulling (1) to the scalar open agree.

Finally the scalar degrees on the translation volume and Laurent row are
$$
 \begin{aligned}
 d&=10+l+\tfrac12\Big(q-a+\sum_{j\ge3} n_j\Big),\\
 P&=-5+\tfrac12\Big(a+3q+\sum_{j\ge3}(4j-5)n_j\Big).
 \end{aligned}
$$
Solving gives (4) and $N=2T-l-1-q$. Only odd primitive degrees can occur by the parity in the absolute comparison. This proves (3).

## Restrictions on the individual Taylor orders

Set $L=T+(3-l)/2$, $n=\sum_{j\ge3}n_j$. Every nonzero leading component in (3) satisfies
$$
 \begin{aligned}
 &q\ge5,\qquad
    \sum_{j\ge3}\max(0,j-L)n_j\le a,\\
 &2(j-L)\le a+q+n\quad\text{whenever } n_j>0,\\
 &a+\sum_{j\ge3,\ j\ \mathrm{odd}} n_j\ge5
                                      \quad\text{if }L\text{ is odd}.
 \end{aligned}                                                  \tag{5}
$$

First lift a polynomial invariant through (2) by reductivity. It has $2q+\sum j n_j$ covariant scalar indices and $a$ contravariant vector indices. The difference is $5L$. By the first fundamental theorem for the special linear group it is a sum of contractions and $L$ determinants of covariant indices. Pairs of opposite determinants reduce to contractions. Each symmetric tensor supplies at most one index to a given determinant. This gives the first line apart from the lower bound on $q$. For a fixed order-$j$ slot at least $j-L$ vector contractions occur there. Those vector doublets for the scalar $SL_2$ are symmetric because the spatial tensor is symmetric in these positions. A symmetric power of $b$ doublets requires at least $b$ further doublets to produce an invariant. There are $a+q+n$ doublets altogether, proving the second line. These bounds can be applied to the contraction expressions before passing to the quotient by $Qr+Rs$.

For the last condition, on the diagonal quadratic pair consider independent sign changes of the axes. Write $W$ for the sum of their five coordinate characters and $\delta$ for their product. The sign character of $S_j$ is $3m$ copies of the trivial character at $j=2m$, and $m+1$ copies of $W$ at $j=2m+1$. Indeed put $B(t)=\sum_{j\ge0}t^j\operatorname{Sym}^j W$. The vector and closed-form series are $(W-t)B(t)$ and $((tW-1)B(t)+1)/t^2$, respectively. The series for the form kernel is
$$
 K(t)=2(B(t)-1)-\sum_{m\ge1}(m+2)t^{2m}.
$$
By the exactness on vectors, the series for $S_j$ is
$$
 K(t)-t(W-t)B(t)
       +t^3\delta\big(((tW-1)B(t)+1)/t^2-K(t)\big)
        =\frac{3t^2+tW}{(1-t^2)^2}.
$$
The factor $\delta$ is the volume character in the sharp map. The last equality follows by evaluating on sign matrices with $b$ negative entries, where $W=5-2b$, $\delta=(-1)^b$ and $B(t)=(1-t)^{b-5}(1+t)^{-b}$. Thus each odd higher slot can carry just one axis sign. The polynomial in (2) transforms by $\delta^L$ on these matrices. When $L$ is odd it must supply all five axis signs from the $a$ vector positions and the odd higher slots, giving (5).

### Excluding four or fewer Hessians

If $n=0$, (4) gives $q\ge5$. Otherwise polarize the higher slots, choose one of order $j\ge3$ and use its tensor coefficients $T_U,T_V$ for the two scalar colours. They annihilate
$$
        (\partial_Y Q,\partial_Y R)
       \quad\text{for every divergence-free homogeneous }Y
                                    \text{ of order }j-1.       \tag{6}
$$
In fact the map to $S_j$ used above kills this pair by the Lie derivative formula. The identity extends from the regular pencil to (2) because (2) is a domain. For fixed generic independent $r,s$, the pairs
$$
       M(z)=\big(z(s)\,z\otimes z,\;-z(r)\,z\otimes z\big),
                    \qquad z\text{ a covector},
$$
span the Hessian solutions of $Qr+Rs=0$. A linear functional on the two matrices annihilating all $M(z)$ gives quadrics $A(z),B(z)$ with $z(s)A(z)=z(r)B(z)$. Relatively prime linear factors force $A(z)=z(r)C(z)$ and $B(z)=z(s)C(z)$ for a common linear form $C$. These are exactly the five equations defining the solution space.

Polarize the Hessian dependence in the $q$ directions $M(z_1),\ldots,M(z_q)$. Write $T_U,T_V$ now for these polarized symmetric $j$-tensors, keeping the other inputs fixed. Take a nonzero vector $w$ annihilated by all $z_i$ and a covector $p$ with $p(w)=0$. In (6) use the divergence-free field $Y(Z)=w\,p(Z)^{j-1}$ and polarize the equation in the $q$ directions and one more $M(z)$. All choices putting an original $M(z_i)$ into the varied slot vanish. Cancelling the factor $z(w)$ in the remaining polynomial gives
$$
              z(s) T_U(z,p^{j-1})=z(r) T_V(z,p^{j-1})
                              \quad\text{for all }z .          \tag{7}
$$
For $q\le3$ one can choose such $w$ for every $p$. For $q=4$ and generic $z_i$, the allowed $p$ form the hyperplane annihilating the common kernel line.

On either allowed space of $p$, the two linear functions of $z$ in (7) must be $z(r)c(p)$ and $z(s)c(p)$ with the same polynomial $c$. Symmetry of the tensors then forces both to vanish. Indeed the gradient in $p$ of $T_U(p^j)$ is $j c(p)r$, and the other gradient is $j c(p)s$. On the allowed space the two linear functions $p(r),p(s)$ are independent for generic data. Restricting the gradients tangentially shows that $c$ depends only on $p(r)$ and only on $p(s)$. Its homogeneity of degree $j-1>0$ makes it zero. This proves vanishing for $q\le3$.

For $q=4$ the value and full gradient vanish on the allowed hyperplane. Therefore each polynomial $T_U(p^j),T_V(p^j)$ is divisible by $\det(z_1,z_2,z_3,z_4,p)^2$. Apply this to every higher slot with its own $p$. The divisibilities hold polynomially in all the covectors since each determinant is primitive and irreducible. The factors from distinct higher slots are relatively prime, whereas the total degree in any one $z_i$ is three. Hence $n\le1$ if $q=4$. If $n=1$ there are exactly five scalar tensors to supply every determinant, so $L\le2$ because four tensors are quadratic. With $T\ge11$ this forces $T=11,l=21,L=2$. Equations (4) give $j=23,a=21$. These violate $2(j-L)\le a+q+n$. This proves the remaining lower bound.

## Seventh order

The [integer replay](image.py) counts multisets of the higher orders $j$ at $T=11$. Starting with just $a\ge0$, the last column imposes all the stated restrictions. These are counts of degree patterns, not dimensions of obstruction spaces. They do not impose the full tensor equations or identify any extension as a physical obstruction.

| $l$ | $a\ge0$ | All of (4) and (5) |
|---:|---:|---:|
| 3 | 684 | 476 |
| 5 | 1597 | 1380 |
| 7 | 3506 | 1867 |
| 9 | 7338 | 2238 |
| 15 | 53963 | 1501 |
| 17 | 99133 | 1222 |
| 19 | 177970 | 987 |
| 21 | 313065 | 785 |

Run `python3 -IB image.py | cmp - image.log` here.
