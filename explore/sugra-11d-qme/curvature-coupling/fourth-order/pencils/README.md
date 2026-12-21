# The first form jet in relative degree seventeen

For the [fourth-order obstruction](../README.md), work at unit coupling in $E(5|10)$ relative to its linear fields $\mathfrak{sl}_5$. Use the [all-negative Laurent model](../../third-order/uniqueness/weight25/) of the principal-weight twenty-five calculation, including its shift by ten. Write $A=F_1$ for the linear Taylor term of the closed two-form. A linear pencil is the map $v\mapsto A(v)$ from a point $v$ of the coordinate vector space to its two-form value.

**In degree seventeen, each first-page group is an image of cohomology supported on pencils with a common factor and transverse rank at most two.** The closed subset of the forty-dimensional first-jet space is
$$
 Z_2=\left\{A=dz\wedge dR\mathrel{\big|}
    R\text{ quadratic},\quad
    \operatorname{rank}(R|_{z=0})\le2,\quad z\text{ a nonzero linear coordinate}\right\}.
$$
In particular the relative obstruction group at this degree is a subquotient of a direct sum of such supported groups. The proof first reduces to the degenerate common-factor locus $Z$, defined by rank at most three. The [nonlinear rank-three calculation](RANK3.md) removes the next stratum. Neither step determines the cohomology on $Z_2$ or the class of the physical residual there.

On the open orbit in $Z_2$ where the transverse rank is two and the map rank three, [linear homology and the shears](TWO-MIXED.md) give a bound of $71\,941$. Including the [positive brackets](BRACKETS.md) reduces it to $1\,935+1\,953+246+15=4\,149$. The [nonlinear slice](SLICE.md) gives $247$ and [translation transport](TRANSPORT.md) gives $68+0+1+0+0=69$. The [higher Koszul differential](TRANSFER.md) leaves exactly one class at $h=2$ on this orbit. At $h=0$, [the adjacent degrees](ADJACENT.md) give lower bounds of 39 with support there and 24 on the open of map rank at least three. On adjoining [the unmixed rank-two orbit](CROSSING.md) at $h=0$, the restriction image has dimension at most 26 and its cokernel has dimension at least 13. These bounds do not determine the image of the physical residual or extension to the whole pencil space.

## The filtration

Let $b$ be the excess over ten in the denominator degree of the constant form $f$, $s$ the translation count and $j=5-s$. Use the increasing filtration by $b+j$. In the differential, multiplication by $f$ lowers $b$ by one, differentiating a Laurent coefficient raises $b$ by one, and adding a translation lowers $j$ by one. The term replacing a translation by two constant forms lowers $b+j$ by one. The preserving differential consists of the ordinary positive-jet differential $Q_+$ and transport of the constant form by a translation. In the conventions of the [relative complex](../STRONG.md#the-two-filtrations) the second term is $-\tau^i A_i\partial_f$ with $\tau^i$ the translation letters and $A_i$ the corresponding two-form coefficient of $A$. Both terms are linear over the polynomial ring of $A$, since $Q_+A=0$.

Pairing the Laurent coefficients with polynomials and using the five-translation exterior line identifies the coefficient space with
$$
 \operatorname{Sym}^b((\Lambda^2 W)^\vee)\otimes\Lambda^j W,
$$
where $W$ is the space of coordinate covectors. The transport term is the Koszul differential on these factors for the map $v\mapsto A(v)$. Explicitly, differentiation of each inverse coordinate is minus multiplication by the corresponding dual letter under the differential pairing. Wedge by a translation letter contracts its exterior dual. At a pencil of constant rank, the two surviving factors are the symmetric powers of the dual of the cokernel and the exterior powers of the dual of the kernel.

For $m$ positive letters of cost $c$, ordinary degree $d$ gives
$$
 c=25-b-2j,\qquad m=d-5+b+j,\qquad c-m=30-d-2b-3j.
$$
Thus the filtration is finite. Use auxiliary cohomological degree $d-w$ at principal weight $w$, then take weight $25$ and special-linear invariants. The variables of $A$ have auxiliary degree zero. Each fixed $b+j$ complex is finite free in each auxiliary degree and bounded above. Indeed the excess $c-m$ gives cost $i-1$ to a letter of positive principal cost $i$, so only the $A$ letters have zero excess. The same bound applies on localizations if signed degrees are allowed for $A$. In a sheaf cohomology degree $a$ the excess is $30-d-2b-3j+a$.

The component of $Q_+$ on the quadratic vectors $X_2$ is $(A\wedge A)^\sharp/2$, where the volume identifies four-forms with vectors. Thus the cohomology sheaves are supported on the integrable pencils $A\wedge A=0$. Every image is a linear space of decomposable forms. For two independent values choose coordinates so they are $e^1\wedge e^2,e^1\wedge e^3$. The plane of every further value must meet both of their planes. Either all the planes contain $e^1$, or one is contained in the span of $e^1,e^2,e^3$ and misses $e^1$. In the latter case all planes are contained in that three-space. Images of dimension at most one have a common factor as well.

In the common-factor case closedness gives $A=dz\wedge dR$. For fixed $dz$, the quadratic is unique modulo $z^2$. The incidence imposing degeneracy of its restriction to $z=0$ projects from a projective space of lines, so both $Z$ and $Z_2$ are closed. In the three-space case closedness removes all dependence on the two other coordinates. With $x=(x^1,x^2,x^3)$ and $\nu=dx^1\wedge dx^2\wedge dx^3$, we obtain $A=\iota_D\nu$, $D=(Mx)^i\partial_{x^i}$, $\operatorname{tr}M=0$. If $M$ is singular, the image has dimension at most two and the pencil lies in $Z_2$ since its common factor and quadratic use at most three coordinates. Otherwise the image determines the three-space and has no common factor. This leaves exactly the two disjoint open pieces considered below.

## The local calculation

At either open piece the quadratic equations have independent differentials in all normal directions, as checked below. Choose that many quadratic vector letters locally and divide by them and their differentials. This is a quasi-isomorphism. Filter by auxiliary degree plus the number of positive jets other than $A$. Only replacement of a quadratic vector by its equation preserves this count. The first differential is therefore the Koszul differential on the equations. The independent ones are a regular sequence cutting out the smooth piece locally. After eliminating them their redundant companions have zero differential at this step. The comparison is bounded in each excess since the remaining letters have positive excess.

At a fixed pencil the resulting positive-jet complex is the Chevalley–Eilenberg complex on the jets of cost at least two with linear differential $[A,-]$. In cost two use a complement to the image of $[A,F_1]$, as prescribed by the eliminated equations. The bracket of two remaining jets has cost at least four. The linear homology in costs at least two therefore agrees with the full adjoint homology there, including the quotient by $[A,F_1]$ at cost two. Filtering by remaining jet count gives this linear homology first, then its induced bracket. The coefficient Koszul term acts on separate factors.

The fiber arguments below suffice for sheaf vanishing in a prescribed representation of any reductive group fixing the base pointwise. In the chosen normal charts the reduced complex is locally free of finite rank in each excess. At a point, split off pairs with invertible differential entries over the local ring. Exactness in the required fiber degree leaves no module there after these splittings. Equivalently apply the same argument in each isotypic component, choosing the normal splitting equivariantly for that group. We use this only with reductive groups and bounded terms in the neighboring degrees.

Assign weights $t_i$ to the coordinates, allowing the volume to have weight $\sum_{\substack{1\le i\le5\\\mathrm{axes}}} t_i$. A vector has the weight of its coefficient minus that of the differentiated coordinate. A form has the weight of its coefficient and its two covectors minus half the weight of the volume. This makes both brackets homogeneous. The principal grading has $t_i=2$. A special-linear invariant of principal weight twenty-five has weight $25(t_1+t_2+t_3+t_4+t_5)/10$ under such a scaling. The all-negative Laurent line and the five-translation line together have weight zero.

## The nondegenerate common factor

Take four coordinates $x$, a fifth coordinate $z$, and $R=( (x^1)^2+\cdots+(x^4)^2 )/2$. Completing the square in the four variables removes the mixed $z$ terms. The stabilizer in $SL_5$ of $A=dz\wedge dR$ consists of
$$
 z\longmapsto a z,\qquad x\longmapsto Bx,\qquad
 B^{\mathsf T}B=a^{-1}I,\qquad a\det B=1.
$$
Its identity component is $SO_4$, and $a^2=1$. The orbit has dimension eighteen and is the entire nondegenerate piece. Indeed the general linear orbit has scalar normalizations available from the stabilizer with arbitrary determinant before imposing the special-linear condition.

For the tangent space write a linear form perturbation as $dz\wedge\eta+\chi$ with $\chi$ horizontal. Then $d_xR\wedge\chi=0$ gives $\chi=d_xR\wedge\beta$ for four constant components of $\beta$, by the Koszul complex of the four $x$ coordinates. Closedness now says $d_x\eta=0$, giving ten symmetric components and four coefficients multiplying $z$. This is $4+10+4=18$, so there are twenty-two independent equations.

We use the following consequence of the same Koszul complex. If $\gamma$ is a horizontal form of degree two or three, $d_x\gamma=d_xR\wedge\gamma=0$, then
$$
 \gamma=d_xR\wedge d_x\lambda.
$$
Write $\gamma=d_xR\wedge\beta$. Then $d_x\beta$ obeys both conditions and has polynomial degree two lower. Induction gives $d_x\beta=d_xR\wedge d_x\mu$. The closed form $\beta+\mu\,d_xR$ is exact by polynomial Euler contraction. This works in each $z$ coefficient.

Write a vector as $a\partial_z+Y$, with $Y$ horizontal. Preservation of $A$ gives
$$
 a=a(z,R),\qquad \partial_R(YR)=-\partial_z a,
 \qquad \operatorname{div}_xY=-\partial_z a.
$$
The first equality follows from $d_xa\wedge d_xR=0$, equivalently annihilation by all rotations. In the other two equalities average $Y$ over the compact rotations. The result has the form $u(z,R)x$. The two expressions on the left become $2u+2R\partial_Ru$ and $4u+2R\partial_Ru$. Thus $u=0$, $YR=0$ and $\partial_z a=0$. The contraction of the horizontal volume by the remaining $Y$ is closed and killed by $d_xR\wedge$. The preceding calculation makes it the image of a closed two-form under $[A,-]$.

For an odd cycle the same calculation on its horizontal part gives $d_xa\wedge d_xR$. Remove this by a vector with $z$-component $a$, choosing a horizontal component of divergence $-\partial_z a$. What remains is $dz\wedge d_xH$. Modulo its radial part, $H$ is a sum of rotation derivatives $(x^i\partial_{x^j}-x^j\partial_{x^i})h$, each equal to $YR$ for a divergence-free $Y$. For the radial part choose
$$
 Y=-\tfrac12(\partial_R H)x,\qquad
 \partial_z a=2\partial_R H+R\partial_R^2 H.
$$
Then $YR+\int_0^R\partial_z a(z,t)\,dt=H(z,R)-H(z,0)$, as required by $d\iota_{a\partial_z+Y} A$. Thus the remaining jet homology consists of the even fields $R^k\partial_z$, $k\ge1$, with exterior cochain letters.

The orbit is affine since its stabilizer is reductive. Take weight one on $x$ and zero on $z$. This fixes $A$. The surviving coefficient factors are horizontal form duals and the $z$-translation dual, all of weight zero, with $j\le1$. The target weight ten and the excess equation give
$$
 2\sum_{\mathrm{surviving\ slots}}k=10,\qquad
 \sum_{\mathrm{surviving\ slots}}(4k-3)=30-d-2b-3j .
$$
The $k$ are distinct, so there are at most two. At $d\ge14$ the only possibilities are $\{1,4\},\{2,3\}$ with $(d,b,j)=(16,0,0),(14,1,0)$. In degree sixteen take $a=-1$, $B=\mathrm{i}\operatorname{diag}(-1,1,1,1)$. Its action on either pair has sign $(-1)^{1+1+5}=-1$. In degree fourteen there is no invariant of $SO_4$ in one horizontal two-form dual. This proves the asserted vanishing.

## The invertible traceless pencils

Take $A=\iota_D\nu$ as above with $M$ invertible and write $p,q$ for the two transverse coordinates. The three entries of $Mx$ are a regular sequence. A linear perturbation annihilated by $A\wedge$ has zero $dp\wedge dq$ coefficient. Its two mixed one-forms annihilate $D$, so each is $\iota_v A$ for a constant horizontal vector $v$ by the Koszul complex of $Mx$. Closedness fixes both transverse derivatives of the horizontal part, leaving a traceless linear field in three variables. This gives $6+8=14$ tangent dimensions, exactly the dimension of the family with a varying three-plane. There are twenty-six independent equations.

### Adjoint calculation

Let $X$ be the horizontal part of an even cycle. Its two transverse derivatives are multiples of $D$ since $\iota_{\partial_p X}A=\iota_{\partial_q X}A=0$. The same Koszul sequence makes the multiples polynomial. Subtracting $hD$ for a function $h(x,p,q)$ leaves $X=X(x)$. This subtraction is realized by the bracket with a closed form having prescribed $dp\wedge dq$ coefficient $h$, obtained by integrating in $p$. The remaining equation is
$$
 [X,D]+(\operatorname{div}_x X)D=0.
$$
Lift this $X$ by adding $-\frac12(\operatorname{div}_x X)(p\partial_p+q\partial_q)$. The lift respects the bracket by the divergence identity. A remaining vertical vector is divergence-free in $p,q$, hence Hamiltonian for $dp\wedge dq$. Every Hamiltonian vanishing at $x=0$ is a sum $\eta(D)$ with $\eta$ a horizontal one-form because $M$ is invertible. The bracket with $d\eta$ removes precisely that vertical Hamiltonian vector, up to the common orientation sign. All brackets with $A$ vanish at $x=0$, so no pure planar vector is removed. A lifted horizontal multiple of $D$ is exact as well, by the two subtractions just described.

For an odd cycle its vertical two-form component is zero. An ordinary potential for it can be made horizontal by subtracting a gradient in the two vertical variables. If the resulting potential is $\eta$, then $\partial_p(\eta(D))=\partial_q(\eta(D))=0$. Subtract a horizontal one-form depending on $x$ alone with the same evaluation on $D$. The difference annihilates $D$ and is therefore $\iota_X A$ by the same regular sequence. Extend $X$ to a divergence-free vector by a vertical correction. This proves that odd classes have representatives depending only on $x$ and involving only horizontal covectors.

The planar positive Hamiltonians thus split off as a Lie algebra factor of the adjoint homology. Indeed the lifted horizontal vectors act on a planar vector by a vertical vector vanishing at $x=0$ since their horizontal order is at least two. The odd representatives commute with planar fields and bracket to zero with each other. In particular the bracket on the horizontal factor preserves the number of odd slots in the cochain differential.

There is at most one surviving horizontal vector of order two. To see this, take the quotient by multiples of $D$ in the last displayed equation and use the semisimple part of $M$. Only its zero eigenspace in the induced action can contribute. Denote its three eigenvalues by $\lambda_i$. None is zero and their sum vanishes. A resonance $\lambda_i+\lambda_j=\lambda_l$ with distinct $i,j$ would force a zero eigenvalue. The remaining possibility $2\lambda_i=\lambda_l$ gives, up to permutation and a nonzero factor,
$$
 (\lambda_1,\lambda_2,\lambda_3)=(1,2,-3).
$$
They are distinct, so in this case the matrix is semisimple.

### Weights and shear degree

The open piece is the associated bundle for the parabolic preserving the horizontal three-space over the affine space of invertible traceless matrices. The latter means the principal open where the determinant is nonzero. Its shear radical $U$ consists of the six linear fields $x^i\partial_p,x^i\partial_q$ and acts trivially on the matrix base. For equivariant cohomology of a sheaf on this bundle, taking invariant derived sections reduces to derived parabolic invariants on the affine matrix space. Indeed pull back along the special-linear group to trivialize the bundle, take sections on the affine product and use the group cochain resolution for descent. Left special-linear invariants are exact and remove the group factor. The Levi invariants remain exact. For the vector group $U$ its cohomology uses $\Lambda^a U^*$ in degrees $0\le a\le6$, as follows also by resolving the trivial representation by polynomial differential forms on $U$ with its translation action.

Put weights two on $x$ and three on $p,q$. This fixes the whole matrix base and gives target weight thirty. Let $n$ be planar length and $r$ the sum of $l-2$ on Hamiltonians of polynomial degree $l\ge3$. Let $h$ count horizontal vector letters. The coefficient Koszul calculation leaves the two vertical translation duals and the duals of mixed or vertical two-forms. Write $k$ for the number of mixed duals among the $b$ factors. The weights of the $j$ translation duals, $k$ mixed duals and $a$ shear duals are respectively $3j,k,-a$.

The planar letters have weight $3r$ and excess $2r-n$. A horizontal vector of Taylor order $i$ has weight $2i-2$ and excess $2i-3$. A horizontal odd field of order $i$ has both weight and excess $2i-2$. Thus for horizontal excess $e$, the two equations at $d=17$ are
$$
 2r-n+e=13-2b-3j+a,\qquad
 3r+e+h+k+3j-a=30.
$$
In particular
$$
 r+n+h+k=17+2b,\qquad
 e\ge\max(h,3h-2),\qquad e-h\text{ even}.
$$
The inequality uses the order-two bound above. Since the cubic Hamiltonians span dimension four, $r\ge\max(n,2n-4)$. Substituting gives
$$
 0\le e-h\le a-4b-3j+k\le a-3(b+j).
$$
Hence $b+j\le2$ and $h\le4$. The center of the vertical $SL_2$ requires $r+a+j+k$ even. These conditions, with $r=0$ exactly at $n=0$, leave the 31 cases checked by pencils.py.

### Positive planar ranks

The following table uses exterior chains on positive planar Hamiltonians. The column headed charge is the exponent for $\operatorname{diag}(t,t^{-1})$. At $n\ge6$ use the whole indicated weight space. It detects all irreducible constituents of the required parity. At $n=5$ take its quotient by the lowering image from charge two greater, which detects just the irreducible of the indicated highest weight.

| $n$ | $r$ | Charge | Dimension | Incoming | Outgoing |
|---:|---:|---:|---:|---:|---:|
| 6 | 8 | 0 | 2 | 0 | 2 |
| 6 | 9 | 1 | 12 | 0 | 12 |
| 6 | 10 | 0 | 48 | 2 | 46 |
| 7 | 10 | 0 | 2 | 0 | 2 |
| 6 | 11 | 1 | 137 | 13 | 124 |
| 7 | 11 | 1 | 13 | 0 | 13 |
| 7 | 12 | 0 | 57 | 1 | 56 |
| 5 | 11 | 1 | 32 | 11 | 21 |
| 5 | 12 | 0 | 22 | 8 | 14 |

For letters $p^{l-i}q^i,p^{v-j}q^j$ use the coefficient $lj-vi$ and output powers $(l+v-i-j-1,i+j-1)$. In positions $s<t$ starting from zero, multiply by $(-1)^{s+t}$ and sort the resulting front letter with its exterior sign. The replay inserts the lowering columns first wherever needed and verifies their independence modulo $1009$. The remaining ranks over that field give lower bounds over the rationals, and their sums exhaust each listed dimension.

Only three cases have $n\le5$. All have $n=5$ and $b=j=k=0$. For $r=11$ the shear degree is five, and $\Lambda^5 U^*$ is a sum of vertical doublets. For $r=12$ it is six with a trivial vertical representation. These are exactly the last two tests in the table. For $r=10$ one needs $h=2,e=4$, so the horizontal letters are the unique quadratic resonance and one cubic resonance. In the eigenvalue case above the only such fields are
$$
 (x^1)^2\partial_{x^2},\qquad
 (x^2)^2x^3\partial_{x^1}.
$$
Their bracket is
$$
 2x^1x^2x^3(x^1\partial_{x^1}-x^2\partial_{x^2}).
$$
It is not a multiple of $D$. The sole exterior pair is therefore removed by the horizontal bracket. This proves vanishing on the invertible traceless piece.

## Supported first page

At each $b+j$ the complement of $Z$ has only the two open pieces above in its cohomological support. Their degree-seventeen invariant hypercohomology vanishes. The exact sequence of supports therefore gives the second surjection in
$$
 H^{17}_{Z_2}\longrightarrow H^{17}_Z\longrightarrow H^{17}_{\mathrm{affine}} .
$$
Here each group uses the preserving differential at that $b+j$, weight twenty-five and special-linear invariants. For the first arrow the next term is the group supported on $Z\setminus Z_2$ in the complement of $Z_2$. By excision the traceless three-space component can be deleted there. The [rank-three calculation](RANK3.md#ranks) shows this next term is zero, so the first arrow is also surjective. The argument uses linearity over $A$ only on the associated graded. The original differential need not be linear over $A$. Taking the finite filtration then gives the claimed subquotient bound.

## Replay

Independent calculations by Codex `bulk_four` and `tensor_transfer`, with a separate [spatial check](lift.py) of the scalar action. The mixed rank-two calculation is by `bulk_four` and its positive brackets by `tensor_transfer`. Run from this directory with Python 3 and a C++20 compiler.

```sh
python3 -IB pencils.py | cmp - pencils.log
python3 -IB rank3.py | cmp - rank3.log
python3 -IB lift.py | cmp - lift.log
python3 -IB two_mixed.py | cmp - two_mixed.log
python3 -IB mixed.py | cmp - mixed.log
```
