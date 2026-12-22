# At most one differentiated current in the doubleton equation

Take the point coefficient of the [second transport equation](secondary.md#the-sourced-coefficient) at determinant nine. Test its spatial three-form by an exterior two-form $U$ at the origin. Write $D$ for the free closed two-form current and $D_0$ for its value there. On the subcomplex in which at most one of the six copies of $D$ has positive additional Taylor order,
$$
                         H^5(d_X)=0 .
$$
Thus an error supported on these terms after a comparison with free currents has a point primitive. No upper bound on the Taylor order of the distinguished current is imposed beyond the original spatial weight.

## The kernel of polarization

Write $E$ for the space of first derivatives, $V=\Lambda^2 E$ and $M$ for the full two-form jet module. The map multiplying $\operatorname{Sym}^5 V\otimes M$ into $\operatorname{Sym}^6 M$ has the prescribed image. Its kernel is
$$
           \ker(\operatorname{Sym}^5 V\otimes V\to\operatorname{Sym}^6 V)
                 =S_{(5,1)} V .
$$
Indeed any term of positive Taylor order in the last factor has a unique such factor. This is an exact sequence of transport modules since the constant-slot subspace is stable. Tensor throughout with the mark $V$. It therefore suffices to prove the following two point vanishings, where $h$ is vector degree and $s$ the number of full currents. Each tensor is acted on only by the linear fields.

| $h$ | $s$ | Linear tensor |
|---:|---:|---|
| 5 | 1 | $\operatorname{Sym}^5 V\otimes V$ |
| 6 | 0 | $S_{(5,1)} V\otimes V$ |

For each shape $w$ of this tensor set $\lambda=(9-w_5,\ldots,9-w_1)$ and $n=\lambda_5$. The first case has $w_1\le6$, $|w|=12$. The second has $w_1\le7$, $|w|=14$, $w_1+w_2\le13$. Indeed on a plane $V$ is one-dimensional, killing $S_{(5,1)}V$. In both cases
$$
 n\ge2+s,\qquad \lambda_4+\lambda_5\ge5+s,\qquad
 \lambda_3+\lambda_4+\lambda_5\ge13+2s .
$$
Use the [relative complex](../seven-transport/#relative-representatives-and-the-contraction-equations). A linear cohomology factor of degree at least three leaves at most three ordinary momentum strips and $s$ potential covectors, excluded by these bounds. The first two linear degrees vanish. For an invariant relative cocycle write the auxiliary tensor in the vector convention $\lambda-(n^5)$ and use the exponent $n$. Realize the auxiliary tensor by the exterior powers of its columns, followed by the Young projection. Use $p\wedge\varepsilon$ for a current, with potential covector $\varepsilon$ modulo its momentum $p$. The four-quadratic restriction vanishes since $8+s<13+2s$.

## Three quadratics and three ordinary momenta

Take the remaining momenta to be the first three rows of the coordinate frame. Call the first three directions horizontal and the other two vertical. At least $\lambda_4-n$ upper vertical auxiliary labels are required by the columns of height four. Thus a triple can occur only for $\lambda_4+\lambda_5\le6+s$. There are at least three auxiliary columns of height exactly three. Indeed $\lambda_3\ge7$ in the first case and $\lambda_3\ge7$ in the second whenever a triple occurs, while $\lambda_4\le4$.

Use coordinates $z^i$ and basis vectors $(e_i)^a$ with abstract vector index $a$. The charge of a field is its number of lower minus upper vertical labels. Write $Y$ for the nine quadratics $z^\alpha z^\beta (e_i)^a$ of charge two, $4\le\alpha\le\beta\le5$, $1\le i\le3$. They commute. Write $R$ for the space of charge-one quadratics. It has dimension $18+6-2=22$, since the horizontal-output fields have one horizontal and one vertical input, the vertical-output fields two vertical inputs, and divergence gives two equations. In the divergence-free monomial basis only the following triples can occur.

* Three fields of $Y$ have at most one surplus label. With a surplus one can have one further upper vertical label, or a horizontal rather than vertical potential.
* Two fields of $Y$ and one of $R$ require all potential labels vertical and precisely the minimum number of vertical upper labels, all in the height-four columns.

To kill a coefficient on three fields of $Y$, use the compatibility equation on four commuting fields. First take all ordinary vector polarizations horizontal and the potential, if present, vertical. Insert an unused $X^a=z^\alpha z^\beta (e_i)^a$ from $Y$. In each of two horizontal auxiliary triples initially containing $(e_1)^a,(e_2)^a,(e_3)^a$ replace $(e_i)^a$ by $(e_\alpha)^a,(e_\beta)^a$ respectively. If there is a surplus vertical label in an auxiliary column, choose $i$ among the horizontal labels in that column. There are at least two choices, hence at least six possible fields before excluding the three inserted ones. In a height-four column with only one vertical label every horizontal label is already present.

Use the [frame differentiation formula](../eleven-six/#a-quadratic-with-triangular-action) on the three ordinary momenta with two completing rows. Under a row shear by a vertical covector an upper vertical label can be replaced by the row label. The inserted fields and the vertical potential are unchanged by the shear. A nonzero Hessian must restore both changed triples. For row $i$ no vertical label in another auxiliary column can be restored without repeating $(e_i)^a$. For a different row neither changed triple can be restored, and there is at most one replaceable label elsewhere. Thus only $X$ acts, with nonzero coefficient one or two up to sign. There are no ordinary polarization corrections. This proves vanishing on these triples.

For a surplus vertical label in an ordinary vector, a change to that label or a vector correction leaves the preceding case. With a horizontal potential, a potential correction replaces it by a vertical one, again giving the preceding case. All other terms use the same two changed triples. This finishes the restriction on three fields of $Y$.

## The charge-one field

Let $Z$ be the twelve-dimensional space of pure vertical cubics with horizontal output, and write $\Psi_j$ for the alternating bracket on $j$ quadratic arguments. At one charge-one field we use its restriction
$$
          R\otimes\Lambda^{j-1}Y\longrightarrow Z\otimes\Lambda^{j-2}Y .
$$
Use the same two changed triples on a relation in $\ker\Psi_4$. The action of the charge-one field on the three $Y$ fields is zero by the preceding result, which holds identically in the ordinary arguments. When a $Y$ acts, a vertical row shear can change an $R$ field only to a $Y$ field. Such terms vanish as well. Thus the test isolates contraction of the relation by the coordinate dual to $X$, for each $X$ in $Y$. Ordinary polarizations are horizontal and the potential is vertical. All these contractions lie in $\ker\Psi_3$ since the $Y$ fields commute.

The [integer test](triple.py) verifies the relations before taking ranks. The image rank of $\Psi_3$ is at least 108, and the span of these contractions has rank at least 684 at each of the two primes. Since
$$
             22\binom92=792=108+684 ,
$$
the triple restriction factors through $\Psi_3$.

The factoring tensor extends to a primitive on one cubic, one quadratic and three ordinary rows. Indeed on the distinguished fields only $Z\otimes Y$ can occur by charge, with the same minimal vertical labels on the other arguments. The bracket is onto this space, so its unique factor respects the symmetry in the completing rows, the ordinary permutations and the gradient equation. A shear of a completing row by an ordinary one lowers the available charge or increases the number of vertical upper slots. There is no source for a shear equation at the maximal charge, since the required height-four columns already have the minimal vertical count. This makes the extension independent of both completing rows. It is polynomial by the [normality argument](../pure-nine/#four-independent-momenta) since dependence of three momentum rows has codimension three. Freezing an ordinary vector of order $b$ leaves two momentum strips, hence $b+5+s\ge13+2s$. Thus ordinary vector orders exceed three. Alternating the cubic and quadratic placements gives a relative primitive, whose differential on three quadratics is precisely the required bracket term up to the chosen sign. Subtract to remove the triple restriction.

## Two quadratics and four ordinary momenta

For the double restriction $H(X,Y)$ we solve
$$
             H(X,Y)=\mathcal L_X F(Y)-\mathcal L_Y F(X)+G([X,Y]).
$$
Use the [one-active-row proof](../pure-nine/#four-insertions) with an ordinary vector in row four and the completing direction five. First take the lowest remaining momentum order $m$ on row four, then the highest spectator weight in the plane of directions four and five. The ordinary potential in another row has only its linear action in this leading calculation. It lowers the spectator weight bound by at most one. Thus the spectator representations on the plane are $(\det)^d\operatorname{Sym}^p$ with
$$
                         2\le d\le4,\qquad d+p\le12.
$$
Indeed $n-s\ge2$, two fields supply at most four fifth lower labels, and at most three ordinary vector polarizations supplement $\lambda_1\le9$.

Use the [double calculation](double.cpp) including the shear equations and requiring $m\ge3$ on $H$. Its [two-prime ranks](low.log) are as follows.

| $d$ | $p$ | $H$ | $F$ | $G$ | Primitive shear rank | Independent incoming | Joint rank |
|---:|---|---:|---:|---:|---:|---:|---:|
| 2 | 0 | 904 | 12 | 52 | 48 | 16 | 904 |
| 2 | 1 | 1102 | 12 | 64 | 48 | 28 | 1102 |
| 2 | 2 through 10 | 1120 | 12 | 64 | 48 | 28 | 1120 |
| 3 | 0 | 198 | 0 | 12 | 0 | 12 | 198 |
| 3 | 1 through 9 | 216 | 0 | 12 | 0 | 12 | 216 |
| 4 | 0 through 8 | 18 | 0 | 0 | 0 | 0 | 18 |

There are only 48 primitive shear rows at $d=2$, on the cubic and at its top charge three. There are none at higher $d$. Thus the displayed rank is exact and all leading primitive values lift through lower spectator weights. The 10169 alternating relations on three quadratics are checked over the integers. Stacking these compatibility tests with the shears, the zero rows for $m<3$ and coordinates selecting independent incoming values gives full rank. The incoming maps obey the compatibility identity on ordered arguments. At momentum degree $m$ the required values use $F$ at $m+1$ and $G$ at $m$, so the low-order zero constraints do not restrict the chosen change for $m\ge3$. Subtraction increases $m$ or decreases the spectator weight at fixed $m$. The lifting and polynomial extension therefore give the displayed equality. The linear gradient condition is retained in the spectator representation at the frame and descends by density.

Fixing an ordinary vector of Taylor order $b$ leaves three momentum strips. In $F$ we have $b+2+s\ge5+s$, hence $b\ge3$. This lets us alternate the distinguished quadratic placement. Subtracting its boundary leaves a term factoring through the bracket on the two quadratics. The [two bracket tests](../seven-transport/#removing-the-double-contraction) of ranks 11200 and 12880 remove this term, including possible further cubic slots.

## One quadratic

There are five ordinary momentum rows. Apply the [single-insertion calculation](../seven-transport/#removing-the-single-contraction) at $2\le d\le13$ with the active vector of order at least three. Here $d$ is the fifth weight before adding the inserted field. The lower bound is $n-s$ and the upper bound is $\lambda_1+4$. The primitive is polynomial, since at most one inverse determinant comes from the potential. Each vector order is at least $n-s\ge2$. After alternation its action on an ordinary linear argument tests the primitive on the brackets of quadratics with traceless linear fields. These span all quadratics. Thus the primitive also vanishes on quadratics and its boundary removes the single restriction. Generation by linear and quadratic fields gives the two required vanishings. The exact sequence then proves the assertion for at most one differentiated current.

Run `sh low.sh | cmp - low.log`. The calculation uses the [four-row operations](../pure-nine/frame.hpp) and the [same elimination bounds](../pure-nine/#replay) with at most three doubled quadratics, two matrix units and spectator weights at most twelve.
