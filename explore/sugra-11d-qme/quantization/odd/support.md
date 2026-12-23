# Relative support of the possible power-seven term

Let $E=E(5|10)$ at unit coupling and $\mathfrak h=\mathfrak{sl}_5$ the linear vector fields. Use $f=F_0$ and $A=F_1$ for the constant and linear Taylor terms of the closed two-form. Write $Z$ for the degenerate common-factor pencils
$$
 A=dz\wedge dR,\qquad
 \operatorname{rank}(R|_{z=0})\le3,
$$
where $z$ is a nonzero linear coordinate and $R$ is quadratic. In ordinary degree fifteen and principal weight twenty the following maps hold.
$$
 \begin{aligned}
 H^{15}_{f=0}(E,\mathfrak h)_{20}
    &\xrightarrow{\ \cong\ } H^{15}(E,\mathfrak h)_{20}
    \xrightarrow{\ \cong\ } H^{15}(E)_{20},\\
 H^{15}_{f=0,A\in Z}(E)_{20}&\twoheadrightarrow H^{15}(E)_{20}.
 \end{aligned}                                                   \tag{1}
$$
The second arrow in the first line is the [seven-input calculation](README.md). The first requires an extension test since the relative puncture has dimension two here. The last line removes the invertible traceless three-space pencils from the possible support of a global class. It leaves the degenerate common-factor calculation open.

## The relative puncture

At principal weight $5T$ let $M$ be a traceless three-by-three matrix and $\mathfrak{ham}_2$ the planar Hamiltonian fields with translations. Use weight $j-1$ on a planar vector of Taylor order $j$. The relative puncture is
$$
 H^{d}_{f\ne0}(E,\mathfrak h)_{5T}
 =
 \bigoplus_{\substack{\ell\ge0\\\mathrm{polynomial\ degrees}}}
 H^{d+T-2\ell}(\mathfrak{ham}_2,\mathfrak{sl}_2)_{2T}
 \otimes\mathbb C[\mathfrak{sl}_3]^{SL_3}_{\ell}.                  \tag{2}
$$
On polynomial relative cochains the restriction in (2) is given in plane and normal coordinates $(p,q,y)$ by
$$
 X=(x(p,q),0),\qquad
 F=dp\wedge dq+\iota_{My}\nu_3 ,
$$
with $x$ the planar vector, its linear slot omitted, and $\nu_3$ the normal volume.

Here is a verification retaining all changes of frame. Put $G=SL_5$, $K=SL_2\times SL_3$. For $f\ne0$ use the [affine resolution](../hessian-transgression.md#an-equivariant-model-on-the-open) with an even dual variable $\xi$ satisfying $f(\xi)=1$ and its differential. Use auxiliary degree equal to ordinary degree plus principal weight, so $f,\xi$ have degree zero and $D\xi$ has degree one. All nontranslation letters have nonnegative auxiliary degree. At fixed principal weight the ordinary degree is bounded below.

Consider the cone of the restriction from polynomial jets to this resolution, shifted for support. It gives the relative Laurent row by the [Cartan comparison](../../curvature-coupling/third-order/uniqueness/#comparing-absolute-and-relative-complexes-at-the-origin) also when the puncture has cohomology. Indeed in the invariant Cartan model filter by auxiliary degree outside the affine-fibre de Rham complex, giving Cartan variables degree two. The preserving differential is fibre de Rham with $f$ fixed. The derivative relation for $f(\xi)=1$ splits using the projector $1-\xi f$, so the preserving relation is $f(D\xi)=0$. By contraction on intersections of coordinate charts and the augmented Čech calculation, only the all-negative Laurent row survives in support degree ten. On this row the next differential is the jet and Cartan differential. This can be read in local independent fibre coordinates by comparison with the Čech resolution via pullback of constants. Insertion on $D\xi$ times a Cartan variable raises the outside degree by two. Invariants commute with these cohomology computations by reductivity on the rational global modules. There is only one row and the filtration is bounded in each total degree.

Use on the split orbit $G/K$ the right-$K$ basic subcomplex of
$$
 \Omega^\bullet(G)\otimes C^\bullet(\mathfrak{ham}_2)
                  \otimes W(\mathfrak{sl}_3),
$$
where basic means invariant and killed by infinitesimal insertions. In the Weil factor take an odd matrix $V$ and an even matrix $M$ with $DV=V^2+M$, $DM=VM-MV$. Both are traceless. For a right infinitesimal change of frame $(L,B)$ the contraction on the linear planar slot and on $V$ gives $-L,-B$. The contraction on $M$ vanishes. For $g\in G$ and ambient coordinate $Z=g(p,q,y)$ substitute
$$
 \begin{aligned}
 X(Z)&=(dg)g^{-1}Z+g\big(x(p,q),Vy\big),\\
 F(Z)&=(g^{-1})^*\big(dp\wedge dq+\iota_{My}\nu_3\big).
 \end{aligned}
$$
Use for $\xi$ the transported dual plane bivector and for $D\xi$ its differential. These expressions are right basic and intertwine left $G$ insertions. The chain identity is the [moving-frame identity](../origin/puncture.md#a-global-moving-frame-calculation) with an independent normal connection.

For the underlying quasi-isomorphism evaluate $V$ on the negative traceless normal block of $g^{-1}dg$ and $M$ on its corresponding curvature $DV-V^2$. Before evaluation, in a split chart the basic complex is the tensor product of the chart de Rham and planar complex with the free Weil algebra. Indeed write the frame as a local section times a variable element of $K$. Restriction to the section recovers a basic element, and the affine connection transformation reconstructs it uniquely. The inclusion of the first two factors is a quasi-isomorphism since the variables $V,DV$ contract in pairs. Evaluation is a left inverse, hence a quasi-isomorphism too. The composite from the initial jets is now the cited moving-frame comparison. The affine-bundle variables on the source do not change cohomology by contraction over each chart. These comparisons glue by Čech descent. The split orbit is affine, so the target can be computed by global sections.

To pass to the left $G$ basic complexes, first use invariant Cartan models filtered by polynomial degree in the Cartan variable. The underlying quasi-isomorphism gives an isomorphism on the first page by reductivity. Each side has a left connection given by the linear field slot or its displayed image. Thus inclusion of basic cochains into each Cartan model is a quasi-isomorphism. Explicitly, filter by degree outside the connection slots and Cartan variables. On the preserving complex the Koszul pairing of connection slots with Cartan variables comes first on filtering by their total count. It leaves their joint constants with the invariant horizontal differential on the next page. The auxiliary lower bounds and the finite number of connection slots bound these filtrations. On the target, left basic cochains have no $dg$ and are determined at $g=1$. Right basicity then removes the planar linear slot and $V$, leaving planar relative cochains times invariant polynomials in $M$. By [the frame scaling](../origin/puncture.md#degrees-after-descent) $M$ has principal weight zero and auxiliary degree two, while a planar word of weight $2T$ and length $n$ has ordinary degree $n-T$. This proves (2) and its restriction formula.

## The two polynomial extension tests

At $T=4$ the [planar ranks](../origin/frame.md#degree-bounds) leave exactly one planar class in degree seven and none in other degrees. Thus (2) vanishes in degree fourteen. In degree fifteen it is the product of the planar class with the degree-six invariant polynomials
$$
                  (\operatorname{tr}M^2)^3,\qquad
                  (\operatorname{tr}M^3)^2 .
$$

Restrict a polynomial relative cocycle instead to
$$
 X=(x,U(y)),\qquad F=b\,dp\wedge dq+\iota_{Y(y)}\nu_3
$$
with a scalar $b$, odd $U$ and even $Y$, both normal vector fields divergence-free. The planar equations separate, and
$$
 Db=0,\qquad DU=-U\cdot\partial U+bY,\qquad
 DY=-U\cdot\partial Y+Y\cdot\partial U .
$$
Pair the planar part with a relative cycle dual to the degree-seven class. This leaves a relative normal cocycle of ordinary degree eight. If it contains $p$ copies of $U$, $q$ of $Y$ and $s$ of $b$, then
$$
 p+q+s=8,\qquad q-s=4,\qquad
 \sum_{\substack{j\\\mathrm{normal\ slots}}}(\operatorname{ord}_j-1)=0 .
$$
Indeed the planar excess of covariant over contravariant indices is $8+2s$. The total excess at weight twenty is $5(4+q+s)/2$. The block determinant-one torus forces the planar excess to be two fifths of this number. The remaining normal excess is exactly $3q$, accounting for the normal volume in each $Y$. Hence $(p,q,s)$ are $(0,6,2),(2,5,1),(4,4,0)$.

Set $b=1$. Give $U$ degree one and $Y$ degree two. The cocycle is now in degree twelve of the relative Weil complex on the divergence-free formal vector fields in three variables. Evaluation at $U=0$, $Y=My$ identifies its cohomology with the invariant polynomials in $M$. Indeed filter by total field count. The preserving differential pairs $U_j$ with $Y_j$ for every order $j\ne1$, including translations. The surviving invariant polynomials in $Y_1$ lift by the curvature
$$
 R=D(-U_1)+(-U_1)^2=(U_0\cdot\partial)(\partial U)(0)-Y_1 .
$$
Bianchi makes the trace polynomials closed. At fixed degree and normal weight zero all jet orders are bounded. This proves the identification, with sign $(-1)^\ell$ on a homogeneous polynomial of degree $\ell$.

Quotient the normal complex by the subcomplex with at least four $Y$ letters. The polynomial cocycle just obtained has zero image there. But the two curvature polynomials have independent cohomology classes in the quotient. To see this, only their terms of type $U^6Y^3$ can remain, since there are just three odd translations. Write the differential as the normal bracket plus $U\mapsto Y$. At weight zero the quotient spaces in degrees ten through thirteen have the following dimensions. An exterior linear vector is omitted in every row.

| Degree | $(p,q)$ | Invariant dimensions | Outgoing rank |
|---:|---|---|---:|
| 10 | $(4,3),(6,2)$ | $146,30$ | 105 |
| 11 | $(5,3),(7,2)$ | $210,15$ | 120 |
| 12 | $(6,3),(8,2)$ | $202,3$ | 83 |
| 13 | $(7,3)$ | $115$ | |

No further types occur because a weight-zero word needs $p\le6+q$ by the translation bound. Adjoining the two trace columns to the map into degree twelve increases the rank from $120$ to $121$ to $122$. Since $205-83-120=2$, these classes span the entire degree-twelve quotient cohomology. A polynomial cocycle therefore has zero evaluation class. By (2), degree-fourteen vanishing and the support sequence, the first map in (1) is an isomorphism.

### Checking the normal ranks

[normal.py](normal.py) uses the order-$j$ character
$\operatorname{Sym}^j V\otimes V^*-\operatorname{Sym}^{j-1} V$
for $V$ the three-dimensional standard representation, reversing torus signs and omitting the subtraction at $j=0$. It takes exterior powers on $U$, symmetric powers on $Y$, and the Weyl alternating sum at weight zero. The resulting dimensions are exact.

A graph records the target derivative slot of every vector index. Its indegrees are the jet orders. Loops vanish by divergence. Evaluate on jets $u\,r^{\otimes j}$ with $r(u)=0$, alternating the exterior slots and symmetrizing the commuting slots of like order. The seed chooses candidates only. Each set of graph columns and tests has a square minor invertible modulo $1009$ of the full character dimension, proving it is a basis over the rationals. To differentiate, insert the advecting vector with an edge to the old vertex and distribute all incoming edges by Leibniz. Use $-UU$ at a $U$ vertex and $-UY+YU$ at a $Y$ vertex in this order, with the exterior product signs. The remaining differential replaces a $U$ vertex by $Y$. For the trace columns take disjoint cycles of length two or three, attaching a new translation to each of three selected vertices. Put each translation just before its differentiated vector before exterior sorting. Each other vertex contributes $-Y_1$.

The [rank log](normal.log) gives exact integer matrix ranks over the rationals and their reductions modulo $1009$, including both consecutive product checks modulo that prime. Each pairing has magnitude at most $32$ and the script checks the signed 64-bit product and permutation-sum bound. Differential columns accumulate with arbitrary precision.

## Removing the invertible pencil

Return to the relative supported complex. In the [pencil filtration](../../curvature-coupling/fourth-order/pencils/#the-invertible-traceless-pencils) use $b$ for Laurent excess, $j$ for missing translations, $k$ for the mixed dual count, $a$ for shear degree, $h$ for horizontal vector count, $e$ for horizontal excess, and $n,r$ for positive planar length and weight. On the invertible three-space piece the same linear calculation, including the possible quadratic resonance, gives at $(T,d)=(4,15)$
$$
 \begin{aligned}
 2r-n+e&=10-2b-3j+a,&3r+e+h+k+3j-a&=24,\\
 r+n+h+k&=14+2b,&e&\ge\max(h,3h-2).
 \end{aligned}
$$
Since $r\ge\max(n,2n-4)$, one obtains $0\le e-h\le a-3(b+j)$. Thus $b+j\le2$, $h\le4$. Also $e-h$ and $r+a+j+k$ are even. The [enumeration](pencil.py) leaves 31 profiles. At $n\ge5$ the charge $r\bmod 2$ detects all irreducibles of the required parity, and all its homology vanishes. Only three profiles have smaller length, all $n=4$, $b=j=k=0$. At $r=8,10$ the shear degree is six, forcing a planar singlet. At $r=9$ the shear degree is five, forcing a doublet. The respective multiplicities are $5,9,13$ with incoming and outgoing ranks $(1,4),(7,2),(7,6)$ by [the planar calculation](pencil.log). This proves vanishing of the relative degree-fifteen group on this open through the bounded filtration.

The absolute restriction of a global degree-fifteen class to this open factors through the relative supported group by the first line of (1). The nondegenerate common-factor piece is removed in absolute cohomology by [the even-weight Hessian calculation](../origin/frame.md#odd-auxiliary-powers). Off these two disjoint pieces in the complement of $Z$, the nonintegrable locus is acyclic by the quadratic-vector equations. The exact sequence of supports proves the last line of (1). This argument concerns the restriction image on the invertible piece. It requires no assertion of absolute acyclicity there.

## Replay

Run both scripts from this directory. The first needs NumPy and python-flint, the second uses the standard library and the existing positive planar differential.

```sh
python3 -IB normal.py | cmp - normal.log
python3 -IB pencil.py | cmp - pencil.log
```
