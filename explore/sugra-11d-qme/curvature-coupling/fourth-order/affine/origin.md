# The constant-form origin consumes fifteen degrees

Use the [polynomial convention](README.md). For the fixed-count differential $d_0$, cohomology supported at $f=0$ vanishes for **$h<15$**. Here $h$ includes the support degree and all vector letters. This holds even for signed counts in the localizations. We give the geometric bound and a second proof which also removes the missing-translation exterior factors from the [first-jet calculation](../pencils/README.md#the-filtration).

## Spatial derivatives

There are ten independent equations $f=0$. Their spatial derivative is the pencil $A=F_1$ taking a direction $v$ to the two-form $A(v)$. If $A$ has rank five, the [support shift](GLOBAL.md#support-shift) gives $h\ge10+5$. At rank $k<5$ use incidence with a kernel line. For fixed $v\ne0$ the equation $A(v)=0$ imposes ten independent conditions. For any constant two-form choose a linear primitive, integrate it in direction $v$, and take the exterior derivative. This gives a closed linear form with the prescribed derivative. Since the lines have dimension four and the fiber at rank $k$ has dimension $4-k$, the codimension in the space of pencils is at least $10-4+(4-k)=10-k$. The spatial rank is at least $k$ on each smooth stratum. Thus here
$$
 h\ge10+(10-k)+k=20.
$$
This argument uses absolute cochains. It applies on the rank-five open and to all closed lower-rank supports by the [finite stratification argument](GLOBAL.md#support-shift).

## Removing the five translations algebraically

Use the top Laurent row at $f=0$, in support degree ten. Let $b$ be the excess denominator degree over ten, $s$ the number of translations and $j=5-s$. Identify each inverse-coordinate power $f_i^{-1-l}$ with $p_i^l/l!$, where the $p_i$ are the ten entries of the dual variable $p$ paired with two-forms in the chosen volume frame. This convention is the differential pairing of the [first-jet filtration](../pencils/README.md#the-filtration). Thus $-\partial_{f_i}$ acts as multiplication by $p_i$. The alternating simple-pole line is trivial on $SL_5$.

The increasing filtration by $b+j$ is finite at weight 25. The positive cost is $25-b-2j$. Linear vector letters in the absolute calculation have cost zero and bounded exterior degree. At fixed $b+j$ the translation acting on the Laurent coefficients is the Koszul differential for the five scalar entries of
$$
 v\longmapsto\langle p,A(v)\rangle .
$$
Exterior degree in this Koszul complex is $j$, using the five-translation volume. The other preserving terms have no translations. In the relative complex they give the positive bracket. In the absolute complex include the linear action on the jets, the coefficient variables and the translation letters. To take the displayed Koszul differential first, filter by the number of nontranslation vector ghosts for $d_0$. For the combined relative calculation filter by the number of positive letters **minus $b$**. Multiplying by $p$ adds one letter $A$ and increases $b$ by one, while the positive bracket adds one positive letter alone. Terms using a factor of $f$, the transport of a positive jet, and the term replacing a translation by two $f$'s lower $b+j$.

The five entries are a regular sequence in the polynomial ring of $A,p$. For $p\ne0$ they are independent linear equations in $A$ since any nonzero linear relation would give a direction $v\ne0$ with $\langle p,A(v)\rangle=0$ identically in $A$. This contradicts surjectivity just proved. The locus $p=0$ has codimension ten. Thus the full ideal has height five, equal to the number of generators, in a polynomial ring. The higher jets and vector slots are free spectator factors. Taking homogeneous components of the Koszul resolution and special-linear invariants preserves exactness.

Consequently **only $j=0$ survives**, and the remaining coefficient ring is
$$
 \mathbb C[A,p]\big/(\langle p,A(-)\rangle).
$$
For the preserving relative differential this is a chain comparison. Project the top translation term onto this quotient and send lower terms to zero. The positive bracket fixes $A,p$ and the image of the transport is the ideal. The filtered comparison therefore includes all subsequent positive bracket maps. This operation is at fixed $b+j$ and does not drop the lower filtration terms of the original problem. In particular it works globally before stratifying the pencil. Taking the Koszul homology of a single rank-deficient fiber would allow additional exterior factors.

For $d_0$ the top row alone proves $h\ge10+5$ also in the relative Laurent complex. At relative degree seventeen after this projection, write $x,y$ for the numbers of positive vectors and positive forms, respectively. The signed count is $w=y-10-b$. Then
$$
 x+y=12+b,\qquad x=2-w,\qquad
 2x+y\le25-b .
$$
In particular the surviving relative terms at the preserving step lie in
$$
 \begin{array}{c|rrrrrr}
 w&-9&-7&-5&-3&-1&1\\ \hline
 x&11&9&7&5&3&1\\
 \max b&1&2&3&4&5&6
 \end{array}
$$
Indeed $2x\le25$ excludes $w<-9$, and $2b\le11+w$. This table concerns support. The [polynomial criterion](README.md) concerns ordinary nonnegative form counts. The two filtrations need not match under the support comparison.

## Returning a primitive to the origin

On absolute cochains take the subcomplex with form count at least $r$. Its restrictions and its augmented localization complex inherit this lower bound, since $d_0$ preserves form count and $d_2$ raises it by two. At fixed total degree $d$ all counts are at most $d$ because $h\ge0$. The finite filtration on these complexes gives
$$
 H^d_{\{f=0\}}(w\ge r,Q)_{25}=0\qquad(d<15+r).
$$
The support sequence therefore makes restriction to $f\ne0$ injective for $d<15+r$ and an isomorphism for $d<14+r$. For $r=3$ the degree-seventeen map is injective. Hence a polynomial cocycle of degree seventeen and form count at least seven is exact if its restriction has a primitive of count at least three. A primitive on a cover must include the overlap equations. Unrestricted puncture exactness alone supplies no such lower bound.

For a relative fourth-order residual, a polynomial absolute primitive suffices by the [relative edge injection](../README.md#relative-and-absolute-obstructions). This last step claims no preservation of the lower count by a relative primitive.
