# The two-tail term for four spinors at determinant nine

Use [family C](tail.md#the-three-families). At effective gauge degree eighteen its excess plus current degree is $2-p$. We prove that the internal outgoing map is injective in the required spatial type. The two operations retained are joining and the fresh singleton taking $p$ to $p+1$.

## The fresh labels

Here the roles of the two rotation groups in the [three-axis formula](tail.md#three-independent-momentum-directions) are exchanged from family $A$. Use the two creation labels $R$ of the exterior model. At the bottom of a string of spin $8-p$ the coefficient is its primitive exterior class of degree $2p$ modulo the empty pair. The multiplication part of a skew action is a singleton with symmetric creation labels. On passage to primitives of degree $2p+2$ this is just multiplication in the quotient by the empty pair. Indeed the pure creation term preserves the ideal. The spin-one action taking $8-p$ to $7-p$ is then the binary quadratic contraction in degree $16-2p$. Its scalar on the lowest input with the raising component of the spin-one action is nonzero by the two-row string. Normalize this factor successively with $p$. All other components follow by equivariance.

We verify that this multiplication persists on the generators of the resolution. The check extends [wedging on the second family](../spin-secondary.md#the-unique-koszul-summand) to both creation labels. Put
$$
  \nu=(19+a,19+d,u+2,v+2,2^d,1^{a-d}),\qquad i=5+a+d,\quad
  u+v=2p\le6 .
$$
The upper bound includes the outgoing target. In the Gram Koszul complex the first two transposed rows have sum $32+i+1$. For a shape $\eta$ from $\Lambda^i(\operatorname{Sym}^2)$ the sum of its first two transposed rows is at most $i+1$ by the Frobenius rule. The other Cauchy shape $\theta$ has transposed first row at most sixteen. Thus both bounds are saturated. The exterior-power shape has diagonal rank exactly two, since rank one has second transposed row at most one and cannot supply the second row of $\nu$. Removing the determinant square on the sixteen-dimensional space leaves $2p$ boxes, which must give exactly the requested traceless type. The individual row bounds now force
$$
    \theta^\top=(16,16,u,v),\qquad
    \eta^\top=(3+a,3+d,2^{d+2},1^{a-d}).
$$
The skew diagram $\nu/\eta^\top$ has row lengths $16,16,u,v$. Its Littlewood–Richardson filling of this content is unique: the first row uses all the ones and each subsequent row exhausts the next letter. There is one copy in the chain group, and one in homology by the modification rule. Thus this entire copy consists of cycles and none are boundaries.

Multiply the scalar generator at $u=v=0$ by $2p$ creation labels, allowing arbitrary labelled slots before grouping them into pairs. On the Cauchy summand this map is nonzero: multiply the determinant square by a highest minor product with columns $u,v$ and project to the traceless summand. One may use isotropic polarizations for those columns. On the coupled Koszul summand the nonzero projection follows by the [row-block argument](../spin-secondary.md#wedging-on-homology). Explicitly, transpose permutation modules by the sign and fill the skew diagram just described in row order. The resulting seminormal vector generates the skew representation by adjacent exchanges of incomparable boxes. Its projection to $(16,16,u,v)$ is nonzero. The vector is fixed under permutations of each of the four row blocks. On its projection the first two blocks must have type $(16,16)$ since they are horizontal strips of size sixteen. The last blocks then have type $(u,v)$ since the remaining skew diagram is that ordinary diagram in the last two rows. These block projections commute with the final isotypic projector. Before final projection they preserve the scalar generator branch at the end of the first thirty-two entries. This proves the claimed nonzero coupling.

The multiplicity is one, since the difference between $\nu$ and the scalar generator is the ordinary diagram $(u,v)$ shifted two columns. The same multiplication test on the endpoint colours appends these labels to the radical $R$. It is nonzero on the raw tensor space: dually remove the radical labels of a highest tensor in the order of the next paragraph. The coefficient on some such list of positions is nonzero and the mixed highest condition on the old labels is unchanged. Use the scalar-to-$2p$ maps to identify the true and tested generator lines. This also identifies the simultaneous pair multiplications. Indeed multiplication by arbitrary creation labels followed by two more agrees with multiplication by all the labels together, both in the primitive quotient and on the endpoint colours. At the given homological degree the scalar shape cannot enter a different family under these multiplications: its second row is at least nineteen. Inside $C$ the two head rows have fixed sum and cannot decrease, so both are unchanged. This proves compatibility with every intermediate two-column projection, including the spin-zero type on two creation labels which by itself is not a symmetric fresh pair.

The nonzero scalar linear covers [of the Gram resolution](../determinant.md#which-joining-map-is-tested) therefore remain nonzero for all $(u,v)$ by comparing the commuting square at linear Gram degree. Only old positions are needed in the extraction. The component with old contracted positions has a nonzero composite, since multiplication tested on all fresh labels is injective on the irreducible old generator. This argument also shows that the ratios between the tested and actual cap multipliers are independent of $(u,v)$ on a fixed cover. The [diamond comparison](../spin-ten/second.md#compatibility-around-a-diamond) applies with both head rows shifted up by one and both tail columns one box longer. The four removed boxes on a diamond are still pairwise incomparable. Thus tested ranks are lower bounds even with the insertions: after collapsing each multiplication edge, the products of cap ratios in the two matchings of a minor agree around each elementary square. No nonzero test ratio is assumed.

## Two heads, two tails and two remaining labels

Order the labels by two even heads $U$, two odd tails $W$ and then $R$. Form the coinvariants $N=(M_K)_P$ on endpoint tensors $M$, where
$$
                 K\colon U\to R,\qquad P\colon W\to R .
$$
Each space of replacements has dimension four. In $N$ take mixed highest weight for $U,W$ and diagonal character $(\det U)^{17}$ after identifying $W=U^*$. Retain the quotient by diagrams of fourth-row width less than two. At the desired shapes the three block weights are
$$
              (19+a,19+d),\quad (a+2,d+2),\quad(u,v).
$$
Conversely the first two columns below the head rows are filled by the odd labels, and the last block fills the rest of rows three and four. Thus these are precisely the shapes in question. At fixed $p$ all two-row types of degree $2p$ and their multiplicities on $R$ occur, by the species rotation. Use the mixed cap on $U,W$, zero on $R$, and append the fresh pair on $R$. Both respect the last-label quotients.

Here is the comparison needed in degrees eighteen and nineteen. On $M_K$ at the ordinary head type $\mu$ the lower rows separate from the first two as in the [last-label calculation](../spin-nine/second.md#two-elementary-facts-on-the-colour-representations). In fact $\mu_2\ge17$, whereas $\nu_3$ is at most the total last-label count plus two by taking $K$ coinvariants on the four even labels first. Before applying the four odd replacements this count is at most six. The adjoint description, keeping the $R$ entries below the first two rows, shows that $P$ acts only on the lower diagram. If its second row has length at least two, this covariant module on two even and two odd labels is free over the four odd replacements, by the hook character. Thus the product of all four $P$ maps injects the coinvariants into $M_K$, shifting the $R$ count by four. It kills diagrams of smaller fourth-row width: after K projection the only lower $W$ entries it can replace by $R$ are in the first two lower rows, with at most two odd entries per row. With fourth-row width at most one their total is at most three. The kernel is therefore precisely the discarded part and is stable under the differential, since the product commutes with both operations. This check also applies to the chain coefficients below, for which $\mu_2\ge17$ follows from the dual polynomial factors.

Use the injection of mixed highest vectors into the quotient by the three symmetric lowerings $L:U\to W$ in the [endpoint sequence](../endpoint.md#taking-a-quotient-before-the-joining-map). This is a chain map for the tested cap and commutes with appending radical labels. Resolve that quotient by the commuting chain variables $\operatorname{Sym}^r L$ on $N$ with the discarded part removed. These chains are exact in positive degrees since all contributing covariant summands are free over the four odd mixed lowerings. Indeed the ordinary second head row is at least seventeen. The quotient by discarded endpoint diagrams is taken summand by summand here.

A closed tested vector therefore lifts to a closed sum on these $L$ chains, with the given vector at $r=0$. Apply the product of the four $P$ operations at every $r$ and then resolve $M_K$ by $\Lambda^kK$, $0\le k\le4$. The $L$ operators commute with that resolution. The ordinary $K$ chains have no positive homology at the weights used: a nontrivial shuffle of the two blocks in the four-row shifted permutation would require the first remaining weight to exceed the second total head weight by at least two. The latter is at least seventeen and the remaining count is at most ten. Resolving at each fixed $L$ degree and lifting gives a closed sum also on the $K,L$ chains. The product of $P$ was used **after** resolving $L$ on $N$, so freeness of $M_K$ over $L$ is not needed.

Put $t=a+d$. The physical counts after these operations, with $q$ the effective degree, are
$$
 \#U=38+t+r+k,\quad \#W=t-r,\quad \#R=2p+4-k,
                     \qquad g=q+5+t+r+k
$$
where $g$ counts all gauge letters. These counts follow from the shifts of the four odd replacements and the two chain degrees. The inequality
$$
                 g-\#U+15=q-18\ge0
$$
holds termwise: at most fifteen $U,U$ singletons occur, and each other path supplies at most its length in $U$ labels. There is no term one degree earlier. In particular the closed lift retains the given leading restriction. At $q=18$ there are no currents, and equality forces the full product of fifteen $U,U$ singletons, ordinary open doubletons $D$, commuting mixed $U,W$ columns and exterior $U,R$ singletons. Write $y=2p+4-k$ for the last count. The doubleton degree minus $r$ is $2-p+k$.

## The one-momentum terms

In the closed lift project the outgoing equation to one omission in the fifteen singletons. Insertion never contributes there. Thus each multidegree in the three momenta satisfies this equation separately. We first rule out every multidegree with at most one nonzero entry, including the constant term.

Decompose the four mixed columns into their scalar and three traceless columns. At lowest power of the scalar column use the [eight-dimensional skew block](../spin-ten/second.md#the-marked-differential). For the $K$ chains use length-zero marks with one $W$ end and a specified $R$ end. Replacing a head on an ordinary singleton by this $R$ label gives the one-omission mark action. At zero omissions the five selected positions are the first five. For paired lengths $z_1\ge z_2\ge z_3\ge z_4\ge0$ the spatial type before marks and strips, with the determinant cube restored, is
$$
 \alpha=(3+z_1,3+z_1,3+z_2,3+z_2,3+z_3),
             \qquad z_1+z_2-z_4=2-p+k .
$$
This calculation uses the nominal $t$ across all diagrams: $\#W=t-r$ gives $t$ directly from the physical count, with no additional truncation after multiplying by the four $P$ operators.

There are at most two horizontal strips including the scalar column. The first three rows must therefore reach nine before those strips. Since $z_1\le 2-p+k$ this requires
$$
     18\le2z_1+z_2+y
         \le 3(2-p+k)+2p+4-k=10-p+2k\le18 .
$$
Equality forces $p=0,\ k=4,\ y=0$ and all four paired lengths six. The spatial type is already the rectangle. There is no scalar or momentum strip.

The remaining term is killed by the first marked differential. The rectangular representation is the sixth determinant power on eight labels, a line with zero rectangular action, and the four $K$ marks occupy the entire exterior fourth power. The marked action sends one such generator to its $U,R$ singleton, multiplied by the omission, with the nonzero symmetric two-by-two replacement matrices of the [one-box calculation](../eleven-scalar/#the-complex-at-fixed-cost). For each omitted generator the other three form distinct exterior basis vectors. In particular a coefficient using a diagonal symmetric replacement is nonzero. It cannot be a rectangular boundary since the determinant line is a direct summand with zero rectangular action. Equivalently this is the adjacent exchange of the fifth and sixth equal rows. No other zero-omission rectangular summand passes the row bound to cancel it. This proves vanishing at lowest scalar power and then at every scalar power.

## At least two active momenta

Take the largest $K$ chain degree in a nonzero closed lift. Project to the coefficient with a new $R,R$ singleton at that chain degree. A joining produces length at least two. An $L$ lowering never creates this singleton, and a $K$ lowering producing it would have had to come from larger chain degree. Thus only the [three-axis insertion](tail.md#three-independent-momentum-directions) remains. Its three singleton columns are independent and there was no such column in the source. For every momentum of positive degree its gradient detects the coefficient, so the corresponding quadratic contraction must vanish on the binary factor. The multidegree before differentiating a specified momentum is recovered from the output.

At least two momenta are active by the preceding calculation. The corresponding quadratics have no common projective root. Their ideal in two variables contains every homogeneous polynomial of degree at least three: their quotient has Hilbert series $(1+x)^2$ by the two-element Koszul resolution. Hence the two contractions have zero simultaneous kernel in degree $16-2p\ge12$. This contradicts the choice of chain degree. The lift is zero, proving the required injectivity in family $C$.
