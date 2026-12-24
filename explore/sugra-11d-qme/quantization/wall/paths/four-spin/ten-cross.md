# A second binary line for families A and B

Take the [comparison cone](bundle.md#comparison-in-degree-eighteen) at determinant ten, with $h$ positive vectors and effective gauge degree $q=20-h$. Keep four ordered Dirac factors and the [two rotations](top.md#the-two-direction-quotient). For orthogonal columns $u\ge v$, let $a=8-(u+v)/2$, $b=(u-v)/2$. Use the [one-tail families](tail.md#the-three-families). Their generator shapes can be written together as
$$
 \lambda=(18+t,1+m+a,1+m-a,1^t),\qquad
 \begin{array}{c|cc}
      &m&i\\ \hline
 A&8-b&2+t\\
 B&9+b&3+t .
 \end{array}
$$
Here $i$ is the resolution degree. In both rows the middle type after removing one determinant is $(w_1,w_2)=(m+a,m-a)$ with $0\le w_2\le w_1\le17$. Conversely these inequalities and $w_1+w_2=2m$ give exactly the indicated labels.

## The filtration

On the actual resolution increase the [generator index](../spin-ten/comparison.md#the-generator-filtration) $l+|\lambda|/2-i$ by one on $B,C$ and all later families. On $A,B$ it is now $l+8+m$, where $l$ is relative momentum order. Leave the two-row source of the comparison unchanged.

An arrow with $s$ fresh skew inputs, dropping momentum order by $d\ge s$ and using $g$ Gram entries, changes the original index by $1-d-g$. The comparison itself changes it by at most $-d$. A minimal free arrow has $s=d=0,\ g\ge1$. For the arrows into the raised part only the following checks are needed.

* A free arrow out of $A_t$ into the raised part would have at most one Gram entry by the [offsets](tail.md#the-three-families). Its target $B_{t-2}$ would lose two boxes of the first transposed row. A Gram entry deletes a vertical two-strip there, so cannot do this. For a target in $C$ the loss in that row is at least three, and higher offsets already exceed the size bound. Free arrows out of the first two resolution terms decrease $i$. A comparison of order one starting in either term can reach at most $i=2$.
* At one fresh input the only size possibilities from $A_t$ to $B_{t-1}$ have $g=0,1$. At zero the first row would have to shrink. At one the two species spins are both zero. This is forbidden for a traceless skew action of species spin one. Here and below take the one-letter lift equivariantly on the full symmetric traceless axis tensor before restricting to the three diagonal axes. The simultaneous substitution is strict and preserves the generator. A target in $C$ would lose at least two boxes of the first row, impossible after removing one alternating Gram pair. There is no other target of the necessary size.
* At two fresh inputs only $d=2,g=0$ can enter from below. The first row excludes $C$. The possible crossings are $A_t\to B_t$ with $b+b'=1$, where $b'$ is the target species spin. Higher input counts give strict decrease.

The linear arrow $B\to A$ has become strict. The two-letter crossing, the internal singleton maps and the linear covers all lower $l+i$ by one, so they occur together after gauge splitting. The calculation of $C$ remains a separate quotient. We identify the combined $A,B$ differential on this page.

## A derived restriction of the free resolution

Before projecting to paths, use the natural polynomial functors of the vector labels. Specialize to one odd first label, two odd labels spanning $R$ and one even label for the tail $\tau$. Equivalently after transposing the generator diagrams these are three even labels and one odd tail. This specialization preserves exact complexes degree by degree by the multilinear permutation-module construction.

Let $V$ denote the sixteen-dimensional orthogonal space. In the free Gram ring on these labels set to zero all Gram entries except the single alternating entry of $R$. Take the derived quotient in first-label degree $18+t$ and tail degree $t$. It can be computed in two ways.

1. Tensor the minimal resolution with the remaining Gram ring. The generator must have first row at least $18+t$ and at most $t$ boxes beyond the first three rows. In $A,B$ these force the given $t$. For $C$ the first condition would require its parameter $a_C\ge t-1$, while its rows below three use at least $2+a_C$ positions. The first two terms have too short a first row. To check the count directly, write $s$ for the largest changed position in the [shifted sequence](finite.md#the-first-relation). The first row is $15+s$, hence $s\ge3+t$. The first $s$ shifted entries are all at least $-(s+6)$, so the $s$th transposed row has length at least one. Thus $s=3+t$ and every row below three has length one. If two positions beyond the second were changed, these and the first two shifted entries would all be at least $-9$, forcing the fourth row to have length at least two. Thus only $A_t,B_t$ occur. On the selected component the first row is filled by the first label and the tail by $\tau$, leaving the displayed middle type on $R$ with one common determinant.
2. Resolve the quotient of the Gram ring by its Koszul complex, tensor with the actual coefficient, and use the same two degrees. On actual polynomial tensors the first odd label has at most sixteen entries. The two even Gram entries between this label and $R$ supply at most two further entries in the exterior Koszul complex. The first-tail Gram entry is odd, so its Koszul variable is commuting and can supply at most $t$. All three bounds must be saturated. No other tail entry is possible and the first-first Gram entry is zero. The sole term is in homological degree $2+t$. Its first-label top gives $\det V$ and the two exterior Koszul variables give $\det R$. Orthogonal invariants commute with this calculation by complete reducibility.

Consequently, after removing $\det R$ and the common homological shift, the two-term free complex is a minimal resolution of the actual two-label coefficient twisted by $\det V$. This argument works independently at every $t$. The twist is implemented by chirality on one Clifford factor. It commutes with the skew actions and conjugates the four Clifford axes by a reflection. The two rotation groups are therefore interchanged. In particular the orthogonal columns become $(16-u,v)$ and the two rows of the free resolution are exactly the [presentation and first relation](finite.md#the-first-relation) on the other binary line.

## Identifying the two-letter map

The derived restriction also computes the action up to the required homotopies. Use the tensor of the free resolution and the Koszul complex above. Projection to the resolved coefficient and projection to the quotient Gram ring are both quasi-isomorphisms. The first carries the lifted skew operations to the actual ones by augmentation and the second carries them to the restricted lifts. The exterior and symmetric Koszul variables are spectators for the actions on fresh $R$ labels. In particular, the two-term complex represents the same action as the [binary bundle](bundle.md#the-bundle-of-formal-coefficients) for the reflected coefficient.

For precision one may compare the lifted actions by the projective induction on alternating fresh inputs. A zigzag through the tensor complex gives such a comparison. To lift into that complex through either surjective quasi-isomorphism, at order zero lift a chain map on the free generators. At each later order lift the specified comparison on each generator and fill the intertwining error in the acyclic kernel, in increasing homological degree. The consistency equation is the already solved equation on the generator boundary and on fewer fresh inputs. These constructions take place over the remaining Gram ring and are equivariant at one fresh input. This argument avoids choosing a strict action on the minimal resolution.

After cancelling the right strings in the bundle, the comparison at zero inputs identifies the whole presentation with $A_t$ and the allowed first relations with $B_t$. The extra relations have first middle weight greater than seventeen and map to zero. These statements follow from the actual primitive presentation and minimality, as in the [first bundle comparison](bundle.md#comparison-in-degree-eighteen).

A one-input comparison homotopy between these rows could only send a presentation to a first relation. Its source has $16-2b$ and target $18+2b'$ positions after removing the determinant. Adding two positions forces $b=b'=0$ with no Gram entry. The traceless action has spin one on this binary line, so the homotopy is zero by equivariance. The strict diagonal can be kept unchanged. A two-input comparison would have to raise homological degree by two and is absent. In the two-input identity any remaining bracket on the fresh skew pair uses a Gram entry between fresh labels. Thus on the part with zero Gram entries both the one- and two-input operations are identified by the zero-input map.

Setting the remaining Gram entry to zero before right-string cancellation sets the mixed trace to zero. The result is just the derived section complex
$$
  \mathcal O(2m-18),\qquad
  \sum_{\substack{1\le j\le3\\\text{axes}}}
       F_j(z)\,X_j\cdot\partial_{p_j}.
$$
Here $p_j$ are the three momentum variables, $X_j$ the exterior singleton columns on the middle plane, and $F_j$ the [axis quadratics](tail.md#three-independent-momentum-directions) on the binary line with coordinates $z$. After taking sections first, $H^1$ gives $A$, $H^0$ gives $B$. The induced two-input arrow is exactly the differential from $m=7,8$ in $H^1$ to $m+2$ in $H^0$. This identification determines both its channels, including their relative sign.

Restriction to these label counts detects the full maps on generators. For one pair this is the [highest projection](radical.md#restriction-to-the-middle-two-heads). For two ordered pairs use the successive Pieri decomposition. Every intermediate diagram must retain the first row and the entire tail, since both steps add boxes and these counts agree at the two ends. The projections onto the intermediate diagrams restrict to the corresponding distinct middle projections. Each step is nonzero by the highest projection, so no linear combination of the path coefficients is lost. The result survives the alternation of the fresh inputs.

## The cap between consecutive tail counts

The normalization just obtained at fixed $t$ can be kept simultaneously with the mixed cap. As in the [one-tail calculation](tail.md#the-one-tail-maps), compare a singleton and a linear cover with two specified old contracted positions. The comparison of the cap differs by a common scalar on an insertion edge. The old cover is nonzero and the fresh multiplication tested on all fresh labels is injective on its irreducible source. This connects the entire $A$ row by the [two-step normalization](radical.md#two-successive-insertions). In $B$ the level $b$ has spins $0\le a\le8-b$. Increasing $b$ by one adds a middle pair with all allowed spin-one couplings. The spins $1,\ldots,7$ on level one connect all nine spins at level zero, and each later vertex has a predecessor. Hence there is just one cap scalar on $B$ as well.

To compare these last two scalars use the two-input identity on $A_t\to B_{t-1}$, retaining one Gram pair on old positions. Neither successive one-input operations nor the fresh bracket can contribute. Indeed a one-input crossing at fixed resolution degree is excluded as in the filtration check. At $t\ge1$ the two intermediate homological degrees are at least three, so the first two resolution terms cannot intervene. The only terms are the two orders of the linear cover and the two-input map. Their tested counterparts obey the same identity by commutation with the cap.

At least one such composite is nonzero. Take $a=b=0$ at the source. The transgression of two quadratics from $\mathcal O(-2)$ through $\mathcal O(0)$ to $\mathcal O(2)$ is the nonzero alternating map on the two quadratics. For example the Čech generator $1/(st)$ multiplied by $s^2,t^2$ gives $s/t,t/s$, regular on opposite charts. The second operation gives $st$ up to the common Čech sign. Equivariance identifies this map with the isomorphism from the exterior square of the spin-one representation to spin one. Use two different orthogonal axes. Their middle product has a nonzero spin-two component, since their symmetric product is traceless and nonzero. This target with $a'=2,b'=1$ is allowed. Taking all fresh labels after the old cover is therefore injective on that irreducible line of generators. The two cap scalars agree. One common rescaling at each $t$ gives the simultaneous comparison.

## After gauge splitting

At this filtration the cap, singletons and two-input arrow are all on the same page after splitting, with cycles as spectators in the associated terms. Equivalently take the derived sections above with the mixed cap and the one-input multiplication, before cancelling the binary strings. Indeed the cap is independent of the binary frame and commutes with adjoining the pair, so the binary cancellation acts just on the indicated summands.

If $e$ counts letters in excess of the open paths, $q_c$ counts current degree and $c=0,1$ denotes section degree, the effective gauge index on the generator rows is
$$
                              q=7+m+e+q_c+c .
$$
The [middle-weight comparisons](ten-edge.md) allow the simultaneous calculation on unrestricted radical labels at the required degree.
