# The mixed momentum equation at relative order 25

Take the [homogeneous scalar equation](axis.md) with eighteen positive gauge arguments and forty-five derivatives. After removing relative orders 27 and 26, the term of order 25 can be removed by one boundary on the actual chiral coefficient.

## The gauge classes needed

Write $k_i$ for nine minus the degree of momentum group $i$ after eliminating group four by parts. At total deficit $k=k_1+k_2+k_3$, the gauge spatial type is
$$
                           (9,9,\theta),\qquad |\theta|=k .
$$
Indeed the three momentum groups give at most three rows, complementary in the five-by-nine rectangle. The residual type $\theta$ contains the three-direction weight $(k_1,k_2,k_3)$ by determinant duality. The group labels are fixed here and below.

Use the ordered Dirac extension by simultaneous reflection, with both branches of the [orthogonal resolution](finite.md#the-first-relation). At resolution degree $i$ starting with zero for the free presentation, let $q$ be gauge length minus $i$. Take [positive splitting](../README.md#the-open-paths) first. Call the two- and four-form currents $D,C_4$, and use primes for derivatives beyond their first-jet expressions. At $i=0$ the first relation quotient is the actual [first-jet bracket quotient](top.md#restriction-of-the-equation) tensored with the differentiated currents as independent factors. Indeed the joining map acts on the free ends alone. Joining first-jet words can create undifferentiated traces, and cannot create a differentiated one. For excess two, meaning two derivatives beyond the number of gauge letters, the possible extra factors are
$$
               D'',\quad C_4'',\quad \operatorname{Sym}^2 D',
                    \quad D'C_4',\quad \operatorname{Sym}^2 C_4'.
                                                         \tag{1}
$$
Denote these factors collectively as marks. The quotient has actual cocycle representatives by multiplication.

We need these precise comparisons, proved [below](#checking-the-resolution).
* At $q=18,k=2$ the marked quotient gives the entire gauge cohomology.
* At $q=19,k=3$ it injects for deficits $(3,0,0),(2,1,0)$ and permutations.
* At $q=16,k=0$ it injects also for orthogonal dimension fourteen.

For the last outgoing weight $(1,1,1)$ we use the actual gauge equation directly.

## Spatial reduction for one action

Let $L_i$ be the [action on spinor $i$](axis.md#the-three-momentum-degrees) with a fresh first jet and one momentum derivative. It acts on the first-jet factor with the marks fixed. The $L_i$ anticommute and square to zero in the quotient. We describe all three actions in coordinates that allow ranks with another momentum degree already lowered.

Use the two leading spatial directions followed by three residual directions. Evaluate the three momenta at unit coordinate lists in the residual directions, in order. On a determinant-nine coefficient this identifies the gauge factor with its highest space for the two leading directions of weight $(9,9)$, killed also by raising any residual direction to a leading one. Equivalently take the quotient by the opposite lowerings. The identification follows by restricting each $(9,9,\theta)$ to its leading two rows. It loses no coefficient since independent momentum triples form an open orbit. The multiplicity on both sides is the full weight space of $\theta$ by the complementary diagram rule.

To compute the scalar of the action, write $E^r{}_j$ for replacing direction $j$ by $r$ on the gauge slots. For group $i$ let $r=2+i$. Differentiating the determinant transformation shows that a derivative of its momentum in direction $j$ evaluates to
$$
                         9\delta^r{}_j-E^r{}_j
$$
on the evaluated coefficient. In fact the simultaneous matrix unit on the three momenta evaluates to that single partial derivative. Write $X_j$ for the action with its new letter in direction $j$. In the quotient by lowerings, each leading $j$ gives $-X_j E^r{}_j F=X_r F$ since the total lowering of $X_j F$ vanishes. For the three residual directions, the matrix-unit term before multiplication is the sum of transpositions of the new direction with the older residual positions. It acts on adding a box to $\theta$ by the content of the added box, its column minus its row, both counted within the residual diagram. This follows by subtracting the two central sums of transpositions on the Pieri summand. Thus the factor on that edge is
$$
                              11-\text{content}.
$$
It is nonzero. Its product to any residual diagram depends only on its boxes. Dividing by these products identifies all the actions simultaneously with insertion in the specified residual direction, followed by the spatial quotient.

Here is the separation of the marks used for the ranks. Filter by the number of residual entries on the marks, taking larger counts as a subspace. Resolve the quotient by lowerings from the leading plane to the residual space by exterior chains, then take the ordinary leading-plane type. At fixed mark count the chain differential acts only on the first-jet factor. For a mark of leading-plane type $\lambda$ the required first-jet type on that plane is
$$
                   (M,N)=(9-\lambda_2,9-\lambda_1).
$$
There is no positive chain homology at these weights. By the [parabolic homology formula](https://doi.org/10.2307/1970237) a nonidentity shuffle between the two blocks requires the first remaining residual weight to be at least $N+2$, by strict inequality of shifted entries. Here $N\ge5$ and the residual degree is at most three. The same argument works on each term of the first relation. Consequently the associated quotient is the first-jet quotient at $(M,N)$ tensored with passive marks. This proves the separation for the calculation of the individual actions. The full marked quotient is retained when comparing primitives.

With $h$ residual entries on (1) the list needed through deficit two is as follows. Repetitions of a type require just one test.

| $h$ | $(M,N)$ |
|---:|---|
| 0 | $(8,6),(7,5)$ |
| 1 | $(9,6),(8,7),(8,5),(7,6)$ |
| 2 | $(9,7),(8,8),(9,5),(8,6),(7,7),(7,5),(6,6)$ |

Indeed the individual differentiated current types are the [hooks](../../current.md#relative-colour-calculation) $(3,1),(3,1,1,1),(2,1),(2,1,1,1)$. Remove the residual boxes and tensor the remaining two-row diagrams. At $h=0$ the symmetric square of $(2,1)$ is $(4,2)$ on the plane. A four-form needs at least two residual entries.

## One-axis ranks

On the first-jet factor keep two leading directions of weights $M,N$, an active residual direction of weight $k$ in the rank table, and a passive one of weight $t$. No other direction occurs in these tests. Use the [exterior strings and trace coordinates](axis.md#a-single-spinor-action). The quotient is by replacements $1\to2,2\to3,2\to4$, generating the required lowerings. Its dimension at each species weight and path count is checked independently by summing the Weyl multiplicities of $(M,N,k+t-j,j)$ for $0\le j\le\min(k,t)$. This uses the ordinary weight string of the last two directions.

The [calculation](mixed.py) uses all open words through length four and both traces of lengths two and four. It uses the [oriented contractions](three.md#the-degree-zero-generator) without independent changes of basis on the words. In particular a joining into a fourth word and closing that word are both retained. In every quotient in this table the first relation powers have full column rank. In the zero weight of the stabilizer the two arrows use the same trace coordinates, with all incoming composites checked. The [two-prime replay](mixed.log) gives the following ranks at the largest active weight required in each row with $k>0$.

| $M,N$ | $k,t$ | Incoming rank | Middle | Outgoing rank |
|---|---|---:|---:|---:|
| $8,6$ | $2,0$ | 162 | 506 | 344 |
| $7,5$ | $2,0$ | 167 | 538 | 371 |
| $8,6$ | $1,1$ | 193 | 1311 | 1118 |
| $7,5$ | $1,1$ | 198 | 1404 | 1206 |
| $9,6$ | $1,0$ | 5 | 46 | 41 |
| $8,7$ | $1,0$ | 66 | 350 | 284 |
| $8,5$ | $1,0$ | 6 | 50 | 44 |
| $7,6$ | $1,0$ | 70 | 388 | 318 |

The preceding positions, including all active weight zero tests, are exact as well. For $h=1$ in a mixed weight, the residual mark lies either on the passive direction or on the active one. In the latter case the replay tests $(k,t)=(0,1)$. For $h=2$ the test is $(0,0)$. The stabilizer has integral spins, so the zero-weight test detects every possible cohomology representation. Modular rank lower bounds exhaust the characteristic-zero dimensions, as in [the preceding order](axis.md#a-single-spinor-action).

It follows that on the full marked quotient each single $L_i$ has zero cohomology at deficits one and two on axis $i$ alone, and at one on $i$ with one on another axis. This last assertion allows the passive deficit to be carried by either the gauge letters or the marks.

## One primitive

A separate injectivity fact is needed. On the marked quotient at zero deficit on axis $i$, with at most two units of deficit on **one** other axis, $L_i$ is injective. To see this restrict first jets to a fourteen-plane and a commuting rotation with independent first jets $H$ on its complement. Keep the marks as abstract spectators. The [reverse operator](top.md#restriction-of-the-equation) replaces a rotation letter by a momentum entry on $i$ with the inverse spin matrix. It vanishes on the source by the degree-nine cap. Its anticommutator with $L_i$ is triangular with diagonal $9+\deg_H$, hence invertible. Setting $H=0$ now detects the source. Indeed the [primitive restrictions](top.md#restricting-a-primitive) on first jets, tensored with the marks, are jointly injective in every required type. On the separated factors above the replay checks every relation inclusion at dimensions sixteen and fourteen and detects all coefficients, including $3114$ of $3114$ for $(8,6,2)$ and $3254$ of $3254$ for $(7,5,2)$. Restriction preserves the filtration, so this proves the assertion before separating marks.

Write $F_{ii}$ for the class with two deficits on $i$, and $F_{ij}=F_{ji}$ for the class with one on each of $i,j$. At weight three on $i$ the outgoing identity gives $L_i F_{ii}=0$. Subtract a full boundary using the single-axis primitive, doing this for all three pure terms. At weight two on $i$ and one on $j$ the remaining class obeys
$$
                         L_i F_{ij}=0,\qquad L_j F_{ij}=0
$$
using also the equation with $i,j$ exchanged. Therefore $F_{ij}=L_i G_j$ for this pair. Since $L_i L_j G_j=0$, injectivity at deficit zero on $i$ gives $L_j G_j=0$. Single-axis exactness gives
$$
                  F_{ij}=L_i L_j H_{ij},\qquad H_{ji}=-H_{ij}.
$$
Here $H_{ij}$ has all three momentum degrees nine and effective gauge degree sixteen. The three remaining coefficients satisfy the actual equation
$$
                      L_1L_2L_3(H_{12}+H_{23}+H_{31})=0 .
$$
Restrict now on **actual** gauge cohomology to the fourteen-plane with the commuting rotation, setting all its higher jets to zero. This is a Lie restriction, and the reverse operators commute in the graded sense with positive splitting. Apply the same triangular argument in order $1,2,3$. At each step the corresponding momentum degree before that action is nine. Set the commuting first jets to zero. At $q=16,k=0$ the marked quotient injects in dimension fourteen by the comparison below. At this weight restriction on the marked quotient is faithful by the tests with no residual entries. Consequently
$$
                           H_{12}+H_{23}+H_{31}=0.
$$
Take $H_1=0$, $H_2=H_{12}$ and $H_3=H_{13}$. The primitive with single deficit on $i$ is $L_i H_i$. Its mixed image is $L_iL_j(H_j-H_i)=F_{ij}$ and its pure image vanishes.

Lift these primitives by gauge cocycles, project back to the chiral slots and alternate. In the leading symbol the four momenta sum to zero. Thus alternation commutes with the induced differential there. A gauge boundary removes the remaining exact term of order 25. Subtract the full differential throughout, retaining the lower orders and all induced vector terms.

## Checking the resolution

At $q=18,k=2$ the gauge derivative degree is twenty. After splitting only resolution degrees $i=0,1,2$ occur, with $2-i$ extra derivatives. At degree one there is a $D'$ or a $C_4'$. For $D'$ the residual counts $0,1,2$ on the mark leave leading types $(8,7)$, then $(9,7),(8,8)$, then $(9,8)$. For $C_4'$ only two residual entries are possible, leaving $(8,7)$. With the same spatial separation the [first cap](finite.md#the-cap-on-the-first-relation) is injective. Here the two remaining weights are listed after the leading pair. The multiplicities include every empty-pair string.

| Weights | Quotient | Independent relations |
|---|---:|---:|
| $8,7,2,0$ | 4896 | 1218 |
| $8,7,1,1$ | 13950 | 3159 |
| $9,7,1,0$ | 1152 | 183 |
| $8,8,1,0$ | 2232 | 422 |
| $9,8,0,0$ | 466 | 62 |
| $8,7,0,0$ | 508 | 20 |

For the remaining degree two use the [three-head shape](finite.md#the-first-relation) $(18,17-u,v+1)$ with column heights $u,v$. The number $f$ of first heads must be eighteen. In twice this count minus the number of gauge letters, singletons of endpoint types $11,12,13$ contribute $3,1,1$. A triple of type $11$ contributes one. No other path contributes positively. Two leading spatial directions give at most ten on the singletons there. A triple needs a residual entry. Hence
$$
                          36=2f\le20+10+6 .
$$
Equality forces two additional $11$ singletons in distinct directions. The remaining paths are doubletons containing the first head. In the [endpoint highest calculation](three.md#the-tail) raising the third head to the second forces all these doubletons to have type $12$, since the $12,13$ singletons already occupy both leading directions. The sole term has $(u,v)=(9,1)$ and is
$$
                        X_{11}^4 X_{12}^2 X_{13}^2 Y_{12}^6 .
$$
Here $X$ denotes the indicated singleton column and $Y$ the doubleton in the leading plane. The extraction to $(16,8)$ pairs heads one and three twice. Its multiplicity is one by the two disjoint horizontal strips of length two. Its coefficient on $X_{11}^4 Y_{12}^8$ is nonzero. Pair each $13$ singleton with the $12$ singleton in the other spatial direction. There is one matching, with two equal orders of contraction. A different pairing cannot give that word distribution. This coefficient is already highest and cannot come from a head lowering, since four singletons have spin at most four. Thus the arrow is injective. This saturated term was also identified independently by the reviewer of the first two no-cycle terms.

For injectivity in degree zero, a higher differential into it at page $j\ge2$ would start at effective degree $q-1$, resolution degree $j$, with $3-j$ extra derivatives. At $q=16,k=0$ in dimension fourteen the two cases are already excluded by the spatial bound. At $j=2$ there are seventeen letters and the first head would require $32\le17+10$. At $j=3$ there are eighteen letters and the one-tail shape requires $34\le18+10+1$. The two-change shape has at least seventeen paths on eighteen letters, requiring at least sixteen singletons, whereas three ordinary heads supply at most twelve in two spatial directions.

At $q=18,k=2$ and $q=19,k=3$ with at most two nonzero deficits, a source at $j=2$ has a differentiated current using at least two letters and leaving at most two distinct residual directions. Even giving the remaining letters three residual entries gives
$$
                       2f\le20-2+10+3+3+1=35<36.
$$
At $j=3$ the possible transposed shapes from the shifted sequence are
$$
                   (19,17-u,v+1,1),\qquad (18,18-v,u+2).
$$
The latter has at least nineteen paths on at most twenty-one letters. This needs at least seventeen singletons. Its six columns allow at most twelve on the leading plane and three more elsewhere. In the former shape the fourth label supplies at most one extra unit on a singleton. With twenty letters the bound is $20+10+6+1<38$. With twenty-one letters and only one remaining direction it is $21+10+3+2+1<38$. This leaves just the spatial shape $(9,9,2,1)$.

### The linear cover at $(9,9,2,1)$

Use four ordinary endpoint labels. The count $2f-21=17$ requires the $11$ column to occupy all four spatial directions. Indeed with at most three such singletons the bound is $9+4+1+2=16$ when all three occur and both leading directions are used. Omitting a leading one cannot increase this bound. After removing the full column the remaining spatial counts are $(8,8,1,0)$. At most four leading $12,13$ singletons, one $14$ and the one residual entry can contribute positively. Each contributes at most one, and five are required in total. The residual entry may instead be used in a triple of type $11$. Thus at most one negative unit is possible, from a singleton without a first head or a triple with one first head. The rest are doubletons with one first head. This also exhausts the weights used for the lowerings below, where label four is absent.

In the [replay](mixed.py) form the six simple raising maps on spatial and endpoint labels. Adjoin the pairing of heads one and four into the three-head target, discarding closed outputs. Its projection modulo first-head lowerings tests the true linear cover. Indeed the deleted boxes form the unique vertical two-strip and the map is nonzero on free generators by minimality and exactness. The pairing commutes with the middle raising $3\to2$, so no additional projection on those labels is needed. A vector mapping to zero must give an output in the span of $1\to2,1\to3$. For the target weights $(18,x,y)$ the columns to subtract are therefore all monomials of weights $(19,x-1,y)$ and $(19,x,y-1)$ with these replacements.

The [log](mixed.log) records the source count, raising rank, lowering count and rank gain for every $(19,x,y,1)$. All lowering columns are independent and the rank gain is the full source count. This proves injectivity over the rationals. It excludes the last possible higher differential into the required degree-zero terms. In particular the proof uses no injectivity assertion for a target with three different residual directions.

Run
~~~sh
python3 -IB mixed.py | cmp - mixed.log
python3 -IB mixed.py 997 | cmp - mixed.log
~~~
