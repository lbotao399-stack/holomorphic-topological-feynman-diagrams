# The second Clifford family at determinant ten

Use the [generator filtration](comparison.md). The gauge degree after the two spinors is $q=23-h$, with $50+h$ spatial derivatives at $h$ vector fields. On this family the preserved integer is $m+l$, odd, where $2m$ is the Clifford degree and $l$ the relative momentum order. We take gauge splitting first, retaining the cycles as spectators on their associated terms. Write $s,R$ for the numbers of two- and four-form currents and $q_c=2s+4R$. On the open paths the linear joining and the first-jet **exterior multiplication** are now taken together.

The transposed generator shape, resolution index and effective gauge degree are
$$
 (18+a,18+b,2+2m,2^b,1^{a-b}),\qquad
 i=2+a+b,\qquad q=17+m+e+q_c,
$$
where $a\ge b\ge0$ and $e$ counts path lengths in excess of one per path. It suffices to take the quotient $m\le6$. The omitted subcomplex has no term at $23-h$ on this page. All adjacent insertions inside the quotient satisfy the cutoff on $m-l$.

## Colour maps and their comparison

Use the [last-label construction](../spin-nine/second.md#the-last-even-label) with two even heads $U$, two odd tails $W$ and a last even line $Z$, in that order. Let $M$ be the tensor of paths. Form the coinvariants
$$
 N=(M_K)_P,\qquad K\colon U\longrightarrow Z,\qquad
 P\colon W\longrightarrow Z
$$
for the two even and the two odd replacements respectively. At $Z$ count $2m$ take the quotient by endpoint diagrams of third-row width less than two. These can enter only at $m=0$. The discarded diagrams are preserved under deletion of positions, and adding two boxes to them cannot give a target of third-row width four. The other four mixed replacements in either direction between $U,W$ act on this quotient.

At mixed highest weight and diagonal character $(\det U)^{17}$, identifying $W=U^*$, this gives precisely the shapes above, once each. Indeed, after the two head rows the odd labels take the first two columns, and the $2m$ occurrences of $Z$ fill the remaining third row. The head and odd weights are $(18+a,18+b)$ and $(a+1,b+1)$. Use the mixed cap $\Delta$ deleting a head and a tail with opposite signs in the two orders, followed by highest projection. The insertion test is
$$
                        X_{ZZ,i}\,\partial_{\zeta_i},
$$
where $X_{ZZ}$ is the exterior singleton and $\zeta$ is the relative momentum. These maps commute with the last lowerings in the graded sense, since $Z$ is in the radical of the cap and neither lowering acts on $Z$.

The insertion is the actual arrow up to nonzero scalar. For the test, dually remove two specified $Z$ labels on a highest tensor at the target. This commutes with the raisings and some pair gives nonzero extraction. By Pieri only the indicated source can occur. For the true insertion, [wedging on Tor](../spin-secondary.md#wedging-on-homology) from the scalar shape to exterior degree $2m+2$ factors through exterior degree $2m$ on alternation of the fresh labels. Only the corresponding second-family shape can be intermediate. Thus every two-label step is nonzero. All actual linear covers are nonzero by the same calculation.

Normalize the comparison by matching the insertions, successively for each $a,b$. The ratio of tested to actual cap at a fixed cover is then independent of $m$. Indeed both cap maps commute with adding a fresh pair, retaining the two specified **old** contracted positions. For the test this holds before path specialization, since neither new position enters the cap, and adjoining the pair respects the mixed highest projection. For the true map use the equation of the lift at linear Gram degree. Comparing the indicated old pair leaves precisely these composites. The actual composite is nonzero because testing the wedge on all fresh labels is injective on its irreducible source. This also proves the comparison if a tested cap coefficient is zero.

### Compatibility around a diamond

The adjacent-level forest for joining alone does not suffice when insertion is retained. The two products of cap ratios from $(a,b)$ down to $(a-1,b-1)$ agree whenever $a>b\ge1$.

To verify this, use the Gram differential before specializing to paths. Both the true differential and the tested contraction square to zero. For the latter the two orders of disjoint odd contractions cancel. The [symmetric-lowering quotient](../endpoint.md#taking-a-quotient-before-the-joining-map) computes the highest projection and preserves this identity. It remains to check that either individual two-step composite of true arrows is nonzero. The four removed boxes in the transposed diagram are
$$
          (1,18+a),\quad(2,18+b),\quad(a+3,1),\quad(b+3,2).
$$
They are pairwise incomparable. In the seminormal restriction to the four positions, a path specifying the two successive pairs has a nonzero vector with fixed assignment of boxes to the two pair blocks and the required interchange signs within each block. This is the composite before symmetrizing the two Gram factors, by successive Pieri restriction. The interchange of the blocks has a reduced word of length four crossing each member of one pair with each member of the other. Its projection onto the reversed block assignment is nonzero. Indeed all four adjacent exchanges are necessary, each has nonzero seminormal coefficient since the boxes are incomparable, and different internal orders have distinct outputs. The original assignment has zero projection there. Thus symmetrizing the Gram factors does not kill the composite. The two true composites are nonzero negatives, which proves the ratio identity even in the presence of zero test multipliers.

Here is a direct rank consequence. In the expansion of any square minor, two permutation terms use the same product of comparison factors. Superpose their matchings, traverse one forward and the other backward and collapse the insertion edges, which have factor one. This gives closed walks in the two-row lattice. The products on the forward and backward arrows of a walk agree. Split at repeated vertices and use induction on the area of a simple loop. At the leftmost vertex of its top row the two consecutive edges are a directed pair or the reverse of one. Replace them by the other two sides of the enclosed unit square. The diamond identity preserves the corresponding product. Backtracking contributes a common factor, and the remaining loops enclose less area. This argument never divides by a test multiplier. Thus the tested minor is the true minor times a common scalar. The rank lower bound holds for the combined test on every pair of consecutive degrees and in every spatial type.

## Three lowering calculations

Let $H_\ell$ be the mixed highest part of $N$ at character $(\det U)^\ell$ and $C_\ell$ the same character after quotienting by the three symmetric lowerings $L\colon U\to W$. Always keep the third-row quotient above. The [endpoint sequence](../endpoint.md) gives
$$
              0\longrightarrow H_\ell\longrightarrow C_\ell
                \longrightarrow H_{\ell+1}\longrightarrow0 .
$$
The insertion commutes with this comparison with the totalization signs. For $H_\ell$ use the effective index $q=\ell+m+e+q_c$. The last map raises that index by one. It suffices to test $C_\ell$ at the prescribed $q$ successively for $\ell\ge17$.

Use the three resolutions of the [order-nine calculation](../spin-nine/second.md#resolving-the-last-label).

1. Resolve the symmetric lowerings on $N$ by chains $\operatorname{Sym}^r L$. Higher homology vanishes since every contributing covariant summand has second head row at least $\ell$ and is free over the four odd mixed lowerings.
2. At fixed chain degree use the cochain resolution for $P$ on $M_K$. In degree $j\ge0$ take $Z$ count $2m+2+j$ and tensor with $\det P^*\otimes\operatorname{Sym}^j P^*$. The map into degree zero is the product of the two odd replacements.
3. At each fixed $j$ resolve $M_K$ by $\Lambda^k K$, $0\le k\le2$. The $K$ operators commute with $L$, the cap and insertion. The relation $[P,L]\subset K$ is needed only on $M_K$. No lift of the $P$ map through the $K$ chains is assumed.

In these terms the physical $Z$ count, the path excess and the budget for omissions and marks are
$$
 \begin{aligned}
 z&=2m+2+j-k,\\
 e&=q-\ell-m-q_c-j+r+k,\\
 \beta&=q-19-2(\ell-17)-q_c-j .
 \end{aligned}                                                     \tag{1}
$$
Indeed for original head and tail counts $u,w$ with $u-w=2\ell$ the physical counts become $u+r+k,w-r-2-j$. Subtract half the excess of physical heads over all other ends from $e+15$ to obtain $\beta$. It counts missing $U,U$ singletons plus the sum of $p-n_U$ over all remaining paths of length $p$ with $n_U$ head ends. This is nonnegative. The same bound on $\ell$ before introducing the chains follows directly from the original counts. Thus only $17\le\ell\le19$ can enter, with $j\le4-h$ at the tested degree.

We verify the slightly larger weights needed here. In the $P$ resolution let $\mu$ be the physical $U$ type and $\lambda$ the endpoint shape. Taking $K$ coinvariants at physical count $z$ retains the ordinary three-row type $(\mu_1,\mu_2,z)$, so $\lambda_3\le z+2$. When $\lambda_3\le\mu_2$ the lower skew block separates and $P$ acts there alone by [the branching calculation](../spin-nine/second.md#two-elementary-facts-on-the-colour-representations). It is free over both odd operations for third row at least two. At $2m=0$ removing the diagrams of smaller width is exactly what is needed for injection by the product. The cochain terms themselves have $z\ge2$.

For the injection at $2m$ one has $z\le12$ and $\mu_2\ge17$. To bound the required group by the cochain resolution it is enough to show exactness of its quotient by $N$ one degree earlier. This follows from the long exact sequence for that inclusion, taking $P$ first on the quotient. There $j\le3$, $z\le17$ and $\mu_2\ge\ell+1\ge18$ from the determinant factor. If $\lambda_3=z+2$, two odd boxes in row three already contribute $\det W$ to the physical odd type. Indeed in the ordinary branching skew diagram for the two odd labels those two boxes must be filled antisymmetrically. This raises the lower bound on $\mu_2$ to nineteen. Otherwise $\lambda_3\le18$. Thus the separated-block argument applies to every contributing summand. For the $K$ chain comparison we need positive homology one degree later. There $j\le5$ and the total last weight is $2m+2+j\le19$, whereas positive ordinary homology requires at least $\mu_2+2\ge20$ by the shifted three-row permutation. Here $\mu$ is the total head weight including the $K$ chains. These comparisons justify the bounds without requiring exactness at unbounded auxiliary weights.

## Removing the relative momentum

Work at fixed $j$, retaining the $K$ and $L$ chains. At fixed odd $m+l\ge1$ extend the columns to all $m\le m+l$ for which (1) makes sense. The added upper columns $m\ge7$ form a subcomplex, and the added lower columns $m<0$ form a quotient. Consequently the two extra groups to bound are the upper subcomplex at $q+1$ and the lower quotient at $q-1$. On each use the filtration by $m$ first and keep the spinor strip of length $l$. The [enumeration](secondary.py) below treats both. On the full extension take insertion first. The polynomial Koszul contraction of $X_{ZZ}$ against $\zeta$ leaves only $l=0$ and no $X_{ZZ}$. Its homotopy trades one singleton for one momentum, preserving the full weight pattern. The ideal of $X_{ZZ}$ is stable for the remaining operations. Now $m$ is odd.

The term $\beta$ bounds all three ranges. In the lower quotient $2m+2+j-k\ge0$ and $j\le3$ give $m=-1,-2$, with $l\ge1-m$. For the upper subcomplex at most ten $U,Z$ singletons and five $Z,Z$ singletons occur, and each further $Z$ end costs at least one. Hence $2m\le20+5$. In the physical calculation after contraction there is no $Z,Z$ singleton and $2m\le10+4$. These are bounds before any spatial tests. All filtrations are finite at fixed spatial weight.

## The marked differential

Remove the top product of the fifteen $U,U$ singletons, writing $H$ for the number of exterior omissions. The mixed columns consist of a scalar column and three traceless columns. The ordinary $U,U$ doubleton is the skew matrix $D$. Mark all paths except these singletons, the mixed $U,W$ columns and $D$. Give a mark cost $p-n_U$, including cost zero for a $U,Z$ singleton. The sum of the marked costs is $\beta-H$. Keep the least total marked cost first. Any differential preserving it must remove one $U,U$ singleton. On the $L$ chains this is multiplication by the [three exterior relations](../higher/kostant.md#the-exterior-quotient) and differentiation in the corresponding commuting variables. Filter next by increasing powers of the scalar mixed column, retaining first the part that does not create one. The scalar column supplies a free horizontal strip.

Use the [eight-dimensional skew calculation](../eleven-scalar/) on the remaining three columns. In addition to its usual marked action there is the $K$ action. Represent a $K$ chain generator by a length-zero mark with ends $W,Z$. It is odd. Replacing one end on an ordinary singleton by $Z$ gives the $U,Z$ singleton, multiplied by the omission and differentiated in this chain generator. It is precisely the one-end mark operation, up to a nonzero scaling of the length-zero mark. Indeed for each skew colour the symmetric head pair maps the dual head label of the chain to a head label of that singleton. This is the same symmetric two-by-two matrix as for replacing a tail in the joining. Its coefficient is nonzero already on two identical head labels. Similarly a physical $W,Z$ mark goes to $U,Z$ with one more jet. The $Z$ end never changes in these operations. The $P$ cochain factors are passive, carrying $\operatorname{Sym}^j W$ on restriction to $\mathrm{SL}_2$.

For the paired-row calculation set
$$
         d_0=q-\ell-m-q_c-j+k-\sum_{\text{physical marks}}(p-1).
$$
This equals the degree of $D$ minus $r$. The unmarked differential is the rectangular action on the symmetric algebra of the exterior square of five spatial and three traceless directions. A paired partition $\lambda$ of eight rows and an increasing list $i_0,\ldots,i_4$ of five positions, numbered from zero, give
$$
 \begin{aligned}
 H&=\sum_{t=0}^4(i_t-t),\qquad
 d_0=\sum_{t=0}^4\lambda_{i_t}-
            \sum_{t=0}^3\lambda_{2t},\\
 \alpha_t&=\lambda_{i_t}+t-i_t+3,\qquad
 \gamma_t=\lambda_{j_t}+5+t-j_t .
 \end{aligned}
$$
Here $j_0,j_1,j_2$ are the remaining positions. The spatial type $\alpha$ includes the determinant cube. In particular signed rows *before* restoring that determinant must be retained. The colour type is $\gamma$. Since $H\le5$ at the two edges as well, $i_0\le1$ and the first paired length is at most $N-2$ for target exponent $N$.

Take the further filtration by the number of odd ends on active marks. Its first differential on the rectangular cohomology is the [one-box Pieri differential](../eleven-scalar/#the-first-differential), acting also on the length-zero marks. It changes the shuffle by one adjacent exchange of equal paired lengths. The [rank calculation](secondary.py) uses the same spatial and colour normalizations. It encodes a physical mark by its length and numbers of head and last ends. The zero-length types with nominal last counts one and two distinguish a $K$ chain and the passive $P$ factor. Their powers are exterior and symmetric respectively. The invariant dimensions are checked independently by Weyl alternation with graded permutation symmetries.

## Spatial tests and ranks

Let $w$ be the spatial type after the physical marks and the potentials of the currents, before the scalar strip. For the two edges include also the $Z,Z$ singleton exterior column and retain the spinor strip separately. Every vector contributes a three-box potential column and a horizontal strip at target exponent $N=10+h$. The [receipt](secondary.log) uses the necessary horizontal Pieri conditions. In particular the upper subcomplex contributes nothing. The lower quotient can occur only at $h=3,m=-1$, with no currents and $w_1\le6$. Its five strips including scalar and spinor pass the [five-row test](transport.md).

In the physical calculation put $t=1+h+s+R$. With $h>0$ the width test applies if $w_{6-t}\le7$ using rows numbered from one. All terms with $h\ge3$ left over have $t\le5$ and $w_{6-t}\le8$, so the five-row test applies. At $h=0$ only $m=1,3$ remain, without currents. The low vector tests also require only $m=1$ without currents.

* At one vector, test a quadratic field. Its coefficient must have type $(11,10,10,10,8)$ by duality for the divergence-free quadratic. Use exponent eleven and the complementary type $(3,1,1,1,0)$, adding the scalar strip by horizontal Pieri.
* At two vectors the only exceptional type is $w=(10,10,8,8,8)$. For two quadratics the coefficient including the scalar strip has size forty-eight. Its first row is at most twelve by moving the two polarizations to the target. Interlacing with $w$ therefore forces $(12,10,10,8,8)$. Use exponent twelve, complementary type $(4,4,2,2,0)$ and the four-box scalar strip. This tests the entire putative coefficient type.

The ranks at both primes $1009,1013$ are
$$
\begin{array}{cc|rrr}
 h&m&\text{incoming}&\text{dimension}&\text{outgoing}\\\hline
 0&1&2&432&430\\
 0&3&0&10&10\\
 1&1&0&14&14\\
 2&1&0&0&0
\end{array}
$$
Each test is separate at fixed paired partition, character, spectator type and multiset of marked costs with last labels. The highest-vector dimensions agree with the characteristic-zero characters. Incoming images are reconstructed in the middle bases, and composition vanishes after the outgoing row projection. The modular ranks are lower bounds over the rationals by the [same pivot argument](../eleven-scalar/#rank-verification). Thus the middle cohomology in all four rows is zero.

This proves the needed gauge support bounds for the [filtered comparison](comparison.md#the-vector-cutoff). The only nonempty transport bounds with $h>0$ are on linear types after first taking the gauge differential. The formal-tail estimates are used as bounds on these same types by the exact sequences above. Run
~~~sh
python3 -IB secondary.py | cmp - secondary.log
python3 -IB secondary.py 1013 | sed '1s/1013/1009/' | cmp - secondary.log
~~~
