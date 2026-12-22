# Lifting the two-spinor equation at determinant order eight

Use the [two-spinor complex](clifford.md) at derivative weight $40+h$ with $h$ positive vector arguments. The skew gauge arguments are positive. Denote the kernel of formal Clifford evaluation in the actual half-spinor representation by $K$. We work modulo $f=m-l\ge7$, where $2m$ is the Clifford degree and $l$ is the order on the second spinor. Suppose $R$ is a degree-twenty-one element of $K$ and
$$
                              d_S R=0
$$
through vector degree six. Then $R=d_S Y$ through vector degree five with $Y$ of degree twenty in $K$.

In particular, lift the actual two-spinor coefficient to a formal coefficient $Z$, with its transpose condition. If $P$ is the given formal skew cocycle and $d_S Z+\beta P$ evaluates to zero through six vectors in this quotient, take $R=d_S Z+\beta P$. The [semidirect identities](spin-contact.md#why-the-identity-is-formal) give the required closure. Replacing $Z$ by $Z-Y$ gives the formal equation needed for the [contact reduction](spin-reduction.md). A reflection-odd pure remainder contributes only $m=7,l=0$ to the bracket substitution. The test uses the equation in degree six to control degree five.

## The graded kernel

Work at fixed $f\le5$, odd. Eliminate the momentum of the first spinor by integration by parts. At the associated graded the complex is at a point, and the second momentum $\zeta$ carries only the linear vector action. Use $E$ for the five-dimensional space of first-derivative symbols. The graded differential is
$$
                        d_g+\gamma+d_X .
$$
Here $d_g$ splits positive gauge letters, $\gamma$ lowers $m,l$ by one by inserting a gauge first jet in two exterior endpoint positions, and $d_X$ acts by transport at the point. We use the [Clifford derivation](clifford.md#the-filtration-by-symbol-order). At vector degree $h$ the gauge degree of interest is $q=19-h$. We first bound the $d_g+\gamma$ cohomology as a $GL(E)$ representation, then take vector cohomology. The only vector degrees needed for the bounds are $0\le h\le5$.

In the formal quotient with $m>8$ the kernel is the whole module. Filter this quotient by $m$ and take $d_g$ first. The $m$ paths are odd exterior words of lengths one, three and five, with at most five singletons, by the [open path calculation](README.md#the-open-paths). Thus $q\ge 3m-10$. Only $m=9$ is possible, with $h=0,2$ by parity. At $h=0$ there are either four or five singletons, at most five longer paths and at most one two-form current. At $h=2$ there are five singletons, four triples and no current. Represent each vector as a closed four-form. The spatial rectangle has width $8+h$ and height five. The initial width is at most seven in both cases, since all singletons give one exterior column. There are fewer than five horizontal strips from $\zeta$, current derivatives and vector derivatives. They cannot fill a new column of height five. This disposes of the quotient by $m\le8$.

## Resolving the covariants

For $0\le m\le8$ use the actual module of orthogonal covariants with values in $\Lambda^{2m}V$ for $\dim V=16$. Its minimal presentation over the Gram polynomial ring has free degree-zero term with generator $\Lambda^{2m}U$ on the auxiliary labels $U$. The kernel $K_m$ has the remaining terms of this resolution with homological degree lowered by one. We use [Sam, Snowden and Weyman, (4.2), §4.4 and Theorem 4.4](https://arxiv.org/abs/1209.3509) and the [same multilinear projections, tensor cobar calculation and endpoint transposition](README.md#the-open-paths) as for the trace kernel.

In the shifted sequence $(2m-8,-9,-10,\ldots)$ change the signs at $s$ entries $-8-j$ with distinct $j\ge1$, changing also the first sign for $s$ odd, and sort. The type-D length is the sum of the chosen $j$'s. Each positive selected magnitude contributes one sum-root inversion for every smaller absolute value, and no ordinary inversions remain after sorting. The first entry, of absolute value at most eight, contributes no such inversion. At the middle degree its sign is fixed by the even sign rule. Subtracting the shift gives the transposed endpoint shape. If $i$ is its resolution degree for $K_m$, half its size minus $i$ is
$$
                      m+8s+1+(8-2m)(s\bmod 2).
$$
The number of nonempty paths is half the size. Their excess $e$ is the sum of length minus one over the paths. The cycles contribute $q_c=2r_2+4r_4$ for the counts of two- and four-form currents. The effective gauge degree adds $e+q_c$ to the displayed integer. The case $s=0$ is the original free module. For $s\ge3$ the integer is at least twenty-five. The two needed families are therefore

| $s$ | Transposed shape | $i$ | Effective gauge degree |
|---|---|---|---|
| 1 | $(17+t,17-2m,1^t)$ | $t$ | $17-m+e+q_c$ |
| 2 | $(18+a,18+b,2+2m,2^b,1^{a-b})$ | $2+a+b$ | $17+m+e+q_c$ |

Here $t\ge0$ and $a\ge b\ge0$ index partitions. A ring entry has degree two in the auxiliary labels. All maps below use the actual resolution with this grading.

### Separating the first family

The first family alone is a subcomplex of the resolution. Its differential is linear in Gram entries, and minimality precludes any other target, including at $m=0$ where both families have equal size at equal $i$. In that case a second-family target at $i-1$ has second row at least eighteen and cannot be contained in the first-family source. The unique linear outgoing map at every positive $t$ is nonzero by exactness and minimality.

The map inserting two fresh skew endpoints lifts on this subcomplex. Before taking the multilinear component it is the Gram-linear map on the exterior generators that removes two alternating entries and pairs them with the fresh skew pair. It preserves the kernels by the corresponding orthogonal contraction. Lift it equivariantly between the free resolutions, tensoring the source with the alternating fresh pair. Such lifts exist by projectivity and complete reducibility in each finite polynomial degree. On the first family the target has exactly the input size plus two. A second-family target at the same $i$ would be larger except when $m=1$. In that case its second row is at least eighteen against fifteen in the input. Thus the lift is scalar on a unique Pieri map, adding two boxes to the second row after transposition, with no Gram coefficient.

At $t=0$ this map is nonzero. The defining relation alternates seventeen entries, pairing $17-2m$ of them with fixed entries and wedging the remaining $2m$. Contracting with the fresh pair gives the next relation with two more fixed entries, up to a nonzero multiplicity. This alternating relation is nonzero formally by the distinct matching monomials. At larger $t$ commute the lift with the nonzero first-family differential. The preceding lift, tested on all fresh pairs, is injective on its irreducible generator by equivariance and remains so over the Gram ring. Induction proves nonvanishing. Two successive insertions on the generator are symmetric in the fresh pairs, since the four added boxes lie in the same row. The odd first jets make their sum zero. The insertion also commutes with the splitting of earlier slots, and the inserted first jet has zero positive gauge differential. This gives a complex with the usual totalization signs and a chain map from the first family to the actual kernel for $d_g+\gamma$.

Filter its mapping cone by $m$, so only $d_g$ and the resolution differential remain. At each $m$ this cone is quasi-isomorphic to the full resolution modulo the first family. Indeed replace the kernel in the cone by its full resolution, using the inclusion of the first family followed by augmentation. The degrees in the quotient are the original $q_{\rm letters}-i$, with no extra shift. The [second-family proof](spin-secondary.md) gives zero in the degree and spatial types in question. Consequently the first family surjects onto the required kernel cohomology. We need only upper bounds on that first family.

## The first-family symbol differential

Take $d_g+\gamma$ before the resolution differential. Here taking the path cohomology and then the first-jet insertion computes the full first step. Project every nonempty path to its exterior first-jet word, and project the cyclic complexes onto cohomology by any equivariant splitting. These maps are quasi-isomorphisms for $d_g$ and commute with insertion of a new singleton. Filtering by $l$ gives the comparison for $d_g+\gamma$.

Use even head labels $1,2$ and one odd label $\tau$ for the transposed endpoint types. The [tensor highest-weight argument](determinant.md#the-two-colour-spaces) in the order $1,2,\tau$ gives weights $(17+t,17-2m,t)$. On the path algebra write $X_{11},X_{12},X_{22}$ for the three odd singleton columns and $B_1,B_2$ for the commuting mixed singleton columns. The indices of these columns take values in the five directions of $E$. There is no singleton with two equal odd ends.

The following small enumeration uses only necessary conditions, before applying any raising operators. For longer paths list their lengths $k=2,\ldots,5$ and their two labels, using graded skew endpoints for even $k$ and graded symmetric endpoints for odd $k$. If their counts of $1,2,\tau$ are $i_1,i_2,i_\tau$, and the three singleton powers of $X$ are $x,y,z\le5$, then
$$
 \begin{aligned}
  2(x+y+z)&=34-2m+i_\tau-i_1-i_2,\\
  \deg B_2&=17-2m-i_2-y-2z,\\
  e+q_c&=2+m-h .
 \end{aligned}
$$
The spatial columns have lengths $x,y,z$, the longer path lengths, $r_2$ copies of two and $r_4+h$ copies of four. Add horizontal strips for $B_2,\zeta$, and $1+r_2+r_4+h$ further strips for $B_1$ and the current and vector derivatives. The last group has fixed total size by the rectangle $(8+h)^5$. Each strip has length at most $8+h$. After deleting $j<5$ strips by Pieri, the sum of the first $5-j$ rows must still be $(5-j)(8+h)$. A column of length $k$ contributes at most $\min(k,5-j)$ to this sum. Applying these bounds gives the following [necessary conditions](spin-rank.log).

* Every candidate has $m\ge3$.
* At $l=1$ and $m<6$ the only possibility is $m=4,h=4,e=2$ with no cycles.
* At $l=0$ only $m=5$ and $h=3,4,5$ remain. The path excesses are $2,3,2$ respectively. Only $h=3$ has a cycle, a single two-form current.

### Positive symbol orders

We prove exactness at $l>0$. Change the auxiliary order to $1,\tau,2$. Applying the replacement $2\mapsto\tau$ to a highest vector in the former order gives a highest vector in the new order. Its reverse followed by this operation acts by the sum of the old $2,\tau$ weights, which is positive. This proves the identification by the matrix-unit relations. The weights now are
$$
              \lambda(l)=(17+t,\ t+1,\ 16-2(f+l)).
$$

Dualize the insertion complex, using the transpose action on the dual so that weights stay in the displayed convention. With factorial pairings on symmetric powers, a test differential in the dual is
$$
                   D=\zeta_i\,\partial_{X_{22,i}},
$$
where the derivative pairs the same first-jet direction. It increases $l,m$ by one. Indeed, retaining the two last labels on a removed singleton commutes in the graded sense with every raising operator. Between the two indicated endpoint shapes, extracting the two labels has Pieri multiplicity one. As in the [cover comparison](determinant.md#which-joining-map-is-tested), this evaluation on highest lines gives the actual arrow up to a scalar depending only on the endpoint shapes, possibly zero in the test. The tested rank is therefore a lower bound for the true rank. There is one such arrow at fixed $t,m,l$. Exactness of the test suffices.

Let $A,B,C$ replace $2\mapsto1$, $\tau\mapsto1$, $2\mapsto\tau$ respectively. The last two operations are odd, with $\{B,C\}=A$. Take their cochain complex on the full path space at the displayed weights, using an odd variable $u$ and commuting variables $v,w$ of the opposite root weights. Its differential is
$$
                      uA+vB+wC-vw\,\partial_u .
$$
In degree zero it computes the required simultaneous kernel. It reduces to $vB+wC$ modulo $vw$, with no $u$. Indeed the projection has acyclic kernel. Subtract a boundary of the form $d(-u\,g)$ to remove a component $vw\,g$, and a closed remaining $u$ component is zero. Thus in degrees $j\ge2$ there are just the separate $B,C$ cohomologies at weights shifted by $j$ times the corresponding root. In degree one, when these separate cohomologies vanish, the answer is the original weight space modulo $\ker B+\ker C$. This follows by writing the two closed coefficients as $B$ and $C$ of two primitives and identifying simultaneous primitives.

On the full path space both separate cohomologies vanish at all required weights. The anticommutator with the opposite matrix unit is the sum of the two linked weights, positive and unchanged by the root shift. The degree-one quotient vanishes when the first head weight exceeds the second. Indeed the ordinary $\mathfrak{sl}_2$ raising $A$ surjects onto every positive weight and its image belongs to $\ker B+\ker C$.

Use the two filtrations of this cochain complex with $D$. At fixed $f,t$ allow $l$ to run from zero, even if initially $f+l<0$. This only adds artificial columns below the needed $m\ge3$ and does not affect degree-zero cochain exactness at those $m$. Above $m=8$ the degree-zero weight space vanishes. The complexes at fixed path excess, spectator content and total spatial weight are finite. Taking the raising cohomology first, no higher arrow can leave cochain degree zero. An incoming higher arrow to column $l$ from degree $j\ge1$ would start at column $l-j-1$. For $j=1$ the head weight difference there is $2m-3+t>0$. For larger $j$ the two separate cohomologies vanish. So any surviving degree-zero $D$ class at $l$ must survive to total degree $l$.

Take $D$ first instead. Its cohomology has $l=0$ and no $X_{22}$, by the polynomial Koszul contraction exchanging $\zeta$ and $X_{22}$. The contraction preserves the indicated weight pattern. Write $R_0$ for this subspace. It is stable under the raisings. The opposite of $B$ also preserves it, so the separate $B$ cohomology still vanishes. For $C$, on singletons the pair $X_{12}\mapsto B_1$ contracts, leaving only $X_{11},B_2$. On longer paths the opposite replacement contracts every positive combined $2,\tau$ weight. Accordingly only longer $11$ paths of odd length can remain, as well as cycles.

At cochain degree $j=l>0$ the $w^j$ coefficient has weight
$$
                         (17+t,\ t+1+j,\ 16-2m+j).
$$
The $2,\tau$ counts must coincide from the $B_2$ factors. Thus $t=15-2m$. At most five $X_{11}$ occur, and each other pair of first-head ends costs at least two excess letters. Hence $e\ge7+t$. Together with $e+q_c=2+m-h$ this forces $m=7,t=1,h=0,1$. At zero vectors the right-hand side is odd, impossible. At one vector there must be five singletons of type $11$, four triples and no current. The initial width including that vector is at most six and two horizontal strips cannot give $(9^5)$.

For $j=1$ it remains to exclude the quotient by $\ker B+\ker C$ on $R_0$. The two columns $X_{11},X_{12}$ form an ordinary doublet for the raising $A$, up to one fixed first label per singleton. All other factors carry the full head action. Removing the fixed labels reduces the head difference $2m-1+t$ by at most ten. Hence $A$ still surjects for $m\ge6$. In the only smaller candidate $m=4,h=4,e=2$, the required weight at column zero has second head count ten. Longer paths supply at most two copies of either head. Since $X_{11},X_{12}$ contribute at most fifteen first labels, the first count $17+t$ requires at least $t$ copies of $B_1$. There are only $t+1$ tail labels, so at most one $B_2$. The second count is at most $5+2+1=8$. This excludes the quotient and proves exactness at every positive order.

### The two excess-two cases

Return to the original auxiliary order $1,2,\tau$ at $l=0,m=5$. Write $\Xi$ for the product of the five $X_{11}$ and the five $X_{12}$, and $D_{ij}$ for the commuting $12$ doubleton, skew in $i,j$. At $h=3,5$ the only distributions are
$$
                     \Xi D^2 B_1^t,\qquad
                     \Xi X_{22} H_{11,3} B_1^t ,
$$
where $H_{11,3}$ is a triple with labels $11$. We suppress spatial indices and the spectator current at $h=3$. The second distribution is in the image of insertion from $m=6,l=1$. Delete $X_{22}$ and give its spatial label to $\zeta$. This is a highest vector, since raising a mixed singleton meets a saturated column, and the same holds after reinserting $X_{22}$. Adding two second-row labels and projecting is the nonzero Pieri component whenever the resulting vector is nonzero. Thus every remaining class is represented by $\Xi F(D,B_1)$.

Use the first resolution differential on these classes. For $t>0$ retain the coefficient with a single $X_{12}$ missing, all $X_{11}$ present, three $D$'s and $t-1$ columns $B_1$. This sector is reached by joining $X_{12}$ with $B_1$, removing the first head and the tail. Vanishing modulo the insertion image implies
$$
                  D_{ij}\frac{\partial F}{\partial B_{1,j}}
                                  = B_{1,i} W                         \tag{1}
$$
for a common polynomial $W$. To check the projection, take the mixed cap pairing head one with the tail and use the highest quotient by lowerings. The unprojected insertion from higher $m$ adds $X_{22}$, absent in this coefficient. A lowering can reach the coefficient only by replacing head two in $X_{12}$ by the tail in an initially saturated product. Replacing a first head instead leaves an $X_{11}$ hole, produces $B_2$ or supplies $X_{22}$. A lowering on a doubleton cannot produce a $12$ doubleton from an allowed pair of higher weight. These statements also cover ordinary head lowering, since creating another $X_{12}$ from $X_{11}$ with $X_{11}$ still full would require six $X_{11}$. The selected cap has exactly one orientation of the two unlike ends of $X_{12}$ that pairs the first head with the tail. The remaining $21$ pair gives the displayed skew matrix up to a nonzero common sign. Both the test cap and the test insertion factor through the respective Pieri projections. For the insertion the component adding two second labels is nonzero before applying it to paths, by the highest example above, or by projecting a row filling. Hence a true relation implies (1), independently of the two edge scalars.

For the signed deleted Pfaffians $P^i$ of the generic five-by-five skew matrix one has $P^iD_{ij}=0$. Since $P^i B_{1,i}$ is nonzero, $W=0$. The [Pfaffian argument](nineteen.md#translation-generators) gives
$$
                     \partial_{B_{1,i}} F=P^i c(B_1).
$$
Indeed the Pfaffians are relatively prime and already have the whole degree two in $D$. Commuting derivatives in two distinct directions and using linear independence of the corresponding Pfaffians gives $c$ constant. Thus only $t=0,1$ survive. The corresponding spatial types are bounded by
$$
 \begin{aligned}
       (\det E)^2\operatorname{Sym}^2(\Lambda^2 E)
       &=S_{(4,4,2,2,2)}E\oplus S_{(3,3,3,3,2)}E,\\
       (\det E)^2\langle P^i B_{1,i}\rangle&=(\det E)^3 .
 \end{aligned}
$$
At $h=3$ the current and three vectors bring the initial width to at most eight. Their four derivative strips cannot fill $(11^5)$. At $h=5$ retain the three displayed types.

## Vector cohomology

The gauge page of $K$ at the point is therefore needed only for $h=4,5$. The bounds are on representations before taking $d_X$. Filter by spatial degree on the gauge and spinor coefficients. Nonlinear vector fields lower this degree on coefficients, so the associated action is just the linear action. For each coefficient shape $\mu$, padded to five rows, the required vector highest weight in the momentum convention is
$$
                      (8-\mu_5,8-\mu_4,8-\mu_3,8-\mu_2,8-\mu_1).
$$
We use [the point character and bracket calculation](../compatibility.md#dimension-independent-of-the-differential) with this weight. For the relative calculation the vector arguments have order at least two. Four vector slots allow at most four positive rows by the momentum Cauchy rule, and total negative size at most four by the polarizations.

### Four arguments

Use all six distributions in the [enumeration](spin-rank.log) without any further joining or highest constraints. Multiply the exterior columns for the three singleton powers and each longer word by Pieri, then include the two horizontal mixed strips. The first mixed strip has length at most twelve. This gives 141 nonzero relative sectors. Each has four positive entries and at most one negative entry. On these sectors the dimension and outgoing rank are both $14743$ in total, with equality separately in each sector. The rank test is the [same bracket test](../pairrank.cpp) with the independent-momentum option also enabled for a single external coordinate at four arguments. In that option $A p_4=s A p_0$ and $Y_1=p_4-s p_0$, omitting the second external coordinate in the [polarization formula](../compatibility.md#polarization-tests). No incoming rank is needed. The additional absolute cohomology possibility is linear-field degree three times nonlinear degree one. The latter requires just a quadratic generator, since the [nonlinear algebra is generated by quadratics](../compatibility.md#reducing-to-a-point). Even before the relative cuts the fifth row of each coefficient is at most three by the column and horizontal strip rules. Thus the first required entry is at least five, excluding this possibility.

### Five arguments

All five entries of each required vector weight are positive. This excludes all contributions from fewer than five nonlinear slots. The [bracket test](spin-five.cpp) gives the following ranks at each of the two primes $997,1009$.

| Vector weight | Relative dimension | Test columns | Outgoing rank |
|---|---:|---:|---:|
| $(6,6,6,4,4)$ | 399 | 650 | 399 |
| $(6,5,5,5,5)$ | 52 | 65 | 52 |
| $(5,5,5,5,5)$ | 13 | 13 | 13 |

Here are the test polynomials. Take momenta $p_i$ and polarizations $X_i$ with $p_i(X_i)=0$, numbering the initial five slots $0,\ldots,4$. In each product use the contraction $p_{g(i)}(X_i)$ at every slot for a function $g$ with no fixed point. There are thirteen such functions up to relabeling. Multiply by the determinant of the five momentum columns to the power of the smallest weight entry. In the first row append two leading three-row minors with their column labels in any of the fifty semistandard tableaux of shape $(2,2,2)$. In the second append one leading entry in any of the five columns. Alternate the five slots. These are genuine highest polynomials and every slot has order at least four.

Insert a sixth field with momentum $t p_5$ and take the coefficient of $t^2$ in the outgoing differential. Only brackets involving that field survive. Replace the $k$th momentum and polarization by
$$
          p_k+t p_5,\qquad p_k(X_5)X_k-t p_5(X_k)X_5 .
$$
Restoring this bracket to position $k$ cancels the position-dependent sign. At most two powers of the original $p_k$ can be lost, so every surviving term has the required Taylor cut. This is a test of the relative differential. The [calculation](spin-five.cpp) uses integer perpendicular representatives, evaluating these substitutions modulo $t^3$ at 439 choices. Each pivot modulo a prime is a lower bound on rational rank. The [replay](spin-rank.py) compares to the exact Weyl character dimensions. No independence of the test columns is assumed.

## Returning to the filtered equation

At each $f$ take the lowest remaining vector component of the cocycle. Its class on the $d_g+\gamma$ page is vector closed by the next component of the cocycle equation. The preceding calculation gives a vector primitive on that page, including at degree five where closure uses degree six. Lift the primitive by a $d_g+\gamma$ cocycle, subtract its total differential and remove the resulting gauge boundary in that component. Continue in increasing vector degree through five. Then lift the primitive from the $f$-graded kernel and proceed to the next $f$. Evaluation and the transpose projector respect the filtrations, and every filtration is finite at fixed derivative weight. This proves the stated lifting assertion. It does not require vector cohomology at degree six.

Run the two tests from this directory with
~~~sh
python3 -IB spin-rank.py | cmp - spin-rank.log
python3 -IB spin-secondary.py | cmp - spin-secondary.log
python3 -IB spin-secondary.py 997 | sed '1s/997/1009/' | cmp - spin-secondary.log
~~~
