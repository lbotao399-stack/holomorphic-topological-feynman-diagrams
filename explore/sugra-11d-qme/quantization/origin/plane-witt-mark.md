# A quadratic transverse argument reduces the plane bound to 61

At weight sixty in degree eleven the [alternating block bounds](plane-witt-blocks.md) reduce further to
$$
 \begin{array}{c|rrr}
 m&\text{previous bound}&\text{removed}&\text{remaining bound}\\\hline
 3&61&43&18\\
 4&481&438&43
 \end{array}
$$
In particular the plane coefficient at [order eighteen](generic-eighteen.md) has dimension at most $61$. The test is the first differential increasing the number $m$ of arguments of $q$-degree at least two. It excludes every single-position component with positive Witt degree after the translation. At $m=3$ one single-position component with no positive Witt arguments still has bound six. The other remaining terms have at least two positions.

## Marking one transverse argument

Use the [Cartan-relative complex](plane-witt.md) and write $T=L/(A\rtimes W)$. Denote its layer with $m$ transverse arguments by $C_m$, including the shift by $m$. The part of the differential increasing $m$ by one uses precisely the following brackets.
* Two transverse arguments give another transverse argument.
* A horizontal argument $A_\phi$, whose Hamiltonian has derivative $\phi(p)$, and $g(p)q^2/2$ give $-W_{\phi g}$.

Write $J$ for this part followed by restriction of the additional transverse argument to $g(p)q^2/2$. This is a cochain map of degree one, with the graded sign. Indeed this argument spans a submodule of $T$ with trivial $A$ action and Witt action $g\mapsto fg'-2f'g$. Its dual introduces one additional independent position, called the mark, with coefficient three in (4) of [the position calculation](plane-witt.md#separating-the-positions) and no divided differences. Denote the target layer with $m$ unmarked arguments and one mark by $C'_m$. A class surviving the first transverse differential must map to zero under $J$.

In each layer write $P(v)=\prod_{i=1}^m(v-x_i)$ using the positions of the $m$ unmarked arguments. Call an $A$ argument with derivative $P(v)\psi(v)$ a tail. Here $v$ is the polynomial argument in $A$. Inserting coefficients depending on $x_i$ means multiplication on the corresponding dual arguments as in [the moment calculation](plane-witt.md#the-preserving-differential). Let $F_s$ be the subcomplex of cochains vanishing on $s+1$ tails. On the associated quotient exactly $s$ tails are used and the remaining $A$ arguments take values in the remainder modulo $P$. Call those arguments active.

We have
$$
                            JF_s\subseteq F_{s+1}.                 \tag{1}
$$
For the bracket of a tail with an unmarked quadratic transverse argument, its own factor $v-x_i$ gives zero. Indeed multiplication by the input coordinate on either factor gives the same product function before the Witt input is evaluated. If the mark is used in the bracket with $A$, at most one tail has been removed. When an unmarked argument is replaced by the mark, the old and new position polynomials have a common monic factor $G$ of degree $m-1$. The remaining tail arguments are multiples of $G$ and hence have image of rank at most one modulo the old polynomial. This assertion holds over the position ring: reduce the other factor modulo the remaining monic linear factor. Alternation then allows at most one tail to become active.

For the bracket of two transverse arguments put their two positions equal after applying the one horizontal derivative of the Poisson bracket. The derivative may hit one of the tail polynomials. If the mark was fused with an unmarked argument, all undifferentiated tails are still tails. When two unmarked positions are fused at $x$, the new tail polynomial has two factors $v-x$ upon substitution. Even its differentiated version retains one of them. Thus all these arguments are multiples of the common factor consisting of $v-x$ and the other $m-2$ unchanged factors. This proves (1) also in this case.

## The first active degree

At fixed $s$ take the active $A$ differential first. Its degree zero cohomology vanishes by the action of $\phi=1$, multiplication by the nonzero polynomial $U=\sum_i u_i$ up to sign. Degree one is the full-collision component. Indeed the [Čech model](plane-witt-blocks.md#the-symmetric-moment-quotient) has a submodule supported at one position whose local cohomology is concentrated in degree one. The quotient has a finite filtration by the pieces on $b\ge2$ positions with local cohomology only in degree $b$. This comparison is equivariant for the Witt action, also with the independent mark. Equivalently the inclusion of the first active cohomology uses the truncation keeping all degree-zero cochains and the active cycles in degree one. Its quotient by the degree-zero cochains and their boundaries is the first active cohomology in degree one. This identifies the single-position term in the total complex without choosing an equivariant splitting.

Here is a distribution description of that term. A first active cocycle $\gamma$ satisfies
$$
   U\gamma(\phi)=\left(\sum_i u_i\phi(x_i)\right)\gamma(1).          \tag{2}
$$
Its class is determined by $\gamma(1)$ modulo $U$, since a multiple of $U$ can be removed by an active boundary. Conversely if a class modulo $U$ is annihilated by all moments, any polynomial lift gives (2) by division by $U$. This defines the active cocycle, including its values on the remainder basis. The coefficient ring of the Laurent variables is free over the $u$ polynomials. Thus after setting $U=0$ we may test orders by extending the $u$ coefficients to their fraction field.

Use the common center $x=\sum_i x_i/m$ and $m-1$ independent differences. Let $\ell$ count the derivative order in the differences, so a factor $y^{-1-j}$ contributes $j$. Over the indicated field the moments of orders $1,\ldots,m-1$ in the differences form a homogeneous regular sequence. Their only common zero is the origin by interpolation, since no proper nonempty subset of the $u_i$ sums to zero. Its quotient has highest degree
$$
                    h_m=(m-1)(m-2)/2
$$
by the complete-intersection Hilbert series. Duality with the all-negative monomials therefore gives $\ell\le h_m$. The filtration by order at most $\ell$ is stable under $W$. Indeed vector fields acting simultaneously preserve the diagonal ideal and multiplication by a difference lowers the order.

The degree of $\gamma(1)$ in $u$ is now $30-m+1+s$ since there is one active argument. Its center coefficient in (4) of the position calculation at order $\ell$ is
$$
            3m+(30-m+1+s)-1-(m-1)-\ell
                   =31+m+s-\ell .                                \tag{3}
$$
The subtraction of one comes from the action on $\phi=1$, using (2) with $\phi=f'$ and keeping the leading order. The $m-1$ difference distributions give the next subtraction. The tail divided differences have coefficient $m$ each with the center. Thus the multiplicities at this order are the [single-position multiplicities](plane-witt-blocks.log) at internal degree $h_m-\ell$. More explicitly, before adjoining the free tail variables both descriptions consist of a center Laurent module tensored with a finite-dimensional space. The moments in the differences and the centered moment ring are independent of the center. Comparing Euler weights on the kernel of center translation identifies the multiplicities, since distinct internal degrees have distinct weights in (3).

## The leading marked map

Pass in (1) from $s$ to $s+1$ tails. On cochains with at most one active argument, the bracket of two transverse arguments lowers the active count by one. It therefore does not contribute on the first active cohomology. In the bracket with $A$, using a tail against an unmarked argument gives zero as above. Using an active argument against the mark leaves too many tails. There is one further case to check.

Suppose the active argument is used against an unmarked transverse position, so that in the original cochain this position is replaced by the mark at $y$. The remaining tails are multiples of the product $G$ for the other $m-1$ original positions. The old polynomial is $G(v)(v-y)$. On reducing modulo it, the sole possible active input is a multiple of $G$. But (2) gives
$$
                         U\gamma(G)=u_yG(y)\gamma(1).
$$
Here $u_y$ labels the slot which is now the mark. Restricting that slot to $q^2$ sets $u_y=0$. Since $U$ is still a nonzero divisor in the remaining variables this term vanishes. Polynomial factors from the remainder division involve the positions alone and do not affect this argument.

It follows that exactly one tail is used against the mark. In the leading order in differences replace $P(v)$ by $(v-x)^m$. The other terms lower that order. After the [translation projection](plane-witt.md#translation-and-the-small-witt-calculation), set $x=0$ in the action on the remaining positions. This projection can be represented on cochains by one translation with center factor $x^{-1}$ and no term without the translation. Indeed the positive fields vanish to second order at zero and the bracket with the translation has no translation component. Since $m\ge3$, the inserted field is positive. The map acts identically on the multiplicity space in (3).

In positive Witt chains put
$$
              q_0=9-m-s,\qquad D=31+m-ms-\ell .
$$
The unmarked chain group has $q_0$ Witt inputs and $s$ alternating polynomial slots with monomials $v^j$. At total Witt weight $k$ the sum of their exponents is $D-k$. The marked chain group has $q_0-1$ Witt inputs, $s+1$ alternating slots, one mark, and the degree parameter $D-(m-1)$. For $e_i=v^{i+1}\partial_v$ the chain coefficient actions are
$$
 \rho_i(v^j)=(j+i+1+m)v^{j+i},\qquad
 \rho_i^{\rm mark}(v^a)=(a-2(i+1))v^{a+i}.
$$
The chain map from the marked group selects a tail $v^j$ and the mark $v^a$, deletes them and inserts
$$
                               e_{a+j+m-1}                        \tag{4}
$$
first among the Witt inputs, with alternating signs on the choice of tail. This is exactly the product $v^m v^j v^a$ in the new Witt argument. The two action coefficients add to $a+j+m-1-i$ as required by the Witt bracket. The action of the inserted field on a second tail of exponent $k$ has coefficient $a+j+k+2m$, symmetric in $j,k$, and cancels in the alternating sum.

## Detection before and after the filtrations

For every positive-Witt-degree contribution at one position in the [previous table](plane-witt-blocks.log), the [exact modular replay](plane-witt-mark.py) checks that (4) is onto on homology. It uses the bracket contraction of [the preceding calculation](plane-witt.py). In detail, each reduced cycle is lifted by successive applications of the negative primitive followed in the iteration by the action boundary. The code checks vanishing of the entire original boundary before and after (4). Projection back uses the same contraction, ordering the negative primitive before the next action. The sum of outgoing rank, incoming rank and additional rank from these marked cycles exhausts every unmarked chain space after contraction.

The preceding marked cohomology at positive Witt degree $q_0-2$ vanishes in each test, with negative degrees empty. These two modular checks imply injectivity on cohomology over the rationals. Indeed the mapping cone of the marked cochain map, shifting the target so it has the same degree, has zero cohomology in the immediately preceding cone degree by exactness. The unreduced cone has integer entries, so the modular rank bound proves this vanishing in characteristic zero.

We also check that passage to these tests loses no leading term through a primitive in another layer. The [first table of the replay](plane-witt-mark.log) gives zero cohomology in total degree eleven of the marked target on every block with tail count at least one for $m=4$ and at least four for $m=3$. These counts start at the least tested $s+1$ in the respective cases. The mark has its own position with coefficient three and no divided differences, and the degree in $u$ in the top active Koszul row is $29+s'$ for marked tail count $s'$. Thus the same block calculation applies directly. In the one-position block the ranks are checked separately for every order in differences. If there is no translation slot the Witt comparison already gives zero.

Consequently if a degree-twelve marked cocycle with at most $s+1$ tails is exact, its projection at $s+1$ is exact there. Indeed the quotient of larger tail counts has zero degree-eleven cohomology. The same argument with the quotient on two or more unmarked positions shows that exactness of a projected cocycle from the first active cohomology is detected in that cohomology. Finally the vanishing at larger orders in differences gives the same implication for a leading order $\ell$. This proves the required detection for (4).

For the dimension bound filter the unmarked kernel of the first transverse differential successively by the number of tails, the contribution from the first active degree, and the order in differences there. At fixed tail count its leading classes can be represented in that associated quotient. If the leading class belongs to the single-position image one can choose its representative in the active truncation above, lifting any change by a boundary before projecting. A zero projection just lowers the filtration. By (1) and the preceding detection, each surviving single-position term of positive Witt degree would give a nonzero marked image, which is impossible. The multiplicities in (3) times the removed dimensions sum to $43$ for $m=3$ and $438$ for $m=4$. This leaves the bounds at the start.

Run `python3 -IB plane-witt-mark.py | cmp - plane-witt-mark.log` in the same directory as the two preceding replays.
