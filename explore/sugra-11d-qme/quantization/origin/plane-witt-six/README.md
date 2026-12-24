# Vanishing in degree eleven at weight sixty

For the Lie algebra $L$ of formal Hamiltonians in $p,q$ modulo constants, give a homogeneous Hamiltonian of degree $j$ weight $j-2$. With $E=-pq$, the result is
$$
 H^{11}(L,E)_{60}
 =H^{11}(L,\mathfrak{sl}_2)_{60}
 =H^{11}(L)_{60}=0 .
$$
This removes the last plane factor on the [nonresonant open at order eighteen](../generic-eighteen.md). The [normal tensor](../normal-eighteen.md) can be nonzero on its own.

## The finite comparison

Use the [filtration by transverse arguments](../plane-witt.md) of $q$-degree at least two. By the [incoming ranks](../plane-witt-incoming.md), only the layer with three such arguments can still contribute. We compute with chains dual to this layer, using the [marked quadratic argument](../plane-witt-mark.md). An unmarked slot is allowed any $q$-degree at least two. The mark, when present, has $q$-degree two.

Write $C_{\ge s}$ for the chain subcomplex with three unmarked transverse slots and at least $s$ tails. A tail is a horizontal argument whose derivative is divisible by the position polynomial of the three slots. Use $M_{\ge s}$ for chains with one additional mark, still forming this polynomial from the three unmarked positions only. The first transverse boundary, with one input thus marked, gives
$$
              J:(M_{\ge5})_{j+1}\longrightarrow(C_{\ge4})_j .
$$
This follows by duality from the [tail bound](../plane-witt-mark.md#marking-one-transverse-argument). A bracket with a horizontal input either removes one tail against the mark or exchanges the mark with an unmarked slot. In the exchange the two position polynomials have a common quadratic factor, so at most one tail becomes active. For a transverse bracket the same statement holds after differentiating the polynomial factors before fusion.

We prove at prime $251$
$$
 \begin{aligned}
 \dim H_{11}(C_{\ge5})&\le18,&
 \dim H_{11}(C_{\ge4}/C_{\ge5})&\le24,\\
 \dim\ker[H_{11}(C_{\ge5})\to H_{11}(C_{\ge4})]&\ge1,&
 H_{11}(M_{\ge5})&=0,\\
 \operatorname{rank}[H_{12}(M_{\ge5})\to H_{11}(C_{\ge4})]&\ge38 .
 \end{aligned}                                                     \tag{1}
$$
The exact sequence for inclusion of the five-tail subcomplex and the first three bounds give at most $18-1+24=41$ dimensions for the middle homology of $C_{\ge4}$. Shift $M$ down by one in chain degree. By the last two tests, homology of the mapping cone in degree eleven has dimension at most $41-38=3$. The unreduced finite chain spaces have bases over the integers localized at $251$. Tail division is monic and alternation splits by averaging. All changes of monomial basis below use units at that prime. Both boundary ranks on the full cone can only increase on passing to the rationals. Thus the same cone bound holds there.

Dually the marked kernel in the quotient retaining at least four tails has dimension at most three. The kernel of the full first transverse differential injects into it. Indeed a class mapping to zero can be represented on at most three tails by the cohomology exact sequence. Such a survivor was excluded by the [one-position](../plane-witt-mark.md) and [two-position](../plane-witt-pair.md) calculations. The [incoming differential](../plane-witt-incoming.md) already supplies three independent classes in the kernel over the rationals. Hence the quotient is zero. This proves vanishing relative to $E$. The [linear field comparison](../plane-witt.md) gives the quadratics-relative assertion and the [degree-eight vanishing](../../planar-later.log) removes the other possible row for absolute cohomology.

## Eliminating the two translations

We give a chain model for (1) that also works over the test field. Let $A_\phi$ denote a horizontal Hamiltonian with derivative $\phi(p)$, and $W_f=-f(p)q$. For $i\ge1$ write $e_i=W_{p^{i+1}}$. Use the two translations $W_1=-q$ and $A_1=p$, where the subscript $1$ denotes the constant polynomial. For a transverse slot encode $p^a q^{c+2}/((c+1)(c+2))$ by $x^a y^c$. This is $c!$ times the transverse monomial in the [moment calculation](../plane-witt.md#the-preserving-differential), so the vertical translation acts on $y^c$ by ordinary differentiation. The mark has basis $p^zq^2/2$.

In each layer use the boundary preserving the transverse count. The translations act on the three slots by the sums of derivatives in their $x$ and $y$ variables, and on the mark by horizontal differentiation alone. On the remaining horizontal and Witt arguments take their brackets projected away from the translations and $E$. These two actions commute. For example, on $e_i$ the first lowers the index with coefficient $i+1$, omitting $E$ at $i=1$, and the second gives $-(i+1)A_{p^i}$. Either order gives $-i(i+1)A_{p^{i-1}}$ with the constant omitted.

Distinguish unmarked slot zero with variables $x_0,y_0$. Filter by the number of positive horizontal and Witt arguments. The boundary preserving this number uses only the translations. Its homology is concentrated on the row containing both translations, with coefficients invariant under the two simultaneous actions. Indeed use differences to slot zero and transport the positive arguments by the negative translation. Then the operators are ordinary derivatives in $x_0,y_0$. Each has a polynomial primitive and only the constants as kernel in its own variable. All degrees needed here are below $251$, including the primitives, since the total exponents of $p,q$ are each $30+j$ in chain degree $j$. Taking the homogeneous Cartan-relative summand is exact. The change preserves the lower bound on tails. Simultaneous horizontal translation carries each position polynomial to the shifted polynomial. The vertical action on a positive Witt argument can introduce another horizontal argument.

Order the remaining arguments as positive Witt fields, horizontal arguments, the three transverse slots, then the mark if present. A translated chain is recorded by its coefficient at $x_0=y_0=0$. To restore it, use the differences in the other slots and mark, and apply
$$
 \begin{aligned}
 e_i&\longmapsto W_{(p-x_0)^{i+1}}+(i+1)y_0 A_{(p-x_0)^i},\\
 A_\phi&\longmapsto A_{\phi(p-x_0)} .
 \end{aligned}                                                      \tag{2}
$$
In this formula omit constants in horizontal derivatives and constant and linear terms in Witt coefficients. The two translations are already present and the linear Witt field is $E$. In particular the restored tail has the full product over shifted positions.

For the preserving boundary this invariant lift is a chain inclusion. Brackets among positive arguments in that boundary cannot create a translation. Evaluating the coefficient of the two translations at $x_0=y_0=0$ is also a chain projection. Indeed the positive action on slot zero has a factor of its horizontal variable. Thus to compute $J$ on homology one lifts a marked cycle, takes the transverse boundary and applies this projection. Brackets removing one of the translations give no term with both present. Permutations of the unmarked slots are effected by (2) and return to the chosen origin. The input cycles will be alternating. The projection in the output uses a distinguished slot. On homology it is inverse to the inclusion of simultaneous invariants, which commutes with permutations. Thus its image represents the required alternating class in ordered homology. We can test independence against all boundaries on ordered slots since the alternating complex splits.

## The preserving boundary and active ranks

Write $x_1,x_2,y_1,y_2$ for the remaining differences and
$$
                         P(v)=v(v-x_1)(v-x_2).
$$
Use the active arguments $A_v,A_{v^2}$ in that order and tails $A_{P(v)v^r}$ with strictly increasing $r$. Let $s$ be the tail count, $k$ the number of active arguments, $q_0$ the number of positive Witt arguments and $m'=0,1$ the number of marks. In the absence of a mark set its horizontal exponent $z=0$. A degree-$j$ chain has
$$
 \begin{aligned}
 j&=5+m'+s+k+q_0,\\
 \deg_y&=28+s+k-m',\\
 \deg_x+z+\sum_{\rm active}i+\sum_{\rm Witt}i+
          \sum_{\rm tails}(3+r)&=34+m' .
 \end{aligned}                                                     \tag{3}
$$
Here $i$ denotes the exponent of an active derivative or the index of a positive field according to its summation domain. These equations follow by counting the exponents of the two original variables, including the translations. In particular seven tails are impossible.

At fixed positive fields and tails the active boundary deletes active argument $i$ and acts by
$$
                       x_1^i\partial_{y_1}+x_2^i\partial_{y_2}.
$$
Use the usual alternating deletion sign, including the preceding fields. The two operators preserve the combined degree $l=\deg_x+\sum_{\rm active}i$ after deletion. At $u=28+s-m'$ the [active elimination](core.hpp) checks all 43 systems in (3), allowing $0\le l\le34+m'-3s-\binom s2$. In active degree zero the quotient has dimensions $u+1,u$ at $l=0,1$ respectively and vanishes beyond them. At degree one it has dimension three for $l\ge2$ and zero below. Active degree two is zero.

Take the remaining Witt boundary at fixed $s$. A positive $e_i$ acts on transverse coefficients by
$$
  \sum_{j=1}^2
   \left(x_j^{i+1}\partial_{x_j}
    -(i+1)x_j^i(y_j\partial_{y_j}+2)\right).
$$
It raises the exponent of the mark by $i$ with coefficient $z-2(i+1)$. The action on an active $A_{v^h}$ is $(i+h+1) A_{v^{i+h}}$, followed by polynomial division by $P$. On a tail of exponent $r$ its action on the quotient polynomial is
$$
 (r+i+4)v^{r+i}
   +\sum_{j=1}^2\sum_{\nu=1}^i x_j^\nu v^{r+i-\nu}.
                                                                    \tag{4}
$$
These are the terms in the [position action](../plane-witt.md#translation-and-the-small-witt-calculation) before contracting the positive Witt bracket.

In active degree zero filter by $x$ degree. At zero and one the residual positive action uses just the first term of (4) and the mark action. On the associated pieces permutations act on the two pairs of differences by the ordinary change of anchor. The lower positive-field terms in (2) increase $x$ degree or change the active or tail count. At degree one use
$$
 x_1y_1^cy_2^{u-c}
       =-\frac{u-c}{c+1}x_2y_1^{c+1}y_2^{u-c-1},\qquad x_2y_2^u=0
$$
in the quotient, taking the right side as zero when $c=u$. The [first test](checks.py) alternates these monomials over the six permutations to obtain the multiplicities. It takes the horizontal polynomial degree for the positive Witt complex from (3) after subtracting the $x$ degree.

In active degree one take a pair of slots $i,j$ and denote the singleton by $h$. At $l\ge2$ representatives for the three directions are
$$
 (A_{v^2}-(x_i+x_j)A_v)\,
 (y_i-y_j)^{u+1}
 \left(x_h-(x_i+x_j)/2\right)^{l-2}.
$$
The active boundary vanishes by the difference of squares. To detect the pair $0,1$ set $x_1=0$ and send $\alpha A_v+\beta A_{v^2}$ to $\alpha+x_2\beta$. This kills the active boundaries and the other two directions. The other pairs follow by permutation. The alternating multiplicity is one for $u+1$ odd and zero otherwise. In the test at $s=4$ the detector gives the same positive action as for [a pair and a singleton](../plane-witt-pair.md). For example the shift on a singleton monomial of exponent $a=l-2$ has coefficient
$$
                   a-2(i+1)+(i+3)+s=a+1-i+s .
$$
Here $i+3$ comes from reducing the action on $A_{v^2}$ modulo $P$ at $x_1=0$. In the sum over the two positions in (4) only the singleton's positive powers remain.

The tests use the full positive Witt boundaries, with $\ell$ the $x$ degree for active count zero. In the table each entry $N-r_{\rm in}-r_{\rm out}$ is before multiplying by the alternating multiplicity.
$$
 \begin{array}{cccc|r|r}
 m'&s&k&\ell&N-r_{\rm in}-r_{\rm out}&\text{multiplicity}\\\hline
 0&4&0&0&451-218-231&5\\
 0&4&0&1&346-157-187&5\\
 0&4&1&-&797-552-241&1\\
 0&5&0&0&60-36-23&6\\
 0&5&0&1&42-23-18&6\\
 0&6&0&0&1-1-0&5\\
 0&6&0&1&1-0-0&6\\
 1&5&0&0&113-113-0&5\\
 1&5&0&1&83-83-0&5
 \end{array}
$$
At $s=4$ these bounds add to $5(2+2)+4=24$. At $s=5,6$ they give $6(1+1)+6=18$. The marked terms vanish. These are first bounds since we took active homology before Witt homology and used only the indicated associated pieces.

## The full marked map

For the remaining ranks keep all terms of the preserving boundary and of $J$. Use zero-based bracket positions $i<j$, sign $(-1)^{i+j+1}$ and the result first. In the transverse boundary of a marked chain take the following pairs.

* An $A_\phi$ and a quadratic slot $g(p)q^2/2$ give $-W_{\phi g}$. If the slot was unmarked, move the mark to the old transverse list.
* Two transverse slots are fused by their Hamiltonian bracket. If the eliminated slot was unmarked and the mark was outside the pair, the mark again enters the old transverse list.

To evaluate the second rule on two monomials with horizontal powers $a,b$ and vertical powers $c,d$ in the encoding above, the resulting powers are $a+b-1,c+d+1$. The coefficient is
$$
  a\,\frac{(c+d+2)(c+d+3)}{(c+1)(c+2)(d+1)}
 -b\,\frac{(c+d+2)(c+d+3)}{(d+1)(d+2)(c+1)} .
$$
Differentiate all horizontal factors, including tail polynomials, before fusing. A fused slot has positive vertical power, so its value at a projected reference slot is zero.

For clarity, the [bracket code](action.hpp) evaluates these rules using the alternating symmetry in the three unmarked slots. For a bracket involving one unmarked slot use slot 2, with multiplicity three. For a bracket of two unmarked slots use 1 and 2 with multiplicity three. Apply the normalized alternation in the output. In a bracket with one unmarked slot the two spectators are already alternating. In a bracket of 1 and 2, the factor per output permutation is $3/6$. There is no multiplicity when a horizontal input brackets directly with the mark.

The function named `fixedref` keeps an unmarked spectator as slot zero. When the mark enters as the new reference, the function named `atmark` restores (2) and sets the mark's own position to zero. The two old horizontal differences are then evaluated relative to the displaced old reference. For instance, the factor used for differentiating the first of two fusing slots at combined vertical power $r+1$ is
$$
 \sum_{\substack{i+j=r\\0\le i\le c,\ 0\le j\le d}}
  (-1)^{c+d-r}\binom ci\binom dj
  \frac{(r+2)(r+3)}{(i+1)(i+2)(j+1)} .
$$
This expands the two shifted vertical monomials in (2).

In either calculation let $G(v)(v-B)$ and $G(v)(v-Z)$ be the old and new position polynomials. Reexpand each old tail by
$$
 G(v)(v-B)v^r=G(v)(v-Z)
  \left(v^r+(Z-B)\frac{v^r-Z^r}{v-Z}\right)
       +(Z-B)G(v)Z^r .
$$
At most one remainder is retained. In differentiating a pair of roots that will coincide, a derivative of either root of the product gives the derivative in $B$ at the double root. When the new reference is the mark it is essential to drop constants in the horizontal derivative **before** taking a bracket. For instance the translated product $(v-X)(v-Y)(v-B)$ has value $-XYB$ at zero. Its projection therefore contributes $XYB$ at $v=B$ in the exchange bracket. This accounts for the correction from the zero-exponent tail.

## Boundary elimination and witnesses

The [chain calculation](solve.cpp) first cancels active boundary pairs on ordered slots over the test field. Here is the elimination rule. Within each active complex process columns in increasing monomial order, using the largest remaining row as pivot. Retain the normalized preimage at every pivot. Pivot rows are disjoint from pivot columns since the active boundary squares to zero. The remaining monomials index a basis after cancellation. For the full boundary the same block of pairs is still invertible. Its diagonal blocks are the active pivots and the other terms strictly lower the positive Witt count. To reduce a row, subtract the full boundaries of its active preimages and repeat on the new terms of smaller Witt count. Delete the paired column coordinates after reduction. This is elimination of a contractible subcomplex, spanned by the paired columns and their full boundaries. To lift a cycle keep the preimages with the subtraction signs. All lifted witnesses and their images are checked against the full, uncontracted preserving boundary.

The contracted ordered spaces with at least four tails have dimensions $20453$ in degree twelve and $31967$ in degree eleven. The ranks of the boundaries into degree eleven at tail counts at least five and at least four respectively are $2147$ and $16024$.

Take the following marked chains in degree twelve using the two translation slots throughout. Lift each chain by the elimination rule and alternate over the three unmarked slots using (2).

1. Use six tail exponents $0,1,2,3,4,7$, mark exponent zero, no other positive arguments and coefficient $y_1^c y_2^{33-c}$ for $0\le c\le11$. Their twelve images increase the boundary rank by twelve at five tails and by eleven at four tails.
2. Use the active derivative $v^2$, five tail exponents $0,1,2,3,12$, mark exponent zero and coefficient $y_2^{33}$. This adds one to the rank at four tails.
3. The [cycle generator](cycles.py) supplies twenty-six more witnesses with five tails and a positive Witt field. It first uses the one-position modules in (4), giving three positive Witt cycles at $D=19$ and four at $D=20$. For $D=19$ start with $x_2 y_1^c y_2^{32-c}$ for $c=2,4,6,8,10$. For $D=20$ start with $y_1^c y_2^{32-c}$ for $c=1,3,5,7,9$. In the second case cancel the residual linear terms by using the degree-zero boundary at $D=19$ and the order-one relation above. The code selects all fifteen trials of the first kind and trials $1$ through $5$ and $11$ through $16$ of the second kind. Each adds a pivot.

Independence modulo ordered boundaries implies independence in the alternating summand. Conversely an alternating cycle killed in ordered homology is killed in the alternating summand by averaging a primitive. The first family thereby proves the lost dimension under inclusion in (1), and the total image rank is at least $11+1+26=38$. This completes (1).

Run `python3 -IB replay.py | cmp - replay.log` here with a C++20 compiler. The [transcript](replay.log) gives the individual dimensions, ranks and pivots.
