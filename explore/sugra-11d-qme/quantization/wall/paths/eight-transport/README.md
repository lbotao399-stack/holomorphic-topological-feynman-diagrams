# Eight-vector transport at determinant order eleven

For eight vectors the gauge degree in total degree twenty-seven is nineteen. By the [degree-nineteen calculation](../nineteen.md) the point coefficient after eliminating translations is
$$
               (\det E)^3\otimes\operatorname{Sym}^2(\Lambda^2 E).
$$
Only the linear fields act on this tensor. At determinant order eleven, point transport cohomology in vector degree eight is zero. We remove the restrictions to four, three, two and one quadratic arguments in that order. The last two steps are in [descent on six and seven ordinary slots](descent.md).

Use the [relative complex and momentum formulas](../seven-transport/#relative-representatives-and-the-contraction-equations). As there, $Q,L_3$ denote the divergence-free quadratic and cubic fields, of dimensions 70 and 160. Write $L_k$ for their analogue in Taylor order $k$. The linear fields are $L_1=\mathfrak{sl}_5$. To justify relativity, positive linear cohomology requires linear degree at least three, leaving at most five nonlinear slots. With at most four slots the width test is immediate. With five slots one quadratic leaves four free momentum strips, and the two quadratic derivatives cannot supply the missing width six. Thus a closed invariant nonlinear cochain in degree five vanishes on quadratics, hence everywhere by [generation](../README.md#the-three-terms-in-total-degree-twenty-one). In the Hochschild–Serre sequence these checks suffice, since all weight spaces are finite dimensional and taking linear invariants is exact.

Remove three determinants and test the two exterior pairs symmetrically against alternating covariant forms $D,D'$. Equivalently by complementary minors the residual exponent eight becomes six with two exterior triples of auxiliary vectors. In this second description, with only four free momenta at least six further lower labels are needed in the missing direction. With three free momenta at least twelve are needed in the two missing directions. The upper vector slots can only increase these requirements.

Let $C$ be a relative closed eight-cochain. Write $I,H,G,F$ for its restrictions with four, three, two and one initial quadratics, respectively. At each stage we replace $C$ by a cohomologous cochain. For $r$ quadratic arguments denote the alternating bracket sum by
$$
 \Psi_r(X_1\wedge\cdots\wedge X_r)=
 \sum_{\substack{1\le i<j\le r\\\text{pairs of insertions}}}
 (-1)^{i+j+1}[X_i,X_j]\otimes
 X_1\wedge\cdots\widehat X_i\cdots\widehat X_j\cdots\wedge X_r .
$$
If the restriction with $r$ quadratic insertions vanishes, the alternating Lie action on the restriction with $r-1$ insertions vanishes on $\ker\Psi_r$. This is the [contraction equation](../seven-transport/#relative-representatives-and-the-contraction-equations) from $dC=0$. Five quadratics leave three momenta and only ten lower labels, so we may start with $r=5$.

## Four quadratic arguments

Take the four other momenta as $e^1,\ldots,e^4$. For an inserted polynomial monomial its charge is the number of lower occurrences of the label five minus the number of upper ones. For the four polarizations $e_{f_i}$ with $f_i\ne i$, let $b$ be eight plus their number of fifth labels minus the number in $D,D'$. At this frame the sum of the charges must equal $b$. Thus $6\le b\le8$ for $I$. Permute the four horizontal labels and the four ordinary rows together, with the alternating sign since eight is even. The [orbit calculation](four.cpp) gives 38111 coordinates. The same construction for seven-cochain primitives gives the following arrays with four ordinary slots.

| Distinguished fields | Allowed total charge | Signed orbit dimension |
|---|---|---:|
| Three quadratics | 6 | 141 |
| One cubic and two quadratics | 6, 7 | 14856 |

Complete the four momentum rows to an invertible matrix $B$ by an arbitrary fifth row. Use the usual frame formula with factor $(\det B)^8$. The charge condition fixes the homogeneity in the last row. Independence of its four shears is the condition that the matrix units $R_{5j}$ for horizontal $j$ annihilate the array. For the first primitive it is automatic. For the second, the only inputs requiring a test have $b=6$, total charge seven, hence pure $(z^5)^3 e_u$, two pure squares $(z^5)^2 e_v$, horizontal vector labels and a fifth covector in each exterior pair. The number of independent shear equations is bounded by 3240. Indeed the identity in the signed orbit count gives
$$
                    3^4\cdot10\cdot4\cdot6\cdot4/24=3240
$$
from polarizations, forms, cubic output, alternating square pair and shear label. For a permutation with $f$ fixed points and $t$ two-cycles the last three factors have character $f^2(\binom f2-t)$, zero off the identity. The computed shear rank is 3240.

These arrays give polynomial primitives. On the open set of rank-four rows, invariance under the shears and scaling removes the completing row. The complement has codimension two, also on incidence $p_i(u_i)=0$ since a zero momentum has codimension four. Normality therefore extends the resulting functions. Each ordinary momentum has order at least five. In fact every lower fifth index of a distinguished field uses column five of $B^{-1}$, with one occurrence of every ordinary momentum in its numerator. There are at least six such indices. The cubic and quadratics cost at most seven inverse determinants and the two exterior forms cost one each. The single possible uncancelled denominator before extension costs one momentum order. Thus alternating the distinguished placements gives a relative primitive without overlaps of low slots.

On four quadratics the first primitive contributes the alternating Lie action on the four remaining fields, and the second contributes the alternating pairing with $\Psi_4$. The combined rank after the shear constraints is at least
$$
                         14271-3240=11031 .
$$
The [integer generation](relations.py) supplies 5157 relations in $\ker\Psi_5$. Each uses at most 23 terms and is checked by direct expansion of the brackets. Apply the [frame derivative](../seven-transport/#relative-representatives-and-the-contraction-equations) on the four moving rows. Stacking the resulting tests with the shears on $I$ and the 11031 independent incoming coordinate rows gives rank 38111 at both [primes](replay.log). The shear rank bound ensures that these incoming coordinates are independent on the allowed primitives in characteristic zero. Every boundary passes the tests, so $I$ can be removed.

## Three quadratic arguments on five ordinary slots

Now $H$ vanishes if any ordinary argument has order at most two. The equations imply
$$
 \begin{split}
 H(X,Y,Z)={}&\mathcal L_X U(Y,Z)+\mathcal L_Y U(Z,X)+
                                    \mathcal L_Z U(X,Y)\\
             &+V([X,Y],Z)+V([Y,Z],X)+V([Z,X],Y).                   \tag{1}
 \end{split}
$$
Here $U,V$ have five ordinary arguments, and the Lie actions hold their displayed insertions fixed. We first prove the decomposition, then make it into a primitive.

Use the [ordered filtration](../seven-transport/#ordered-five-momentum-calculation) by fifth momentum degree $m$ increasing and then by ordinary fifth weight $d$ decreasing. Here $6\le d\le12$. In the leading action only momentum row five moves. The four choices of $f_5$, the inserted field labels and $d$ suffice. The action on the inserted fields uses the matrix units $R_{5j}$, with $d$ added to $R_{55}$. The leading equations split by the four horizontal weights $w$ of the inserted fields and $e_{f_5}$ together, each vector counted positively and covector negatively. The total weight of three quadratics and $e_{f_5}$ is $-2$, so
$$
                         m=d-2-\sum_{\substack{i=1,\ldots,4\\
                                             \text{horizontal labels}}}w_i .
$$
Only $m\ge3$ is required. A solution for (1) in this order uses $U$ at order $m+1$ and $V$ at order $m$. Thus restoring the other rows and the omitted terms of the fifth row affects only later steps of the filtration.

For each horizontal weight up to permutation, the [matrix](three.cpp) imposes that the alternating leading action on $H$ factors through $\Psi_4$. Its extra variable $B$ takes a cubic and two quadratics. The following map annihilates $\operatorname{im}\Psi_4$ by Jacobi and skew symmetry,
$$
  A\otimes(X\wedge Y)\longmapsto
      [A,X]\otimes Y-[A,Y]\otimes X+[X,Y]\wedge A
       \quad\text{in}\quad (L_4\otimes Q)\oplus\Lambda^2L_3 .
$$
Thus its dual gives an independent source of solutions in $B$ alone. Use coordinate rows of these solutions and of the incoming $H$ in (1). The incoming $H$ satisfies compatibility by the Lie identity, since all commutators factor through the brackets. The [two-prime results](replay.log), summed over weight representatives, are as follows.

| $d$ | $\dim H$ | $\dim B$ | Jacobi rows | Incoming rows | Equation rank |
|---:|---:|---:|---:|---:|---:|
| 6 | 22949 | 153125 | 14340 | 5886 | 155848 |
| 7 | 23321 | 154335 | 14451 | 5991 | 157214 |
| 8 | 23372 | 154515 | 14465 | 6005 | 157417 |
| 9 through 12, each | 23377 | 154532 | 14465 | 6005 | 157439 |

The last three columns add to the first two in every weight space. Thus the leading equations suffice, proving (1) by filtration. Each step may be projected to an individual weight since brackets add weights. The ordered equations on the full momentum chart are Lie equations on all Taylor slots, including constants. They agree with the given compatibility relation because the initial restriction has orders at least three. Every $U$ here is polynomial with ordinary orders at least $8-2-4=2$, and every $V$ has orders at least $8-2-5=1$. Alternate both on the five ordinary slots.

### Extending the two quadratic slots

We claim $U(Y,Z)$ vanishes on a further quadratic $W$. The [sixth-power argument](../seven-transport/#three-insertions-at-four-momenta) applies with a fixed extra slot as follows. At four independent momenta use the two auxiliary exterior triples and exponent six. Only $Y=Y_j,Z=Y_k,W=Y_l$ with $Y_j=(z^5)^2e_j$ can occur. All vector and auxiliary labels are horizontal, $j\ne k$ and $l$ need not be distinct. Take a horizontal $i$ outside $\{j,k,l\}$, write $t=f_i$ for the desired polarization and set $X=z^i z^5 e_t$. All four quadratics commute. On the other four fields test (1) with the additional argument $W$ and with $f_i$ temporarily changed to $5$. The left side is zero since $I=0$.

The $X$ action restores $f_i=t$ with coefficient $-\mu_i$, up to a common sign, where $\mu_i$ is six plus the number of vector and auxiliary labels $i$. Other terms of this action decrease that number, as the Hessian changes an $i$ to $t$ and the other corrections replace an $i$ by $t$. Each of the two other actions has just the possible correction at row $i$ changing the lower $i$ of $X$ to $5$. Its coefficient has magnitude two. It replaces one square output by $t$ and $f_i$ by that output, with repetitions in the alternating pair giving zero. For fixed $i,l$ these equations are strictly diagonally dominant since $\mu_i\ge6>4$. Induction on the number of labels $i$ gives the claim.

Consequently $U$ extends as the part of a seven-cochain with exactly two quadratics. Subtract its boundary. The new $H$ factors through $\Psi_3$, including the possible terms in which a quadratic bracket is inserted among the ordinary arguments of the primitive. This operation could have changed the fourfold restriction. The next two tests control precisely these overlaps.

### Two cubic-slot tests

At four ordinary momenta only total charges at least six can occur among the remaining fields. Use the [extension matrices](extend.cpp) on those homogeneous components.

1. An alternating four-quadratic value $\eta(X,Y,Z,W)$ which factors through $\Psi_3$ on its first three arguments is a linear combination of the pairings
$$
 M([X,Y],[Z,W])-M([X,Z],[Y,W])+M([X,W],[Y,Z])                       \tag{2}
$$
for symmetric $M$ on two cubics. The equations for the factorization have 945 coordinates of $\eta$ and 832 coordinates of a functional on $L_3\otimes Q\otimes Q$. The latter admit 16 independent changes by $([A,X],Y)$ using Jacobi. The 5040 equations stacked with these 16 rows and the ten independent coordinates of (2) have full rank 1777.
2. Let $S(X,A,B)$ be symmetric in the cubic slots $A,B$. If the alternating sum of $S(X,[Y,Z],[W,T])$ on the five quadratics is zero, then
$$
                      S(X,A,B)=R([A,X],B)+R([B,X],A).              \tag{3}
$$
These expressions satisfy the equation by Jacobi. There are 3064 coordinates. The 46306 tests together with 144 independent incoming coordinate rows give rank 3064.

To apply the tests, first work at each four-momentum frame. The equations separate by charge, so the tested expressions exhaust the restrictions there. Membership in the images of (2) and (3) is a linear condition on the field labels, hence holds polynomially by density. Equivariant linear sections onto these images exist by complete reducibility. This allows the corresponding $M,R$ to be chosen polynomially and with the alternating symmetry of the ordinary slots.

Apply the first test to the new $I$. Use a primitive on two quadratics and a cubic given by $M([X,Y],A)$ with four further slots. Its fourfold boundary is (2) multiplied by a common sign and two, and its threefold boundary still factors through $\Psi_3$. The other four slots have order at least four since a further field of order at most three leaves three free momenta and at most $4\cdot2+3=11$ lower labels in $I$. Subtract the required multiple. Now $I=0$ and $H$ still factors through $\Psi_3$.

Choose a representative $V(A,X)$ of this factorization by an equivariant section. Its five remaining slots have order at least three since $I=0$. On two cubic slots take
$$
                          S(X,A,B)=V(A,X)(B,-)+V(B,X)(A,-).
$$
Closure on five quadratics gives exactly the alternating condition of the second test. Terms retaining at least four quadratics vanish. The four remaining slots of $S$ have order at least four, because $3+2+3+3=11<12$ rules out another cubic. Subtract $R([A,X],B)$ from $V(A,X)(B,-)$ using (3), alternating the placement of that single further cubic. This preserves the factorization by Jacobi and makes $V$ alternating on its cubic slots. It now extends to a seven-cochain with one quadratic and at least one cubic, by moving these to the distinguished positions. Its boundary removes $H$ with the appropriate common sign and leaves $I=0$.

The [remaining steps](descent.md) remove the two lower restrictions.

## Replay

Run the [script](replay.sh) with Python 3.10 or later and a C++17 compiler and compare with the [record](replay.log). The [bracket implementation](brackets.hpp) uses one omitted monomial per divergence coefficient and scales the quadratic, cubic and quartic bases by $2,6,12$ respectively. The inserted-field matrix units act on the projected basis, with a factor of two clearing denominators. Common factors on the alternating Lie action are immaterial since the variables for bracket factorizations are independent.

Coordinates used to fix incoming solutions come from rank increases under ordinary elimination. Outgoing [sparse elimination](../seven-transport/rank.hpp) may discard expensive rows. When needed the [remaining calculation](residual.hpp) back-substitutes onto the free columns and eliminates the original equations there. A deterministic trial vector only skips rows. Every new pivot is obtained by exact modular elimination on all remaining columns. Thus each modular rank supplies a rational lower bound. The reverse bounds follow from the indicated solution spaces.

Sparse elimination reduces every coefficient upon accumulation. In the remaining calculation the sums of at most 512, 1500 and 1800 products of residues in the three stages fit signed 32-bit integers since $1800\cdot1012^2+1012<2^{31}$. The trial vector uses signed 64-bit accumulators. Even in the fourfold test a row has at most 23 terms before alternation, each with at most five choices of acting field, the five divergence expansions each with sum of absolute coefficients at most three, and at most two matrix units of absolute coefficient sum at most $8+8+12$. Including the polarization corrections gives a bound $23\cdot1012\cdot5\cdot3^5\cdot40^2\cdot1012<2^{63}$ for the trial scalar product.
