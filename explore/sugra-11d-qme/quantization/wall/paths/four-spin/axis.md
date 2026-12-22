# A common primitive at relative order 26

At zero vectors take the actual homogeneous four-spinor equation at determinant nine. After the [order-27 reduction](top.md) the relative order can be lowered from 26 to 25 by one boundary. This includes differentiated cycles and both orthogonal branches.

## The three momentum degrees

Eliminate the fourth momentum by parts. Use the cohomology of positive gauge splitting $d_g$ at fixed relative order. Write $L_i$ for insertion of a first skew jet acting on the $i$th spinor, contracted with differentiation in momentum group $i$. These are the three terms lowering the order by one. They anticommute on this cohomology, including $L_i^2=0$. Indeed the distinct spinor actions commute and the square on a single slot gives the bracket of two first jets, the splitting of a second jet.

Each of the three momentum degrees is at most nine. Write $F_i$ for the leading class with degree eight on group $i$ and nine on the other two. Closure at order 25 gives
$$
             L_i F_i=0,\qquad L_i F_j+L_j F_i=0
                             \quad(i\ne j).
$$
Here $i,j$ are fixed group labels. For the first equation take the three successive degrees $9-k,9,9$, $k=0,1,2$, with the distinguished group first. The skew degree is $17+k$ and its spatial derivative degree is $18+k$. The required gauge shape is
$$
                              (9,9,k).
$$
Indeed removing the two full horizontal strips leaves a three-row rectangle. Removing the remaining strip gives exactly this shape. Thus the spatial calculation can be made in three directions. In the quotient by spatial lowerings the insertion uses a new first jet in direction three. To check the coefficient, restrict to the three rows after the two full strips. Pair the highest gauge vector with the momentum monomial in direction three alone. It is the unique complementary extremal coefficient. Differentiating that monomial gives the nonzero factor $9-k$. Projection of a tensor with the third direction appended to the new highest quotient is the Pieri map. It kills lowerings from the old tensor since the third direction is killed by the two simple lowerings. Overall nonzero factors on the two arrows do not affect their ranks.

## Gauge cohomology with one extra derivative

Use the [orthogonal presentation](finite.md#the-first-relation) on the ordered Dirac extension by simultaneous reflection. Write $N$ for the orthogonal dimension. In addition to $N=16$ we will need $N=14$ at $k=0$. Count the free presentation as resolution degree zero. At resolution degree $i$ there are $17+k+i$ positive gauge letters. Thus after positive splitting only $i=0,1$ can contribute. At zero there is exactly one first additional derivative of the closed two-form $D$, written $D'$. Indeed the open words have only first jets and a closed four-form needs four directions. The mark $D'$ has spatial type $(2,1)$ by closedness. At one there is no mark.

The only possible higher differential into the degree-zero term starts at $i=2$ with $18+k$ first jets. Its transposed generator has first head of length $N+2$, with three even heads. This is impossible. Call the number of first heads $f$. In $2f$ minus the number of letters, a singleton of type $11$ contributes three, $12,13$ contribute one, and a triple with ends $11$ contributes one. No other word or cycle contributes positively. In the first two spatial directions there are at most two of each singleton. With a third direction there is at most one more $11$ singleton. At $N=16$ this gives
$$
             2f\le18+k+10+3+\max(0,k-1)\le34<36 .
$$
At $N=14,k=0$ the bound is $18+10=28<32$.

Use the two alternating sets of ends of the [exterior model](top.md#the-two-direction-quotient). Let $T$ be empty-pair multiplication and $C$ its contraction, with $[C,T]=N-2p$ at exterior degree $2p$. At fixed species weight $n$ let $P_p$ be the free spatial multiplicity on $p$ nonempty words, allowing arbitrary closed doubletons and the specified mark count. The primitive coefficient on $p\le N/2$ paths is
$$
                        P_p/C^{N+1-2p}P_{N+1-p}.
$$
The indicated power gives the first differential. The [calculation](axis.py) checks its injectivity on the entire unmarked term at $N=16,k=1$, and on each marked term used below. Consequently $F_i$ has only the marked presentation, and the marked quotient embeds in the gauge cohomology for the incoming and outgoing tests.

Here are the matrix conventions. There are nine exterior singletons, three exterior triples and two sets of three commuting doubletons, open $Y$ and closed $D$. Use directions $23,31,12$ in that order for either doubleton. The mark is the determinant times the matrix units modulo their scalar sum. Take the spatial quotient by both simple lowerings. The program verifies its dimension by alternating the six shifted weights with shifts $(2,1,0)$. The cap closes $Y$ to $D$, joins two singletons to $Y$, or joins a singleton to $Y$ to make a triple. In species coordinates $11,12,22$ the opposite-weight pairing has entries $1,-1/2,1$, as obtained by polarizing the alternating determinant pairing twice. Joining a singleton to $Y$ retains its species. The three common nonzero factors can be absorbed successively into the bases of $Y,D$ and the triple, since the cap never acts on the mark. Longer words vanish. Exterior signs are those of the displayed word order in the program.

The following counts include the multiplicity $N+1-2p$ of the empty-pair string, summing every weight $n$ of the second rotation.

| $N$ | Mark | $k$ | Quotient | Independent first relations |
|---:|---|---:|---:|---:|
| 16 | absent | 1 | 1770 | 884 |
| 16 | $D'$ | 0 | 508 | 20 |
| 14 | $D'$ | 0 | 312 | 62 |
| 16 | $D'$ | 1 | 3222 | 313 |
| 16 | $D'$ | 2 | 8746 | 1885 |

## A single spinor action

For the selected Clifford axis use creation in species one plus annihilation in species one. Write $X_{11},X_{12},X_{22}$ for creation singletons with a fresh skew jet. The action on the gauge page is, up to a common nonzero factor,
$$
               X_{11}-[C,X_{12}]+\tfrac12[C,[C,X_{22}]] .
$$
Indeed commuting $C$ through creation in species one gives annihilation in species two, and through creation in species two gives minus annihilation in species one. Expanding the Clifford square differs from the displayed expression by the simultaneous skew action on the two species. On an open first-jet word this is the sum of brackets with its letters, hence zero on the gauge page. The mark and closed words have no free colour ends.

The axis stabilizer is $SO(3)$ on the other three Clifford axes. Its Cartan weight is $m-8-n$ at total exterior degree $2m$ and species weight $n$, since $m-8$ is the empty-pair weight and a singleton of species $11$ raises both weights by one. All rotation spins here are integers. Thus vanishing of cohomology on the weight zero implies vanishing on the full coefficient, by complete reducibility and the weight strings.

At $m=8+n$ use inputs $T^{m-p}F$ for $F$ in the selected quotient basis on $p$ paths, $|n|\le p\le\min(m,16-m)$. These are triangular in the primitive decomposition. For the output of total degree $2m$ take the traces $C^{m-r}$ modulo the empty pair and the first relations at each allowed $r$. These coordinates separate all strings. Explicitly for an unprojected term with $p$ paths the commuting rule is
$$
 C(T^{m-p}F)=T^{m-p}CF+(m-p)(17-p-m)T^{m-p-1}F .
$$
The second term is absent for $m=p$. Thus at $r\le p$ the trace coordinate is
$$
       \frac{(m-r)!}{(p-r)!}
       \frac{(16-p-r)!}{(16-m-r)!}\ C^{p-r}F
                      \pmod{T,\ \text{first relations}}.
$$
At $r>p$ it vanishes. This formula follows by induction with the preceding commutator.

On this zero weight the [two-prime replay](axis.log) gives
$$
         66\xrightarrow{\ \operatorname{rank}66\ }
         438\xrightarrow{\ \operatorname{rank}372\ }1236,
                  \qquad 438-372-66=0 .
$$
The spatial dimensions agree with the characteristic-zero characters and the relation maps have full column ranks, so the chosen quotients are valid over the local ring at each tested prime. The code changes input and output coordinates in the middle and checks all 66 zero composites as well. The two rank lower bounds exhaust the middle dimension in characteristic zero. In particular $F_i=L_i G_i$ for an order-27 class $G_i$ with skew degree seventeen and one $D'$.

## The common choice

For the mixed equation we now have
$$
                             L_i L_j(G_j-G_i)=0 .
$$
Restrict the gauge algebra in all five directions to a fourteen-plane and the commuting rotation of its complementary plane. Keep just the first jets $H$ of that rotation. This is a Lie restriction on positive jets, since the rotation is central in the restricted algebra. The mark then restricts to $D'$ of the fourteen-plane. Each $L_i$ is injective on restricted classes of momentum degree nine in group $i$, even with other groups present. Indeed the [triangular homotopy](top.md#restriction-of-the-equation) uses the free exterior variables $H$ and commutes in the graded sense with gauge splitting. Its reverse operation vanishes at degree nine by Pieri, and the anticommutator has diagonal $9+\deg_H$ with a strictly lowering remainder.

Apply this first to $L_j(G_j-G_i)$ and then to $G_j-G_i$. Setting $H=0$ gives equality on the fourteen-plane. The restriction is injective here even before chiral projection. As in the [primitive restriction formula](top.md#restricting-a-primitive), retain $t$ empty pairs on the complement and project to the primitive on the plane. The resulting tests are the cap powers $C^t$ for $\max(0,p-7)\le t\le\min(2,p-|n|)$ on weight $n$, with nonzero scalar factors. The mark is a spectator. The code verifies all relation inclusions and joint detection of $508$ out of $508$ coefficients. Hence $G_i=G_j$.

Project the common primitive back to the chiral slots and alternate. The momentum action of permutations on the leading symbol is the action on four momenta with sum zero. A lift by actual gauge cocycles and alternation therefore removes the leading order on the gauge page, and a gauge boundary removes the remaining exact coefficient. Subtract the full differential of both primitives. This introduces only lower relative orders at zero vectors and the induced terms at higher vector counts.

The single-axis reduction and restriction were supplied by the independent reviewer `mt_scale_review`. Run

~~~sh
python3 -IB axis.py | cmp - axis.log
python3 -IB axis.py 997 | sed '1s/997/1009/' | cmp - axis.log
~~~
