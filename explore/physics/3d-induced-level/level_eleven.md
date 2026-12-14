# A neutral level discrepancy at spin eleven

Take two chiral multiplets with nonzero real charges $u,v$,
zero superpotential and both flavour charges zero. Use the
[relative comparison](level_all.md), writing $x$ for the
variable recording the number $R$ of ghosts and partners. At
spin eleven and charge ratios
$$
              v/u\in\{2,-2,3,-3,1/2,-1/2,1/3,-1/3\}
$$
the **total dimensions differ**, even without the count grading.
The complete spin-eleven polynomials are
$$
\begin{array}{ll}
 \text{zero level after quantum corrections}
     &3x+42x^2+127x^3+2x^4,\\
 \text{nonzero classical level}
     &3x+42x^2+128x^3+3x^4.
\end{array}                                                     \tag{1}
$$
This is the first difference for these ratios by the
[comparison through spin ten](level_ten.md).
Multiply by $1+x$ in the absolute complex. In particular an
unfiltered all-spin extension of the degree-two theorem to
degree three is false. A fourth-order map from count five to
count one is essential at spin eleven.

## Quotient by the preceding spin

Write $a$ for the count of $B$ and partner letters, so that spin
$J$ is $a$ plus total jet order. Let $D$ denote the zero-level
classical operator, and $Q_2,Q_4$ the order-two and order-four
operators in the [rational units](fourth.md). Their count drops
are $0,2,4$ respectively. Use charges $(1,b)$ with $b=v/u$.
This is sufficient by homogeneity of degree $1,3,5$ respectively,
and exchange of the two species gives the reciprocal ratios.

For linear algebra we divide spin eleven by the image under
total differentiation $\partial$ of spin ten. All the operators
commute with $\partial$. In particular, the sum of the spoke
currents pairs with the total emitted momentum in each of the
[fan and cycle rules](special_fourth.md#operators-on-the-required-cells).
Differentiating an input slot either differentiates a spectator
or inserts its spoke current, giving the ordinary total derivative.
The remaining arguments use this quotient only for the classical
operators and the displayed orders two and four.

For each monomial fix a letter type with smallest positive
multiplicity, breaking ties in alphabetic order. In a derivative
the leading term raises its largest jet index. Its coefficient is
the multiplicity at that index for a commuting letter, one for
an odd letter. All other terms have smaller largest index in the
chosen type. Different inputs have distinct leading terms, since
the chosen type depends only on multiplicities and one recovers
the input by lowering its largest index. Thus $\partial$ is
injective here. The quotient basis discards these leading terms,
using the same triangular equation to express each discarded
term in that basis.

For $D$ and for the nonzero-level classical differential, the
quotient counts exactly the new classes above spin ten.
Indeed use the [lowering operator](level_three.md#passage-to-all-spins)
with weights $1,0,1/4,3/4$ on $B,c,\phi,\psi$. It commutes with
the classical differential and has commutator $2J$ with
$\partial$. The positive-spin derivative strings split, so the
same quotient can be taken before or after classical cohomology.
Only positive spins occur in the degrees in question. At nonzero
level the [contractible-pair computation](level_six.md#exact-specialization)
uses just the matter letters. Equivalently replace $c_{j+1}$
by the $j$-th derivative of $\sum_i q_i\phi_i\psi_i$ at level
one. This commutes with $\partial$ and preserves spin.

For the quantum comparison we do **not** require the higher
operators to commute with lowering. We use the induced maps
on the quotient to detect actual images in spin eleven as
explained below.

## Exact ranks

The [replay](level_eleven.py) uses ordinary jets in the
[zero-level matrices](derivatives.py). For $Q_4$ it uses all
ordered choices of three internal $B$ spokes and the two matching
endpoints, with the signed [path moments](special_fourth.py).
The other term sums over unordered sets of four $B$ slots,
using the [symmetric cycle formula](mixing.md) which already
includes the $4!$ assignments. Both contributions retain the
spectators. In particular the cycle term includes total spoke
order three where needed. The program checks
$$
 D^2=0,\qquad DQ_2+Q_2D=0,\qquad DQ_4+Q_4D+Q_2^2=0
$$
on the respective quotient basis inputs used here before reducing
their outputs. It also checks the translation identities on the
preceding raw inputs. For each of $b=2,-2,3,-3$ all ranks below
are computed in characteristic zero by clearing column denominators
and taking the integer matrix rank.

In the nonzero-level matter quotient the dimensions in
$R=3,4,5$ are $264,165,22$ and the outgoing ranks are $141,22,0$.
There are no higher terms. Thus two degree-four classes are new.
Adding the preceding one gives three. At zero level let $D_a$
denote the map out of $R=3$ at count $a$ in the quotient.
The following table includes the outgoing rank from degree four.

| $a$ | Degree-four size | Rank of $D_a$ | Rank out of degree four | Degree-four cohomology |
|---:|---:|---:|---:|---:|
| 1 | 23 | 19 | 2 | 2 |
| 2 | 218 | 180 | 37 | 1 |
| 3 | 672 | 504 | 168 | 0 |
| 4 | 776 | 539 | 235 | 2 |
| 5 | 475 | 338 | 137 | 0 |
| 6 | 197 | 152 | 45 | 0 |
| 7 | 68 | 57 | 11 | 0 |
| 8 | 17 | 16 | 1 | 0 |
| 9 | 3 | 3 | 0 | 0 |

No other count has degree-four terms. The [full rank
receipt](level_eleven.json) also gives exactness in degrees
five and six, with no terms above those. Including derivatives
from spin ten, the classical degree-four dimensions on counts
$0,1,2,4$ are therefore $1,3,1,3$ and all others vanish.
There is no outgoing differential on this row.

## The two-loop and fourth-order images

In a two-count interval compute the rank of
$$
 \begin{pmatrix}D_a&0\\Q_2&D_{a-2}\end{pmatrix}
$$
on the quotient. Its excess above the sum of the diagonal ranks
is precisely the rank of $Q_2$ on the classical kernel modulo
target boundaries, by elimination of the first block.
For $a=3,4,5,6$ the ranks are $524,720,842,692$, with excesses
$1,1,0,1$ respectively. Each image lifts to spin eleven, since
a classical cycle in the quotient lifts to a classical cycle
by the splitting above. The target at count two is exhausted,
and the target at count one also has the derivative of the
[spin-ten hit](level_ten.md). That derivative is nonzero in
classical cohomology.

There is a further image. On counts $5,3,1$ the matrix out of
degree three is
$$
 \begin{pmatrix}
 D_5&0&0\\
 Q_2&D_3&0\\
 Q_4&Q_2&D_1
 \end{pmatrix}.
$$
Its rank is $863$. The diagonal ranks sum to $861$ and the
two-loop excesses sum to one. The additional rank is the
fourth-order obstruction. Indeed for $DX=0$ at count five
solve $DY=-Q_2X$ at count three. This is always possible by
vanishing of degree-four classical cohomology at count three.
The last component $Q_4X+Q_2Y$ is then tested modulo the
classical boundaries and $Q_2$ of classical cycles at count
three. These are exactly the remaining column choices. A change
of $X$ by a classical boundary also leaves this test unchanged
by the displayed differential identities. A two-loop boundary
in the source lifts by taking a full boundary, so cannot give
a nonzero test.

This hit lifts to ordinary spin eleven. Lift $X$ first by the
classical splitting, and solve for $Y$ in the full spin since
the same count-three cohomology vanishes there. In the quotient
the correction differs from any previous solution by a classical
cycle and hence gives the same nonzero test. Together with the
two-loop hits this exhausts count one. The preceding fourth
arrow on count zero also persists by differentiation, as that
classical target is a nonzero derivative with no two-loop hit
by the [all-ghost result](pure_all.md).

Finally exactly **one** dimension is hit at count four. Indeed
the [classical source](pure_three.md) at count six has dimension
four. It receives two independent images from degree two at
count eight by [injectivity](pure_bound.md). The dimension
after two loops is one by the [two-loop row](pure_three_rank.md)
and its [resonant completion](pure_three_resonance.md).
Thus the outgoing rank is $4-2-1=1$. At counts at least eight
the spin-eleven degree-three classical source is zero since
$J-a<4$. There is no later hit at count four. This leaves two
degree-four classes in the final quantum answer.

The raw relative dimensions by degree at this spin are
$56,985,4424,7031,4420,1033,63$, giving Euler characteristic
$-86$. The common lower-degree dimensions are $0,3,42$.
Hence the degree-three dimension is $125$ plus the degree-four
dimension, proving (1).

~~~sh
python3 -B level_eleven.py | cmp - level_eleven.json
~~~
