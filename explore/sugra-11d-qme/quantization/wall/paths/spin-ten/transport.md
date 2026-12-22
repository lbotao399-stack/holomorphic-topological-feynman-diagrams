# Transport tests with passive momenta

Work in the [point complex](../seven-transport/) with $h$ positive vector fields and a linear tensor coefficient. Include among the coefficient factors some symmetric powers of the first-jet space $E$. We call their momentum arguments passive because nonlinear fields act by zero on them. Let $t$ count all momentum rows, active and passive. The remaining tensor has type $w$ at determinant exponent ten. As in the [frame calculation](../eleven-six/) we can equivalently test against exponent $n=10-w_1$ and auxiliary vectors of Young symmetry
$$
                     (10-w_5-n,\ldots,10-w_1-n).
$$
An exterior power adjoining a passive strip can first be combined with $w$ by Pieri, decreasing $n$ by at most one. For $t<5$ we can move $5-t$ leading rows of $w$ into additional passive symmetric powers by repeated horizontal Pieri. This gives exponent $10-w_{6-t}$ before the other exterior powers. The tensor summand projections commute with the differential.

These tests suffice in [the enumeration](first.py) and at the [two edges](edges.py).

* If $t\le5$ and $w_{6-t}+2<10$, a closed invariant cochain vanishes. Indeed insertion of a linear or quadratic field leaves $t-1$ horizontal strips and at most two additional boxes. Use [Cartan's formula and generation](../README.md#the-three-terms-in-total-degree-twenty-one).
* With five rows and $n\ge2$, the cohomology vanishes for $h\ge3$. At $h=2$ we use this only if the restriction to two quadratics is already zero.
* With six rows and $n\ge3$, the cohomology vanishes for $h\ge4$. At $h=3$ we use this only if the restriction to three quadratics is already zero.

The two qualifications hold for $h=2,3$ with three additional two-form currents in the calculation. Before adjoining the three potential covectors, $n\ge5,6$ respectively. At three ordinary rows, the two missing directions need $2n$ lower labels. The quadratics and the three potential covectors provide at most $2h+3<2n$.

Use invariant relative representatives in the last two tests. Indeed a contribution with at least three linear arguments has at most three total remaining momentum strips and cannot contribute when $n>0$. The linear cohomologies in degrees one and two vanish. Write $F,G,H$ for the restrictions of a relative closed cochain to one, two and three quadratic fields.

## Fewer than five independent rows

The [ordered action](../seven-transport/#ordered-five-momentum-calculation) works on any number of independent rows at most five. Complete to a five-row frame and choose an active row as row five. The remaining rows including the completion are fixed while differentiating that momentum. In increasing order of its degree $m$ and then decreasing order of its ordinary weight $d$, only the action on the fifth row enters. The matrix-unit formula on the polarization of row five and the displayed insertions is unchanged. The auxiliary tensor and all other polarizations contribute their fifth weight to $d$. The same applies to the spectator weights in each completing direction. For the tests with $t=5,6$ there are at most four other moving polarizations, and the coefficient gives at most ten, so $d\le14$ for the single restriction, $d\le13$ for the double and $d\le12$ for the triple. The last bound uses $h\le5$ here.

Once the next restriction vanishes, $m\ge3$ on all ordinary vectors. The leading compatibility ranks and their conclusions are as follows.

| Restriction | $d$ used | Leading terms allowed by the ranks |
|---|---|---|
| $F$ | 2 through 14 | Action of the inserted field on an array without insertions |
| $G$ | 1 through 13 | Alternating action on a one-quadratic array, plus a cubic bracket |
| $H$ | 3 through 12 | Alternating action on a two-quadratic array, plus the alternating cubic bracket with the remaining quadratic |

Use the [single](../seven-transport/#removing-the-single-contraction), [double](../eight-transport/descent.md#one-frozen-taylor-field) and [triple](../eight-transport/#three-quadratic-arguments-on-five-ordinary-slots) matrices. At $d=5$ see the [extra rank](../eight-transport/five.md). At $d=3,4$ the [additional calculation](lowtriple.cpp) gives the following sums over the horizontal weight representatives, at both primes in the [replay](replay.log).
$$
 \begin{aligned}
    11179+106870&=10107+2594+105348,\\
    17294+133437&=12484+4250+133997 .
 \end{aligned}
$$
The first two terms on the right count the Jacobi changes and the independent incoming coordinates. These tests split by the four other weights, including the completing directions. Thus on each leading equation the possible primitives must supply the same total lower weight in those completing directions. In particular when all primitives are excluded the leading coefficient itself is zero. No extension of arbitrary arrays across a change of completing rows is needed in that case.

## Five rows

With $k$ quadratics there are $k$ missing directions. The $2k$ available lower labels leave only $n=2$ at equality. In particular a triple requires all six lower labels in the three missing directions, and all upper labels horizontal, in the two-dimensional space of the remaining rows. The only contraction on the three symmetric quadratic inputs uses two three-row determinants with one index of each input in each. It is symmetric under exchanging two inputs. The three horizontal outputs must then alternate in dimension two, giving zero. For $h<3$ this restriction is absent.

For the double restriction the possible primitives supply at most two or three lower labels in two missing directions, fewer than four. Thus $G=0$ by the leading double test. At the single restriction a primitive with no inserted fields supplies no lower label in the missing direction. Hence $F=0$ too. In the stated $h=2$ case start with $G=0$. Generation finishes the argument.

## Six rows

Four insertions leave two momenta and at most eight lower labels in three missing directions. Thus $8<3n$ gives zero. A triple has two missing directions, requiring at least six lower labels. The two possible primitives provide at most four or five. Hence $H=0$ by the leading triple test with $d\ge n$. For the stated $h=3$ case this was checked directly.

For the double restriction there is one missing direction. The one-quadratic primitive is excluded. The cubic term gives a factorization of $G$ through $[X,Y]$. To see this without lifting an arbitrary array, restrict the leading test to the kernel of this bracket. At each step a bracket-valued array can be subtracted on the chart: it is an ordered frame array at the same momentum order and its alternating action vanishes on the kernel of the three-field bracket sum, even before imposing the completing-row shears. This leaves only later steps. The final membership in the bracket image is a linear condition on the inserted slots, hence holds polynomially by density. The [two bracket identities](../seven-transport/#removing-the-double-contraction) now give the alternating cubic primitive, so $G$ can be removed without reintroducing $H$.

The single test uses a full five-row frame. It gives $F(X)=\mathcal L_X T$ with $T$ polynomial since there are no lower inserted indices. All its ordinary vector orders are at least $n\ge3$. Retain the homogeneous degrees of the passive momenta and alternate on the ordinary vectors. Then $\iota_X dT=F(X)$ for quadratic $X$. Generation proves exactness.

## Seven rows with two passive two-forms

Here $h=5$ and the coefficient before the two additional currents is one of
$$
                   (4,4,2,2,2),\quad (3,3,3,3,2),\quad (3^5).
$$
Use passive potentials $\varepsilon,\varepsilon'$ modulo the respective momentum covectors. Four quadratics and both potential covectors give at most ten lower labels in two missing directions, fewer than the required twelve. Thus the fourfold restriction vanishes. The relative argument still applies because three linear arguments leave four momenta and two potential covectors.

At the first type, take determinant exponent eight with two symmetric-in-the-pair alternating covector forms, as in the [four-row test](../pure-nine/#two-and-three-insertions). The desired summand is contained by Pieri. The [passive replay](../pure-nine/passive.sh) omits both potential row actions. At both primes the [result](../pure-nine/passive.log) has $38596$ triple entries and $138+6096$ primitive entries. The exact shear rank is $1424$. Adding the $4724$ independent incoming coordinates to the shears and compatibility equations gives full column rank $38596$. Thus $H$ is a sum of the alternating action on a two-quadratic array and a term through the three-field bracket sum. The [polynomial extension](../pure-nine/#four-independent-momenta) applies unchanged. In particular a further ordinary vector of order $l$ would require $4+l+2\ge12$ or $5+l+2\ge12$ respectively in two missing directions. The remaining ordinary orders are at least six and five. Thus there is no overlap of the distinguished quadratic or cubic slots, and these arrays extend to a primitive removing $H$.

For the other two types use exponent seven before adjoining the potential covectors. The effective exponent is at least five. The leading triple test excludes the two-quadratic term in one missing direction. The remaining factorization through the three-field bracket sum follows by the same ordered subtraction and density as for the cubic bracket above. Choose its coefficient by an equivariant section on the inserted slots, which preserves the passive gradient and permutation conditions. An additional ordinary vector of order $l$ requires $5+l+2\ge14$, so there is no low overlap. The resulting cubic and quadratic primitive removes $H$.

Use now the [lower restrictions at effective exponent four](../seven-transport/nine-current.md). The double test acts on three vector momenta and two passive momenta, with $4\le d\le12$. Projecting the exterior covectors into the auxiliary tensor first makes every homogeneous passive degree an independent linear argument. The two primitive bounds on ordinary orders are two and one. The linear-slot argument still excludes a further quadratic in the first primitive because a cubic supplies only three lower indices in the missing direction. Thus $G$ is removable.

For $F$ freeze one passive argument at its given degree. The remaining frame has four vectors and one passive momentum. In the [pole calculation](../seven-transport/#removing-the-single-contraction) the covector multiplying $X(v)$ on the determinant divisor is the sum of $c_i^2p_i$ on the four active rows only. It is generically nonzero since those four rows are independent. Normality holds on the product of the four incidence varieties and the free passive covector space. A zero passive momentum costs five dimensions. Hence the primitive is polynomial, of order at least four on the selected vector momentum. The [constant-field test](../eight-transport/descent.md#the-last-contraction) works before alternation because only that vector row moves at its lowest order. Restore the prescribed passive homogeneous degrees, project to the given tensor summands and alternate the vector slots. The resulting primitive removes $F$, as required.
