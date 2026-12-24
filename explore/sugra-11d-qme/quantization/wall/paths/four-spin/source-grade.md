# The local grade with transverse spinor derivatives

Take the [principal parts equation](source-poles.md#moving-the-pole-at-infinity)
at the root $s=1/z=0$ distinguishing $(12)$ and $(34)$.
The rational section $Y_U$ is regular here and $d_S Y_U=Y_A$.
The right hand side has at most five paths and no relative
derivatives within either pair. We show that the error in the
residue of the differential has zero four-to-two contraction in
the required quotient, after an evaluation-preserving change.

## A filtration on the full stalk

Let $P$ be the difference of the two pair sums and use the two
differences within the pairs as transverse momenta. These three
relative momenta and total conservation give the four individual
spinor momenta $r_i$. For a monomial let $u$ be the total order of
the two transverse momenta, $p$ the open path count, and $j$ the
power of $s$ in the regular frame. Filter by upper bounds on
$$
                              p-j+u .
$$
Both gauge and vector differential preserve the filtration.

For positive gauge splitting the three counts stay fixed. A spinor
Taylor insertion using any transverse derivative lowers $u$ at least
once, and can create at most one path. If it uses only $P$ derivatives,
the even orders give simultaneous skew substitution and the odd
orders give the [active one-end action and creation](axis-local.md#choosing-a-frame).
The latter creation has a factor of $s$ and there is no double
contraction on that axis.

Vector transport does not change $p$ or $j$. A term using a transverse
derivative can restore at most one power of transverse momentum through
the vector pairing with $r_i$. If only the pair difference $P$ is
differentiated, the sum of the four vector factors instead uses $P$
or the total momentum. The common zeroth term cancels by conservation
and zero divergence. This proves the assertion also on varying vector
spectators, where a total spinor momentum can differentiate an old
vector. In particular no nonlinear invariance assumption on a
single-axis subcomplex is needed.

Use the quotient by grades at most six, so $Y_U$ gives a cocycle there.
At fixed determinant and cochain degree the quotient sees only finitely
many Taylor coefficients: $p$ is bounded by the skew count and $u$
by the total spatial degree. Its gauge page can be computed separately
at each associated grade $w\ge7$. At this grade the
[single-axis inclusion](axis-local.md#the-local-subcomplex)
is still a gauge quasi-isomorphism. To check this, filter by spatial
degree off the cycles and then by $p+l$ as there, where $l$ counts
all three relative momenta. Splitting preserves the new grade.
After splitting, first-order transverse creations retain exactly the
constant terms of their two unit coefficients. They act by the two
Koszul differentials on the transverse first-jet singletons and
momenta. Their reverse contractions lower $p$ by one and increase
$u$ by one at the same $j$. They therefore work in every grade,
including $j=0$. Active creation is the remaining differential on
that page and commutes in the graded sense with these contractions.
All filtrations are finite. This proves the inclusion at fixed grade.
On the reduced space $u=0$ and $p-j=w$ is preserved exactly.
The [exterior first-jet projection](lattice.md#from-the-open-calculation-to-principal-parts)
also works grade by grade.

For transport on this gauge page use the increasing Lie weight of
the vector jets, giving a vector of order $a$ weight $a-1$.
At a fixed weight the ordinary bracket and the linear coefficient
action remain. Every nonlinear coefficient action increases the
weight, also when the total momentum differentiates a vector.
The passive tests below therefore apply to the associated
representations and to their subquotients.

## Which high grades can occur

For $h$ vectors the skew count on $Y_U$ is $q=19-h$.
We start at $h=6$. The [local torsion](root-torsion.md#filling-the-empty-factors)
has grade $k+1$ with $3k+1\le q\le13$, so cannot contribute.
On the torsion-free part use order-zero representatives including
the active singleton. There are at most five such singletons.
For odd $q$, the [pure second rotations](lattice-three.md#the-second-rotation)
require odd counts in each of the three odd directions. Hence at
least two odd words are perpendicular to the active axis, of
length at least three. With $p\ge w\ge7$ the minimum open count
is $2p-5+2$ for odd $q$ and $2p-5$ for even $q$.
Old currents carry independent jets.

Let $\mu$ be the passive spatial type. Use the following bounds.

* At six, $q=13$. With no positive-derivative currents the generic
  fiber has width at most six since its words and constant currents
  all have size at least two. The torsion-free component embeds there.
  With a positive current the only possibility is the five active
  singletons, two perpendicular triples and a single two-form, giving
  $\mu_2\le4$ after adding the potential box and one strip.
  Thus the [six-vector transport proof](six-residue.md#transport-in-the-quotient)
  applies.
* At seven, $q=12$. With no positive current, $|\mu|=12$ implies
  $\mu_3\le4$. Otherwise there is just one positive two-form and
  ten remaining letters. There are either four singletons and three
  doubletons, or five singletons, a triple and a doubleton.
  The width is at most four before the current, since the
  singletons make one column. Its potential adds only one box,
  and the horizontal momentum strip then gives $\mu_3\le4$.
* At eight, $q=11$. The only possibility is the five singletons
  and two perpendicular triples, giving $\mu_1\le3$.
  At nine, $q=10$, the two ten-letter profiles above give
  $\mu_1\le4$.
* At ten and above the minimum counts already exceed $q$.

For seven through nine apply the
[successive marked-vector bounds](../spin-ten/upper/README.md#seven-vectors)
to $\lambda=(9-\mu_5,\ldots,9-\mu_1)$. Its first entry is at most
nine. At seven $\lambda_3\ge5$, at eight $\lambda_5\ge6$ and at
nine $\lambda_5\ge5$. Positive linear degrees at seven leave at
most four nonlinear arguments. The [degree-four and lower lists](source-types.md#which-types-are-needed)
exclude $\mu_3\le4$. At eight a positive linear degree leaves at
most five arguments, excluded by the same lists for degree five
or the lower calculations. At nine it leaves at most six. The
[six-row theorem](../spin-ten/transport.md#six-rows) applies at six
with $9-\mu_1\ge5$. At smaller degrees the lists or the momentum
strip count apply. Thus every high grade has zero transport
cohomology in the tested positions.

## The primitive at five

At each grade, starting with the largest, remove the first nonzero
vector coefficient of the cocycle by a transport primitive lifted
through gauge cohomology and a remaining gauge primitive. More
explicitly a first coefficient in degree $h$ is a gauge cocycle.
The equation in degree $h+1$ makes its class transport closed.
The vanishing just proved gives a primitive in the gauge group at
$h-1$. Lift it by a gauge cocycle and subtract its total differential.
Then remove the remaining gauge boundary at $h$. This is applied
within one associated grade, with the full transport obtained by
the finite Lie-weight filtration.

For this descent to keep starting at six, use the following choice
on lifting through the grade filtration. Every gauge class in a high
grade has a representative in the single-axis model at relative
order zero, by the absence of torsion. Take the exterior first-jet
words themselves and all the closed-current jets, multiplied by
$s^{p-w}$. Their full gauge differential is exactly zero, including
in lower grades. The claim follows from positive splitting on
first jets and the absence of any spinor momentum. This choice
also works for the gauge-class lift of a transport primitive at
five: it has the same skew count $q=13$ as the term at six.
The only later terms of this subtraction start at six.
Gauge primitives at $h$ only affect that count and higher ones.
Descend over the finite range of high grades.

Extend every local primitive to a rational section $W$ by taking
its finite Taylor polynomial in the regular frame, retaining all
coefficients seen by the quotient. On the global cochain add
$\mathbb D(0,W)$ with the sign giving the required subtraction.
It changes no actual evaluation by the residue theorem and puts
no pole at infinity in the principal parts. It can change the formal
paired residue. At five this change is precisely the formal
residue from the undifferentiated representatives just described,
with the opposite sign to the infinity residue. Its cycle bound is
given in [the compatibility calculation](all-source.md#compatibility-at-four-and-five-vectors).

## The remaining residue

Apply the two-frame transition of the
[six-vector proof](six-residue.md#residue-at-the-paired-root).
For an order-$j$ term of $Y_U$ with $p$ paths the infinity
contribution is the residue of
$$
           \exp(zT)\, z^{2p-18-j}\exp(-C/z)Y ,
$$
where $C$ here is the mixed contraction.
With $a$ raisings and $b$ contractions the two exterior degrees
sum to $2p+2a-2b=2(17-p+j)$.
The sum of finite residues equals the negative of this infinity
residue before evaluation, coefficientwise in the exterior degrees.
The first hexagon can use at most ten ends on the contracted pair.
The relative order $l$ on the untouched pair is at most $u$:
the two internal momenta have a fixed sum and the common momentum
on the untouched pair can be moved to the spectators.
Thus the remaining Clifford degree $2m$ obeys
$$
                      m-l\ge 12-p+j-u\ge6 .
$$
After skew transpose the filtration quotient has only odd $m-l$,
so this entire error is in $m-l\ge7$. More explicitly the
pair-exchange projection preserves the lower bound, and the first
possible associated grade six is killed by negative transpose.
This proves the desired differential identity on the formal
contact. Exchange of the two hexagons on the paired coefficient
gives the zero second contact, as in the
[oriented calculation](jacobi.md#an-arbitrary-four-spinor-input).
