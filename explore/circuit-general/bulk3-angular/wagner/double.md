# Two numerator powers between the final pairs

Use the [four-anchor model](README.md) and the
[single negative extension](signed.md). At an interior coordinate
we now allow $n_0=-2$. Either the first exponent is negative and
the second is positive, or $a_0=b_0=-1$. In the first case the
bound $b_0\le7$ requires $a_0\ge-9$. In the second case store the
lexicographically smaller of the two lists first. Every other
interior entry is strictly positive.

In the double-negative case the equations at fixed $h$ preserve
this branch or hit the boundary. Indeed changing slot zero moves one
of the two negative ones up to zero. Conversely a single negative
entry cannot reach two negative entries in one unit shift because
the positive entry can at most decrease to zero. At $h=1$ the
auxiliary rises use a pair avoiding slot zero. Stage ten corresponds
to the list $(-2,10,11,11)$ after ordering the three positive sums.
All other lists starting with $-2$ use stage nine. The older lists
and all their auxiliary pairs remain unchanged.

## The radial moments

Suppose $a_i=0$, $b_i=-m$ with $m=0,1,2$. Put the other anchors
at $0,e,\infty$ and denote the variable anchor by $Z$. As before
the left pair is $(X,Y)$ with link $h$ and the right is $(T,Z)$
with link $c_i$. Their coupling is $|Y-Z|^{2m}$. Write
$$
 A=(|Y|^2,|Y-e|^2,1),\qquad B=(|Z|^2,|Z-e|^2,1).
$$
For a triple define
$$
 P(A)=A_0 A_2-\tfrac14(A_0+A_2-A_1)^2.
$$
This is the squared norm of the part of $Y$ perpendicular to $e$.
The corresponding quantity for $Z$ is $P(B)$. Write
$$
 M=A_0B_2+A_2B_0
 -\tfrac12(A_0+A_2-A_1)(B_0+B_2-B_1).
$$
Rotating each pair independently about $e$ preserves both measures
and all factors except the coupling. At fixed radial data the squared
distance is $M-2\sqrt{P(A)P(B)}\cos\theta$, with $\theta$ the angle
between two independent uniform directions in the 15-dimensional
orthogonal space. Its cosine has zero mean by reflection and second
moment $1/15$ because the squared coordinates sum to one with equal
means. The three exact angular factors in ascending order of $m$ are
therefore
$$
 1,\qquad M,\qquad M^2+\frac4{15}P(A)P(B).
$$
Equivalently the coefficient of $A_iB_j$ in $M$ is
$(1-2\delta_{ij})/2$. Both $P$ and $M$ are invariant under simultaneous
permutation of the three anchor indices, using
$4P(A)=2\sum_{i<j}A_i A_j-\sum_i A_i^2$.

Each angular factor is homogeneous of degree $m$ separately in both
triples. For a monomial $A^u B^v$ shift the direct triple on $Y$
by $-u$ and that on $Z$ by $-v$, keeping the two other triples and
both pair links fixed. The shifts restore the incident sums and can
only decrease the powers in the strict pair and triple tests, proving
absolute convergence of each scalar integral. If the right link is
zero this scalar integral factors further into two ordinary bubble
integrals. The same method also accommodates a negative right
link $c_i=-l$ for $l=1,2$. In the resulting right scalar integral,
apply the degree-$l$ angular polynomial a second time, now to
$T,Z$. Both triples have sum $16+l$ and each entry is at most
seven. Each entry is therefore at least $2+l$ before the shift
and at least two afterwards. The two bubble integrals converge.
Multiply both pair results and divide by $\Gamma(8)$ once.
The incoming Gamma weights are frozen throughout.

## Checks of the moments and the previous rows

The [coefficient routine](moments.py) gives 1, 9 and 36 monomials in
the three cases. For the last case the integer matrix obtained
by multiplying the coefficients by 15, in equal row and column
order $00,01,02,11,12,22$ for the quadratic monomials, is
$$
\begin{pmatrix}
4&-8&-8&4&7&4\\
-8&16&1&-8&1&7\\
-8&1&16&7&1&-8\\
4&-8&7&4&-8&4\\
7&1&1&-8&16&-8\\
4&7&-8&4&-8&4
\end{pmatrix}.
$$

The [independent check](double_check.py) only needs the uniform
average on the 30 signed coordinate directions of the transverse
space. This average has the same constant, linear and quadratic
moments as uniform spherical measure. Take one transverse direction
fixed and replace the other by these 30 choices. Sample the axial
coordinate and the transverse radius at
$$
 (0,1), (0,2), (0,3), (1,1), (1,2), (2,1)
$$
in each pair. A polynomial of total degree at most two in the first
two squared distances is determined by these six evaluations.
In fact the three values at axial coordinate zero are on a line
of constant difference of the distances. A polynomial vanishing
there is divisible by that line. The two points at axial coordinate
one similarly force a second parallel linear factor. The last point
forces the remaining constant to vanish. With the homogeneous
degrees checked separately, 36 evaluations for each of the three
powers suffice. All 108 identities hold over the rationals.

An independent check of every bubble pair uses Gaussian means.
With the two positive Schwinger parameters at a point written
as $\lambda(1-t),\lambda t$, the mean is $te$ and each coordinate
has variance $1/(2\lambda)$. For the other point use
$\mu(1-s),\mu s$. Put $R=(t-s)^2$ and
$W=1/\lambda+1/\mu$. The Gaussian expectations of the three
successive link insertions are
$$
 1,\qquad R+8W,\qquad R^2+18RW+72W^2,
$$
by the second and fourth moments of 16 independent Gaussian
coordinates. For the two visible powers $i,j$, integrating an
extra factor $\lambda^{-p}t^k$ in the Gaussian normalization
gives
$$
 \frac{\Gamma(i+j-8-p)\,\Gamma(8-i+p+k)\,\Gamma(8-j+p)}
 {\Gamma(i)\,\Gamma(j)\,\Gamma(16-i-j+2p+k)}.
$$
This follows by integrating the exponential
$\exp(-\lambda t(1-t))$ first, then using the beta integral in $t$.
For each insertion power $m=0,1,2$, all ordered triples summing
to $16+m$ with entries below eight occur on both points.
The Gaussian answer agrees in all $441+225+100=766$ ordered cases.

The same [replay](double_check.json) enumerates the ordered
lists with $n_0=-1$ or $-2$, $1\le h\le7$,
$1\le n_i\le15-h$ for $i>0$ and $\sum n_i=32-2h$.
It records the priority, all coordinates, all fixed-level rows
with their cut data, the additional boundary rows at $h=2$ and
sample auxiliary systems with $d=(3,3,2,1,0,0)$ at $h=1$.

| First sum | Lists | Coordinates | Divergence rows | Sample lifts | Lift rows |
|---:|---:|---:|---:|---:|---:|
| $-1$ | 329 | 24,780 | 70,114 | 30 | 13,074 |
| $-2$ | 266 | 19,272 | 56,767 | 9 | 3,298 |

For $n_0=-1$ the digest equals the digest of these same lists
computed before this extension. The [older test](signed_check.py)
covers the nonnegative sums. In general the $-2$ branch of the
coordinate generator, the new swap of two negative entries and
the two new priorities all require $n_0=-2$. The auxiliary rise
never decreases a negative sum. The other shifts never decrease
any paired sum. Therefore all earlier systems keep their
coordinates, order, cut tests and choices.

## Streaming reduction

The [driver](streamed.py) takes the compact eleven- or twelve-edge JSON from
[scalar.py](scalar.py). It checks the canonical digest without
expanding the input into a list of lists. Each power tuple
and its original integer coefficient are stored in 20 bytes.
An eleven-power record has a trailing zero in the power list,
unambiguous since all input powers belong to $1,\ldots,7$.
The [independent packing replay](../../../../notes/reviews/2026-12-13-wagner-stream.md#eleven-and-twelve-input-powers)
compares the full ordered seeds at both widths.
As in the previous calculation the ordered anchor labels are
preserved at every shift. The first sweeps are grouped by sorted
spectator powers. Their unresolved coordinates are collected
before any step that changes the spectator.

Each terminal row retains all four powers at each integrated
vertex, the six pair powers, the link power and its complete
signed rational weight. Equal records may be emitted in more
than one batch. The assembly reads every record, checks all
strict cuts and sums duplicates over the rationals. The 19-byte
temporary keys store the powers alone. All arithmetic after
unpacking is exact.

The driver uses the same simultaneous pin permutations as in
[the preceding calculation](signed.md). After any 200,000
distinct path keys, the pending terms go to scratch files by
link power and a checksum of the 11 signed bytes. The four
buckets for each link power from three through seven are only
for memory control. The full eleven bytes are compared to combine
identical entries. The endpoint equations are linear in the input
weights, so each bucket can be reduced separately, keeping all
link shifts and contact terms. The resulting Laurent coefficients
are summed before integration. Checksums for record files refer
to the complete uncompressed lines including the final newline.

~~~sh
python3 -B signed_check.py | cmp - signed_check.json
python3 -B double_check.py | cmp - double_check.json
archive="$(mktemp -d)"
python3 -B scalar.py "$archive" 392
export HTF_ENDPOINT_CACHE="$archive/cache"
python3 -B streamed.py "$archive/392.scalar.json" --archive "$archive" --stop reduced
python3 -B streamed.py "$archive/392.scalar.json" --archive "$archive" --resume reduced --stop prepared
python3 -B streamed.py "$archive/392.scalar.json" --archive "$archive" --resume prepared
~~~

Use a fresh archive for a full replay. A restart with the same
archive reuses completed spectator batches or endpoint buckets,
verifying the original scalar digest or the bucket digest.

## Graph 398

For [398](398.json) the integrated minor gives 1,320,555 terms in
16 spectator classes. The reduction has 15,735,947 terminal terms.
The collected endpoint pairs number 3,796,848. Adding the product
and endpoint planes gives 46,312 rows before integrating the
two-point sector separately. In the [unit frame](../README.md#current-and-orientation-conventions)
the sum of all three sectors is
$$
-\frac{197408513119459489}{5631771259699200000}
+\frac{36655005665415959}{117328567910400000}\zeta(3)
+\frac{229539857}{603542016000}\zeta(3)^2
+\frac{36256481113327}{130365075456000}\zeta(5)
-\frac{8611115587}{13795246080}\zeta(7).
$$
Its floor after multiplication by $10^{28}$ is $419700482742340967$.
The [independent verification](../../../../notes/reviews/2026-12-13-wagner-stream.md)
includes all three sectors. The final minimum paired sum on this
graph is zero. This evaluation tests streaming separately from the
negative-power algebra. To reproduce the calculation, substitute 398
throughout the driver commands above. Compare the final standard output
to [398.json](398.json).

## Graph 392

For [392](392.json) the anchor labels are $1,2,7$, the spectator
is $4$, and the linked pair is $3,5$. Of the 1,760,889 terms from
the original determinant, 7,176 have first paired sum $-1$ and
841 have first paired sum $-2$. The latter comprise 656 with one
negative power and 185 with both powers equal to $-1$.

The 18 spectator classes require 608,075 fixed-level systems.
These give 24,851,466 boundary terms and leave 158,307 coordinates
at link power one. The three subsequent sweeps have the following
exact counts.

| Sweep | Additional boundary terms | Remaining coordinates |
|---|---:|---:|
| Single | 9,322,518 | 71 |
| Pooled | 48,143 | 6 |
| Promoted | 5,599 | 0 |

The resulting 34,227,726 contributions consist of 19,121,156
triangle products, 14,853,493 path contributions and
$194004+51881+7192$ two-point products at angular orders zero,
one and two respectively. After combining coefficients there are
9,504,807 endpoint pairs. The product and endpoint planes have
$17559+28885=46444$ rows in total, with zero residual diagonal.
Adding the two-point sector in the
[unit frame](../README.md#current-and-orientation-conventions)
gives
$$
-\frac{48918471264214662823}{1064404768083148800000}
+\frac{655957870477720513}{1642599950745600000}\zeta(3)
+\frac{138616487}{10561985280000}\zeta(3)^2
+\frac{46563042599669}{130365075456000}\zeta(5)
-\frac{1222862969}{1532805120}\zeta(7).
$$
The [rational zeta bounds](../../../../notes/reviews/2026-12-13-path-bare.md)
put its product with $10^{28}$ strictly between
$-110140158454598979$ and $-110140158454598978$.
Compare the final standard output of the driver commands above to
[392.json](392.json).

## Graph 354

For [354](354.json) take anchors $1,2,7$, spectator $4$ and
linked pair $3,5$. There are 1,253,715 scalar terms in eighteen
spectator classes. The 248,841 fixed-level systems leave 61,692
coordinates at link power one. The single, pooled and promoted
steps leave 56, 3 and 0 respectively. The 16,900,464 terminal rows
consist of 10,510,804 triangle products, 6,384,631 path contributions
and 5,029 two-point products. Collecting gives 4,340,151 distinct
endpoint coefficients. The two planes have $17479+30184=47663$
rows with zero residual diagonal. Adding the direct sector in the
[unit frame](../README.md#current-and-orientation-conventions) gives
$$
\frac{28374347152111567501}{118267196453683200000}
-\frac{427870494722155183}{205324993843200000}\zeta(3)
+\frac{884783821}{12674382336000}\zeta(3)^2
-\frac{121441567998089}{65182537728000}\zeta(5)
+\frac{4556877619}{1094860800}\zeta(7).
$$
The floor after multiplication by $10^{28}$ is $-68955874431958346$.
The [independent integration](../../../../notes/reviews/2026-12-13-wagner-stream.md)
checks each sector. Replace 392 by 354 in the driver commands above
and compare the final output with [354.json](354.json).

## Graph 405

For [405](405.json) the anchors are $0,4,5$, the spectator is $1$
and the linked pair is $6,7$. Of the original 1,359,627 scalar terms,
3,294 have paired sum $-1$ and 333 have paired sum $-2$, including
73 with both powers negative. Across sixteen spectator classes
the 329,559 fixed-level systems leave 101,992 coordinates at
link power one. The three sweeps leave 51, 3 and 0 respectively.

The 21,712,468 terminal terms comprise 13,059,023 triangle products,
8,551,213 path contributions and $82634+17704+1894$ two-point
products at angular orders zero, one and two. Combining equal
labels yields 5,551,434 endpoint coefficients. The two planes have
$17580+28624=46204$ rows and zero residual diagonal. With the
two-point contribution the [unit-frame](../README.md#current-and-orientation-conventions)
answer is
$$
-\frac{366629769559706903}{2111914222387200000}
+\frac{22177803187764181}{14666070988800000}\zeta(3)
+\frac{82503781}{301771008000}\zeta(3)^2
+\frac{4407127057741}{3259126886400}\zeta(5)
-\frac{2894583431}{958003200}\zeta(7).
$$
The [independent integration](../../../../notes/reviews/2026-12-13-wagner-stream.md)
reproduces all five coefficients and places $10^{28}$ times this
period strictly between $-35370774509739150$ and $-35370774509739149$.
Replace 392 by 405 in the driver commands and compare the final
output with [405.json](405.json).

## Graph 396

For [396](396.json) the anchors are $1,2,7$, the spectator is $4$
and the linked pair is $3,5$. The 1,817,415 input terms split over
eighteen spectator classes. The 262,550 fixed-level systems leave
59,054 coordinates at link power one. The single, pooled and
promoted sweeps leave 44, 6 and 0 respectively. Of 16,561,977
terminal contributions there are 9,836,170 triangle products,
6,721,455 path terms and 4,352 two-point products. The combined
4,477,872 endpoint coefficients and the triangle products give
$38115+16857=54972$ plane rows with zero residual diagonal.

After the two-point contribution, the
[unit-frame](../README.md#current-and-orientation-conventions)
value is
$$
\frac{4618119886718370209}{29566799113420800000}
-\frac{739687459294530073}{547533316915200000}\zeta(3)
+\frac{10947269647}{28165294080000}\zeta(3)^2
-\frac{105001758585701}{86910050304000}\zeta(5)
+\frac{744230841793}{275904921600}\zeta(7).
$$
The [independent calculation](../../../../notes/reviews/2026-12-13-wagner-stream.md)
places $10^{28}$ times the result strictly between $61359042216329315$
and $61359042216329316$. Replace 392 by 396 in the driver commands
and compare with [396.json](396.json).

## Graph 368

For [368](368.json) take anchors $1,2,7$, spectator $4$ and
linked pair $3,5$. The 168,188 scalar terms split into six
spectator classes. The 42,572 fixed-level systems leave 17,697
coordinates at link power one. The single, pooled and promoted
sweeps leave 35, 6 and 0 respectively. The 3,672,700 terminal
contributions comprise 2,463,875 products and 1,208,825 paths.
The latter reduce to 813,029 distinct endpoint coefficients.
The planes have $16799+37422=54221$ rows with zero residual
diagonal. There is no separate two-point contribution.

The [unit-frame](../README.md#current-and-orientation-conventions)
value is
$$
\frac{185177272501643}{2444345164800000}
-\frac{533803210519693}{814781721600000}\zeta(3)
+\frac{23239}{653184000}\zeta(3)^2
-\frac{98666881}{167961600}\zeta(5)
+\frac{3764694763}{2874009600}\zeta(7).
$$
The [independent integration](../../../../notes/reviews/2026-12-13-wagner-stream.md)
places $10^{28}$ times the result strictly between $-163805863010076216$
and $-163805863010076215$. Replace 392 by 368 in the driver commands
and compare with [368.json](368.json).

## Graph 383

For [383](383.json) use the eleven-edge record with placement one.
The anchors are $2,5,7$, the spectator is $6$ and the linked pair
is $1,3$. The 77,561 terms split into seven spectator classes,
including 290 terms with paired sum $-1$. The 38,448 fixed-level
systems leave 12,192 coordinates at link power one. The single,
pooled, promoted and inverse sweeps leave 41, 14, 4 and 0 respectively.

Of 2,731,075 terminal contributions, 1,778,494 are triangle products,
936,109 are path contributions and $14037+2435$ are two-point
products at angular orders zero and one. The collected 660,404
endpoint coefficients and the products give $32463+16640=49103$
plane rows with zero residual diagonal. Including the two-point sector,
the [unit-frame](../README.md#current-and-orientation-conventions)
answer is
$$
\frac{1567249476328561}{21901332676608000}
-\frac{2837414658044257}{4562777640960000}\zeta(3)
+\frac{2172067}{234710784000}\zeta(3)^2
-\frac{2013035676943}{3621252096000}\zeta(5)
+\frac{226634879}{182476800}\zeta(7).
$$
The [independent integration](../../../../notes/reviews/2026-12-13-wagner-stream.md)
places $10^{28}$ times the value strictly between $-72348333381906084$
and $-72348333381906083$. Run the complete sequence with

~~~sh
archive="$(mktemp -d)"
python3 -B scalar.py "$archive" 383
python3 -B streamed.py "$archive/383.scalar.json" --archive "$archive" --placement 1 | cmp - 383.json
~~~

## Graph 357

For [357](357.json) take anchors $1,2,7$, spectator $4$ and
linked pair $3,5$. The 293,028 scalar terms give sixteen spectator
classes. The 12,936 fixed-level systems leave 12,665 coordinates at
link power one. The single, pooled and promoted sweeps leave 25, 3
and 0 respectively. Of 3,117,466 terminal contributions, 2,364,752
are triangle products and 752,714 are paths. The paths reduce to
510,196 endpoint coefficients. Both planes together have
$16554+29332=45886$ rows with zero residual diagonal.
There are no additional two-point terms.

The [unit-frame](../README.md#current-and-orientation-conventions)
period is
$$
-\frac{2727533649054178183}{19711199408947200000}
+\frac{1247742973047773}{1036994918400000}\zeta(3)
+\frac{7558703}{234710784000}\zeta(3)^2
+\frac{3894914313517}{3621252096000}\zeta(5)
-\frac{438536707}{182476800}\zeta(7).
$$
The [independent integration](../../../../notes/reviews/2026-12-13-wagner-stream.md)
puts $10^{28}$ times the result strictly between $-23632171555821648$
and $-23632171555821647$. Replace 392 by 357 in the driver commands
and compare with [357.json](357.json).

## Graph 322

For [322](322.json) take placement one with anchors $3,4,6$,
spectator $7$ and linked pair $0,5$. Of the 95,490 scalar terms,
3,469 have first paired sum $-1$ and 544 have first sum $-2$,
including 80 with both powers negative. Across nine spectator
classes the 35,008 fixed-level systems leave 30,282 coordinates
at link power one. The single, pooled and promoted sweeps
leave 6, 3 and 0 respectively.

The 1,838,250 terminal contributions comprise 1,117,343 triangle
products, 654,078 path terms and $49004+15763+2062$ two-point
products at angular orders zero, one and two. The collected
463,783 endpoint coefficients and triangle products give
$23192+16461=39653$ plane rows and zero residual diagonal.
With the two-point contribution the
[unit-frame](../README.md#current-and-orientation-conventions)
answer is
$$
-\frac{61354415516423}{111995451187200000}
+\frac{47291383266349}{11406944102400000}\zeta(3)
+\frac{484009}{22004136000}\zeta(3)^2
+\frac{15317612579}{3621252096000}\zeta(5)
-\frac{801101}{91238400}\zeta(7).
$$
The [independent calculation](../../../../notes/reviews/2026-12-13-wagner-stream.md)
puts $10^{28}$ times the answer strictly between $11111157491026041$
and $11111157491026042$. Replace 383 by 322 in the placement-one
commands above and compare with [322.json](322.json).

## Graph 400

For [400](400.json) take anchors $1,3,6$, spectator $5$ and
linked pair $2,4$. The 317,979 inputs split into fifteen spectator
classes. The 8,182 fixed-level systems leave 10,241 coordinates
at link power one. The single, pooled and promoted steps leave
10, 3 and 0 respectively. The 2,459,736 terminal contributions
consist of 1,869,645 triangle products and 590,091 path terms.
The latter combine into 403,484 endpoint coefficients. The two
planes have $16583+22283=38866$ rows with zero residual diagonal.

The complete [unit-frame](../README.md#current-and-orientation-conventions)
result is
$$
-\frac{11653181960329373}{39109522636800000}
+\frac{4220778793197761}{1629563443200000}\zeta(3)
-\frac{229711}{1047816000}\zeta(3)^2
+\frac{598409189963}{258660864000}\zeta(5)
-\frac{594454411}{114960384}\zeta(7).
$$
The [independent calculation](../../../../notes/reviews/2026-12-13-wagner-stream.md)
puts $10^{28}$ times the answer strictly between $203100962939939319$
and $203100962939939320$. Replace 392 by 400 in the driver commands
and compare with [400.json](400.json).

## Graph 335

For [335](335.json) take anchors $0,5,7$, spectator $3$ and
linked pair $4,6$. The 101,834 scalar inputs give 17 spectator
classes and 44,034 fixed-level systems, leaving 27,889 coordinates
at link power one. The single, pooled and promoted passes leave
31, 3 and 0 coordinates respectively. The 4,994,396 terminal
contributions split into 3,497,268 triangle products, 1,477,053
path terms, 18,050 ordinary two-point terms and 2,025 second
moments. The 967,070 grouped path coefficients give 22,984 plane
rows. Together with 17,505 product rows these give zero residual
diagonal.

Including the two-point terms, the
[unit-frame](../README.md#current-and-orientation-conventions)
value is
$$
-\frac{2636031786451087}{21999106483200000}
+\frac{251420220449477}{241416806400000}\zeta(3)
-\frac{350101}{9144576000}\zeta(3)^2
+\frac{612780417659}{658409472000}\zeta(5)
-\frac{189747461}{91238400}\zeta(7).
$$
The [independent calculation](../../../../notes/reviews/2026-12-13-wagner-stream.md)
puts $10^{28}$ times the answer strictly between $-3935130565123377$
and $-3935130565123376$. Replace 392 by 335 in the driver commands
and compare with [335.json](335.json).

## Graph 330

Use placement one in [330](330.json) with anchors $3,4,6$,
spectator $7$ and linked pair $0,5$. Among the
275,794 input monomials, 480 attain the minimum paired sum
$-2$, including 63 with both powers negative. The 15 spectator classes require
149,974 fixed-level systems. At link power one, 57,832
residual coordinates remain before the cascade. The subsequent
counts are 35 after single reduction, 6 after pooled reduction, 0 after promoted reduction.
The 8,869,314 terminal contributions split into 5,449,019 triangle products, 3,280,558 path terms, 106,254 ordinary two-point terms, 29,256 second moments, 4,227 fourth moments.
The 2,230,808 collected path coefficients give 30,323 plane rows,
which combine with 16,792 product rows with vanishing diagonal.

Adding the direct products gives the
[unit-frame](../README.md#current-and-orientation-conventions) value
$$
\frac{19521458849070307421}{532202384041574400000}
-\frac{65623618758685769}{205324993843200000}\zeta(3)
-\frac{3698663497}{12674382336000}\zeta(3)^2
-\frac{3570388639691}{12415721472000}\zeta(5)
+\frac{467701261}{729907200}\zeta(7).
$$
The [independent calculation](../../../../notes/reviews/2026-12-13-wagner-stream.md)
places $10^{28}$ times this answer strictly between $-344596099041957274$ and
$-344596099041957273$. Replace 392 by 330 in the driver commands and include
`--placement 1` in each invocation of `streamed.py`.
Compare the resulting archive with [330.json](330.json).

## Graph 375

Use placement one in [375](375.json) with anchors $2,5,7$,
spectator $6$ and linked pair $1,3$. Among the
480,257 input monomials, 645 attain the minimum paired sum
$-2$, including 121 with both powers negative. The 18 spectator classes require
158,733 fixed-level systems. At link power one, 65,860
residual coordinates remain before the cascade. The subsequent
counts are 61 after single reduction, 6 after pooled reduction, 0 after promoted reduction.
The 10,801,254 terminal contributions split into 6,726,263 triangle products, 3,925,228 path terms, 114,345 ordinary two-point terms, 31,003 second moments, 4,415 fourth moments.
The 2,587,449 collected path coefficients give 30,325 plane rows,
which combine with 16,795 product rows with vanishing diagonal.

Adding the direct products gives the
[unit-frame](../README.md#current-and-orientation-conventions) value
$$
\frac{7838669619281398531}{266101192020787200000}
-\frac{209664152392973177}{821299975372800000}\zeta(3)
-\frac{3025176997}{25348764672000}\zeta(3)^2
-\frac{59858216258591}{260730150912000}\zeta(5)
+\frac{50897837}{99532800}\zeta(7).
$$
The [independent calculation](../../../../notes/reviews/2026-12-13-wagner-stream.md)
places $10^{28}$ times this answer strictly between $31076684424002291$ and
$31076684424002292$. Replace 392 by 375 in the driver commands and include
`--placement 1` in each invocation of `streamed.py`.
Compare the resulting archive with [375.json](375.json).

## Graph 370

Use placement zero in [370](370.json) with anchors $1,3,6$,
spectator $5$ and linked pair $2,7$. Among the
103,604 input monomials, 432 attain the minimum paired sum
$-1$. The 17 spectator classes require
44,384 fixed-level systems. At link power one, 28,123
residual coordinates remain before the cascade. The subsequent
counts are 31 after single reduction, 3 after pooled reduction, 0 after promoted reduction.
The 5,027,305 terminal contributions split into 3,518,365 triangle products, 1,488,838 path terms, 18,077 ordinary two-point terms, 2,025 second moments.
The 973,437 collected path coefficients give 22,984 plane rows,
which combine with 17,505 product rows with vanishing diagonal.

Adding the direct products gives the
[unit-frame](../README.md#current-and-orientation-conventions) value
$$
-\frac{47683185522055571}{703971407462400000}
+\frac{47399762390371}{80472268800000}\zeta(3)
-\frac{497597}{100590336000}\zeta(3)^2
+\frac{3812026239523}{7242504192000}\zeta(5)
-\frac{107319197}{91238400}\zeta(7).
$$
The [independent calculation](../../../../notes/reviews/2026-12-13-wagner-stream.md)
places $10^{28}$ times this answer strictly between $2534800792856620$ and
$2534800792856621$. Replace 392 by 370 in the driver commands and include
`--placement 0` in each invocation of `streamed.py`.
Compare the resulting archive with [370.json](370.json).

## Graph 334

Use placement zero in [334](334.json) with anchors $1,3,6$,
spectator $5$ and linked pair $2,7$. Among the
107,983 input monomials, 210 attain the minimum paired sum
$-2$, including 24 with both powers negative. The 11 spectator classes require
88,603 fixed-level systems. At link power one, 32,183
residual coordinates remain before the cascade. The subsequent
counts are 13 after single reduction, 1 after pooled reduction, 0 after promoted reduction.
The 5,328,927 terminal contributions split into 3,342,434 triangle products, 1,917,780 path terms, 54,313 ordinary two-point terms, 12,773 second moments, 1,627 fourth moments.
The 1,358,516 collected path coefficients give 28,717 plane rows,
which combine with 17,115 product rows with vanishing diagonal.

Adding the direct products gives the
[unit-frame](../README.md#current-and-orientation-conventions) value
$$
\frac{3946049297024663}{422382844477440000}
+\frac{1425667999073}{32591268864000}\zeta(3)
-\frac{6673}{98232750}\zeta(3)^2
-\frac{7333066487}{226328256000}\zeta(5)
-\frac{159647}{5702400}\zeta(7).
$$
The [independent calculation](../../../../notes/reviews/2026-12-13-wagner-stream.md)
places $10^{28}$ times this answer strictly between $149259098759465452$ and
$149259098759465453$. Replace 392 by 334 in the driver commands and include
`--placement 0` in each invocation of `streamed.py`.
Compare the resulting archive with [334.json](334.json).

## Graph 336

Use placement zero in [336](336.json) with anchors $0,5,7$,
spectator $3$ and linked pair $4,6$. Among the
275,931 input monomials, 310 attain the minimum paired sum
$-2$, including 56 with both powers negative. The 18 spectator classes require
136,724 fixed-level systems. At link power one, 54,351
residual coordinates remain before the cascade. The subsequent
counts are 54 after single reduction, 3 after pooled reduction, 0 after promoted reduction.
The 10,436,154 terminal contributions split into 6,827,490 triangle products, 3,528,629 path terms, 63,770 ordinary two-point terms, 14,522 second moments, 1,743 fourth moments.
The 2,321,198 collected path coefficients give 28,725 plane rows,
which combine with 17,397 product rows with vanishing diagonal.

Adding the direct products gives the
[unit-frame](../README.md#current-and-orientation-conventions) value
$$
-\frac{3848618188142305729}{24191017456435200000}
+\frac{1151384111363870113}{821299975372800000}\zeta(3)
+\frac{2063773687}{6337191168000}\zeta(3)^2
+\frac{5409859214833}{4345502515200}\zeta(5)
-\frac{509862671}{182476800}\zeta(7).
$$
The [independent calculation](../../../../notes/reviews/2026-12-13-wagner-stream.md)
places $10^{28}$ times this answer strictly between $109195044877219712$ and
$109195044877219713$. Replace 392 by 336 in the driver commands and include
`--placement 0` in each invocation of `streamed.py`.
Compare the resulting archive with [336.json](336.json).

## Graph 378

Use placement zero in [378](378.json) with anchors $1,3,6$,
spectator $5$ and linked pair $2,7$. Among the
112,279 input monomials, 150 attain the minimum paired sum
$0$. The spectator has negative power at infinity in
1,228 terms, including 110 at power $-2$. The
28 spectator classes require
103,338 fixed-level systems. At link power one, 27,489
residual coordinates remain before the cascade. The subsequent
counts are 57 after single reduction, 7 after pooled reduction, 0 after promoted reduction.
The 7,438,368 terminal contributions split into 5,115,482 triangle products, 2,319,330 path terms, 3,556 ordinary two-point terms.
The 1,426,058 collected path coefficients give 35,280 plane rows,
which combine with 16,225 product rows with vanishing diagonal.

Adding the direct products gives the
[unit-frame](../README.md#current-and-orientation-conventions) value
$$
\frac{21980209966313}{5866428395520000}
-\frac{70925969987}{1851776640000}\zeta(3)
-\frac{735541}{2095632000}\zeta(3)^2
-\frac{1389261443}{41150592000}\zeta(5)
+\frac{880039}{11404800}\zeta(7).
$$
The [independent calculation](../../../../notes/reviews/2026-12-13-wagner-stream.md)
places $10^{28}$ times this answer strictly between $104632315453731843$ and
$104632315453731844$. Replace 392 by 378 in the driver commands and include
`--placement 0` in each invocation of `streamed.py`.
Compare the resulting archive with [378.json](378.json).

## Graph 363

Use placement zero in [363](363.json) with anchors $0,4,5$,
spectator $1$ and linked pair $6,7$. Among the
239,219 input monomials, 60 attain the minimum paired sum
$0$. The spectator has negative power at infinity in
782 terms, including 33 at power $-2$. The
25 spectator classes require
350,006 fixed-level systems. At link power one, 111,107
residual coordinates remain before the cascade. The subsequent
counts are 81 after single reduction, 6 after pooled reduction, 0 after promoted reduction.
The 23,920,693 terminal contributions split into 15,923,391 triangle products, 7,993,459 path terms, 3,843 ordinary two-point terms.
The 4,993,456 collected path coefficients give 32,101 plane rows,
which combine with 17,262 product rows with vanishing diagonal.

Adding the direct products gives the
[unit-frame](../README.md#current-and-orientation-conventions) value
$$
\frac{20232258423421399}{156438090547200000}
-\frac{1831788458700337}{1629563443200000}\zeta(3)
-\frac{1023623}{8382528000}\zeta(3)^2
-\frac{728545366019}{724250419200}\zeta(5)
+\frac{1434703159}{638668800}\zeta(7).
$$
The [independent calculation](../../../../notes/reviews/2026-12-13-wagner-stream.md)
places $10^{28}$ times this answer strictly between $-220167311316585366$ and
$-220167311316585365$. Replace 392 by 363 in the driver commands and include
`--placement 0` in each invocation of `streamed.py`.
Compare the resulting archive with [363.json](363.json).

## Graph 393

Use placement zero in [393](393.json) with anchors $1,2,7$,
spectator $4$ and linked pair $3,5$. Among the
321,477 input monomials, 108 attain the minimum paired sum
$0$. The spectator has negative power at infinity in
1,583 terms, including 66 at power $-2$. The
28 spectator classes require
368,852 fixed-level systems. At link power one, 88,962
residual coordinates remain before the cascade. The subsequent
counts are 57 after single reduction, 7 after pooled reduction, 0 after promoted reduction.
The 23,522,139 terminal contributions split into 15,089,930 triangle products, 8,425,628 path terms, 6,581 ordinary two-point terms.
The 5,183,740 collected path coefficients give 34,739 plane rows,
which combine with 17,225 product rows with vanishing diagonal.

Adding the direct products gives the
[unit-frame](../README.md#current-and-orientation-conventions) value
$$
-\frac{428819634821929}{6704489594880000}
+\frac{120661546166291}{217275125760000}\zeta(3)
+\frac{32271383}{301771008000}\zeta(3)^2
+\frac{1802028525083}{3621252096000}\zeta(5)
-\frac{38298188479}{34488115200}\zeta(7).
$$
The [independent calculation](../../../../notes/reviews/2026-12-13-wagner-stream.md)
places $10^{28}$ times this answer strictly between $-37706909785086194$ and
$-37706909785086193$. Replace 392 by 393 in the driver commands and include
`--placement 0` in each invocation of `streamed.py`.
Compare the resulting archive with [393.json](393.json).
