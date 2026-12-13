# Level 36 at eighteen flavours. Endpoint and Berezin review

The [archive reader](../../explore/twisted-holography-N4/finiteN_k2/stable-lift/level36-explicit/coherent_archive.py)
distinguishes two representatives. The **intermediate** coherent
expansion has nine inverse connections and \(j\) antifield connections
in column \(0\le j\le 9\). Its degree-zero term differs from the
earlier all-ordinary seed. The **final** corrected representative
returned by the column reader has the 633 original all-ordinary
trace products in degree zero and adds the
[prefix correction](../../explore/twisted-holography-N4/finiteN_k2/stable-lift/level36-explicit/pure-seed.json)
in degree one. Columns two through nine agree. Both normalized integrals
are exactly the centred level-36 primary. The ten tables and direct
integral below concern the intermediate expansion.

## All ten coefficient tables

Follow the [row and sign conventions](../../explore/twisted-holography-N4/finiteN_k2/stable-lift/README.md#polarizing-the-one-sided-differential).
For the active row set \(A\), let \(Y\) contain its nine inverse rows.
Let \(c(\pi)\) count cycles including fixed points **within the specified
set**. The required coefficient on a wiring is the right action of

\[
 G_Y^+(2)=\sum_{\pi\in S_Y}2^{c(\pi)}\pi,\qquad
 G_A^-(18)=\sum_{\pi\in S_A}\operatorname{sgn}(\pi)18^{c(\pi)}\pi,
 \qquad F_{Y,A}=G_Y^+(2)G_A^-(18)^{-1}.
\]

Simultaneous relabelling conjugates both sums. The second factor is
central on all active rows, so the order of these two factors can be
reversed. The coefficient on each individual permutation depends only on
its cycles read as necklaces of the two row marks. Two permutations with
identical necklaces are conjugate by matching the corresponding cycles
letter for letter. Rotations preserving a cycle's marks and permutations
of repeated necklaces generate the full stabilizer. The odd row sign
belongs to the exterior ordering of the diagram. It does not twist this
group algebra coefficient.

The [independent checker](verify_20261213_colour_gram.cpp) decodes one
labelled permutation per key. It counts each orbit by dividing
\(9!j!\) by the product of the stabilizer orders above, verifies key
uniqueness and recovers \((9+j)!\) in each column. The checker computes
\(F_{Y,Y}G_Y^-(18)=G_Y^+(2)\) by all \(30\cdot9!=10\,886\,400\)
convolution summands on the thirty target cycle types.

For every decoded permutation and every selected antifield row \(i\),
the checker swaps the actual outgoing targets of rows \(i,a\). Write
\(J_i(B)=\sum_{a\in B}(ia)\) for sets excluding \(i\). The two endpoint
identities, with the same exterior sign factored out, are

\[
\begin{aligned}
 F_{Y,A}\bigl(18-J_i(A\setminus\{i\})\bigr)
   &= F_{Y,A\setminus\{i\}},\\
 F_{Y,A}\bigl(2+J_i(Y)\bigr)
   &= F_{Y\cup\{i\},A}.
\end{aligned}
\]

On the first right side extend permutations by the fixed point \(i\).
Every permutation moving \(i\) must receive zero. This is checked against
the preceding table over the rationals. The first equation determines
the new table uniquely since the sum of at most seventeen permutation
operators has norm at most seventeen in the regular representation.
Inserting \(i\) after an existing row in a cycle or making it a singleton
proves the factorizations of \(G^-\) and \(G^+\) with the indicated
minus and plus signs. Thus the verified first equation and initial
convolution imply the second equation as well. The checker additionally
forms the second left side and verifies equality across every choice of
newly inverse row producing the same recoloured class, with full orbit
coverage. The [log](2026-12-13-colour-gram.log) records the column,
class count, covered permutations, individual choices of \(i\) and
recoloured class count. There are 263,433 classes, 2,144,151 choices
of \(i\) and 229,019 recoloured classes.

The physical differential splits a letter into two linked by an ordinary
edge. Map the old incoming column to the first letter and the old
outgoing row to the second. Swapping any two old targets before or after
this operation gives the same new wiring. The ordered antifield list
stays fixed. In the convention with all \(h\) first, a physical split
carries the ordinary graded prefix sign times \((-1)^j\), and removing
the \(r\)-th antifield carries \((-1)^{r-1}\). These are precisely the
signs obtained by performing the two operations in the interleaved
word and then moving the remaining \(h\)'s to the front. Thus the same
tables apply to both the endpoint and the physical split, including
when a split creates an extra ordinary row.

## Replay of the ten word columns

The [independent word checker](verify_20261213_colour_words.py) starts
from the original list of letter splits. Every ordered pair \(b,c\)
in that list has a unique parent \(a\) and coefficient \(q\) in \(Qa\).
To parse a segment joined by \(h\)'s, contract its last pair first and
multiply by \(-q(-1)^{|b|}\), with \(|b|\) the physical parity.
This reconstructs each of the 25 local words and its coefficient.
The checker also tests **every** split at each possible position and
every cut into a prefix and suffix. Inserting \(b h c\) in place of \(a\)
gives precisely \(-q(-1)^{|b|}\) times the coefficient before insertion.
Deleting \(h\) to the ordinary edge then cancels the physical split.
Deleting \(h\) to the inverse edge gives the two shorter substituted
segments with their product coefficient times \(-q\), including the
graded sign from crossing the prefix. These matches exhaust the 24 local
cuts, in both directions.

For each trace the checker computes the number of distinct rotations
of its decoration preserving the original undecorated trace. It then
counts permutations of identical trace factors modulo their decorated
stabilizers. Checking distinct orbits and summing their sizes recovers
the full product of the local choices. For every record in the compressed
stream, mixed-radix division recovers the trace choices. Counting all
pairs of an earlier odd physical field and a later antifield, within and
between groups, reproduces its sign. The resulting [receipt](2026-12-13-colour-words.json)
covers 765 trace orbits, all 15,211,619 signed records and 20,924,487
terms before these stabilizers. There are 127,113,300 physical splits
and as many deletions in each of the two endpoint channels before the
permutation multiplication. Column nine has no physical split.

After cancellation at ordinary edges the inverse-edge sum is therefore
the substitution into the seed variation, with every original edge
changed to \(-y\). To check why the first matrix identity suffices at
**all** degrees, factor the generic comparison \(y\) through a
two-dimensional space. In any trace the successive factors flanking
each substituted segment compress that segment to a two by two matrix
of the original parity. The generic rank-two seed variation is a
polynomial identity for these matrices over the graded ring with the
antifields adjoined. It follows degree by degree. Equivalently, after
polarization the coefficients vanish on all rank-two pairings on the
inverse slots. The positive Gram factor, the Gram matrix of exactly these
permutation tensors, kills their kernel. Commutation with the negative
Gram inverse gives zero in the original diagrams. This argument
imposes no rank relation on the original inverse meson.

## Direct integral

Keep the empty meson \(m\) independent, with odd columns \(\alpha_i\)
and odd rows \(\beta_i\) of length eighteen. Initially localize only
this formal algebra. Put \(y_{ij}=\beta_i m^{-1}\alpha_j\), let \(z_i\)
be commuting parameters and take an arbitrary wiring \(\sigma\) on the
nine slots. With \(Z=\operatorname{diag}(z_1,\dots,z_9)\),

\[
 \det\!\left(m+\sum_{i=1}^9 z_i\alpha_{\sigma(i)}\beta_i\right)^2
 =(\det m)^2
   \det\!\left(I+Z(y_{i,\sigma(j)})_{ij}\right)^{-2}.
\]

Indeed in every positive power of the trace logarithm, taking the
initial odd column to the end crosses an odd number of odd factors.
This gives the minus sign in the exponent. For any even-entry matrix
\(B\), the same trace logarithm grouped into disjoint cycles gives

\[
 [z_1\cdots z_s]\det(I+ZB)^r
 =\sum_{\pi\in S_s}\operatorname{sgn}(\pi)r^{c(\pi)}
          \prod_{i=1}^s B_{i,\pi(i)} .
\]

At \(s=9,\ r=-2\), the coefficient on the right of the first identity
is therefore \((-1)^9(\det m)^2\) times the all-\(y\) wiring
\(\sigma G_Y^+(2)\). The left side is polynomial. For any \(j\) one
may first apply \(G_A^-(18)^{-1}\), hold each resulting set of antifield
connections fixed and use the same polynomial identity on the nine
remaining rows and their assigned columns. This removes the formal
inverse before physical evaluation in every column.

For column zero now set \(m=\bar\psi\psi\),
\(\alpha_i=\bar\psi v_i,\ \beta_i=\bar v_i\psi\) with independent
physical dyads \(v_i\bar v_i\). The matrix
\(T=\sum_i z_i v_{\sigma(i)}\bar v_i\) acts on the two colour indices.
The left side becomes \(\det(\bar\psi(I+T)\psi)^2\).
In the top exterior coefficient each of the eighteen columns of
\(\psi\) contributes \(\det(I+T)\). Therefore

\[
 \int\det(\bar\psi(I+T)\psi)^2
 =18!\,19!\,\det(I+T)^{18}.
\]

For the constant, the convention
\(\int \exp(\bar\psi B\psi)=\det(B)^2\) on flavour matrices gives two
applications of \(\det(\partial_B)\). On \(\det(B)^r\) the result of
one application is a scalar times \(\det(B)^{r-1}\) by covariance.
At the identity the scalar is
\(\sum_{\pi\in S_{18}} r^{c(\pi)}=\prod_{a=0}^{17}(r+a)\).
Taking \(r=2,1\) gives
\(18!\,19!=778817392288148379660189696000000\).

By the rectangular determinant identity the last squarefree coefficient
uses \(B_{ij}=\bar v_i v_{\sigma(j)}=x_{i,\sigma(j)}\) and exponent
\(18\). For an arbitrary \(\sigma\), with subscripts indicating the type
of all nine connections, this proves

\[
 \int(\det m)^2[\sigma G_Y^+(2)]_y
 =(-1)^9\,18!\,19!\,[\sigma G_Y^-(18)]_x.
\]

Apply the identity linearly to \(\sigma G_Y^-(18)^{-1}\). The signed
degree-zero archive has an additional \((-1)^9\) from the nine
substitutions \(x\mapsto-y\). The two signs cancel. The convolution
checked above cancels the inverse exactly. Returning the exterior
markers of odd physical slots in their original order recovers every
seed weight by graded polarization. Positive antifield columns vanish
on restriction to the integration variables. The integral divided by
\(18!\,19!\) is exactly the centred \(O_1\).

## Independent first equation and physical coefficients

The [Python check](verify_20261213_colour_vacuum.py) reads the word
archive directly. It recovers all 633 normalized degree-zero weights,
then decodes the 11,340 stored first-column terms. After the ordinary
endpoint multiplication verified above, the cancellation with the
physical split holds separately for each seed trace product. The other
endpoint gives 7,222 formal trace products with ten inverse edges.
Writing the comparison matrix as a product through a two-dimensional
space turns these into traces of two by two matrices. Their sum
vanishes in the full polynomial ring with independent even entries and
exterior odd entries. This identity is used in the comparison space.
In the original space the positive Gram factor annihilates this kernel.

The same calculation on the normalized integral gives 3,908 nonzero
terms on unrestricted two by two matrices. The traceless scalar-free
odd top coefficient is \(-7680\). See the [receipt with archive
hashes](2026-12-13-colour-vacuum.json).

## Restoring the literal seed

The [prefix calculation](../../explore/twisted-holography-N4/finiteN_k2/stable-lift/level36-explicit/pure_seed.py)
uses the same two endpoint identities for fewer active slots. At fixed
wiring and seed weight the comparison primitive has marks
\(\sum_{i=0}^8(-1)^i y^i h x^{8-i}\), where powers denote consecutive
slots. Replacing \(h\) by \(x+y\) telescopes to \(x^9+y^9\). This changes
the intermediate \(-y^9\) into \(x^9\). Adding the physical differential
of the same primitive gives the [118,044 first-column corrections](../../explore/twisted-holography-N4/finiteN_k2/stable-lift/level36-explicit/pure-seed.json).
The next differential vanishes by \(Q^2=0\).
For this corrected representative the direct integral reduces to the
vacuum computation alone. Its degree-zero term already contains \(O_1\)
times the determinant vacuum. The direct intermediate computation above
checks consistency independently of the prefix change.

The [December 12 criterion](2026-12-12-score-audit.md#level-36-route-and-nonduplication)
allows a complete factored expansion retaining every endpoint and
physical term. The [original word replay](../../explore/twisted-holography-N4/finiteN_k2/stable-lift/level36-explicit/verify_coherent.py)
and independent checks above verify the ordered summands, including
repetitions and the terminal column. The [character check](2026-12-13-characters.md)
gives a further test of the inverse Gram tables. I support the remaining
B1 quarter-point for this explicit tree-level calculation.

Run from the repository root with Python 3.10 or later, NumPy and GMP.

~~~sh
base=explore/twisted-holography-N4/finiteN_k2/stable-lift/level36-explicit
g++ -std=c++17 -O3 notes/reviews/verify_20261213_colour_gram.cpp -lgmpxx -lgmp -o /tmp/colour-gram
gzip -dc "$base/coloured-inverse.txt.gz" | /tmp/colour-gram | diff - notes/reviews/2026-12-13-colour-gram.log
python notes/reviews/verify_20261213_colour_vacuum.py | diff - notes/reviews/2026-12-13-colour-vacuum.json
python notes/reviews/verify_20261213_colour_words.py | diff - notes/reviews/2026-12-13-colour-words.json
~~~
