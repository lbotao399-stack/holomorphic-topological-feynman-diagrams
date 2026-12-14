# Degree ten on the asymmetric two-star terminal

The [117](current_117.json) and [127](current_127.json) tensors
start from the original [historical graphs](../fiveloop/enum_d3.json).
Both use the same [two-star transfer](z5_first.md#computation-from-original-edges)
and the same terminal edges as 129 and 150. Here only the identity
automorphism survives. This gives fourteen independent angular
integrations per graph. Graph 127 already supplies **all five**
coefficient channels in every nonzero rational direction, using
a single graph and a single current insertion. Its geometric
exceptions form one orbit of degree ten.

We use ranks in the ordered coefficient list
$$
           1,\quad \zeta(3),\quad \zeta(5),\quad
                  \zeta(7),\quad \zeta(3)^2.
$$
No independence assumption about the real numbers enters the proof.
Both tensors have 25 strictly positive and 23 strictly negative
slots in the original frame, by the Euler bounds in the [direct
calculation](direct_307.md#exact-signs). The [integrator](z5_first.py)
uses 3,047 and 1,148 bare numerator terms, respectively. In each case
the 36 conservation equations have rank 33. For the final edge the
[dipole law](../six-loop-source-polynomials/dipole.md#rescaling-a-single-conductance)
gives $F_{47}=3K/8$ at 117 and $F_{46}-F_{47}=3K/8$ at 127, with
$F_j$ the zero-based edge-major first slots and $K$ the respective
bare value. The scalar reductions at denominator power nine pass
all strict cuts. All 28 diagonal remainders vanish. Individual term
counts and hashes are in each tensor's integral records.

## Directional rank theorem

Inject $(a,b,c,-a-b-c)$ on sites $8,9,10,11$, with at least
one nonzero entry. The sixteen directional currents always span
$K$ by incidence at a site of nonzero charge. The first four
channels suffice at 117. At 127 the fifth channel of $K$ itself
equals $1/776160$. Remove the bare line by sending any row $v$
to the coordinates $K_0v_j-v_0K_j$ for $j=1,\ldots,r$, with
$r=3,4$ on the two graphs. Both $K_0$ are nonzero.
For each edge make its $3r$ coefficients in order $a,b,c$ primitive
by clearing denominators and dividing by the positive gcd.

The [replay](z5_general.py) finds row rank five on each resulting
array, with basis on edges $0,1,3,7,10$. Write $S$ for these five
rows evaluated on the charge, a $5\times r$ matrix. At both graphs
its order-three minors span all ten cubics. Thus the total rank
including $K$ is **four everywhere at 117** and at least four at
127.

At 127 take the five maximal minors of $S$. Their projective common
zeros are exactly
$$
                [1:t:g(t)],\qquad P(t)=0,
$$
where the [exact receipt](z5_general.json) gives $P$ of degree ten
and $g$ of degree at most nine in ascending order under
`polynomial` and `c_of_b`. At these points the rank is four.
Everywhere else it is five. Exactly six of the ten are real.

Here is the elimination argument, also used with four rows and
$r=3$ below. The top coefficients of the $r+1$ minors on setting
$a=0$ form an invertible array, so no point is lost on setting
$a=1$. Solve for each monomial of degree $r$ in $b,c$ as a
combination of the lower degrees. On the ordered basis
$1,b,c,b^2,bc,c^2,\ldots$ below degree $r$ form the matrices of
multiplication by $b,c$, using these rules on the last degree.
They commute. Every minor vanishes on the constant row by construction
and hence on every row by commutation. This proves the indicated basis
is independent in the quotient as well as spanning it.
The first $r(r+1)/2$ powers of $b$ starting at one also give a basis.
Use the primitive characteristic polynomial of multiplication by $b$
and express multiplication by $c$ as a polynomial in it. These are
$P,g$. The trace form on the power basis is nonsingular. Its signature
counts the real points since each complex-conjugate pair contributes
one positive and one negative direction. The replay uses signs of
consecutive leading principal minors, all nonzero.

At 127 the squarefree reductions of $P$ modulo $17,19,43$ factor
in degrees $(1,9),(10),(1,2,7)$. Irreducibility follows modulo
19. The Galois group acts transitively, contains a nine-cycle and
hence acts doubly transitively. The seventh power of the permutation
of type $(1,2,7)$ is a transposition. Conjugation supplies every
transposition, proving the group is $S_{10}$.

## Minimum fixed linear readings with the bare value supplied

Allow constant linear combinations of original edge responses over
the indicated field. Choose them once to recover the full span
in **every** nonzero direction over that field. The minimum numbers
of additional readings are

| Graph | Rational | Real | Algebraically closed of characteristic zero |
|---:|---:|---:|---:|
| 117 | 3 | 4 | 5 |
| 127 | 4 | 5 | 5 |

In particular the rational column permits combinations of several
edges per reading. The [receipt](z5_general.json) gives the weights
on the five **primitive** basis rows. Direct expansion of the resulting
determinants and removal of the positive content gives the recorded
cubic and quartic. Monomials of degree $r$ have order
$a^{r-i}b^{i-j}c^j$, with $0\le i\le r$, then $0\le j\le i$.
The cubic misses all 307 projective points modulo 17.
The quartic modulo 19 vanishes only at $[1:9:11]$. There all
three partial derivatives vanish modulo 19 and the value on the
displayed integer vector divided by 19 is 17 modulo 19.
Consequently no primitive rational zero exists. Indeed normalize
the first coordinate to one modulo $19^2$ and expand about that
integer vector. Every possible lift has the same nonzero value
modulo $19^2$. The generic ranks give the matching lower bounds.

At 117 three readings over the reals fail by odd degree.
The original four edges $0,1,3,13$ suffice by the elimination above,
giving a sextic with zero real roots. Over an algebraically closed
field four readings fail. A nonzero charge and nonzero right kernel
vector give a point of $\mathbb P^2\times\mathbb P^2$. Each
reading imposes one bilinear equation, a hyperplane on the Segre
embedding. Four hyperplanes necessarily meet this projective
variety of dimension four.

At 127 the determinant of four readings is a constant combination
of the five maximal minors. Over the algebraic closure any such
quartic has infinitely many projective zeros. Over the reals
one must also exclude a quartic with just isolated real zeros at
the six exceptions. To do so, differentiate the five minors with
respect to $b,c$ in the chart $a=1$. Stacking the two arrays of
cubic coefficients gives column rank five by direct calculation.
Evaluation of each cubic at the ten points is injective by the
quotient basis above. Hence the two derivatives evaluated over
the ten points still give rank five. At most five points are
needed to attain that rank, and **every** five suffice by the
$S_{10}$ action on the algebraic entries. In particular five of
the six real points suffice even for real linear combinations.
Thus every nontrivial combination has a nonzero derivative at some
real exception and vanishes along a smooth real arc there. The
zero combination also fails. This proves the lower bound.

## Consequences for positive word lengths

To insert the constant one by conservation at every nonzero charge,
the edges left out must separate all four sources. To preserve the
whole flattened rank simultaneously the retained set needs at least
five independent rows modulo conservation and at least three cut
relations, hence at least eight edges. At eight, separation and
independence force the complement to be a forest with one source
per component. Indeed each cycle in the complement reduces the
dimension of the restricted cycle space below five. Conversely such
a forest allows recovery of every omitted edge by conservation.
The exact counts are 1,387 sets at 117 and 1,537 at 127.
The same eight edges $0,1,3,5,7,10,11,15$ work on both.

By inserting constants at every position except one, any positive
length list of nonzero rational directions therefore supplies all
five channels on 127, matching the [angular upper bound](README.md).
Over the algebraic closure the same holds when one direction lies
outside the exceptional orbit. Even on a list consisting entirely
of exceptions, the two graphs together give all five channels:
117 gives the first four and 127 supplies its bare value. This
argument leaves higher insertion ranks on 127 alone at all-exceptional
lists open.

## Exact replay

Reuse an archive directory on restart.

~~~sh
archive=$(mktemp -d)
for j in 117 127
do
  python3 -B z5_first.py "$j" --archive "$archive/$j" | cmp - "current_$j.json"
done
python3 -B z5_general.py | cmp - z5_general.json
~~~
