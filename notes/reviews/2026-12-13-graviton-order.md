# The sharp order of a marked product of single gravitons

[Source convention for single gravitons](../../sources/LLC_main.tex#L4099) ·
[Heat and color normalization](2026-12-13-annular-product.md) ·
[Exact tests](2026-12-13-graviton-order.py) ·
[Receipt](2026-12-13-graviton-order.json)

For $r\ge2$ single-graviton representatives, every iterated binary
marked product has degree at most $2r-3$ in $\hbar$, independent
of the lengths, Taylor orders and bracketing. The bound is attained
for each $r$ at every matrix rank $N\ge3(r-1)$. The examples are
closed quantum products with a nonzero classical cohomology class.
The degree statement concerns the specified marked representatives.
It does not minimize the degree among cohomologous completions.

## Why the number of factors bounds the order

Keep each graviton as a coefficient of
$\operatorname{Tr}((dC)^{p_i})$, where $C$ is the odd matrix
superfield and
$$
 dC=dx^{+\dot a}\partial_{+\dot a} C
       +d\theta_I\partial_{\theta_I} C .
$$
In the $i$th graviton keep the three odd coordinates $\theta_i$
and set its commuting differentials $d\theta$ equal to a generic
triple $u_i$. Keep the anticommuting $dx$ as well. All subsequent
claims hold coefficientwise by polynomiality. The observation
that two single gravitons have proportional odd factors on a
second spoke pair motivated the following general count.

Expand the binary product by the
[marked graph formula](../../sources/LLC_main.tex#L3024).
An order-$n$ term has $n$ ordinary cubic vertices and $2n$
physical contractions, in addition to its scalar marks.
A physical edge directly between the two inputs of any binary
operation vanishes because it is parallel to the mark.
Consequently every physical edge has an ordinary end.
For this count keep all ordinary odd integrations until every
contraction has been made. In particular if a later operation
differentiates an earlier output $C$, the latter still carries
its original ordinary odd argument. Displaced jets differentiate
the holomorphic variables only.

Delete the $r$ graviton vertices and the marks. The ordinary
graph is a forest, since each edge between ordinary vertices
carries the three odd differences and their product vanishes on
a cycle. Let $s$ be the number of its components. There are
$n-s$ internal edges and $n+s$ spokes to gravitons. After using
the internal odd differences, each component has a single odd
triple $\vartheta_j$. A spoke from graviton $i$ to component $j$
contains either the three differences $\theta_i-\vartheta_j$,
or their exterior derivative in direction $u_i$. In coordinates
with $u_i$ the third basis vector, both possibilities are divisible
by the first two differences. In invariant terms the spoke
contributes two linear exterior factors spanning
$$
 \{\lambda(\theta_i-\vartheta_j):\ \lambda(u_i)=0\}.
$$
Every such linear form kills the three simultaneous translations
of all triples and the separate translation of each $\theta_i$
along $u_i$. For $n>0$ these $r+3$ directions are independent,
since there is an ordinary component. The exterior product can
therefore survive only if
$$
 2(n+s)\le 3(r+s)-r-3,
 \qquad 2n-s\le2r-3,\qquad n\le2r-3 .
$$
For two factors the bound is one.

Equality forces $s=n$. Every ordinary vertex has two spokes.
Indeed, ordinary valence is at least two at its creation by the
Laman inequalities of the binary bracket, and the average is two.
A single vertex cannot receive two spokes from the same graviton.
Replace each component by an edge on its two graviton labels.
Applying the same count to every subset of at least two labels
shows that this graph has at most $2k-3$ edges on any $k$ of them.
The total is $2r-3$, so the graph is Laman. Repetition of any pair
is excluded.

To see the exterior geometry explicitly, eliminating the two
spokes at an ordinary vertex by integrating its odd triple leaves,
for a ghost output, the one-form
$$
 (u_i\times u_j)\cdot(\theta_i-\theta_j)
$$
up to the ordering sign. This follows by taking the two independent
directions to the first two coordinate axes and then changing basis.
For $u_i=(x_i,y_i,1)$ the remaining independent coordinates
of $\theta_i$ can be taken with third component zero modulo $u_i$.
The corresponding edge row is $(y_i-y_j,x_j-x_i)$ in block $i$
and its negative in block $j$. This identifies the familiar planar
rigidity test after a common rotation of the two columns in every
block. Only the necessary edge bound was used above.

## A closed product reaching equality

Use $q=r-2$ and the three components
$$
\begin{aligned}
 A&=\operatorname{Tr}((\gamma^1)^r),\\
 B&=\operatorname{Tr}(\beta_1(\gamma^2)^{r-1}),\\
 L&=\operatorname{Tr}((\beta_1\beta_2-\beta_2\beta_1)\gamma^3)
       -\operatorname{Tr}(b(\gamma^3)^2)/(\mathrm i g).
\end{aligned}
$$
Here $b$ is the top superfield letter in the
[component convention](../../sources/LLC_main.tex#L4771), and
$g$ is the gauge coupling. From
$\partial_{\theta_3}C=\gamma^3+\theta_2\beta_1-\theta_1\beta_2+
\theta_1\theta_2 b/(\mathrm i g)$ one has
$L=-[\theta_1\theta_2]\operatorname{Tr}((\partial_{\theta_3}C)^3)/3$.
Likewise $B=-[\theta_3]\operatorname{Tr}((\partial_{\theta_2}C)^r)/r$
and $A$ uses the first derivative at $\theta=0$.
Thus these are single gravitons. Begin with $A\star B$ and
apply $L\star(-)$ exactly $q$ times.

Each component is closed. Classically $Q_0 C=C^2$ after the
standard common rescaling and the variation of the traced
differential is a commutator. In positive orders at least two
spokes of the single-input fan use the same graviton and the
same ordinary triple. Their two common exterior factors occur
twice. Closure of the product follows by the
[marked Leibniz identity](../../sources/LLC_main.tex#L2842).
For nontriviality put all three scalar matrices and the top
letter equal to $H=\operatorname{diag}(1,1,-2,0,\ldots,0)$,
take $\beta_1=\eta H$ for one odd variable $\eta$, and take
the other fermions and all jets to vanish. The constant ghost
can be set to zero. The classical product is then
$$
 (2+(-2)^r)^2\,\eta\,\left(\frac6{\mathrm i g}\right)^q\ne0 .
$$
Every classical boundary vanishes there, since the square of
a diagonal odd superfield is zero. A power-series boundary would
have a classical boundary as its constant coefficient.

### Output and forced contractions

Write
$$
 X=\partial_{+\dot-}\gamma^1,\qquad
 Y=\gamma^2,\qquad Z=(\partial_{+\dot-})^2\gamma^3,\qquad
 p=\partial_{+\dot+}c .
$$
Take the order $2q+1$ output with one $X$, one $Y$, $q$ letters
$Z$ and $2q+1$ letters $p$. All ordinary outputs are ghosts.
There is no interaction between two ordinary vertices by the
equality case. Each operation is a parallel fan with one
spoke per input at each ordinary vertex.

The first operation has order at most one by the two-graviton
bound. A new left factor has length three. It cannot be hit
three times in a term contributing to this output. Indeed,
for the fan the current determinants are
$[P_j,P_{\rm left}+\sum_i r_iP_i]$ with ordinary momenta $P_i$
and split fractions $r_i$ as in the
[fan calculation](../../explore/twisted-holography-N4/annular-handle/unmarked/product.md).
Each ordinary momentum must have its plus component only.
Each determinant therefore requires a derivative on a surviving
left letter. Derivatives carried by a contracted letter multiply
this determinant by a polynomial in the same momenta and cannot
supply a missing left letter. Thus every new left step has order
at most two. The total forces the first step to have order one
and each subsequent step order two.

Each added factor retains just one letter. All these letters
must survive to give the $q$ copies of $Z$, since neither hub
has $\gamma^3$. Hence each added factor contracts with both
original hubs, once each by the no-repetition rule. The first
step uses the unique $\beta_1$ of $B$ and one $\gamma^1$ of $A$.
The differentiated $\gamma^1$ of this step must survive as $X$.
At every later step the right input is the fixed root. A derivative
of a contracted right letter gives a current involving only the
left and ordinary momenta. It cannot move onto another surviving
right $\gamma^1$. Therefore no contracted letter has a holomorphic
input derivative.
The later steps must each use $\beta_1$ against the first hub
and $\beta_2$ against the second, so the top-letter term of $L$
does not enter this output. The target graph is the edge between
the two hubs with $q$ length-two paths in parallel.

### Local signs

Use $\operatorname{Tr}(t_at_b)=\tau\delta_{ab}$ with $\tau=1/2$.
For a paired slot with row and column indices $a,b$ in the left
trace and $c,d$ in the right, strip off the common factor
$g\tau/(\mathrm i\,32\pi^2)$ per contraction pair. The remaining
color tensor in the first step is
$$
 K_{ab;cd}=\delta_{ad}p_{cb}-\delta_{bc}p_{ad}.
$$
The heat and odd signs and the central marked pair are checked
in the [Gaussian calculation](2026-12-13-annular-product.md).
The first step has scalar factor $1/2$. In a later step the
two new fermions are on the left, reversing both commutators.
The four negative kinetic pairings give positive sign.
For the order $\beta_1\beta_2$ contract the second pair first.
The derivative of the fermion at each ordinary cubic crosses
its own ghost. Both remaining fermion derivatives on the left
cross an even number of odd letters. The first crosses the
second ghost and the first external fermion, and the last crosses
both ghosts. Their combined sign is positive. The reversed
order $\beta_2\beta_1$ changes the derivative sign and has the
opposite coefficient in $L$. Thus each cyclic leaf orientation
has the same positive weight with its own index routing.
Assigning the ordinary vertices in the opposite order exchanges
both fermionic derivatives and the two ghost coefficients.
The two assignments cancel the symmetry divisor $2!$. The
spatial weight for each step is $1/6$ from the heat Gaussian.
Moving the new pair of ghosts past earlier pairs or the first
ghost has even sign.

### Disjoint color triangles

At $N\ge3(q+1)$ take matrix units with zero-based indices.
Give $X$ the unit $e_{01}$ and $Y$ the unit $e_{20}$. Give $Z$
the sum of $e_{3i,3i+1}$ for $1\le i\le q$. The odd matrix $p$
has an independent odd coefficient on each of the following
units, in the displayed order.
$$
 e_{12},\qquad
 (e_{3i+1,3i+2},e_{3i+2,3i})_{i=1}^q .
$$
Extract their ordered product. One trace must run through $XpY$
and the others through the $q$ separate triangles $Zp^2$.
Indeed a trace cannot move between two disjoint index sets,
and every specified odd coefficient must occur. There are at
least $q+1$ nonempty faces. The color graph has $q+2$ cyclic
vertices and $2q+1$ paired labels. Its number of faces is
$q+1-2h$ at genus $h$. Thus the graph is planar and there are
no empty faces.

Number the parallel paths $0,1,\ldots,q$ in cyclic order at
the first hub, starting with the direct edge. At the second
hub the order must be reversed. To see this, suppress the
bivalent leaf vertices along the color paths. The faces are
the cycles of the product of the two cyclic orders. There are
$q+1$ faces only when that product is the identity.
Let $F_j$ be the face from the gap after path $j$ at the first
hub, passing along path $j+1$ to the second hub, then returning
along path $j$, with path indices cyclic. If $X$ lies in $F_t$,
then $Y$ must be in the corresponding gap at the second hub.

Every leaf has one $Z$. The position of each is forced since
$F_t$ has none and every other face has one. Leaf $j\le t$
places its $Z$ in $F_{j-1}$ and leaf $j>t$ in $F_j$. This
follows by starting at $F_t$ and advancing to the two outer
ends of the ordered list of leaves. The number of ghosts sent
by path $j$ into $F_j$ is zero for $j\le t$ and one for $j>t$.
In fact $F_t$ must read $XpY$, with its ghost on the path
to the second hub. The other faces each require two ghosts.
Each leaf supplies two across its two adjacent faces, which
propagates these counts in both directions. The direct edge
always sends its single ghost into $F_q$.

For each $j\le t$ there is one routing. For each $j>t$
there are two choices of which of its two ghosts goes into
each face. Swapping these choices preserves the sign. Both
terms in $K$ switch signs, and the two ghost labels are
interchanged. In $F_j$ the ghost on that path also changes
sides of $Z$, exchanging the two ghost positions in the
reading starting at $Z$. In $F_{j-1}$ the leaf has no $Z$,
so the position in the reading is unchanged. The two permutation
signs cancel.

For an explicit sign evaluation, order the ghosts by the direct
edge $0$ and then the two spokes $2j-1,2j$ of each leaf, first
to the first hub and then to the second. Take the negative term
of $K$ on the direct edge. For $j\le t$ take respectively the
positive and negative terms, and for $j>t$ take both negative
terms. This is one of the allowed routings and has coefficient
$(-1)^{1+t}$. Read $XpY$ first, then each $Zp^2$ beginning at
its $Z$ in leaf order. For $t=q$ the ghost label order is
$0,2,1,4,3,\ldots,2q,2q-1$. For $t<q$ it is
$$
 (2t+2),\
 (2j,2j-1)_{1\le j\le t},\
 (2t+1),\
 (2j,2j-1)_{t+2\le j\le q},\
 0.
$$
Both permutations have sign $(-1)^q$. Thus summing all placements
of $X$ and all routings gives
$$
 \sum_{t=0}^q(-1)^{q-t+1}2^{q-t}
 =\frac{(-2)^{q+1}-1}{3}.
$$
There are $r$ choices for the first contracted scalar on the first
hub. With the initial $\beta_1$ fixed at the second hub, each of
the $q!$ orders of the labeled leaf paths at the first hub fixes
the opposite order and the position of $Y$. The $q$ triangles of
the detector may be assigned to the $Z$ faces in $q!$ orders.
Both permutations move whole pairs of odd coefficients and have
positive sign. Combining the scalar weights and multiplicities,
the coefficient of the specified exterior monomial at order
$\hbar^{2q+1}$ is
$$
 \boxed{
 r(q!)^2\frac{(-2)^{q+1}-1}{6^{q+1}}
 \left(\frac{g\tau}{\mathrm i\,32\pi^2}\right)^{2q+1}.
 }
$$
In particular it never vanishes.

## Independent finite checks

The [program](2026-12-13-graviton-order.py) tests the rigidity
rows on all simple graphs with $2r-3$ edges through $r=6$.
For the given rational directions the independent counts are
$1,1,6,100,3355$. It also checks the spoke incidence rows of
the explicit two-hub witnesses through $r=40$. For $q\le4$
it follows every possible cyclic leaf orientation and every
term of $K$ with the prescribed hub order. Each face count
agrees separately.

The second color check uses actual matrix entries and no face
classification. After the first derivative the color expression
is $r$ times
$\operatorname{Tr}(U V p)-\operatorname{Tr}(V U p)$, where
$U$ is the sum of words with $q$ remaining first-hub letters
and one $X$, and $V$ is its second-hub analogue with $Y$.
A remaining hub entry at $(a,b)$ inserts $[e_{ba},p]$ at
the paired leaf slot. The other hub similarly inserts
$[e_{dc},p]$. Take the trace of $Z$ times the ordinary
commutator of these two odd matrices. The minus here puts the
two odd coefficients in the same order for both cyclic
orientations. Repeating this operator on all monomials gives
the integers $-2,3,-48,900$ for $r=2,3,4,5$ respectively.
After division by $2\cdot6^q$ the coefficients are
$-1,1/4,-2/3,25/12$ as in the formula.

~~~sh
python3 -B 2026-12-13-graviton-order.py | cmp - 2026-12-13-graviton-order.json
~~~
