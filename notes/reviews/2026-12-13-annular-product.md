# Extremal products from the heat Gaussian and two nonzero families at every genus

[Charged product](../../explore/twisted-holography-N4/annular-handle/unmarked/product.md) ·
[Unmarked test](2026-12-13-annular-unmarked.md) ·
[Independent calculation](2026-12-13-annular-product.py) ·
[Exact receipt](2026-12-13-annular-product.json)

I obtain the same heat factor, order-four sign and one-handle
coefficients. The empty-rim bound also yields a closed answer at
each genus. In the notation of the charged product the two families
for every integer $h\ge0$ are
$$
\begin{aligned}
 c_{4h+1,\,2h,\,k}
   &=(-1)^k\frac{(2h)!}{h+1},\\
 c_{4h+2,\,2h+1,\,k}
   &=
   \begin{cases}
   (2h)!/(h+1)& k\text{ odd},\\
   0 & k\text{ even}.
   \end{cases}
\end{aligned}
$$
The corresponding coefficient of
$\operatorname{Tr}(Yp^k Zp^{m-k})$ at that genus is
$$
 \frac{(g\tau/\mathrm i)^m N^b}{(m+1)!(32\pi^2)^m}\,c_{m b k},
 \qquad
 Y=(\partial_{+\dot-})^m\gamma^2,\quad Z=\gamma^3,\quad
 p=\partial_{+\dot+}c,\quad \tau=\tfrac12 .
$$
Here $m$ is the product order, $b$ the number of empty traces and
$N$ the matrix size. These are identities of the cochain operation
with the marked central pair.

## Gaussian computation without a current integral

Keep the order $(i,A),(i,B)$ for each $i=1,\ldots,m$, then the
mark $(A,B)$. The required $m$ ghosts exhaust the interaction
outputs. Equivalently, deleting the two inputs leaves a forest
whose connected components each carry at most two spokes because
of the common odd variables. If it has $s$ components, it has
$m-s$ internal edges and $m+s$ spokes. Thus $s=m$. The exterior
weights of the scalar and fermion slots leave only the pair
$\gamma^1,\beta_1$ at each interaction.

Place the second input at zero, the first at $y$ and the ordinary
vertices at $x_i$. Let $a_i,b_i$ be their two edge times and $c_0$
the time on the marked line. Use the
[flat kernels](../../explore/twisted-holography-N4/annular-ward/contact.md).
In the scalar part each propagator contributes
$-e^{-|z|^2/(2t)}/(32\pi^2t^3)$ while the heat edge has one
additional factor $t$. After its cut sign the exterior numerator
in every cut is
$$
 \prod_i(\bar x_{i1}\bar y_2-\bar x_{i2}\bar y_1)
$$
in the ordered barred volume. On the marked cut set $d\bar y=0$
in the one-forms, so that each pair gives the displayed factor.
For a cut in a physical pair, all other pairs still need to supply
both of their own differentials. A heat form on $x_i-y$ sets
$d\bar x_i=d\bar y$ in the two remaining one-forms of that
pair and the mark. A heat form on $x_i$ sets $d\bar x_i=0$.
The resulting extra minus in the latter case is canceled by
the even position of that edge.

Put
$$
 R_i=a_i+b_i,\qquad s_i=\frac{a_ib_i}{R_i},\qquad
 H=c_0^{-1}+\sum_i R_i^{-1}.
$$
Completing the square gives $x_i=(b_i/R_i)y+u_i$, with
independent complex Gaussian vectors $u_i,y$. Their covariances
per coordinate are $2s_i,2/H$ respectively. The scalar Gaussian
volume is
$$
 (2\pi)^{2m+2}\left(\frac{\prod_i s_i}{H}\right)^2.
$$
In every barred determinant one can replace $x_i$ by $u_i$.
The specified Taylor monomial is
$y_2^m\prod_i x_{i1}/m!$. Each $u_i$ must pair with its own
holomorphic coordinate. Thus only the first term in each
determinant contributes. The $m!$ contractions of the remaining
$y$ variables remove the Taylor divisor, leaving expectation
$4^m\prod_i s_i/H^m$.

For the cut at time $t_j$, the remaining positive time density
with its $2m$ differentials is
$$
 t_j c_0^{-3} H^{-m-2}\prod_i R_i^{-3}.
$$
The cut factor $t_j$ is the radial contraction of the time
volume. Each time ray meets the cut of its unique smallest time
except on a set of measure zero. In the section $c_0=1$, change
each pair to $b_i/R_i$ and $\rho_i=1/R_i$. The ratio variables
give a unit cube. Repeated elementary integration gives
$$
 \int_{\rho_i>0}(1+\sum_i\rho_i)^{-m-2}\prod_i d\rho_i
 =\prod_{j=2}^{m+1}j^{-1}=\frac1{(m+1)!}.
$$
The physical tangent volumes, the scalar kernels, the two Gaussian
factors and conversion of $2m$ derivatives give
$$
 (-8)^{m+1}
 \left(\frac{-1}{32\pi^2}\right)^{2m+1}
 (2\pi)^{2m+2}4^m\,4^{-m}
 =\frac{(-1)^m}{(32\pi^2)^m}.
$$
This sign is canceled by the odd Wick operation. With the
$\beta_1$ slots in order, remove the pairs from the right.
At step $j$ the derivative on the second trace crosses $j-1$
earlier fermions and $m-j$ remaining ghosts. Its partner crosses
one more ghost. The two kinetic signs cancel in each pair,
so all steps give $(-1)^{m^2}$. Assigning the vertices in a
different order changes the signs of both the external fermions
and the ghost coefficients by the same permutation sign. Summing
these assignments removes the interaction factorial. The central
pair has unit contraction and meets an even first input.

## Ordered matrix derivatives

Write $\Gamma=\gamma^1$. For a fixed entry of the fermion trace
the color sum is
$$
 \mathrm i\sum_{D,i,j} C_{Dij}
 (t_i)_{ab}(t_j)_{cd}p^D
 =\tau(\delta_{ad}p_{cb}-\delta_{bc}p_{ad}).
$$
Indeed, use the trace of the commutator and twice apply completeness.
Including the center in that identity has no effect inside the
commutator. Strip off $\tau/\mathrm i$ and the scalar coupling.
The ordered derivative for $\beta_{cd}$ sends $\Gamma$ to
$[e_{dc},p]$ and kills $p$. This rule permits a direct computation
on matrix entries without joining traces. The
[program](2026-12-13-annular-product.py) applies the four such
derivatives successively to the monomials of
$\operatorname{Tr}(\Gamma^4 e_{01})$, retaining the order of
the external odd variables. With $Z$ at each of the five
remaining positions in the directed six-cycle it gives
$$
 (0,-4N,0,-4N,0)
$$
at every $N$ from six through eleven.

For the full polynomial in $N$, label the $\beta$ slots in order.
A matching assigns the labels to the scalar slots. Each use of
the matrix derivative has two possible routings. Following the
resulting matrix indices gives a cyclic word on each closed
strand, including the empty ones. Reading from $Y$ and retaining
only the cases with all letters on that strand gives the
single-trace part. The sign is the product of the commutator
signs and the permutation sign of the ghost labels encountered
on that strand. This second calculation gives the same integer
table through $m=6$ as the charged product. In particular the
two surviving order-four coefficients are
$-4N g^4\tau^4/(120(32\pi^2)^4)$.

## Classifying the maximal number of empty rims

The two cyclic words before contraction can be read as
a word in the blocks $t_jD_j$ or $-D_jt_j$ followed by $Y$,
and the word $t_1\cdots t_mZ$. The letter $D_j$ carries the
$j$th odd coefficient. Each empty rim contains at least one
gap between consecutive $t$ factors in the first word with
no intervening letter. The required neighboring blocks are
$-D_i t_i$ then $t_jD_j$. Such pairs cannot overlap, so
$b\le\lfloor m/2\rfloor$.

Take equality. Every empty rim now uses exactly one bare gap.
The corresponding gap in the second word must connect the same
two labels in reverse order. It cannot contain $Z$. Therefore
the second word is tiled by disjoint consecutive pairs
$(i,i+1)$ and, for odd $m$, one singleton. Each pair appears
as a block in the first word in the unique form
$$
 -D_{i+1}t_{i+1}\,t_iD_i .
$$
For $m=2b$ there is a unique tiling of the second word.
For $m=2b+1$ the singleton has odd position, and there are
$b+1$ possible tilings.

Set $d=\lceil m/2\rceil$. Label these blocks $1,\ldots,d$
in their second-word order. Let $\gamma=(1\,2\,\cdots\,d)$
be that cyclic order and $\pi$ the order in the first word,
forgetting the $Y$ separator for now. Starting at block $j$
in the first word, following the strand enters the second word
after its last label. It then goes to the first label of block
$\gamma(j)$ and returns to the first word, before advancing
to block $\pi\gamma(j)$. Thus the nonempty part forms one
strand exactly when $\pi\gamma$ is a $d$-cycle. The signs of
these permutations already force $d$ odd.

For each permissible $\pi$ the $d$ placements of $Y$ choose all
starting blocks of this traversal. The $Z$ lies on the transition
from block $d$ to block $1$ in the second word. For each
$s=0,\ldots,d-1$ exactly one placement of $Y$ starts $s$ full
steps before this transition.

* **Even length.** Each step contributes the last ghost of the
  starting block and the first ghost of the following block in
  the second word. There are $2s+1$ ghosts before $Z$. Exchanging
  two step pairs is even. In natural block order the ghost list
  is $2,3,\ldots,m,1$, of sign $-1$. The $b=d$ reversed blocks
  give an additional $(-1)^b=-1$. Every odd $k$ thus receives
  $+1$ for each permissible $\pi$.
* **Odd length.** The singleton can have its ghost after its
  $t$, of sign $+1$, or before its $t$, of sign $-1$. In the
  first case the outgoing ghost is absent, in the second the
  incoming ghost is absent. Exactly one step has one ghost and
  the rest have two, so reordering the steps is still even.
  In natural block order the list is a cyclic rotation of
  $1,\ldots,m$, of positive sign since $m$ is odd. The paired
  blocks give $(-1)^b=+1$. Before $Z$ there are $s+1$ outgoing
  positions and $s$ incoming positions. Summing over the singleton
  block and its two orientations, the coefficient for $2s$ ghosts
  is $(s+1)-s=1$. For $2s+1$ it is
  $(d-s-1)-(d-s)=-1$.

## Counting the permissible cyclic orders

Here is an elementary signed-minor evaluation. Use the permutation
matrices in
$$
 P_d(x)=\sum_{\pi\text{ a }d\text{-cycle}}\det(1-x\pi\gamma).
$$
A permutation contributes one factor $1-x^l$ per cycle of length
$l$, so the desired count is $-P'_d(1)/d$.

For a proper nonempty subset $I$ of size $j$ the principal minor
is zero unless $\pi$ maps $\gamma(I)$ onto $I$. If at least
two labels of $I$ lie outside $\gamma(I)$, conjugating $\pi$
by their transposition preserves the cycle condition, fixes the
domain pointwise and changes the sign on the image. Such subsets
cancel. The remaining subsets are the $d$ cyclic intervals of
length $j$. By rotation take $I=\{1,\ldots,j\}$. On the domain
$\{2,\ldots,j+1\}$ the map must form a single path from $j+1$
to $1$ through $2,\ldots,j$. Any smaller closed cycle is
forbidden. The path has $(j-1)!$ possible orders and the
remaining part of the full cycle has $(d-j-1)!$. Each minor
has positive sign. The decreasing path gives the identity
on $I$ after composition with $\gamma$, and conjugating its
interior labels changes the signs of domain and image together.
Consequently
$$
 P_d(x)=(d-1)!(1+(-x)^d)
       +d\sum_{j=1}^{d-1}(-x)^j(j-1)!(d-j-1)!.
$$
The alternating sum in its derivative can be evaluated by
$$
 \sum_{j=0}^{d-1}(-1)^j j!(d-1-j)!
 =d!\int_0^1\big((1-t)^d-(-t)^d\big)\,dt
 =\frac{d!(1-(-1)^d)}{d+1}.
$$
It follows that $-P'_d(1)/d=(1-(-1)^d)(d-1)!/(d+1)$.
Putting $d=2h+1$ and using $2h+b=m-1$ proves both formulas.

## Consequences and checks

For each $h\ge1$ both families have $n=2h+b=m-1\ge4$.
Under the three-slot, genus-preserving and one-flux-per-empty-rim
assignment of the [unmarked comparison](2026-12-13-annular-unmarked.md),
these charged coefficients violate the predicted zero. This
compares cochain operations, without identifying a protected
product of cohomology classes.

The directed cycle test at $N\ge m+2$ singles out one cyclic
word. At any nonzero maximal-rim entry it also detects the
sum over genera for all sufficiently large finite ranks.
Indeed the other terms have powers at most $N^{b-2}$ and
the sum of their absolute integer coefficients is bounded by
$2^m m!$, the total number of routings. The explicit sufficient
inequality $N^2(2h)!>(h+1)2^m m!$ precludes cancellation.

The [receipt](2026-12-13-annular-product.json) contains the
barred wedge signs at each cut and Gaussian Wick moments at
positive rational times through $m=6$. It uses an inverse
precision matrix and sums Wick pairings by permanents. It checks
the signed cycle polynomial for $1\le d\le9$, and reconstructs
the maximal-rim contributions in the original matrix slots
through $m=14$ without filtering by the proposed cycle rule.
The leading absolute coefficients at $h=0,1,2,3$ are
$1,1,8,180$.

~~~sh
python3 -B 2026-12-13-annular-product.py | cmp - 2026-12-13-annular-product.json
~~~
