# Refinement by marked disks and recursive splits

The [marked identity](marked.md) and the [fixed-position estimate](static.md#fixed-position-estimate)
give the following refinement of the [moving bound](envelope.md).
$$
 \boxed{\displaystyle
 \frac{|D_6(1)|}6\le\frac{7022017087}{5806080000000},
 \qquad -\frac1{696}<k_6^{\rm top}<\frac1{829}.}
$$
The sign of the coefficient remains open.

## Fixed positions

Take $h$ independent uniform interior points in the unit triangle.
Write $N_h$ for the number of assignments to the supported marked
disks having positive oriented faces, counting all $h!$ assignments
and all possible marks. The total absolute mass of $D_h$ is at most
$$
                       \frac{\mathbb E N_h}{2^h h!}.             \tag{1}
$$
Indeed each assignment has the same law for a given marked disk
and each point has unnormalized volume $1/2$. Apply the absolute
estimate separately. Unlike the sweep, each disk is tested only at
the final exterior triangle. This makes $N_h$ invariant under
permutations of the three exterior corners. For an orientation
reversal reverse also the cyclic orders of the disk.

Use the point order and triple signs of the
[orientation enumeration](envelope.md#ordering-the-points), with
the two finite corners labelled $0,h+1$ and the vertical corner
$h+2$. Let $C_{a,k}$ be the total number of $k$-element subsets
of the remaining interior points lying inside a triple with
$a$ exterior corners, summed over all such triples. The
[area calculation](envelope.md#a-finite-averaging-certificate) gives
$$
 \mathbb E C_{a,k}=\binom3a\binom h{3-a}
             \binom{h-3+a}k m_{a,k}.
$$
At $h=4$ the one-change condition on sign quadruples and negative
sign on $0i5$ leave 268 patterns. On all of them the checker obtains
$$
 N_4\le7+3C_{0,1}+6C_{1,1}+3C_{1,2}-4C_{2,2}+4C_{2,3}.
$$
The five respective means are $1/3,16/3,3/4,6,6/5$.
This bounds the expectation by $461/20$ and the absolute mass of
$D_4$ by $461/7680$.

## Recursive splitting frequencies

At $h=6$ use also the following statistics in the same finite
averaging argument. Take all 720 orders of the six points.
In a triangle with ordered corners $(a,b,c)$ insert the first point
$p$ and recurse on the remaining points, in their induced orders, in
$$
                    (p,b,c),\qquad(a,p,c),\qquad(a,b,p).
$$
The result is an ordered ternary tree with an internal node for
each inserted point. For explicit membership of a later point $q$
let $x,y,z$ signify positive orientation of $(p,b,q),(c,p,q),(a,p,q)$.
The three tests are respectively
$x\land y,\ \neg y\land z,\ \neg z\land\neg x$.
The code asserts that exactly one holds on every tested split.
Relabelling the outer triangle permutes the three children by the
same permutation at every node. Hence the counts $H_j$ of insertion
orders per tree orbit $j$ are invariant under all six corner changes.
The 1,428 ordered shapes give 244 orbits.

For a tree $T$ let $n_v$ count internal nodes in the subtree rooted
at $v$, including $v$. Its exact probability for one random order is
$$
                   p(T)=\prod_{v\ \mathrm{internal}}
                         \frac{2}{n_v(n_v+1)} .
$$
Indeed, conditional on the inserted point the probabilities of the
three children are its barycentric coordinates. Their joint law is
uniform on the simplex. For prescribed child counts $i,j,k$ with
$i+j+k=n_v-1$ the multinomial coefficient times the integrated
probability is
$$
 \frac{(n_v-1)!}{i!j!k!}\frac{2i!j!k!}{(n_v+1)!}
 =\frac{2}{n_v(n_v+1)}.
$$
The children have independent uniform positions after affine
rescaling. This proves the product by induction and gives
$\mathbb E H_j=720\sum_{T\in j}p(T)$.

## Exact certificate

The [price vector](ternary.txt) contains 720 prices for height
rankings and 11 coefficients for $C_{a,k}$ in the same orders as
the [moving certificate](prices.txt), followed by 244 tree prices.
The latter use lexicographically least representatives under the
six simultaneous permutations, recursively encoding a leaf by the
empty tuple and a node by an ordered triple. Denote the three
lists by $p_r,b_{a,k},d_j$. For a sign pattern $D$ let
$p_*(D)$ be the least compatible height price. As in the moving
bound all 330,948 admissible endpoint patterns and their 2,930,040
compatible rankings are included. The [integer verifier](ternary.cpp)
checks on the 55,239 orbits that
$$
 10^4 N_6(D)-\sum_{g\in S_3}p_*(gD)
   -6\sum_{a,k}b_{a,k}C_{a,k}(D)-6\sum_j d_jH_j(D)\le478 .
$$
For $N_6$ it forms 240,260 disk assignments passing the vertical
corner tests, weighting each by the number of marks strictly
inside every separating triangle. All other required signs are
intersected as sets of patterns. Tree frequencies are calculated
by the actual splits on each order. No optimization program is
needed to verify the prices.

Each of the six actual height rankings has a uniform distribution
and price at least the corresponding minimum. The mean price for
a single ranking and the two expected weighted sums are respectively
$$
 -\frac{359744353}{360},\qquad
 -\frac{14412921433}{2100},\qquad
 \frac{126297136}{15}.
$$
Add $478/6$ to their sum and divide by $10^4\cdot64\cdot720$.
By (1) the result bounds $|D_6(1)|/6$ as claimed.

## Lower terms

At four interiors the nine positive areas sum to one. Thus
$|S_2-5/9|\le4/9$, so
$$
 \left|D_4(S_2)-\frac59\left(4A_4+\frac{D_2(S_2)}{40}\right)\right|
 \le\frac49\,\frac{461}{7680}.
$$
Using the [two-interior moments](marked.md#every-symmetric-polynomial-moment-at-two-interiors)
and the [known fourth order](low.md#returning-to-the-physical-coefficient),
the desired coefficient is
$$
 k_6^{\rm top}=\frac{D_6(1)}6-\frac{D_4(S_2)}{240}
   +\frac{A_4D_2(S_4)}6+\frac{D_2(S_{22})}{9600}
   -\frac{A_4}8-\frac1{15360}-\frac1{46080}.
$$
The [driver](ternary.py) verifies both endpoints using the alternating
series for $16\arctan(1/5)-4\arctan(1/239)$. The
[receipt](ternary.json) records both endpoint floors after multiplication
by $10^{12}$. Replay with Python, python-flint, NumPy and GNU C++17.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B ternary.py | cmp - ternary.json
~~~
