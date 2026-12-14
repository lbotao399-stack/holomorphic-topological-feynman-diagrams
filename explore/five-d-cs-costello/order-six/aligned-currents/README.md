# Arbitrarily many currents on the aligned two-arm prisms

On each of the original graphs 383, 384 and 385, for rational balanced
sources and **every finite word** of holomorphic currents on the
nineteen original edges, the geometric integral lies in
$$
 \boxed{\mathbb Q\pi^3+\mathbb Q\pi^5+\mathbb Q\pi^7}.
$$
The span is sharp separately on every graph. At the single assignment
$$
 ((1,0),(-1,1),(2,3),(-2,-4))
$$
one gets the entire span at **each prescribed list of components of
length at least two**, varying only the edge labels. For length one
the ranks, in the two component orders, are $(3,3),(3,3),(2,2)$
respectively. Allowing either component gives rank three for all three
graphs already at length one. The claims use the original geometric
normalization before multiplying by the heat factor.

[Arbitrary words](word.py) · [First moments](word.json) ·
[Local moments](local.json) · [Fixed-list minors](sharp.json) ·
[Higher shifts](derivative.json)

## The marked square and integration by parts

Use the nine core edges in the order of
[the two-arm formula](../six-core/two.md), starting at zero.
The marked edges are 0 and 1, and the square through them is
$F=\{0,1,3,5\}$. Write $U$ for the sum of the 75 spanning-tree
complement monomials. For Schwinger powers $\alpha$ and pole $q$
the scalar measure on a positive scale section is
$$
 \prod_e T_e^{\alpha_e}\, U^{-q}\,\Omega_{\log T},
 \qquad \sum_e\alpha_e=4q .
$$
Here $\Omega_{\log T}$ is the product of $dT_e/T_e$ over the eight
free slots when one length is fixed at one. The bare formula has
$q=13/2$ and two strictly half-integral powers at 0 and 1. The
[raw polynomial test](local.py) counts 3,142 terms over 1,499
distinct powers **before** any local moments. For the diagonal power
$$
 H=\sum_{i\in F}\alpha_i-2q
$$
the counts at $0,1,2,3,4,5$ are $1167,1118,617,204,34,2$.
Every raw power converges by the [strict subset test](../six-core/two.py).
The [bare wheel formula](../aligned/README.md) needs $H\ge0$.
Ordinary current expansion alone can violate this inequality.

Use the two [arm lifts](../k4/currents.py) on oriented layers
$(8,0,9,1)$ and $(7,4,5,2)$. For a given component, the total
source on a layer and its length-weighted offset are distributed
between the two end vertices. All resulting charges are on the
four vertices of $F$. The reduced flow is the average of tree flows
with weights $T^u/U$ for the tree complements $u$. Indeed every
tree flow obeys incidence. To check the cycle voltages, deleting
a tree edge gives a two-component forest. At fixed forest the
coefficients of the voltage sum are its net charge times the signed
crossings of a cycle through that cut, hence zero. Lifting back to
the original edges is affine in that flow, with coefficients
polynomial in the local shares, tails and sources.

Each current therefore has the form $B/U$ with
$B=\sum_u b_u T^u$. The same argument applies to any such numerator
whose coefficients, for $u$ meeting $F$ just once, depend only on
the missing edge $i$. Call these four coefficients $b_i^*$.
For the tree flows this holds because the other three edges already
connect all charged vertices. Every attached tree branch carries
zero current. Among the 75 complements, the counts meeting $F$ in
$1,2,3,4$ edges are $32,32,10,1$. Set $D_i=T_i\partial_{T_i}$.
Then
$$
 B=B_{\ge2}+\sum_{i\in F}b_i^*D_i U
$$
where the first term is supported on complements meeting $F$ at
least twice. Absorb each such monomial into $\alpha\mapsto\alpha+u$,
$q\mapsto q+1$. This preserves $H\ge0$ and preserves convergence
since $T^u/U\le1$.

If $m$ current factors remain, including the factor being reduced,
write $A$ for the product of the other $m-1$ numerators. For the
derivative terms use
$$
 \int\frac{T^\alpha A\,D_iU}{U^{q+m}}\Omega_{\log T}
 =
 \frac1{q+m-1}\int
 \frac{T^\alpha (\alpha_i A+D_i A)}{U^{q+m-1}}\Omega_{\log T}.
$$
Fix an edge outside $F$ to one. With other lengths fixed $U$ is
affine in $T_i$ with both coefficients positive. Each numerator is
at most linear in that length. The primitive vanishes at both ends
because $0<\alpha_i<q$ by convergence. Each expanded term of the
derivative is absolutely integrable by the same complement bound
and bounded local coefficients. The operation $D_i$ retains the
single-hit property since it just keeps terms containing $i$.
Thus in **both branches** the number of factors falls by one,
without introducing a negative $H$. This step avoids having to
regularize a positive denominator on the inverted diagonal.
The [derivative checks](derivative.py) compare both orders of
evaluation on two-factor tests and also exercise inputs whose naive
expansion would reach $H=-2$.

## The wheel sum for unbounded shifts

We give the dimension-dependent steps of the
[wheel calculation](../aligned/README.md). At pole $q$ use
dimension $n=2q$, odd, and $\lambda=q-1$. In its doubled
rim and spoke formulas replace 26 by $2n$ and 13 by $n$.
The spokes remain integral. Each rim power $\beta_i$ is strictly
half-integral and less than $q$. For the two derived powers this
uses the strict inequality $\sum\alpha_i>q$ on each triangular
face. Negative half-integral powers are allowed. Put
$d_i=\lambda-\beta_i\in\mathbb Z_{\ge0}$.

All radial cut inequalities hold by convergence. In fact, send
the radii of a proper subset to zero relative to the rest, keeping
generic angular directions and other ratios in a compact open box.
The chord gives the growth of the larger endpoint radius to power
$2H$. The resulting strict inequality is exactly the cut inequality
at the worse of the shifts $j=H,-H$. If the fixed radius belongs
to the shrinking subset, change the scale section first. The same
argument at a common collision of all rim points, with three
displacements shrinking in generic relative directions, gives
$$
 \sum_i\beta_i-H<3q,\qquad \sum_i d_i+H>q-4 .
$$
The direct sorted radial integral at fixed valid harmonic degrees
therefore converges termwise. The rational contour continuation
in the [bare proof](../aligned/README.md) applies unchanged, including
for growing individual exponentials.

At degree $s-\lambda$ the two-edge eigenvalue product on the right
has bounds on each fixed derivative of order $m$ of the form
$$
 C_m s^{-2-2d_2-2d_3-m}\exp[-c s(|v_2|+|v_3|)]
$$
for positive $c$ at large $s$. Here $v_i$ are successive log-radius
differences. This follows by differentiating the finite convolution
of exponentials, as in the bare proof. Each diagonal multiplication
on this product acts by
$$
 B(s)\longmapsto 2(\cosh(v_2+v_3)-1)B(s)
 -[B(s+1)-2B(s)+B(s-1)]
 -\frac{\lambda}{s}[B(s+1)-B(s-1)] .
$$
Each application improves the bound by $s^{-2}$ with all fixed
derivatives. Use the integral form of the finite differences, the
derivative bounds on $1/s$, and absorb the quadratic factor from
the hyperbolic cosine into part of the exponential. After finitely
many steps a positive decay constant remains. Including the other
two edges, harmonic multiplicity of degree $2q-2$, and the three
log-radius integrations gives the exponent
$$
 2q-9-2\sum_i d_i-2H<-1 .
$$
This justifies the grouped series for arbitrarily many insertions.

### Why the pole order stays at most seven

Let $C_{\delta,j}(s)$ be the angular transfer coefficient at shift
$\delta$ and log-radius shift $j$ in the bare recurrence. For fixed
$j$ its action on an even polynomial $f$ is
$\sum_\delta C_{\delta,j}(s)f(s+\delta)$. This is again an even
polynomial. Indeed $(f(s+1)-f(s-1))/s$ is even and regular at zero.
The other operations are sums of opposite shifts and scalar
multiplication.

Use the even monomials up to twice the number of distinct shifts
minus two. The resulting system for the coefficients is a Vandermonde
matrix on $(s+\delta)^2$. For a given $j$ the shifts have the same
parity. Two distinct nodes can coincide only at an integer $s_0$,
and every coincident pair separates to first order. Lagrange
interpolation has just one vanishing denominator factor at such a
collision for each node in that pair. Thus the transfer coefficients
have only simple poles, with opposite residues for
$\delta,\delta'=-2s_0-\delta$. To see the last assertion, group
equal nodes at $s_0$ in the residue equations and use invertibility
on the remaining distinct nodes.

At a fixed transfer term the radial contour has four lists each
of left and right nodes. No single list has a repetition. After
halving the common-parity nodes, the radial formula therefore has
only integer poles of order at most $4+4-1=7$. A possible order
eight in the product requires a transfer pole and a collision of
four left and four right nodes. At $s_0$ replacing $\delta$ by
$\delta'$ interchanges the left and right poles on the second
path, since $s_0+\delta'=-(s_0+\delta)$. The other path is
unchanged. At an eight-node collision every edge supplies one node
of each kind, so the collision is preserved, as is the multiset
of all other factors. The leading coefficient from this collision
is the same for the two shifts. Indeed it comes from the local
factor
$$
 (z-z_0+(s-s_0))^{-4}(z-z_0-(s-s_0))^{-4}
$$
in the unscaled contour variable, times the common value of the
other factors. Summing over collisions gives identical order-seven
coefficients. The opposite transfer residues cancel the possible
order eight. This proves the uniform bound.

The grouped function is even by simultaneous reversal of $s,\delta$.
Its multiplicity vanishes at every positive half-integer below
$\lambda$, and the other factors have only integer poles. Thus the
full half-integer lattice sum divided by two gives exactly the
physical sum. Odd orders cancel, and even orders $2,4,6$ give
$\pi^2/2,\pi^4/6,\pi^6/15$ respectively. The gamma prefactor is
rational times $\pi^{-1}$ as before. Each local share integral gives
$\pi$ times a rational number, so the final geometric span is the
one asserted above. The [general evaluator](scalar.py) checks every
bare scalar and [higher powers](derivative.json) through dimension
33 and diagonal degree 22.

## Original sources and sharpness

The function `word(index,c,d,inputs)` uses the frame
$(1,0),(-1,1),(c,d),(-c,-1-d)$.
An entry of `inputs` is a zero-based original edge label and a triple
of rational component values on the first three sources, with the
fourth determined by balance. The [edge table](word.json) gives
the orientations for each case. The three output entries multiply
$\pi^3,\pi^5,\pi^7$. For other balanced sources with
$b=[p_0,p_1]\ne0$, use $c=[p_3,p_2]/b$ and $d=[p_0,p_2]/b$,
multiply by $b^6$ and use the actual source components as tests.
The frame applies only to the bare part. The bare formula before
integration has powers $c^i d^j$ with $i\ge2$, $i+j\le4$.
Consequently at either $[p_0,p_1]=0$ or $[p_2,p_3]=0$ the entire
density vanishes, even with insertions.

Here are the local moments used in the calculation. On one arm the
bare term contains $[x(m-n)]^a(s+xn)^b(m-n)$, with simplex variables
$x,s$ and tail variables $m,n$ as in the
[two-arm calculation](../six-core/two.md). Insert an additional
$x^X s^S u^U m^M n^N$ from the lifted current, and put $p=a+1$.
For $k=0,\ldots,b$ the binomial coefficient $\binom bk$
multiplies the product of
$$
 \frac{(b-k+S)!}{\prod_{t=0}^{b-k+S+1}(3/2+a+k+X+t)},\qquad
 \frac{1}{p+k+M+N+2}
 \left(\frac{p!(k+N)!}{(p+k+N+1)!}
       +\mathbf1_{\rm split}\frac{(-1)^p p!M!}{(p+M+1)!}\right).
$$
These are the simplex integral and the two tail triangles
$n<m,m<n$, the latter present only on a split. The remaining
share factor divided by $\pi$ is $3(5/2)_U/(8(3)_U)$ on an
unsplit and $-(3/2)_U/(8(3)_U)$ on a split, with rising factorials.
This integrates every local polynomial in the recursion.

For a short check on the lower bound let $Y$ be the current entering
the parallel pair, and $L,R$ the first and second tail offsets
along its two paths. The first-path current is
$Z=u(Y+L+R)-L$. The mean share $\bar u$ is $5/6$ on an unsplit
and $1/2$ on a split. All other factors of the bare density are
independent of $u$ after removing the share weight. Thus
$$
 \text{mean of }Z-\bar uY=(\bar u-1)L+\bar uR.
$$
The right side is independent of the other arm's share.
For the unsplit case $L=0,R=mp_0+np_1$.
For the split case $L=mp_0,R=np_1$. On the other arm replace
$m,n,p_0,p_1$ by $v,w,p_2,p_3$. Both means and their product are
therefore accessible by taking actual linear combinations of
one- and two-edge moments. The [tail table](local.json) names
each such monomial by its four exponents in $m,n,v,w$.

The [rank check](sharp.py) compares both first-path identities
with the independent calculation of every first moment at
$c=2,d=3$. It obtains [nonzero minors](sharp.json) for each
component on graphs 383 and 384. For 385 each component alone
has rank two. To reach rank three take both components or take the
product of the two means on the same component. In the latter
case, writing $(x,y,z,t)$ for its four source values, row 19 in
the minor is the moment of
$$
 (xz\,mv-xt\,mw-yz\,nv+yt\,nw)/4 .
$$
One can pad any word with either component by taking the signed sum
of incident currents at a vertex carrying a nonzero source in that
component and dividing by this value. Hence for any prescribed list
of length at least two use a one-component minor on 383 and 384.
On 385 use the two-component first minor if the list contains both
components, otherwise the repeated-component second minor. Insertions
commute as scalar current factors. This proves the fixed-list claims.

The [separate review](../../../../notes/reviews/2026-12-13-aligned-currents.md)
checks the reduction and gives minors for every rational frame
with $c\ne0$ when the component labels vary.

## Replay

Run from this directory with the same dependencies as the bare
calculation. The first-current replay collects shifted scalar weights
once for all edges and checks conservation in each channel.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B scalar.py
python -B derivative.py | cmp - derivative.json
python -B local.py | cmp - local.json
python -B word.py | cmp - word.json
python -B sharp.py | cmp - sharp.json
~~~
