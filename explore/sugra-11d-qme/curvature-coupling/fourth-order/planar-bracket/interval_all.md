# The two-ghost Wilson relation at every order

Use the [later-left prescription](endpoint.md#endpoint-prescription) on time-independent holomorphic ghost jets. Let $T(p)$ be the [one-shifted affine Yangian generator](comparison.md#which-algebra) evaluated on a plane exponential, $\eta=\sigma_3$ and $F=J/e$ the [rank-one bulk multiplier](triality.md). For $z=[p,q]$ the entire ordered heat sum satisfies
$$
 \boxed{\displaystyle
 F(z)T(p+q)=[T(p),T(q)]+
 \sum_{\substack{h\ge1,\ 2\le L\le h+1\\\text{folded cycles and probes}}}
 \eta^h\sum_{\substack{\Gamma\\\text{labelled ghost graphs}}}
 \frac{\displaystyle\int_\Gamma T(k_1)\cdots T(k_L)}
 {|\operatorname{Aut}\Gamma|}.}                                      \tag{1}
$$
The integral uses the vertex factors $F$, the sign of [the folded kernel](interval_four.md#folded-kernel-including-time-order) and the indicated probes in decreasing time order. Sum over orders before using an automorphism group that permutes probes. Equivalently keep the order as part of the graph and divide only by order-preserving automorphisms. The equality holds coefficientwise in both parameters, before projecting the words. The [matrix calculation](../../../../line-defects/m2-fusion/ordered.md) extends this endpoint relation to every rank. It requires no assertion about factorization at general transverse separations.

## The degree-thirteen coefficient

At $z=1$ take $[s^6V^2]$ in the scalar multiplying $T(p+q)$. By (1), the [bulk value](soft_distinct.md) minus the [symmetric line value](quantum.md) gives the sum of all ordered interval terms,
$$
 \begin{aligned}
 [V^2]c_6-\frac{1536^2\cdot74269156}{5775(13!)^2}
 &=
 \frac{1269563784636886882122931253}{798918882210190353743381250000}\\
 &\quad-\frac{797704860384712945817527}{4954395385692089745408000000}\pi^2 .
 \end{aligned}
$$
The conversion uses $\sigma_3^2=-1536s^3V$. The interval sum is positive and irrational.

Subtract the [two-cycle terms and 44 four-cycle pairs](interval_four.md), the [six three-cycle triples](interval_collision.md) and the [two four-cycle triples](interval_angles.md), including both radial boundaries. For the remaining tree at three cycles and $35+13+1$ graphs at four cycles, the sum in the same units is
$$
 \begin{aligned}
 &-\frac{3079566672475621227030246308131991791477518463319}
 {13170568128908690527163181452639232000000000}\\
 &+\frac{235563537795289587300322940408178839011215727}
 {9943120012603049361092183605641216000000}\pi^2\\
 &-\frac{6012292765473653}{1999045830253215744}
 \left(\pi^2\log 2-\frac76\zeta(3)\right).
 \end{aligned}
$$
This fixes one sum by subtraction. The 50 individual integrals remain open. No linear independence of the three periods is assumed.

The [rational check](interval_balance.py) adds the grouped graph entries in the [logs](interval_balance.log). Multiplying by $10^{10}$, the full interval sum lies strictly between 18 and 19, the directly evaluated part between 25 and 26, and the remainder between $-7$ and $-6$. For $\pi$ use the [alternating bounds](soft_distinct.md). For $\log 2$ use 24 terms of twice the inverse hyperbolic tangent series at $1/3$, with tail bounded by $9/(4\cdot49\cdot3^{49})$. For the Riemann zeta value $\zeta(3)$ the tail after 2,048 terms is between $1/(2\cdot2049^2)$ and $1/(2\cdot2048^2)$ by integration.

~~~sh
python3 -IB interval_balance.py | cmp - interval_balance.log
~~~

## The common form

Take $r=2,3$ exterior labels. Use $N$ trivalent bulk sites, $L\ge1$ ordered one-flag line sites and $E$ edges. Fold the line sites to one root for the incidence matrix. Require connectivity after folding, allowing a line flag itself to carry an exterior input. Write $j=L-1$ for the gap count, $h=E-N$ for the cycle count. Counting flags gives
$$
 N=2h+r-L,\qquad E+j=3h+r-1.
$$
Use the $E$ positive edge times $t$ followed by the $j$ positive gaps $\delta_i=\tau_i-\tau_{i+1}$ between consecutive line sites. Divide out the common scaling $(t,\delta)\mapsto(\lambda^2t,\lambda\delta)$, orienting by radial contraction. Set the last line time to zero.

Take the grounded incidence $D$ with tail positive, an integral basis $C$ of the cycle lattice and integral completion $R$ with $CR=1_h$. Write $\chi=\det[D,R]=\pm1$ and $P$ for the permutation sign from line flags in word order followed by bulk flags in vertex order to oriented edge pairs followed by exterior labels. At each bulk vertex use $F$ on the area of the first two incoming momenta in the chosen flag order. Use $M=C\operatorname{diag}(t)C^{\mathsf T}$ and $U=\det M$. Let $\beta$ be $C$ applied to tail minus head times with bulk times set to zero. The holomorphic currents $y$ are the grounded Kirchhoff currents. At a line site $k_i$ is the incoming current or its free exterior label.

The real form of degree $h$ is
$$
 \rho=\frac{\exp(-\beta^{\mathsf T}M^{-1}\beta/4)}
 {(4\pi)^{h/2}\sqrt U}\,
 \operatorname{Wick}\bigwedge_{\substack{1\le i\le h\\\text{cycle rows}}}
 \left(d\beta-\tfrac12 dM\,M^{-1}\beta\right)_i,\qquad
 \text{pair matrix}=-\tfrac12 dM\,M^{-1}\wedge dM .
$$
Use the exterior differential in the integration variables and the ordered Wick rule. In fact, for $A=C\operatorname{diag}(\sqrt t)$, integrate the normalized Gaussian volume of covariance $2\,1_E$ in $\xi$ on the affine fibers $A\xi=\beta$, orienting the quotient by the rows of $A$. The projected differential is $A\,d\xi=d\beta-dA\,\xi$. The conditional mean and covariance of $\xi$ are
$$
 A^{\mathsf T}M^{-1}\beta,\qquad 2(1_E-A^{\mathsf T}M^{-1}A).
$$
Since $dA\,A^{\mathsf T}=dM/2$ and $dA\wedge dA^{\mathsf T}=0$, these give precisely $\rho$. Fiber integration proves closedness by Gaussian decay on compact parameter subsets. The form is pulled back from the oriented affine planes. In particular one can change their defining rows by a parameter-dependent invertible matrix, keeping just its orientation sign. For such a change use $d\beta-dA\,\xi$ in the transformed rows. The simplification using $dM/2$ was in the original frame.

For the [two holomorphic blocks](../../../../../code/htk/CONVENTIONS.md#23-independent-currents) use the transposed current columns times $dt$. Thus the total form is
$$
 \Omega=\rho\wedge U^{-2}
 \bigwedge_{\substack{\mu=1,2\\\text{planar coordinates}}}
 \bigwedge_{\substack{1\le i\le h\\\text{cycle rows}}}
 \left(C\operatorname{diag}(y^\mu)\,dt\right)_i .
$$
Differentiating Kirchhoff gives each block as $-M$ times the independent current differentials. The two determinants cancel $U^{-2}$. Consequently $\Omega$ is closed, scaling-basic, and annihilated on wedging with any $dy_e^\mu$. Multiplying by all vertex multipliers and ordered line letters preserves closedness. All statements use fixed polynomial coefficients of the formal generating series.

For $r=2$ take the top integral with weight
$$
 P\chi\,(-1)^{\binom h2+hj}\eta^h.                               \tag{2}
$$
Call the resulting sum, including the symmetry divisors, $E(p,q)$ as in the [second-order calculation](endpoint-stokes.md#projection-in-the-actual-line-algebra). At $h=0$ the one-edge graph and free gap give $-F([p,q])T(p+q)$ and $[T(p),T(q)]$. A self-edge in the folded graph has zero current and kills a holomorphic row. Every nonempty bulk component needs two exterior momenta since otherwise all its incoming areas are zero. Thus only one connected bulk component carrying both tests can contribute. A single probe on it at $h>0$ is joined by a bridge. The forms depend on the $3h$ other times only up to common scale, so their degree $3h$ forces zero.

For the remaining graphs the internal cycle count is $\ell=h-j$. Choose the [adapted rows](interval_four.md#folded-kernel-including-time-order) so that $\beta=Bb$ for $b$ the first $j$ probe times relative to the last one. The gap-to-$b$ determinant is one. On $t_0=1$ the last $j$ real rows must supply $db$. The first $\ell$ rows give minus the mean rows of the folded determinant, with the same pair matrix. Integrating the Gaussian in each chamber leaves exactly the factor $(4\pi)^{-\ell/2}/\sqrt S$ times the ordered expectation in that formula. The sign agrees since
$$
 \binom h2+hj+\ell
 \equiv\binom{N+1}2+NE+\binom h2+\ell+1+\binom L2+L-2\pmod2.
$$
The [flag and radial calculation](interval_four.md#folded-kernel-including-time-order) uses only trivalence, the two endpoint flags and the $L-2$ interior times. Its determinant reduction applies at every $h$. This proves that $E=0$ is (1).

## Stokes with three exterior inputs

At $r=3$ the degree $3h$ is one below the projective dimension. Multiply (2) by $(-1)^j$ and use the same ordered weights. The [sector and orientation calculation](interval_faces.md) proves absolute convergence, and gives precisely these two types of faces.

* An internal collapse inserts the four-leg bulk curvature. Its coefficient at $2n$ collapsed loops includes $(-\eta^2/(4\pi))^n$. These terms sum to zero by the [scalar master equation](all-orders.md#the-scalar-equation) with the [line parameters](triality.md#the-two-parameters-from-diagrams).
* A line collapse puts $E$ on two flags at one line site, in place of its single letter. With $t$ sites preceding it the sign is $(-1)^t$ in addition to the outer weight (2) with the two-flag site in the permutation. The two flags can end on external ghosts or be contracted with the remaining graph. The case of a lone shrinking gap gives the commutator.

At outer cycle count zero the only possibilities are one ordinary cubic attached to the two-flag site, or that site and one more letter. For the former the flag list is (head, spectator, tail, first test, second test). The sign for the spectator last in the exterior list is positive. For the latter the two orders differ by $(-1)^t$. Therefore modulo $\eta^{k+1}$, if $E=0$ modulo $\eta^k$, Stokes gives
$$
 \sum_{\substack{(p,q,r)\\\text{cyclic}}}
 \left(m([p,q])E(p+q,r)+[E(p,q),T(r)]\right)=0
 \pmod{\eta^{k+1}}.                                               \tag{3}
$$
Here $r$ now denotes the third momentum and $m$ is the [Moyal multiplier](comparison.md#exact-first-nonlinear-term). All positive outer cycle counts supply at least one extra $\eta$. Substitution of momenta in the inner identity is legitimate for each outer current. The outer operation takes products with a whole value of $E$ in its assigned slot.

## Generators

At each order $E$ vanishes if one test has polynomial degree at most three. For $h\ge2$ the two holomorphic blocks contribute $[p,q]^h$, since changing the two source directions multiplies their determinant by that power. This follows also by writing both current rows as linear combinations of the two unit-source rows. Each of the $N$ areas is a scalar times $[p,q]$. The lower bound
$$
 h+N=3h+2-L\ge 2h+1
$$
excludes these graphs. Bulk corrections to $m$ begin at area degree seven. The only other connected graph is the [ordered triangle](endpoint.md#endpoint-prescription). Its two time assignments give minus the [symmetric nonlinear term](comparison.md#exact-first-nonlinear-term) with $F$ at its two vertices. On a cubic first input only their leading areas contribute. This cancels precisely the quadratic word in the defining relation for $t_{3,0},t_{0,n}$, since
$$
 \frac{3!n!}{i!(n-3-i)!}
 \int_0^1\frac{v^{i+2}(1-v)^{n-2-i}}2\,dv
 =\frac32(i+1)(n-2-i).
$$
The terms on the right commute at equal first exponent zero. Quadratic rotations act on each letter and preserve every area. The unipotent subgroup fixing $x^3$ takes $y^n$ to $(y+c x)^n$, spanning its degree. Rotating the cubic gives every cubic. Degrees zero through two follow directly from the linear defining relation.

Start with $k=0$ in (3). If the first two inputs have identically zero pairing with every test in $E$ modulo $\eta^{k+1}$, their Moyal bracket does too. Thus the inputs with this property form a Lie subalgebra. It contains every polynomial, since
$$
 [x^3,x^{n-2}y]_{\rm Moyal}=3x^n
$$
and rotations generate all the mixed modes. Induction gives (1) in the formal series, without dividing by a deformation parameter.

## Replay

The [grounded calculation](interval_check.py) uses the vertex Laplacian in place of the cycle inverse. The [checks](interval_check.log) cover 962 ordered instances through four cycles, 9,306 line signs and 190 bulk signs through eight cycles. They differentiate the real form through five cycles, detecting the opposite covariance sign whenever pairs occur. The [independent change of frame](interval_frame.py) includes the derivative of a nonconstant orientation-reversing matrix. It reproduces [21 nonzero ladder values and five bulk Pfaffians](interval_frame.log). See the [sector argument](interval_faces.md#absolute-convergence-on-the-chambers) for the role of these frame changes.

Run in this directory with python-flint, SymPy, NetworkX and the checkout dependencies of [the folded calculation](interval_four.md) and [the bulk periods](soft_core.md).

~~~sh
set -eo pipefail
python3 -IB interval_check.py | cmp - interval_check.log
python3 -IB interval_frame.py | cmp - interval_frame.log
~~~
