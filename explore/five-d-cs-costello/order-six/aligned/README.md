# Exact two-arm integrals on the aligned prism

For graphs **383, 384 and 385**, both half-integral edges meet the
same rectangular face. Inverting the dual position integral gives a wheel
with four half-integral rim powers and a polynomial on one diagonal.
All 405 scalar periods in the [two-arm table](../six-core/two.md) lie in
$$
 \mathbb Q\pi+\mathbb Q\pi^3+\mathbb Q\pi^5 .
$$
The [scalar values](wheel.jsonl) have nonzero $\pi^5$ coefficient
on 389 rows. The [integrated results](evaluate.json) include the
complete momentum polynomials and their original 72 assignments.
Before restoring the heat factor each geometric integral lies in
$\pi^3(\mathbb Q+\mathbb Q\pi^2+\mathbb Q\pi^4)$ at rational sources.

The contribution to the **original** determining equation with the
divisor 64 and common $(\epsilon\pi\nu)^3$ removed is as follows.
All four coefficients are strictly negative.

| Rank power | Constant | $\pi^2$ | $\pi^4$ |
|---:|---:|---:|---:|
| 0 | $7657/68762925000$ | $9108152413/21123970560000$ | $-3737/85536000$ |
| 2 | $7657/377213760000$ | $9108152413/115880067072000$ | $-26159/3284582400$ |
| 4 | $-569/43464960000$ | $-24783605831/1802578821120000$ | $142361/102187008000$ |
| 6 | $-15349/10059033600000$ | $-20405405161/7210315284480000$ | $117211/408748032000$ |

The [optimal paired formula](../paired-extra/shift.md) now takes
the three rows under `shifted_finite` in the results as its finite
parts. Delete the two lines with index 383 from the
[smaller table](../paired-extra/smaller.jsonl). This leaves 8,975
labels on 3,968 graphs, including 68 ordinary labels for $N^6$.
The two-arm families 59 and 286 remain in the other rank equations.
This calculation leaves the full sixth coefficient open.

## From the dual prism to a wheel

Use $q=13/2$ and write $a,b,c,d,e,f,g,h,i$ for the nine **doubled**
Schwinger powers in the order of base 383. In the
[planar dual](../six-core/mixed.md), label the three terminals
$0,1,2$ and the two star centers $A,B$. The doubled position powers
to the terminals are $(h,a,c)$ from $A$ and $(e,b,i)$ from $B$.
The three opposite edges $12,02,01$ carry $d,g,f$, respectively.
These are the original powers because dualizing and passing to
positions complement each power twice. The normalization is
$\prod_{t=a,\ldots,i}\Gamma(t/2)$ times the position integral.

Fix terminal 0 at the origin and 2 at a unit vector. Invert the
three free positions in the unit sphere. Each squared distance
between free points divides by both squared radii, the distance to
the fixed unit vector by one squared radius. The Jacobian at a free
point multiplies by the squared radius to power $-2q$. Thus at each
free point the new edge to the inversion center has power $2q$ minus
its old incident sum. Now use terminal 2 as the hub. In order
$(1,A,\text{inversion center},B)$, the rim powers $\beta_i$ for
edge $i\to i+1$ and spoke powers $\gamma_i$ to vertex $i$, indexed
cyclically from zero, are
$$
\begin{aligned}
 2\beta&=(a,26-a-c-h,26-b-e-i,b),\\
 2\gamma&=(d,c,26-c-i-d-g,i).
\end{aligned}
$$
The remaining diagonal contributes $|x_0-x_2|^{2H}$ with
$H=(a+b+d+f-26)/2$. Here $x_i$ are rim positions relative to the
hub. In the order $H=0,1,2,3,4,5$ the counts are
$146,130,85,34,9,1$. The crucial facts are $H\ge0$ and
$D_i=11/2-\beta_i\in\mathbb Z_{\ge0}$.
There are two cases $\beta_2=-1/2$. The argument below includes them.

Write $x_i=e^{r_i}\omega_i$ with $\omega_i$ on the unit sphere.
The fixed $r_2$ equals zero. Rotational invariance lets us also
average $\omega_2$ with probability measure. Use
$v_i=r_i-r_{i+1}$ and $z=\omega_0\cdot\omega_2$.
After the change to log radii the common factor is
$$
 \frac{8\prod_{t=a,\ldots,i}\Gamma(t/2)}{\Gamma(q)^4}
 \exp\left(\sum_i A_i r_i\right),
 \qquad A_i=2q-2\gamma_i-\beta_{i-1}-\beta_i+
                   H\mathbf1_{i\in\{0,2\}} .
$$
Indeed the fixed unit edge in the projective normalization contributes
$1/\Gamma(q)$, and each free radial measure contributes $2/\Gamma(q)$.
The remaining factors are
$$
 \prod_i(2\cosh v_i-2\omega_i\cdot\omega_{i+1})^{-\beta_i}
 \ (e^{r_0-r_2}+e^{r_2-r_0}-2z)^H .
$$
Homogeneity gives $\sum A_i=0$.

## Angular transfer

Put $\lambda=q-1$, $s=n+\lambda$ at harmonic degree $n\ge0$.
For the zonal kernel $(2\cosh v-2z)^{-\beta}$, write
$k_\beta(s,v)$ for its eigenvalue on the degree-$n$ harmonics
with sphere probability measure. By the
[finite Gegenbauer expansion](../../../circuit-general/half-integer-wheels/README.md),
for $D=\lambda-\beta$ this eigenvalue is
$$
 k_\beta(s,v)=\frac{\Gamma(q)}{\Gamma(\beta)}
 \sum_{l=0}^D\frac{(-1)^l\binom Dl\, e^{-(s+2l-D)|v|}}
                  {\prod_{j=0}^D(s+l-D+j)} .
$$
This holds for $v\ne0$ also when $\beta=-1/2$.
Indeed put $u=e^{-|v|}$ and use the generating expansion of
$(1-2zu+u^2)^{-\beta}$. The degree-$n$ eigenvalue is
$(\beta)_n u^n/(q)_n$ times the hypergeometric polynomial with
parameters $(n+\beta,\beta-\lambda;n+q)$ at $u^2$.
This follows by integrating the Gegenbauer Rodrigues formula by
parts $n$ times and expanding the resulting spherical average.
Multiplication by $u^\beta$ gives the displayed formula. Here
$(b)_n=\prod_{j=0}^{n-1}(b+j)$.

Integrate over the two intermediate directions $\omega_1,\omega_3$.
On the first two edges take degree $n$. On the last two take
degree $n+\delta$. The multiplicity for the trace is
$$
 M(s)=\frac{2s}{11!}\prod_{j=1,3,5,7,9}(s^2-j^2/4).
$$
Starting at $(\delta,j)=(0,0)$ with coefficient one, multiply by
the diagonal polynomial $H$ times. Each step takes one of four moves,
adding coefficients at coincident destinations.
$$
\begin{array}{c|c}
\text{destination}&\text{multiplier}\\ \hline
 (\delta,j\pm1)&1\\
 (\delta\pm1,j)&-(s+\delta\pm\lambda)/(s+\delta)
\end{array}
$$
The shift $j$ means the factor $e^{j(r_0-r_2)}$. For the angular
moves use the three-term recurrence for the Gegenbauer polynomial
normalized to one at $z=1$. Its two coefficients for multiplication
by $z$ are $(n+2\lambda)/(2s)$ and $n/(2s)$. Equivalently, start at
degree $n$ in the first two-edge convolution, multiply its normalized
polynomial by the diagonal, and pair with the second convolution.
The multiplicity at the final degree cancels its squared norm.
Any move below degree zero has coefficient zero.

For each $(\delta,j)$ let $A'_i=A_i+j(\mathbf1_{i=0}-\mathbf1_{i=2})$.
Absolute convergence of the finite radial expansion at fixed degree
follows by checking every proper nonempty subset $S$ of the rim
vertices for $j=\pm H$. The doubled minimum margin is two.
$$
 \sum_{i\text{ crossing }S}\beta_i
       >\left|\sum_{i\in S}A'_i\right|.
$$
Order the four log radii and use their three nonnegative gaps.
For each gap, the two sides of the inequality are the least decay
from the rim edges and the largest growth from the radial weight.
Each higher harmonic or exponential term only improves the decay.

## Why the harmonic sum converges

Seven inputs have $\sum_i\beta_i=20$. Expanding the chord and
summing its terms separately to infinity would lose convergence.
Instead keep the complete coefficient at a given $n$ together.
For large positive $s$ the bilateral Laplace transform of the
eigenvalue in $v$ is
$$
 \frac{\Gamma(q)}{\Gamma(\beta)}
 \frac{2\,4^D D!}{\prod_{l=0}^D((s+2l-D)^2-w^2)} .
$$
This follows from the finite expansion by matching the residues
in $w$. Its inverse is a constant times the convolution of the
$D+1$ functions $e^{-a|v|}/(2a)$ at $a=s+2l-D$.
Consequently for $m=0,1,2$, also at each bounded shift of $s$,
$$
 |\partial_s^m k_\beta(s,v)|\le
 C s^{-2D-1-m}e^{-s|v|/4}.
$$
To see this, each differentiation of an individual factor costs
$s^{-1}$ after absorbing powers of $s|v|$ in the exponential.
Keep $e^{-s|v|/4}$ by the triangle inequality and integrate the
remaining exponentials over the $D$ convolution variables.

For $H>0$ apply the first diagonal factor on the second convolution
$B(s)=k_{\beta_2}(s,v_2)k_{\beta_3}(s,v_3)$.
The exact result is
$$
 (2\cosh(r_0-r_2)-2)B(s)
 -[B(s+1)-2B(s)+B(s-1)]
 -\lambda[B(s+1)-B(s-1)]/s .
$$
The first term gains two inverse powers of $s$ by
$|r_0-r_2|\le|v_2|+|v_3|$, absorbing the quadratic and exponential
growth in a fraction of the decay. The other terms gain two by
the derivative bounds. The remaining diagonal factors have bounded
shift coefficients at large $s$ and retain exponential decay.
The integrated absolute bound for the grouped summand is therefore
$$
 C' s^{11-4-2\sum D_i-3-2\mathbf1_{H>0}} .
$$
The factor $s^{-3}$ comes from integration over three independent
log radii after absorbing $e^{\sum A_i r_i}$ in the edge decay.
On all inputs $\sum D_i+\mathbf1_{H>0}\ge3$, hence the exponent is
at most $-2$. The angular expansion converges at every collection
of distinct radii. The bound just proved permits summing the grouped
terms after integration.

## The radial residues

For each transfer term let $c_i=\sum_{a=0}^i A'_a$ and let
$\delta_i$ be zero at edges 0 and 1 and $\delta$ at edges 2 and 3.
Then $\sum c_i v_i=\sum A'_i r_i$. Integrate the four differences
against the constraint $\sum v_i=0$ by Fourier inversion. Fixing any
three differences has unit Jacobian. At large $s$ the transforms above
are evaluated at $c_i-z$ with $z$ on the imaginary axis, with measure
$dz/(2\pi\mathrm i)$. Their left and right poles in $z$ are
$$
 L-s,\quad R+s,\qquad
 L=c_i-\delta_i-D_i+2l,\quad R=c_i+\delta_i-D_i+2l,
 \qquad 0\le l\le D_i.
$$
Every $L,R$ has common parity, since $j+\delta$ has the parity of $H$
and the doubled spokes are even. Subtract the common minimum and
divide all nodes and the translated integration variable by two.
Write $L',R'$ for the two resulting lists. The powers of two from the
denominators, measure, four transforms and original radial normalization
cancel. The common coefficient remaining outside the series is
$$
 \prod_{t=a,\ldots,i}\Gamma(t/2)
 \prod_{i=0}^3\frac{D_i!}{\Gamma(\beta_i)} .
$$
It is rational times $\pi^{-1}$. The [implementation](wheel.py)
retains this rational coefficient separately.

After translating the new contour variable by $s/2$ the integral
has integrand $(-1)^m P_L(w)P_R(w-s)$, where $m=\sum_i(D_i+1)$
and $P_L(w)=\prod_{u\in L'}(w-u)^{-1}$, likewise for $P_R$.
If their coefficients at $(w-u)^{-k}$ and $(w-v)^{-t}$ are
$A_{uk},B_{vt}$, respectively, summing the left residues gives
$$
 \sum_{u,k,v,t}
 \frac{(-1)^{m+t}\binom{k+t-2}{k-1}A_{uk}B_{vt}}
      {(s+v-u)^{k+t-1}} .
$$
For the lowest degrees it is important that this equality is an
identity of rational functions. Indeed the direct finite radial
expansion on the 24 ordered simplices gives only products of
reciprocals of affine functions of $s$ and the rational eigenvalue
coefficients. It agrees with the residue answer for every sufficiently
large $s$. The strict cut test justifies the direct integration at
every actual nonnegative degree in a valid transfer term. Thus the
formula applies even to degree zero on the two rows with a growing
individual eigenvalue. No bilateral transform of that growing function
is needed. The transfer terms with negative final degree vanish, since
their angular coefficients are zero and their rational radial factors
have only integer poles.

## Summation and replay

Multiply each radial term by its transfer coefficient, sum over
$(\delta,j)$ and multiply by $M(s)$. The code checks that the
resulting rational function is even, has degree at most $-2$, has
only integer poles of order at most seven and vanishes at the five
positive half-integers less than $11/2$. For evenness one may also
send $s\mapsto-s,\delta\mapsto-\delta$. This interchanges the two
node sets and negates the radial residue sum, canceling the sign of
$M$. The zeros follow from $M$ and the pole locations.

Extend the sum from $s=11/2,13/2,\ldots$ to the entire half-integer
lattice and divide by two. In partial fractions every odd pole order
has zero symmetric sum after translation by its integer pole location.
This holds also for order one by taking symmetric cutoffs first.
For even order $k$ the answer per unit coefficient is
$(2^k-1)\zeta(k)$. Euler's evaluation at $k=2,4,6$ gives the stated
channels after the common $\pi^{-1}$. The code instead starts at
$11/2$ and checks cancellation of all finite endpoint corrections.

The [evaluation](evaluate.py) replaces each scalar in the
[three geometric tensors](../six-core/two.json), restores $\pi^2$
from the two arms and removes $\pi^3$ from the geometric factor.
Each polynomial row $[a,b,x,y,z]$ thus denotes
$$
 [p_0,p_1]^{6-a-b}[p_3,p_2]^a[p_0,p_2]^b
       (x+y\pi^2+z\pi^4).
$$
It contracts the three results with all original matrix labels,
permutation signs and graph symmetry divisors. These sums are compared
to the original mixed table, the [planar equation](../planar/README.md),
the [paired equation](../paired/README.md) and the
[double-trace subtraction](../paired-extra/shift.md).
The sign checks use the alternating series for
$16\arctan(1/5)-4\arctan(1/239)$ with rational endpoints.

~~~sh
python -B wheel.py | cmp - wheel.jsonl
python -B evaluate.py | cmp - evaluate.json
~~~
