# Restoring the action on two frozen waves

On the [three exceptional point rows](transport.md#point-coefficients)
the coefficient tensor is $\Lambda^2 E^*=E\otimes\det(E)^{-1}$.
Use a covector $t$ to test the $E$ index. The determinant
exponent on the result is eleven. Keep the two divergence-free
frozen fields labelled, with momenta $P,Q$ and polarizations $U,V$
respectively. Their Taylor orders are $p,q$. The weight $s$ on
the strict inputs and any other labelled input is the sum of
orders minus one on each input. Hence
$$
              1+p+q-2+s=33,\qquad p+q=34-s.
$$
Filter by increasing $s$, removing the lowest weight first. The
preserving map is the strict differential on the unfrozen inputs.
Write $d_j$ here for the part of the strict differential increasing
$s$ by $j$. For $j>0$ this acts on a frozen wave by a strict
vector of order $j+1$. This notation for the filtration is local
to this calculation.

## Evaluation in a frame

For the three independent rows $t,P,Q$ use the matrix $M$ having
them as rows. Use the coordinate vectors $(e_i)^a$ and dual
covectors $(e^i)_a$ of the normal space, $i=1,2,3$. The first
row refers to $t$. At the identity frame write $U=e_i$, $V=e_j$
with $i\in\{1,3\}$ and $j\in\{1,2\}$. For these evaluations the
unfrozen inputs have weight
$$
      (11,11,11)-(1,p,q)+e_i+e_j ,
$$
where $e_i,e_j$ in a weight mean the corresponding unit triples.
Indeed the general value on independent rows is the identity-frame
value on $MU,MV$ and on pushforwards by $M$ of the remaining
fields, multiplied by $\det(M)^{11}$. This follows by the
determinant character, with
$$
                 M_*X(x)=M X(M^{-1}x).
$$
All frame calculations in the [replay](two_waves.py) use zero-based
indices. If there are $h$ strict and $a$ other unfrozen inputs, no
weight coordinate is below $-h-a$. In particular $p,q\le12+h+a$.

It is legitimate to enlarge the coefficient space to arbitrary
frame values at each weight for the **outgoing** tests. They
extend rationally by the displayed formula. The wave action is
defined on this localization, by ordinary differentiation. The
bracket relations still hold there as identities of differential
operators. On the preserving page evaluation is injective on
polynomial cohomology. In fact the preserving differential acts
only on the unfrozen inputs. Take its cohomology first, then take
the prescribed polynomial factors and project equivariantly by
reductivity. A zero frame value gives zero on a dense open, hence
zero as a polynomial with values in this cohomology. Consequently
a zero initial class can be removed by a polynomial primitive.
An incoming class required in the argument below is lifted
explicitly.

## Differential on the frame

Take a monomial contribution $x^\alpha\partial_l$ to the new
strict vector, with $\alpha$ the exponent triple. The bracket with
the first exponential wave is
$$
 [x^\alpha\partial_l,Ue^{P(x)}]
 =\left(P_l x^\alpha U-(\partial_U x^\alpha)e_l\right)e^{P(x)} .
$$
Thus at $P=e^2$, $U=e_i$ apply to the coefficient of the wave
the two operations
$$
 \delta^2{}_l\,\partial_P^\alpha\big|_{U=e_i}
       -\alpha_i\,\partial_P^{\alpha-e_i}\big|_{U=e_l}.
$$
Omit the second term if $\alpha_i=0$. Use the chart $P_2\ne0$,
extending the functional to ignore the second polarization
component, so the second term also drops out for $l=2$. This extension
can be used before differentiation because the whole bracket on
the divergence-free combination is divergence-free. Equivalently,
a change of extension factors through the divergence, which gives
zero on that bracket. The second wave uses row three in the same way.

In a derivative of row $i$ of the identity frame ($i=2,3$), each
transverse derivative in direction $j\ne i$ applies the infinitesimal
matrix unit $E_{ij}$ to the other polarization and all unfrozen
inputs. These operators commute with one another for fixed $i$.
The polarization of the differentiated wave is held in its two
free coordinates. For longitudinal derivatives use the falling
factorial of the scaling degree on that row. This degree is eleven
minus the unfrozen weight in that position, plus one if the other
polarization has that label. This recipe follows by factoring
the varied row into its diagonal scaling and elementary shears.
In the ordered exterior list the action at zero-based position
$k$ has sign $(-1)^{k+1}$. The preserving part uses the bracket
with sign $(-1)^{k+l}$ on the strict pair at positions $k<l$,
putting the bracket first. An unfrozen labelled input stays in
the last position as in [the four-vector calculation](four.md).

## The two successive tests

Use $x$ for a preserving cohomology representative at weight $s$.
If $d_0 y=d_1x$, a corrected input starts with $x-y$. The next
test on this input and all possible preserving cohomology changes
$z$ of weight $s+1$ is
$$
                       d_2x-d_1 y+d_1z .
$$
Pair with cycles of the preserving chain complex at weight $s+2$.
A preserving boundary added to $z$ gives zero on these cycles.
Choosing the representative of $x$ is harmless by subtracting
a full differential in the frame, retaining its next terms.

For five strict vectors the [upper list](../normal/five.md) permits
only $s=7,8$ before either wave acts. The nonzero dimensions of the
enlarged frame groups in the [transcript](two_waves.log) are
$$
\begin{array}{c|rrrrrrr|r}
 q&10&11&12&13&14&15&16&\text{total}\\\hline
 s=7&0&0&1&1&1&1&0&4\\
 s=8&3&9&14&14&14&9&3&66
\end{array}
$$
With the four corrections included, the test at $s=9$ gives
$$
\begin{array}{c|rrrrrrrrr}
 \text{output }q&8&9&10&11&12&13&14&15&16\\\hline
 \text{rows}&1&6&15&25&33&33&25&15&6\\
 \text{cumulative rank on }z&0&3&12&26&40&54&63&66&66\\
 \text{cumulative joint rank}&0&3&13&27&42&57&66&69&69
\end{array}
$$
The allowed leading direction has dimension at most
$4-(69-66)=1$. The direct test on weight eight is injective.

## The incoming polynomial

At four strict vectors and $p=q=14$ the initial frame value
is $Q(U)P(V)$ times the alternating Taylor coefficient on
$$
       (x^1)^2\partial_2,\quad (x^1)^2\partial_3,\quad
       (x^1)^3\partial_2,\quad (x^1)^3\partial_3 .
$$
Here $x^1$ denotes the first coordinate. This tests the sole
weight $(10,-2,-2)$ of the [four-vector row](four.md).
Transporting it from the frame differentiates along $M^{-1}e_1$
ten times altogether and takes output components by $P,Q$.
The vector $\det(M) M^{-1}e_1$ depends polynomially on $P,Q$
alone. Thus $\det(M)^{11}$ leaves one determinant factor,
exactly linear in $t$, and the result is polynomial including
dependent rows. Its preserving differential is zero. Its first
wave action is nonzero in the weight-seven preserving cohomology
at $q=14$ by the first row test with one column. The second wave
action goes to $q=13$, so cannot cancel that value. The full
boundary of this polynomial therefore spans the possible
weight-seven direction. Subtract it before removing the
weight-eight part. This gives zero in the polynomial complex.
The same incoming test excludes the weight-six four-vector class
itself from any closed lift.

The [independent rational evaluation](incoming_check.py) pairs
the first wave at $p=13,q=14$ with a cycle of weight $(10,-1,-2)$.
On the twenty ordered basis elements the cochain is closed and
the cycle annihilates every preserving boundary. Their
[pairing is $1440$](incoming_check.log). This tests the incoming
direction over the rationals before reduction at either prime.

## Ranks in characteristic zero

The [rational witnesses](../normal/five-witness.py) give a lower
bound on every required preserving weight multiplicity. Include
the extra weight $(14,-2,-3)$ at $s=9$ when checking the output
of the five-vector calculation. It contributes on the frame,
although its first part excludes it from the original polynomial
test. For a highest weight $\lambda$ and a decreasingly sorted
weight $(a,b,c)$ of the same total, interlacing at the two-variable
step gives the multiplicity
$$
 \max\big(0,1+\min(\lambda_1,a+b-\lambda_3)
             -\max(\lambda_2,a+b-\lambda_2,a)\big).
$$
In the tested input degrees and at the same cochain degree on
the output weights, the sum of these lower bounds equals the
dimension minus the two preserving ranks computed modulo each
prime. Thus both preserving ranks there are exact. In particular
the quotient by the image of the preserving differential on
the output has the same dimension in both characteristics.

Here is a rank argument allowing a correction that might itself
depend on the prime. Work over the integers localized at that
prime. The verified preserving ranks give unit minors of full
rank and hence free kernels, images and cohomology with reduction
commuting with these operations. Choose lifts of the preserving
basis columns at $s,s+1$ and form the matrix of the two equations
at $s+1,s+2$. Include arbitrary correction columns at $s+1$ in
the first equation and take the second equation modulo the
preserving image at $s+2$. In characteristic zero the rank of this
matrix is at least its modular rank. The rank from the arbitrary
correction columns alone is the preserving rank at $s+1$ plus
the rank of $d_1$ on preserving cohomology there. This latter
rank is full on all 66 columns, or all eight columns in the
[marked test](four.md), by the corresponding modular minor.
Hence the rank increase from the $s$ columns is at least the
computed joint rank minus that full rank. This proves the stated
bound without assuming the individual modular corrections lift.
For the single-step tests one simply takes the matrix modulo the
preserving image on the output, with the same rank comparison.
Only the indicated output weights are used for lower bounds.
All denominators in the monomial bases are units at both primes.

Run here with Python 3.11 or later and python-flint.

~~~sh
for prime in 1009 1013; do
    (python3 -IB two_waves.py --prime "$prime" &&
     python3 -IB two_waves.py --marked --prime "$prime") | cmp - two_waves.log
done
~~~
