# Independent audit of the mixed-ring angular proof

The [four-generator result](../../explore/five-d-cs-costello/order-six/bipartite/mixed_rings.md)
passes. I replayed the [receipt](../../explore/five-d-cs-costello/order-six/bipartite/mixed_rings.json)
including all 659 cases, 14 upper subtractions, and the simultaneous
reversal of tilts. I give a direct minimal-dimension calculation below.
The [both-parity calculation](../../explore/five-d-cs-costello/order-six/bipartite/mixed_both.md)
is a separate extension.

## Cuts and angular normalization

A long log-radius gap separates a union of disjoint arcs. Each arc
with boundary edges $i,j$ contributes a possible growth rate
$|c_i-c_j|$ and an edge cost $\beta_i+\beta_j$. This comparison
is termwise valid also when one cost summand is negative. A proper
subset of coinciding vertices gives paths, hence independent
integrable edge differences. At full coincidence the remaining
scale requires $2\sum\beta_i<md$, equivalent to $2N>f$ in
the source notation. At equality the comparable-gap region already
has logarithmic divergence. Each strict test therefore has a role.

For every cycle size the free radial factor $(2/\Gamma(q))^m$
times $m+1$ factors $\Gamma(q)/2$ and Jacobian two is $\Gamma(q)$.
The two beta kernels each remove $\Gamma(h/2)$. Counting square
roots of $\pi$ gives $\pi^{-m/2}$ after all edge gamma functions.
The same [signed argument](2026-12-13-signed-spoke.md) applies
in all these dimensions. In particular $h=1$ permits a logarithmic
singularity in the last convolution at a zero gap. It is locally
integrable. A pair $r+u\ge f$ must use one and the same edge by
the strict cut, with simple positive indices of opposite parity.
The degree exponent after Mellin integration is then a half-integer
outside the integers. No logarithmic subtraction is required.
The upper endpoint after summing degrees is controlled by
$2N-f-1>-1$ in the variable $1-t$ at $t=1$.

## Residue and parity checks

The substitution sends $S^a C^b\,d\theta$ to
$\mathrm i^{a+1} S^a C^{-1-a-b}\,d\theta$. On the complete
angular differential the two reflected lists, prefactor and
Jacobian multiply to the phase $\mathrm i^{4-2f}=1$. The germ
$w=(\theta-\mathrm i\mathcal R\theta)/2$ is sent to
$\mathrm i w$, so a zero Laurent constant in that germ respects
the symmetry even with lower poles. When evaluating actual
endpoints one must still use the stated $S$ and $C$ cutoffs.

With only one repeated parity, $U^2,V^2$ do not occur.
The $UV$ coefficient has possible letter $s$, but $s$ is fixed
and $UV$ changes sign, so that residue vanishes. Its primitive
vanishes at $C=0$ by odd cosine parity and regularity there.
Likewise the $XV,YU$ terms yield equal $s$ residues. For $XU,YV$
one can bypass the lower bound on the two indices. Their coefficient
differentials are rational in $S^2$, with possible poles only at
zero, one and infinity, and are regular at one by the simple-pair
test. The substitution swaps one and infinity and interchanges
the coefficients. Hence they are regular at infinity as well.
Take the primitive for $XU$ zero at infinity. Its transform, the
primitive for $YV$, vanishes at least quadratically in $C$.

Let $B$ be the value of that $XU$ primitive at $C=0$.
The only pole introduced on passing to $X^2,Y^2$ is $-Bt$
in the first coefficient. If its residues are $a l+b t$,
the second has $-a l+(b-a)t$. Thus $a=b=-B$.
At the common cutoff $XU=J(xtx)+2J(txx)$, leaving the
weight-three term
$$
 -2a\big(J(lcc)-J(lxx)+J(xtx)/2\big)
  =-2a\left(\frac{21}{16}\zeta(3)-\frac{\pi^2}{8}\log2\right).
$$
The relative coefficient is exactly $-2/21$. At the last endpoint
$V-Y^2/2$ tends to $-\pi^2/24$ by $dV=Y\tanh(Y)\,dY$.
Independent $Y$ and $Y^2$ terms cannot survive without logarithmic
divergences. Lower constants are rational by Taylor expansion.
These checks use [the established word evaluations](2026-12-13-unaligned.md).

## Three-dimensional check

Take $2\beta=(1,1,2)$, $2c=(1,1,0)$, with $2\gamma=(1,2,2)$.
Then $h=1$, $P_+=(1,1)$, $P_-=(0,0)$, $A_+=4U/C$ and
$A_-=4V$. The gamma prefactor is $1/(2\pi)$. Since
$d(C/S^2)=-(1+C^2)S^{-3}\,d\theta$, the required integral is
$$
 \frac{16}{\pi}\int_0^{\pi/2}\frac{1+C^2}{S^3}UV\,d\theta
 =\frac{16}{\pi}\int_0^{\pi/2}\frac{XV+YU}{S}\,d\theta
 =\frac{16}{\pi}\left(4\beta(4)+\frac{\pi^2}{6}\beta(2)\right).
$$
The omitted endpoint product is zero since $U,V$ vanish cubically
at zero and grow at most quadratically in $\log C$ at the other
end. This recovers the first row of the receipt directly.

## Independent review of the both-parity extension

The [both-parity proof](../../explore/five-d-cs-costello/order-six/bipartite/mixed_both.md)
passes as well. Its own replay agrees byte for byte, including the
26 unordered five-dimensional cases, the three signed controls and
the determinant of the five witnesses. The
[independent check](2026-12-13-mixed-rings.py) reconstructs the
weight-four matrix by placing both words in the merged index list.
The two injections are strictly increasing with jointly surjective
images. Their intersections give exactly the tied exponents and
added phases, so this construction counts every strict-index term
once. At a single leading divergent letter the two divergent
words cancel before constructing a row. The real quotient has
$(400+36)/2=218$ words. I checked the five reflection substitutions
by pulling back the differentials and reversing orientation. In
particular the two imaginary-pole letters give $B_2-B_3$ and
$B_2-B_1$, respectively. The original and extended matrices both
have rational rank 208. Since $Z+B_2=d\log(y/(1+y))$, the sign of
the reflected polylogarithm term is negative in the word value.
The resulting extra integral is
$$
 L=\pi^4/40-\log^4(2)/8-3\operatorname{Li}_4(1/2).
$$

The added integration by parts is valid at both endpoints. For an
odd-odd coefficient the pole test at $C=0$ excludes a pole at
$z=1$ after $z=S^2$. Reflection exchanges $1,\infty$ and the
two coefficients, so the primitive normalized at infinity is a
polynomial in $1/z$ without constant term. With $B=D(1)$,
$t=dz/(2(1-z))$ and $l=dz/(2z)$, the pair
$Dt-B(l+t)$ and $D_*t-Bl$ is regular at $1$ and exchanged
by reflection. At a common cutoff $B U^2$ cancels the integral
of $2BtXU$ exactly. The $D_*V^2$ endpoint vanishes by the
quadratic zero. The surviving lower constants are rational and
the surviving new integral has coefficient $-2B$. These checks
also apply when the original angular integral needs upper power
subtractions.

For a separate check of this coefficient use $a=2-d$ and
$j=(m-1)/2$ for a positive odd cosine exponent $m$. The value
at one of the primitive of $S^{3-2d}C^m\,d\theta$ vanishing at
infinity equals
$$
 \frac{j!}{2a(a+1)\cdots(a+j)} .
$$
Indeed this is the partial fraction expansion of the rational
function on the right, with no denominator zero in the allowed
range. I computed both pole lists directly from the original
tilts, multiplied each double-pole residue by the half-integer
beta factor in the proof and applied this formula. The
[results](2026-12-13-mixed-rings.json) recover all eight extra
coefficients and the witness determinant $-7696581394432$.
Thus the stated span is attained. This argument requires no
independence assertion for the five real values.

~~~sh
python3 -B 2026-12-13-mixed-rings.py | cmp - 2026-12-13-mixed-rings.json
~~~
