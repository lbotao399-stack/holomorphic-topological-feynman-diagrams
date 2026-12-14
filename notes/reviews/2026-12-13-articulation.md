# Independent review of half-plane cuts and lifted angular factors

I checked the [cut theorem](../../explore/circuit-general/topological/boundary-four/articulation/README.md)
and [angular recursion](../../explore/circuit-general/topological/boundary-four/articulation/angles.md)
in the ordered harmonic conventions.

For a component attached at one aerial point, quotienting simultaneous
horizontal translation and positive dilation leaves $2N$ coordinates if
no ground remains. Fixing one ground leaves $2N+1$. Prescribed
directions in either section are linear constraints and determine at
most one regular preimage. This gives integrable coefficients. In the
one-ground case they are multiples of the root angle differential,
since the radial generator annihilates every factor. Reflecting all
variables across that ground gives sign $(-1)^N$ on the coefficient,
after extracting the root angle differential.

The joint Jacobian of the two normalized ground angles is positive.
Two even-size sides therefore give half the product of their zeroth
moments by central reflection of the ordered triangle. Each cap is
also half the corresponding moment by the same reflection. This fixes
the factor $+2$ in left-right order. Two odd sides give zero, as their
moments separately vanish. A ground-free part has its constant times
$1/2$ on capping. Thus all nontrivial factors at ranks two and four
use the third and fifth order tables, with a factor of two per join.
The reciprocal witnesses work in every order. At each interface the
slot retained at the left joining vertex precedes that on the right,
and capping recovers the two original signed words.

Independently, at fixed $s,t$, the numerator ray in the parent-edge
ratio crosses to argument $\pi(s-1)$ for $s>t$ and $\pi(s+1)$ for
$s<t$, starting at $\pi t$. The denominator ends at $\pi(1-s)$.
The lifted angle ends at $s-\mathbf1_{s>t}$. Since the oriented
coordinates are $dr\wedge ds$, the factor $ds\wedge d\Phi$ integrates
against $\Phi^b$ to $-\Phi(\infty)^{b+1}/(b+1)$. The jump need never
be differentiated. In particular $K1=1/2-t$ and the two first powers
at 010212 give half the square of $-1/12$, or $1/288$. The Bernoulli
path formula follows by the zero-mean primitive recursion.

I replayed both scripts from the articulation directory. All 715 cuts
and their reversals, 254 mixed words, 120 decorations, 54 ordered
angular tests and 342 star and path tests passed. The cut theorem uses
connected aerial graphs at odd order and the angular result allows
polynomial weights in the specified bounded lifts. Neither argument
supplies arbitrary unbounded differentiated kernels.
