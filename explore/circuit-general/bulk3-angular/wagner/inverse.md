# Backward choice of the spectator equation

The [spectator identity](cascade.md) is a relation on completed
position integrals with $n=a+b$ fixed. It can be used when a requested
power vector occurs in any of its terms. This gives one more pass
in [the reduction](cascade.py) if the previous passes leave a remainder.

For a requested anchor-pair vector $d$ and distinct anchors $j,l$,
choose $l$ at infinity and take the divergence along $T-A_j$.
Besides $d$, the possible starting vectors are exactly
$$
 d-e_{jl}+e_{ji},\qquad d-e_{jl}+e_{li},\qquad i\notin\{j,l\}.
$$
Indeed the positive and negative terms of the divergence shift the
start by $e_{jl}-e_{ji}$ and $e_{jl}-e_{li}$ respectively. For each
candidate recompute the spectator powers by the four incident sums.
Test the start and every nonzero shifted term against all strict
cuts. The program keeps only equations with nonzero coefficient at
the requested vector. It uses the same rational check on auxiliary
interiors and the same separate checks on all active $(n,d)$ labels
as in the previous passes.

The difference matters, for example, when the spectator powers
are $(7,7,1,1)$. Both sevens must be at $j,l$ for a valid divergence
starting at these powers, since increasing either would fail the pair
bound. The unshifted coefficient is then $7-7=0$. A start with powers
$7,6,2,1$ in suitable order can instead reach the requested vector
by increasing six to seven and decreasing two to one. The shift
choices and convergence conditions decide whether this works for
each exterior configuration.

## Historical index 266

At placement 1 use anchors 1, 6, 7, spectator 4 and linked pair 0, 2.
The input has 52,564 scalar terms and denominator 129,600. There are
123, 653, 1,792, 4,079 and 8,217 systems at successive linked powers
five through one. The first four levels leave no interior coefficients.
At power one, 3,065 systems require more identities.

| Pass | Emitted summands | Remaining coefficients |
|---|---:|---:|
| Descending powers | 949,004 | 7,845 |
| Single pair | 850,933 | 48 |
| Pooled equations | 26,602 | 14 |
| Incoming labels first | 9,086 | 4 |
| Backward spectator choices | 21,502 | 0 |

All four coefficients before the last pass have spectator powers
$(7,7,1,1)$. Their three distinct exterior vectors, in the original
pair order of the four anchor slots, are
$(0,3,3,1,0,2)$, $(1,1,2,2,1,2)$ and $(1,2,1,1,2,2)$.
The last pass uses seven combinations with spectator equations, one
with several auxiliary pairs alone and 107 with a single pair. The
full stream contains 1,857,127 summands including repeated terminals
from distinct batches.

The product sector has 1,323,644 terms giving 16,743 plane rows. The
533,483 other terms give 401,505 nonzero endpoint pairs. Their 65
systems, including 20 contacts, produce 21,428 further plane rows.
The [signed result](266.json) with the same source convention as
[the first chart](README.md) is
$$
\frac{75000618294726053}{469314271641600000}
-\frac{1131730642467209}{814781721600000}\zeta(3)
-\frac{1383727}{12573792000}\zeta(3)^2
-\frac{642800271137}{517321728000}\zeta(5)
+\frac{253211447}{91238400}\zeta(7).
$$

To replay from the original labelled graph use

~~~sh
python3 -B scalar.py /tmp/htf-v84 266
python3 -B calculate.py /tmp/htf-v84/266.scalar.json --placement 1 --cascade --fast | cmp - 266.json
~~~

The backward choice is invoked only if the earlier passes leave
a remainder. For example [337](cascade.md) finishes before this step.
