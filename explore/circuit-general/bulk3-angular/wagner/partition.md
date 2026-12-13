# Changing the three anchors term by term

The following applies to a six-vertex graph with two triples. All nine
edges between triples are present. Each triple also has one internal
edge and one vertex off that edge. Either triple can be the set of
finite anchors, with the other giving a linked pair and a spectator.
This covers all 39 eleven-edge entries of the [two-star list](scalar.py).

## Allocation lemma

For any strictly convergent integer scalar term of that shape at level
eight, at least one of the two choices has strictly positive total
power from its linked pair to infinity. In particular, an interior
term can always enter the [signed block reduction](blocks.py).

**Proof.** Take the [completed position powers](README.md), with
finite edge powers $8-\alpha_e$ between one and seven and sum forty.
Add the power to infinity at each finite vertex so the incident sum
becomes sixteen. At infinity this gives $6\cdot16-2\cdot40=16$ too.
Write $c_\infty,f_\infty$ for the powers there from the two off-edge
vertices. The two linked pairs exhaust the other four vertices. Thus
the two candidate pair sums at infinity add to
$$
               16-c_\infty-f_\infty\ge2
$$
by the strict two-vertex inequalities. At least one is positive.
At all finite anchors both pair entries are positive. At infinity
a zero entry gives a terminal, and a negative entry has a positive
partner of at least its magnitude whenever the sum is nonnegative.
These are exactly the starting sign conditions.

The [implementation](partition.py) also accepts a zero sum, preferring
direct boundary terms when possible. The choice is made separately
for every original signed summand, before any reduction. Both readings
of a summand have the same gamma product. Pin independence follows by
the common log-scale integral in the [position proof](README.md).
No propagated cancellation is needed for this change of variables.
The lemma guarantees admissible starts only. Subsequent shifts, cut
conditions and exhaustion of all residual rows are checked afresh.

## Eight more original Wagner values

Here the powers and signs are those of the original graphs with the
[unit source frame](../README.md#current-and-orientation-conventions).
The links give the five rational coefficients in `channels`, together
with the original scalar, terminal and plane digests. An entry in
the last column gives the counts for which the pair sum excludes
the other choice in [chart order](calculate.py). These counts can
include terms already on a boundary.

| Index | Scalar terms | Terminal terms | Plane rows | Sign | Forced choices |
|---|---:|---:|---:|---:|---:|
| [321](321.json) | 6,751 | 329,438 | 25,405 | − | Single chart |
| [325](325.json) | 1,397 | 47,308 | 35,627 | + | Single chart |
| [326](326.json) | 6,748 | 526,920 | 38,362 | + | Single chart |
| [327](327.json) | 9,653 | 337,762 | 37,438 | − | 476, 108 |
| [328](328.json) | 2,923 | 88,767 | 25,599 | − | 56, 56 |
| [339](339.json) | 2,942 | 423,650 | 39,225 | + | Single chart |
| [371](371.json) | 2,912 | 90,800 | 25,599 | + | 56, 56 |
| [382](382.json) | 9,593 | 346,290 | 37,436 | − | 468, 108 |

All eight magnitudes are distinct by the [real Euler checks](../../../../notes/reviews/2026-12-13-wagner-eight.md).
The [independent partition check](../../../../notes/reviews/2026-12-13-fixed-slots.md)
rebuilds all completed powers, factors and 1,408,512 proper cut tests
for 327 and 328. Together with 320 these values give the
[fixed six-slot construction](fixed_slots.md) for every direction list.
