# The three simultaneous boundary tests on the ten coordinate waves

I recover the three one-form boundary values of the
[common primitive](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine/full-tests/README.md)
as $0,0,-8$ at unit coupling. All 57 individual signed contributions
agree. This calculation uses the original argument order throughout,
with no reordering of the exterior factors by their lengths.

## Left derivative signs

Use the nine vectors at positions $0,\ldots,8$ and the final
potential at position 9 as in the [one-form test](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine/one.md).
For $(p,u),(q,v)$ at $i<j<9$, the ordered odd substitutions into
$-X\cdot\partial X$ give $p(v)u-q(u)v$ at momentum $p+q$.
Insert that vector first with sign $(-1)^{i+j-1}$, from moving the
two selected odd inputs to the front. For $j=9$, the negative Lie
derivative gives potential $-q(u)v-v(u)p$ at momentum $p+q$.
Insert it last with sign $(-1)^i$. The terms are the two parts of
the Lie derivative on a one-form. In this case the first eight odd
letters of the nine-input functional have even total parity, so
moving the odd differential to the last argument costs no further
sign. Fusion of two forms is absent. There are nineteen nonzero
fused tests before the three seed evaluations.

For the ten constant two-form actions, enumerate all increasing
subsequences of generators at each slot separately. Start with the
actual fused inputs. An action at $e^a\wedge e^b$ on a vector $u$
returns the potential $u^b e^a-u^a e^b$. On a potential $c$ with
momentum $p$ it returns $(e^a\wedge e^b\wedge p\wedge c)^\sharp$.
Keep the resulting vector or potential according to the parity
required by the particular seed slot. Every surviving complete
assignment has five conversions from form to vector for the
third seed, hence the third result in the conventions of the
ten-operator product is $-8g^5$.

At slot $j$ of the fused list each assigned action first acquires
$(-1)^j$ from the initial odd letters before $j$. All slots before
the final potential are vectors. The other signs come directly from
flips of those preceding parities. With mask $M$ already assigned
to the preceding slots and disjoint mask $N$ to the next slot, the
new sign is
$$
 (-1)^{\#\{(a,b)\in M\times N:a<b\}}.
$$
Indeed a smaller generator number acts earlier on the test and
has already flipped one preceding parity. Multiplying the nine
slot factors consecutively with this rule keeps the entire Koszul
count in the original order. Only the alternating vector arguments
of the seed require a permutation sign at the end.

## Determinants

For the two [planar seeds](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine/simultaneous.md)
split the unique determinant containing two potentials by linearity
in the first potential. This leaves a sum of five products of
single-slot functionals. The signs for moving the unpaired potentials
to the ends of their respective determinants multiply to $-1$ in
the first seed and $+1$ in the second, including the last potential
of the split determinant. For the third seed the two determinants
are
$$
 [q_8\alpha_8 q_0 q_1 q_2]\,[q_3 q_4 q_6 q_7 q_8].
$$
The first gives three transpositions when $\alpha_8$ moves last.
Pair the eight vector slots with momenta at positions
$(7,3,1,7,1,0,5,6)$ in order. Each seed uses all $9!$ assignments
before the zero-determinant tests.

This verifies the coordinate-wave part directly. The seeds admit
vector slots carrying only one derivative. An argument using a
cycle defined only against relative cochains must account for
those slots, since the relative condition can remove linear vector
jets. The raw wave check does not use any such removal.

## Replay

Run the [separate evaluator](2026-12-13-full-tests.cpp) from this
directory and compare every pair with the [receipt](2026-12-13-full-tests.json).

~~~sh
g++ -std=c++17 -O3 -ftrapv 2026-12-13-full-tests.cpp -o /tmp/check-three-seeds
/tmp/check-three-seeds | cmp - 2026-12-13-full-tests.json
~~~
