# All three rank powers survive five integrations on the cube

For marked five-loop core **one** use all 17 placements with the
[adjacent isomorphisms](adjacent5.md#the-length-choices).
After integration of edges $0,1,2,7,10$ the three functions
multiplying $N^2,N^4,N^6$ are linearly independent over the reals.
In fact the two variables $T_4,T_9$ alone suffice for independence
when all other exterior lengths are fixed as below.

Let $J_j$ denote the coefficient of $N^j$, using the
[signed five-length convention](signed5.md), including $\pi$
before $1/(6\pi^3)$. Set $T_{11}=16$ and all other exterior
lengths to $T_e=e+1$. The following bounds are strict.

| Power $j$ | Lower bound of $10^{40}J_j$ | Upper bound |
|---:|---:|---:|
| 2 | -153789632472657762813517801 | -153789632472657762813517800 |
| 4 | -10251118642310449960570129 | -10251118642310449960570128 |
| 6 | -1160041928253770665645437 | -1160041928253770665645436 |

Consequently $N^2J_2+N^4J_4+N^6J_6<0$ for every real $N\ne0$
at this exterior setting. The strict inequalities persist on
an open neighbourhood by continuity.

These conclusions concern the marked, shifted representation
and this choice of length labels. Six exterior projective
integrations remain on the cube. The results give no lower
bound on rank after those integrations.

## Independence from a spanning tree

The five integrated edges and edges 4 and 9 form the tree
$$
 (0,5),(0,6),(0,7),(2,5),(3,5),(1,6),(3,4).
$$
Set $s=T_4,z=T_9$. Consider any one placement after extracting
its distinguished square root. Its integrated value is analytic
in $s,z$ through zero. Here is a general argument.

Let $U_{00}$ be the cotree determinant polynomial at $s=z=0$.
For a given tree in the expansion of $U$, add a missing edge
4 or 9 and delete an edge of its cycle outside the displayed
tree. Such an edge exists by acyclicity. Repeat for the other
missing edge if necessary. The resulting cotree monomial in
$U_{00}$ has the same exponents on all five integrated lengths.
Thus $U_{00}>0$ and, uniformly on their positive orthant, for
any finite $R$,
$$
 |U-U_{00}|\le c_R(|s|+|z|)U_{00}
               \qquad (|s|,|z|\le R)
$$
with a finite constant depending also on the fixed exterior data.
The same argument works for any selected exterior edges whose
addition to the integrated edges creates no new cycle.

The numerator is polynomial after extracting the distinguished
root. Its coefficients in $s,z$ are absolutely integrable over
$U_{00}^{15/2}$ by [exterior interpolation](signed5.md#compact-squares-and-cancellation-at-the-origin),
since all fixed positive exterior determinants are comparable
to $U_{00}$. Hence the binomial expansion in
$(U-U_{00})/U_{00}$ on a small bidisk can be integrated
termwise. The same reasoning about a positive centre follows
by positivity of the cotree coefficients.

The [placement list](full5.json) gives only the four distinguished
edges $11,8,4,9$. At the fixed remaining lengths the first two
roots are 4 and 3. Therefore, as a row of functions,
$$
 (J_2,J_4,J_6)=(a,b,c)+\sqrt s\,(d,e,0)
               +\sqrt z\,f\,(-32/3,-17/12,0)
$$
where all six entries are analytic through zero. The last row
comes from placement 93 alone. If a constant combination of the
three functions vanishes identically, substitute $s=v^2,z=w^2$
near the origin. Even and odd Taylor coefficients in $v,w$ force
that combination to vanish on each row separately. Continue all
three identities in the positive quadrant to $(s,z)=(5,10)$.
There the determinant is
$$
          c f \left(-17d/12+32 e/3\right).
$$
The first factor is the [sixth power](signed5.md). For the
other two the strict bounds in the same scale are

$$
 \begin{aligned}
 -328415324923216605012832 &<10^{40}f<
 -328415324923216605012831,\\
 268143485777292907423110 &<10^{40}(-17d/12+32e/3)<
 268143485777292907423111 ,
 \end{aligned}
$$

so the determinant is nonzero. The analytic argument also
applies to an almost-everywhere dependence, by continuity.

## Exact recovery and bounds

Two placements, 97 and 106, are already available by the
[sixth-power lift](lift.md#recovering-the-polynomial-numerator).
Divide their individual samples by the sixth-power weights
$-3/16,-3/32$ respectively before applying each new weight,
keeping their square roots. For the other 15 placements use the
same [finite-field density](periods5.cpp) with scalar factor one,
leaving out both the bracket weight and the distinguished root.
The signed weights are $-\mathrm{sign}\,[3w_a+w_c,p]$ divided by
sixteen times the original signed denominator, as in the
[position formula](fold.md#five-loops-with-a-distinguished-square-root).
They are recorded for all powers in the receipt.

The common moment denominator is now
$D=840^2\cdot360360=254270016000$.
As in the lift, primitive determinant and section polynomials
give integrality after this clearing. The maximal absolute
determinant-expansion coefficient sum is 1632. The same unit
current and pairing bounds, three marked lengths at most 16
and section length 16 give the sample bound
$$
       D\cdot9018659^5\cdot1632\cdot3\cdot16^2.
$$
Twice this bound is less than the product of the six primes
already used. Recover all $15\cdot12691$ samples separately.
At two additional length settings consisting of positive squares
the program checks the finite-field evaluator against the original
[polynomial position calculation](fold.py) for every new placement
and prime.

Using the displayed branch rows, form the five rational sample
columns for $a,b,d,e,f$. These omit the common $\pi$ and the
two explicit radicals in the formula. Interpolate each column,
integrate all incident moments with the [four-coefficient rule](signed5.md#exact-reduction-to-four-coefficients)
and verify the resulting rational functions at five settings
against the higher-order recurrence. For each of the four
coefficients use the common denominator given by the maximum
pencil exponents across all five columns. On each compact square
take out the smallest powers of $r,q$ across the columns, padding
the numerators by the nonnegative even differences. Thus the denominators are
$A^5 C^4(B_1B_2B_3)^9D_1^4D_2^3D_3^4$ and $A^6B_i^{10}$.
The common powers of $r,q$ are unchanged from the sixth power.

Use the [same analytic bounds](signed5.md#uniform-bound-and-certified-integration),
including the removable singularity for each column separately
by absolute convergence of its placements. The [replay](full5.py)
checks the five bounds by rational arithmetic and gives a
common ceiling $10^{40}$. With 92 Gauss–Legendre nodes in
each of twelve subintervals on each axis, the total error in
each column before restoring $\pi$ is bounded by
$$
       8\cdot10^{40}3^{-184}/(1-1/3)<10^{-43}.
$$
All operations on real balls use 384 bits. The [receipt](full5.json)
records the sectors before $\pi$, the branch values after $\pi$
and the complete coefficients at the stated setting.

With the [folded data](fold.md#replay-and-rank-scope) and
optionally the [sixth-power streams](lift.md#exact-residue-and-checks)
in the cache directory, run

~~~sh
python3 -B full5.py /tmp/fold.jsonl --cache /tmp | cmp - full5.json
~~~

The fifteen new columns per prime can also be checkpointed with
the option --prime followed by one of the six primes.
