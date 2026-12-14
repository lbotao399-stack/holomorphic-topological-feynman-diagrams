# Simultaneous complementation and the seven rational families

Use the [completed integer labels](README.md#coefficient-theorem)
on the ten edges of the five vertices, all in $[0,n]$, with
$q=n+2$. In the chart omitting vertex $v$ set the six original
Schwinger powers to one plus the **opposite** labels on the other
four vertices. Define the normalized value
$$
           I_q(a)\prod_{j\ne v} m_{vj}! .                       \tag{1}
$$
This is independent of $v$. It is unchanged by all permutations
of the five vertices, the five
[inversions](../../../notes/reviews/2026-12-13-tetrahedral-residue.md#six-letters-from-inversion)
and the simultaneous replacement
$$
                          m_{ij}\longmapsto n-m_{ij}.            \tag{2}
$$
Consequently the coefficient of $x^m$ in $(\det X/2)^n$ multiplied
by $\prod_{i<j}m_{ij}!$ also has all three symmetries. The factorials
are necessary. At $n=3$ the lexicographic list
$(1,1,1,3,1,2,2,3,1,0)$ and its complement have coefficients
12 and 9 respectively. Both weighted coefficients are 1728.

## Proof at the level of the integral

Write $b_{ij}=m_{ij}+1$, so each vertex has total $2q$ and
$0<b_{ij}<q$. In the chart omitting $v$, place two of the other
points at zero and a unit vector. Integrate the other two in
dimension $2q$ with measure $d^{2q}x/\pi^q$ per point, using
squared separations to powers $-b_{ij}$ for the finite edges.
Denote the value by $K$. By the cut and opposite-edge convention
of the [determinant proof](README.md#dropping-to-dimension-four),
(1) equals
$$
                     K\,\frac{\prod_{i<j}\Gamma(b_{ij})}{\Gamma(q)}.
$$
The finite chart is independent of the two fixed points by the
projective cut formula applied with each choice of cut. To
exchange the omitted point with the point at zero, invert the two
integrated positions in the unit sphere about zero. The squared
separation of two positions is divided by the product of their
squared radii, and the volume measure at $x$ gains the factor
$(x^2)^{-2q}$. Thus the edges to zero acquire the former exponents
to the omitted point by the vertex sums. This proves the full
permutation symmetry of (1). The inversion fixing the four labels
at the omitted point, and taking every other label to $n$ minus
its opposite, preserves (1) by direct inversion of projective
Schwinger variables.

For the last symmetry take an **integrated** vertex $i$ and
let $a_1,a_2,a_3,a_4$ now denote the four incident position powers,
the fourth towards infinity. Apply the
[four-point substitution](../../iib-bcov/README.md#exact-prism-periods-under-conformal-transformations)
in a chart with just three finite neighbors. Here are the details
at infinity. Write $S=a_1+a_2+a_3$, let $d_j$ be the squared
distance between the two finite neighbors other than $j$, and use
$$
      F(x)=d_1x_2x_3+d_2x_1x_3+d_3x_1x_2,\qquad H(x)=\sum_j x_j .
$$
Schwinger parametrization, Gaussian integration and integration of
the common scale give the projective integrand
$$
 \frac{\Gamma(S-q)}{\prod_{j=1}^3\Gamma(a_j)}
 \prod_{j=1}^3 x_j^{a_j}\ F(x)^{q-S}H(x)^{S-2q}
$$
with the two logarithmic ratio measures. The powers are strictly
integrable since $S=2q-a_4>q$ and each incident power is below $q$.

Substitute $x_j=d_j/y_j$. The absolute logarithmic Jacobian is one,
$F(x)=H(y)\prod_j(d_j/y_j)$ and $H(x)=F(y)/\prod_j y_j$.
The transformed incident weights are $q-a_j$ including $j=4$.
The additional separation factors are
$\prod_{j=1}^3 d_j^{q-a_k-a_l}$ with $k,l$ the two other finite
neighbors for each $j$. Thus a nonincident edge $kl$ receives
$b_{kl}+a_k+a_l-q$, equal by the row sums to the power on its
opposite edge among the four neighbors. The same equality fixes
the new edges to infinity.

The old $K$ is the new one times
$\prod_{j=1}^4\Gamma(q-a_j)/\Gamma(a_j)$ by the displayed
normalization. This is exactly the ratio of the new to the old
product of all ten gamma factors, so (1) is unchanged. The
substitution complements the incident labels and exchanges
opposite labels on the other edges. Composition with the inversion
fixing $i$ gives (2). The coefficient assertion follows from
the [coefficient theorem](README.md#coefficient-theorem).

## Classification through power 40

Combine the permutations and inversions first. These generate
the action on six letters described in the
[independent calculation](../../../notes/reviews/2026-12-13-tetrahedral-residue.md).
The complement commutes with them. The [replay](complement.py)
takes the 58 exceptional five-vertex orbits in the
[census](tetrahedron.json) and checks equality of (1) over all
five chart choices and every member of each enlarged family.
The [seven classes](complement.json) have pairwise distinct
normalized values. At $q=34,36,40$ complementation joins two
previously distinct six-letter orbits at each power.

| $q$ | Five-vertex orbits in the class | Labelled inputs | Value of (1) |
|---:|---:|---:|---:|
|19|6|720|$472780800/221$|
|21|6|720|$404526779596800/54587$|
|21|6|720|$42313782067200/600457$|
|26|4|360|$323547453066313728000/81719$|
|34|12|1440|$263021618678721197365002240000000/20677$|
|36|12|1440|$4671529738001384857149250732032000000000/8084707$|
|40|12|1440|$580129912396471148894521793036943360000000000/247110827$|

This is a classification of the admissible cancellations in the
stated finite range. The forced rational cases of (5) in the
[counting argument](README.md#exact-counts-at-arbitrary-denominator-power)
are separate.

~~~sh
python3 -B complement.py | cmp - complement.json
~~~
