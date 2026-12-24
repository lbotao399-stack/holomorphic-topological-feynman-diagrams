# The four-spinor comparison at determinant ten

Use four ordered Dirac factors at the flat point, with the
[shifted sections](source-poles.md#principal-parts) and their
evaluation on the actual coefficient. At $h$ vectors take spatial
degree $50+h$. Write $d_S$ for the abelian-spinor gauge and
transport differential, and $\mathbb D$ for the shifted one.

Let $C$ have degree twenty in the vector and skew arguments,
and $\mathcal A$ degree twenty-one in the shifted sections.
Through eight vectors suppose
$$
             d_S C+\operatorname{ev}\mathcal A=0,\qquad
             \mathbb D\mathcal A=0 .
$$
Then through seven there are $V,\mathcal U$ with
$$
    C=d_S V+\operatorname{ev}\mathcal U,\qquad
    \mathbb D\mathcal U=-\mathcal A .                         \tag{1}
$$
In the last vector count the residual at eight still obeys the
outgoing gauge equation obtained by taking the **full** boundary.
This result also holds in the physical signed projection. It
does not construct $\mathcal A$ for a given actual source.

## The one-axis test

Use the [filtered comparison](ten-cross.md) in effective gauge
degree $q=20-h$. All families after $C$ in the
[resolution list](tail.md#the-three-families) have initial offset
at least twenty-four. The [extra species](ten-extra.md) and
[family C](ten-double.md) have zero contribution with transport.
For families $A,B$ use the second binary line with its
[two endpoint comparisons](ten-edge.md). Write $s,r$ for
counts of closed two- and four-forms and $q_c=2s+4r$.
Only $q_c\le12-h$ needs testing because the smallest offset
of the two actual families is eight. This cutoff is on the
original middle cohomology to be bounded.

In the full calculation filter by odd cochain degree $j$, then
by $n-m$, where $2m$ is the radical degree and $n$ the number
of radical-radical singleton paths. The cap preserves $m,n$.
A head lowering creating such a singleton drops out. The
insertion raises both by one. Thus the three pure columns
separate as in the [balanced calculation](vector.md#separating-the-three-singleton-columns).
The other complex is independent of them at fixed $m-n$. Its
cohomology carries the ordinary radical-plane action on the
nonpure factors alone. Every irreducible of the prescribed
degree contains the balanced weight. No exchange projection
is needed in this calculation.

The pure complex is a tensor product over the line. In axis $i$
its differential is
$$
          F_i(z) X_i\cdot\partial_{p_i},
$$
where $F_i$ is the corresponding binary quadratic, $X_i$ the
exterior singleton column and $p_i$ the symmetric momentum.
The line degree at $m$ is $2m-18$. At positive combined degree
in $X_i,p_i$ contraction by the reverse Koszul map divided by
that degree splits the constant differential
$X_i\cdot\partial_{p_i}$ into two-term isomorphisms. Choose
the splitting equivariantly for spatial linear changes.
Each summand is now multiplication by $F_i$ between line
bundles of consecutive degrees differing by two. At every point
at most one $F_i$ vanishes. With two or more positive axes
the complex is locally contractible. With just one, only
the cokernel on its zero divisor survives. It has no higher
sheaf cohomology.

Take a surviving two-term summand from $m$ to $m+1$. For
the spatial type of this cokernel we can use the **source**
of the constant isomorphism. It has $0\le n\le4$ and positive
momentum order. Its total position is that of the source
with one added section degree, even when the source itself
has no first sheaf cohomology. With zero positive axes the
test instead has $n=0$ and no momentum, with section degree
one at $m\le8$ and zero at $m\ge9$. This accounts for both
directions of the crossing in the calculation by sections.

## Bounds before the current action

For the [balanced profiles](vector.md#the-remaining-labels)
write $\beta=8-m$ and use the following input degrees.
Here $q'$ is the parameter in
[the enumeration of the other labels](vector.py).

| Test | $q'$ | $\beta$ | Pure factors in the test |
|---|---:|---:|---|
| One positive axis | $20-h$ | unrestricted | one exterior column of length $n\le4$ and a nonempty horizontal strip |
| No active axis, section degree one | $20-h$ | $\ge0$ | none |
| No active axis, section degree zero | $21-h$ | $<0$ | none |

Indeed the count equation in the [full complex](ten-edge.md#the-full-complex)
gives $q'=q+1-c$ for section degree $c$. In the first row
using the adjacent source replaces $m+1$ by $m$ and $c=0$ by
$c=1$. The effective position is unchanged. The bounds on $j$
and the middle degree give $14-q'\le\beta\le q'+4$.
To check the negative doubleton edge explicitly, in the
[paired-length notation](tail.md#counts-and-ranks) both first
rows omitted require $H=10$. With $E$ including $q_c$ and
$k=k_2+k_3$, the counts give
$$
 18=n+y+q'-16+2\beta+k-2j-E+M-W
                  \ \le\ 10+q'-16+2\beta+2 .
$$
Here $y\le5$, $M\le E$ and $W\ge0$. Thus $\beta>0$ in this
case. In the [negative-difference bound](vector.md#the-remaining-labels)
only $E-q_c$ is available to the marks. For first paired length
$z_1$, as in the [two-current test](currents.md#two-two-forms),
$$
  -d_0\le z_1\le-\beta-k+(E-q_c)/2,\qquad
  d_0=q'-16+\beta+k-j-E .
$$
Thus $E+q_c\le2(q'-16-j)$, $j\le q'-16$ and $z_1\le5$. Otherwise $j\le q'-14+\beta$ by nonnegative
doubleton difference. The first selected position is zero
or one. The first spatial row is at most $10+h$, so first
paired length at most sixteen suffices in this calculation.

Use the [passive vector tests](ten-grade.md#transport-with-all-current-derivatives)
with the same width ten, including positive linear degrees.
Remove the current strips as in that calculation. For the
open paths with marked lengths $2$ through $5$ use one vertical
strip for each length with the given total. Add the two exterior
columns of lengths $y,n$ and the horizontal strip of the
commuting column of length $V$ in the balanced profiles.
The remaining active momentum strip, if present, requires the
open type $v$ and the type $w$ before that strip to satisfy
$$
      v_i\ge w_i\ge v_{i+1}\quad (1\le i\le4),\qquad
      v_5\ge w_5,\qquad v\ne w.
$$
The [code](ten-cone.py) first applies the necessary prefix-size
and width bounds of the [earlier transport test](transport.py)
and then these Pieri bounds. The [record](ten-cone.log) leaves
only $h\le3$ with multiple copies of $D$ and no four-form.
The two zero-axis rows are empty. There is no contribution at
positive linear degree, including the scalar restriction at three.

At $h=0$ with three or four copies, the $174,90$ possible open
types have sizes at most $33,24$ respectively. On the rank-four
open the [constant-form test](plane.md#one-kind-of-current)
would require sizes $50-6=44$ and $50-8=42$. Hence the invariants
vanish. For one through three vectors apply the first quadratic
action on one labelled two-form. For the target
$\tau=(10-v_5,\ldots,10-v_1)$, a weight $w$ after that label
must allow $s-1$ further strips and $s-1$ further boxes.
In particular $w\subseteq\tau$, $|\tau|-|w|\ge2(s-1)$ and
$$
 \sum_{\substack{1\le i\le6-s\\\mathrm{rows}}}
        \max(0,\tau_{i+s-1}-w_i)\le s-1 .
$$
Use this superset of weights for the
[one-current maps](../../../odd/sextic/#the-quadratic-action)
on the quadratic rows. The two modular tests give the same
ranks, with the multiplication tables reconstructed over the
rationals and all adjacent compositions checked.

| $h$ | $s$ | Open types | Weights | Incoming | Middle | Outgoing |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 34 | 12 | 0 | 12 | 12 |
| 1 | 3 | 54 | 10 | 0 | 10 | 10 |
| 1 | 4 | 32 | 66 | 6 | 78 | 72 |
| 2 | 2 | 121 | 50 | 0 | 70 | 70 |
| 2 | 3 | 64 | 42 | 0 | 58 | 58 |
| 3 | 3 | 24 | 101 | 6 | 257 | 251 |

## Lifting the comparison

Apply the [relative quotient](../spin-eleven/#strict-vector-arguments)
through strict excess four to the resolved cone. The lifted
translation differences commute with vector transport by the
[product rule](../spin-ten/comparison.md#a-lift-on-all-gauge-orders).
The generator filtration is preserved since a vector action
does not increase relative momentum order. At fixed generator
index take the cycle filtration **before** gauge and vector
cohomology. The two-input crossing adds two singletons, leaving
the old cycles untouched. Its constant map has no Gram factor.
Closing a path increases cycle count and hence drops out.
The actual open gauge cohomology at this stage is tensored
with the full current jets. All the foregoing resolution,
line and weight comparisons on the open part bound its spatial
representations, which are semisimple at fixed degree.

Filter by spatial degree off the currents. Only the linear
action on the open coefficient remains, whereas the currents
keep their full Lie derivatives. In this range strict bracket
cohomology at width ten through four fields is confined to
the quadratic row. The current tests above and in the
[endpoint corrections](ten-extra.md#two-or-three-two-forms)
therefore use only outgoing excess at most four. In degree
zero the quadratic equations imply all higher ones by
generation, so the constant-form test also works in this
quotient. Polarizing the two-forms and filtering by degree
on all labels except the tested one justifies the one-label
ranks. Undo polarization by averaging. All low relative
terms are now removed.

Lift this primitive invariantly and extend by zero on linear
arguments. Subtract its full differential. On the remaining
relative excesses and the positive linear summands take actual
gauge cohomology first. The passive bounds exclude these terms
through seven, since the only positions using current actions
had strict excess at most three and no linear factor. At the
first nonzero vector count the outgoing equation makes the
gauge class transport closed. Lift the transport primitive
by a gauge cocycle, then remove the gauge boundary at that count.
Repeat through seven. One can work on the resolved comparison
throughout, since resolution augmentation is a gauge
quasi-isomorphism at every vector count and commutes with the
vector action. Its kernel can be removed by the same ascending
procedure. Projecting to the signed physical coefficient gives
(1).

~~~sh
python3 -IB ten-cone.py 1009 | cmp - ten-cone.log
python3 -IB ten-cone.py 1013 | cmp - ten-cone.log
~~~
