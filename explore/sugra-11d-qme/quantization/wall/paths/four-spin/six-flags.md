# A common isotropic flag for the two remaining terms

There are two contributions to bound at $h$ positive vector
arguments and determinant nine.

* In [the original three-space](six-projective.md#the-four-rows)
  take the excessive generators with first row $f=19+t$ at
  effective degree $16-h$, including their cone shift.
* In [the one-tail extension](six-tail.md#the-simultaneous-calculation)
  take $w_3<0$ after $w_1\le18$ at degree $15-h$.

The same flag computation works for both. In the formulas below
$\epsilon=0,1$ distinguishes them, respectively. Write $Q$ for
the actual number of skew arguments before subtracting any
resolution or chain degree.

## The lower terms and the flag

Use the [parabolic weights](six-tail.md#the-simultaneous-calculation)
on the second contribution. Since $w_1\le18$, the first moved
position is at least two. Two remaining rows before the second
moved position are impossible since the second would be increased
by at least two. The moved positions must be $2,3,4+t$.
For $t>0$ the second remaining row is increased by one,
so $\lambda_4=0$. For $t=0$ the negative third weight gives
the same equality. The remaining hook and the original diagram
are therefore
$$
       \nu=(22+t,1^t),\quad\lambda=(19+t,a,b),
            \quad w=(a-1,b-1,-1-t).
$$
The replacement cohomology occurs in degree $t$ after its shift.
The lowering homology again keeps just its highest summand.
Filter by the third weight. On fixing this weight only the
displayed $t$ can occur. The cap has no preserving contribution
there, as it would have to decrease the first row with both the
middle weight and $t$ fixed.

More explicitly one can take the replacement cochains first
by the filtration counting fresh pairs and cap applications,
at fixed third weight. The surviving terms are concentrated
in the indicated first row and replacement degree. Hence only
the ordinary induced multiplication is needed. The two smaller
rows of $\lambda$ carry the two remaining labels. To see the
multiplication, in the ordinary parabolic calculation the
harmonic representative has the first three cochain labels with
the dual middle determinant, and the next $t$ cochain labels
with the dual third middle coordinate. These are exactly the
inversions of $2,3,4+t$. In the extremal tensor all other boxes
of the first row are in the single head and the two lower rows
are in the first two middle coordinates. Adjoining two of these
coordinates does not change the cochain wedge. Projection onto
the same counts therefore gives ordinary two-label multiplication.
This extremal comparison holds before the signed specialization,
including all possible Pieri components. Equivalently this is
the highest quotient for the first endpoint row and the last
middle weight. Thus at fixed $t$ the action is projected onto
the two-dimensional quotient of the creation space by its
last line.

On the first contribution fix $f$ by the first-row filtration.
Write the other rows as $a,b$. Let $L\subset Z$ be a line and
let $R=Z/L$. The flag space over the original $\mathbb P^3$ is
$\pi:\mathbb P(Z)\to\mathbb P^3$. Relative Serre duality on
the two-dimensional projective fibers gives $S_{(f,a,b)}Z$
as the degree-two direct image of
$$
               S_{(a,b)}R\otimes L^f\otimes\omega_\pi ,
               \qquad \omega_\pi=L^3(\det Z)^{-1}
$$
when $f\ge a$. There is no other direct image in this range.
This is the highest first-row multiplication: on dual sections
the map takes the corresponding two positions from the
two-row tensor annihilating $L$. Equivalently, fixing a first
label at maximal count $f$ in an endpoint Schur tensor leaves
exactly the two-row tensor, and adjoining positions in the
complement preserves this count. On the flag this is induced
by the projection $Z\to R$. The coefficient including the
original twist becomes
$$
                   S_{(a,b)}R\otimes(\det Z)^{-11} L^{22+t}.       \tag{1}
$$

The same flag is the space of isotropic two-planes $R^*$ in
the six axes. Each such plane extends to exactly one maximal
isotropic plane in each component, as its orthogonal quotient
is two-dimensional. On the reflected component the creation
space $Z'$ has last line $L^{-1}$ and the same quotient $R$.
Thus $\det Z'=(\det Z)L^{-2}$. For the second contribution
the ordinary degree-zero direct image from this description
of the flag uses the bundle
$$
             S_{(a,b)}R\otimes(\det Z')^{-11}(L^{-1})^{-t}.
$$
It gives the stated weight $(a-1,b-1,-1-t)$ with the
three-space twist. The last expression equals (1).
The two projections to $R$ are restriction of the axes to
the same isotropic two-plane. Accordingly the five fresh
momentum differences give exactly the same singleton map.
This argument uses the full flag, without a choice of
splitting of the quotient $R$.

## The first endpoint row

Resolve the highest quotient at $f$ by chains for replacement
of its first label by either of the other labels. Write
$k=0,1,2$ for the chain degree, so the physical first count
is $f+k$. The sum of the two remaining shape entries includes
these $k$ chain labels. The creation restricted to the other
two labels commutes with these replacements.

At flag section degree $c$ the total position is
$$
                    Q-6+c-k=16-h-\epsilon.                      \tag{2}
$$
For the first contribution the original section degree is $c-2$,
with the three-space shift and the cone shift. For the second
the cochain degree $t$ cancels the tail shift in
[the count equation](six-tail.md#the-simultaneous-calculation).
These yield (2) with the same sign.

The extensions just made introduce no endpoint error.
At the tested position and the following position
$Q\le23-h-\epsilon+k$. The sum of the first two physical
counts is at most $15+Q$, since at most fifteen singletons
can use only those labels. In positive first-head homology
the ordinary parabolic formula would require the original
second row to be at least $f+k$, and so both first rows
would sum to at least $2f+2k>38+k$. Thus the chain resolution
can be used, with no positive homology in the required range.
If $a\ge f+2$ even the unprojected chain terms would have
first two counts at least $f+k+a-1>38+k$, since only one
chain position can count towards $a$. At $a=f+1$ the
relative two-dimensional projective calculation is singular.
This justifies extending the first contribution to all
two-row types. For the second, in (2) and the next degree
one has $15+Q\le37+k$, excluding even $a=20$.
Hence $a\le19$ as required by $w_1\le18$.
These tests are on the first-jet path page, after gauge
splitting. They apply to the full spaces at the indicated
weights. Alternatively the extra quotient in a chain
resolution is tested in the next degree by the long exact
sequence.

## Rank of the fresh map

Take the first-head chain count as a filtration and separate
the pure singleton columns of the two remaining labels.
Filter also by the other columns, which are unchanged by
the resulting pure map. Take the dual complex on the
five-dimensional flag with the canonical twist, using
Serre duality on each term. The differential on the three
pure singleton columns is the Koszul deletion by five
momentum variables and the squares of the projected axes.
The sum of the six squares is zero and the remaining rank
is at least two. If the rank is three, the corresponding
momentum combinations are independent, and the cohomology
has no pure singleton and at most two momentum strips.

Rank two occurs only on a set of dimension at most two.
Indeed the squares of three distinct nonzero projective
directions in a plane are independent. Thus in rank two
the isotropic two-plane has a basis supported on disjoint
coordinate sets $I,J$. For fixed supports the projective
isotropic quadrics have dimensions $|I|-2,|J|-2$.
Their sum is at most two. In a neighborhood of this set
two independent columns and their momenta still contract,
leaving at most three momentum strips and one exterior
column. On a spatial type supported there, the dual sheaf
degree $c'=5-c$ is at most two. This includes the possible
extra support at pure singleton count zero.

For the count-zero cohomology sheaf the degree is at most
three even on the full flag. Here are details of this
bound. At fixed spectator data put the terms of the dual
Koszul complex in degrees $-n$, with $n$ the pure singleton
count. To bound the degrees four or five of its
degree-zero homology sheaf, only the original bundles at
$n=0,1$ can contribute to total degrees above three.
At count zero the corresponding $Q$ in (2) is at most
$22-h-\epsilon+k$, and adding one singleton increases
this by one. Thus on these two bundles the relative
degree-two calculation above is exact, including its
possible singular term. The dual bundles have direct
image only in degree zero along the original flag
projection, by relative Serre duality. Their cohomology
above degree three vanishes. The other homology sheaves
of this complex are supported in dimension at most two.
Consequently no higher arrow can cancel a degree-four
or degree-five class of the count-zero sheaf: its outgoing
targets have still larger sheaf degree in negative complex
positions, and no positive complex position exists. This
proves the bound by the two hypercohomology calculations.

Substitution into (2) now gives the following upper list.
A type needing a third strip, or any pure column, belongs
to the second row.
$$
\begin{array}{c|c|c}
 \text{strips }u & Q-k\text{ at most}&\text{pure columns at most}\\\hline
 2&20-h-\epsilon&0\\
 3&19-h-\epsilon&1
\end{array}
$$

## Spatial bounds and the currents

Take $s$ closed two-forms and $b$ closed four-forms, with
$q_c=2s+4b$. Let $x\le5$ count the first–first singletons,
$n$ the pure singleton multiplicity and $M$ all paths of
length at least two. Every longer path uses at most its
length minus one first labels. Hence
$$
           19+t+k\le Q-q_c+x-n-M,\qquad
           n+M\le Q-k-14-q_c .
$$
Put $B=Q-k-14-q_c$ using the upper bound in the table.
The columns before the $u+s+b$ horizontal strips have
width at most $3+B+s+b$ and at most $Q-s-b$ boxes.
The three fixed columns are $11,12,13$. For $i=1,2$ their
first $i$ rows together with the other columns supply at
most $(3+B+b)i+s$ boxes. As in the
[single-tail calculation](six-tail.md#spatial-tests) use
horizontal interlacing with the passive minima, allowing
$k$ up to two in the total box count.

The [integer test](six-tail.py) leaves $b=0$ and the
following triples $(u,h,s)$:
$$
\begin{array}{c|l}
\epsilon & (u,h,s)\\\hline
0&(2,0,3),(2,2,2),(3,0,2),(3,1,2),(3,2,1),(3,3,1)\\
1&(3,0,2).
\end{array}
$$
All use the quadratic row for vector cohomology.
At $h=3$ a positive linear factor would require the
rectangle, excluded by the same width bound on the last
row. For one labelled two-form keep the quadratic
action and make the others passive. With $u+s-1=3$
there are three passive strips and the width before
them is at most $3+B+s-1$. The required second row
after the active label is therefore at least
$9-(3+B+s-1)\ge2+h$. With $u+s-1=4$ the first row
is at least $9-(3+B+s-1)\ge3+h$ and $h<2$.
These are precisely subsets of the
[one-label calculation](ten-extra.md#two-or-three-two-forms).
The highest row is at most nine and the outgoing degree
at most four. The two verified ranks there exhaust each
weight separately. This proves the two comparisons.
