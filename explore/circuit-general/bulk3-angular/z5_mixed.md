# A binary quadratic and an entirely real exceptional orbit

The original first currents on [73](current_73.json),
[75](current_75.json) and [96](current_96.json) use the
[asymmetric two-star calculation](z5_general.md) with the same
terminal and ordered channels. At each graph the 36 equations
have rank 33. The final dipole gives $F_{47}=3K/8$ on 73 and
$F_{46}-F_{47}=3K/8$ on 75 and 96, in the notation of
[the transfer](z5_first.md). This leaves 14 integrations per
graph. The 42 original reductions retain the share and triangle
terms, pass all strict cuts and have zero diagonal remainders.
There are 31, 32, 26 positive entries, respectively, all other
signs strictly negative.

Keep the balanced charge $(a,b,c,-a-b-c)$ on the four sites.
As before, we count formal coefficient ranks with no assumption
on transcendence. The [calculation](z5_mixed.py) and
[receipt](z5_mixed.json) start from the full tensors.

## A binary multiplication law at 73 and 75

At both graphs the bare vector uses only the first three channels.
All fifth coefficients are fixed multiples of the fourth. In order
73, 75, the ratios of the $\zeta(3)^2$ to the $\zeta(7)$ coefficient
are
$$
           -\frac{12832}{2114595},\qquad
           -\frac{36}{121765}.
$$
The fourth column is supported precisely on edges 10 through 15
and is a multiple of $a$ on each. The directional rank at either
graph is **four if $a\ne0$, three if $a=0$**, excluding zero.
Across both graphs together it is five if $a\ne0$, three otherwise.
Indeed the lower three channels will always be spanned, and the
two ratios above are different.

To prove the rank and see the structure, remove the bare line as
in [the degree-ten argument](z5_general.md#directional-rank-theorem).
Take the same primitive basis on edges $0,1,3,7,10$. The first four
rows have only the two low columns. Denote those columns by
$A(a,b,c)^{\mathsf T}$ and $B(a,b,c)^{\mathsf T}$, respectively,
where $A,B$ are constant four-by-three matrices. The certificate
solves the rational linear equations
$$
      LA=\begin{pmatrix}T\\0\end{pmatrix},
      \qquad LB=\begin{pmatrix}0\\T\end{pmatrix}
$$
for invertible $L,T$. Put $(q_0,q_1,q_2)^{\mathsf T}=
T(a,b,c)^{\mathsf T}$. Use the homogeneous binary quadratic
$q=q_0 u^2+q_1uv+q_2v^2$. The four transformed rows act on
a functional $(s,t)$ on the two low columns by giving the
coefficients of
$$
                             q(su+tv).
$$
This is injective for every nonzero $q$. The fifth row supplies
one further independent column exactly when $a\ne0$. This proves
all the ranks, since the bare value itself is available by
conservation. For every positive word length these are also lower
bounds at **each** slot of a prescribed list of nonzero directions.
Insert the constant one at the other slots by conservation. In
particular the joint five-channel bound is attained at every
length when some slot has $a\ne0$.

## Minimum fixed linear readings on either graph

Allow arbitrary constant linear combinations over the field of
directions, with the bare value supplied, as in the
[previous minimum problem](z5_general.md#minimum-fixed-linear-readings-with-the-bare-value-supplied).
The minimum is **four over the rationals, five over the reals,
four over the complex numbers**. The four complex combinations
cannot all have real coefficients. More generally, over a field
of characteristic zero the minimum is five precisely when

* every cubic has a root in the field,
* every sum of two squares in the field is a square,
* minus one is not a square.

At every other field of characteristic zero it is four. These
conditions concern rational directions over the field itself.

Here is a proof. For each graph write $f(q)$ for the first row
of $T^{-1}$ applied to the quadratic coefficients, up to nonzero
rescaling. Thus the plane $a=0$ is $f=0$. With $f_i$ the three
coefficients of this functional, put $d=f_0 f_2-f_1^2$. The
receipt makes the row primitive and verifies $d>0$ over the
rationals, so $f_0\ne0$.

Any successful measurements must include the high column.
By constant row operations retain a single row carrying that
column. Its restriction to the low columns may be modified by
adding any linear combination of the four multiplication rows.
All other readings are linear functionals on cubics.

**Three readings cannot suffice.** With two low readings form
the linear map $q\mapsto M(q)$ giving the two-by-two matrix
on $(s,t)$. Its kernel must be zero, since a nonzero $q$ in the
kernel leaves at most one row at a direction needing at least
two. Thus its image is a hyperplane of the space of two-by-two
matrices. On this hyperplane the singular matrices span the
whole hyperplane over the given field. Indeed row and column
operations put its defining equation into the form of a zero
entry or trace zero. In the first case use the remaining three
matrix units. In the second use the two off-diagonal units and
the rank-one matrix with rows $(1,1),(-1,-1)$. Thus some singular
matrix occurs off the plane $f=0$, where both low readings must
have rank two. This is impossible.

**Four readings.** We can suppose the three low readings independent,
since fewer fail by the preceding argument. Their common kernel is
a line of binary cubics, generated by $h$. Rank two on the low
columns fails exactly at the quadratic cofactors $q=h/\ell$
of linear factors $\ell$ over the field, up to scalars. The loss
is then exactly one. Four readings succeed for some choice of
the remaining high row if and only if every such cofactor lies in
$f=0$. Necessity follows off that plane. For sufficiency avoid
one affine hyperplane in the choice of the high row for each
cofactor. Its value on the missing functional can be varied since
$q\ell$ is nonzero. Only finitely many hyperplanes are forbidden.

An irreducible cubic therefore suffices. A square $\ell^2$ on
$f=0$ also suffices, by taking $h=\ell^3$. An irreducible
quadratic $q$ on the plane suffices by taking $h=q\ell$.
In all remaining cases every cubic has a linear factor and every
nonzero quadratic on the plane has two distinct linear factors
over the field. A successful $h$ would have to split completely,
and repeated factors would give a square cofactor. Three distinct
linear factors have three independent quadratic cofactors, by
evaluation at the three roots. They cannot all lie on the plane.

Finally, writing the plane equation as
$f_0 q_0+f_1 q_1+f_2 q_2=0$, its quadratic discriminant becomes
$$
          q_1^2-4q_0q_2=
           (q_1+2f_1 q_2/f_0)^2+d(2q_2/f_0)^2.
$$
Every nonzero form here splits distinctly exactly when every
nontrivial $x^2+d y^2$ is a nonzero square. Setting $x=0$
requires $d$ itself to be a square. Conversely if sums of two
squares are squares, then the positive rational $d$ is a square
by repeated addition of one and division. This proves the field
criterion.

## Two disjoint exceptional orbits

At 96 the same five primitive edges give the full five-channel
matrix with the bare line restored. The
[commuting matrix proof](z5_general.md#directional-rank-theorem)
applies verbatim, now with **ten real** exceptional directions.
They have rank four, all other directions rank five. The
irreducible degree-ten polynomial and the expression for the
third coordinate are in the receipt. The squarefree factor
degrees at $7,19,61$ are $(1,2,7),(1,9),(10)$, proving the
group is $S_{10}$. The same derivative-rank test gives minimum
five linear readings in addition to the bare vector over the
reals and the algebraic closure.

The two orbits on 96 and 127 are disjoint. An intersection would
make them equal by transitivity, whereas only six points on 127
are real. Thus for **every** nonempty prescribed list of nonzero
directions over any characteristic-zero field, at least one of
these two graphs alone attains the full five channels. Use a
nonexceptional graph for the first position and pad the rest
by constants. There are 840 common eight-edge supports fulfilling
the forest test of the [earlier calculation](z5_general.md#consequences-for-positive-word-lengths).
One is $(0,1,3,5,7,10,14,15)$.

## Exact replay

The [independent check](../../../notes/reviews/2026-12-13-z5-mixed.md)
also considers readings restricted to actual individual edges.

~~~sh
archive=$(mktemp -d)
for j in 73 75 96
do
  python3 -B z5_first.py "$j" --archive "$archive/$j" | cmp - "current_$j.json"
done
python3 -B z5_mixed.py | cmp - z5_mixed.json
~~~
