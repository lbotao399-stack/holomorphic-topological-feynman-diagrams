# The homogeneous eleventh pair and a sourced extension

Use formal [two-spinor coefficients](../clifford.md) at total
degree twenty-six with $55+h$ derivatives on $h$ vectors.
Let $K_0,K_2$ be the pure even and two-spinor terms. Let $d$
be the pure differential, $d_S$ its extension with the spinors
abelian and $\beta$ bracket substitution. Assume
$$
 \begin{aligned}
   dK_0&=0 &&(h\le9),\\
   [\pi_j K_0]&=0 &&(j\ge9),\\
   d_S K_2+\beta K_0+S&=0 &&(h\le7).
 \end{aligned}                                                     \tag{1}
$$
The projection $\pi_j$ retains $j$ cyclic factors of Lie degree
two. The second condition concerns the metric classes of a
difference of lifts. The third equation is in the quotient
specified below. It allows $S=0$, or any combination of the
two [three-spectator sources](cycle-quotient.md)
$T_2^{[2]}H$ and $T^{[2]}U$. Then
$$
                \pi_{11} T^{[0]}(K_0,K_2)\in\operatorname{im}d
                          \qquad (h\le7).                         \tag{2}
$$
Here $T,T_2$ are the first and second wall derivatives and the
brackets count output spinors. In particular two lifts with
the same other sources and the specified pure classes give
the same projected contact modulo boundaries. Existence of a
lift with the [full source](second-source.md) is a separate
condition.

## The retained terms

Write $q$ for skew degree, $a$ for nonempty cycles, $m$ for open
paths, $l$ for relative spinor order, $R=2a+m$, $L=R+l$ and
$f=m-l$. Use negative formal transpose. Discard $L<17$,
any cyclic Lie degree at least four, and open Lie degrees at
least three at $L=17$. At $h\ge5$ also discard an intact symmetric
product of an odd number at least three of skew Lie words anywhere
in one path or cycle. These are differential subspaces killed by
$\pi_{11}B$ for $B=T^{[0]}(0,-)$ by the [cycle test](cycle-quotient.md#the-quotient).
In (1) discard also $f\ge7$. In this proof **keep** every value
of $h+q-R$ until taking a finite filtration.

We need only the following hypotheses on $S$ before the
$f$ cutoff.
$$
        R\le16,\qquad m\le6,\qquad
        (d_S S)_{m=7,\,l=0,\,R=17}=0 .                            \tag{3}
$$
The last test is taken after the preceding exclusions. To check
it for the two indicated sources use the [cut estimates](cycle-quotient.md#bounds-on-the-cuts),
whose matrix exclusions occur at $h\ge5$. In the two-line cases
there are at most two paths from the lines themselves and one
more per outside action. For the crossed cut the first wheel
has at most six paths and reconnecting two skew cuts adds no
exterior ends. On a whole $Q=[\Psi,\Psi]/2$, two spinor cuts
can leave the two index lines, one original matrix and at most
three ordinary skew actions. All other cases have at most six
paths by the same counts.

Only $m=6,R=16$ can reach the last test. It requires four
ordinary skew actions outside the two open index lines, with
one letter on each line. Exactly two cases attain this bound.

1. In the mixed block on $E_2=[Q,Q,F,F]_4$ beside a fourth
   trace, move all derivatives off the whole $E_2$ before
   varying $Q$. Here $F=\partial A$ is a skew first jet and
   the brackets denote the symmetric fourth trace. The four
   ordinary skew actions are first jets by the [momentum
   determinant](../oriented.md#the-simplex-identity). The two
   remaining $F$'s are first jets as well. The subsequent
   double skew cut on the other fourth trace differentiates
   neither set of letters. Six singleton first jets vanish by
   alternation in five directions.
2. In the mixed cut on the surviving $B_3=[Q,F,F,F]_4$ move
   all derivatives off that factor first. The mixed Hessian
   differentiates one skew slot once. Thus besides the
   determinant on the spinor and four skew sites there is
   only one linear momentum. Use the centered momentum
   $(r_2-r_1)/2$ for the spinors with momenta $r_1,r_2$,
   eliminating their sum by conservation. At least one
   relative power is needed since $m=6$ is even. At most
   two are possible, so only order one survives. At most
   one of the six first jets has an additional derivative.
   The only action raising $m$ and dropping order one inserts
   another singleton first jet, again giving zero.

The same argument counts derivatives on the whole spectator
factors. In case 2, if the relative power comes only from the
Hessian momentum, the determinant's spinor slot is replaced by
a total spectator momentum and supplies at most one extra
derivative. Centering diagonalizes transpose and preserves all
the filtrations used here. This proves (3).

## The pure term

As in the [pure reduction](ten-pure.md#the-coupled-cut),
remove the metric classes at nine or more cycles by the full
pair boundary. At ten or more cycles put the remaining pure
terms in closed current representatives, by gauge comparison
at each vector count. Use the spin metric completion on the
old two-forms $D$. It removes their bracket variation and retains
a fourth trace $C_4$. At $s$ metric and $r$ fourth traces
$$
                  h+2s+4r=26,\qquad r\ge1 .
$$
At zero vectors even allowing nine cycles, the [Darboux test](../spin-nine/contact.md#pure-currents)
requires row $6-r$ of $(s-i,s-i,i,i,0)$, $0\le2i\le s$, to
reach $11-r$. For $r=1,2,3,4$ its maxima $0,4,3,5$ are
strictly below $10,9,8,7$. At two vectors remove $(s,r)=(10,1)$
by the [integrated four-form calculation](../marked-scaling.md#integrated-assertion),
with translation weight $55+5h$ and base weight at least $110-10$.

The remaining terms at ten or more cycles are
$(h,s,r)=(2,8,2),(4,9,1)$. A tree keeps a fourth trace.
Two cuts on different traces reduce the count, and two on
the same trace with another fourth trace intact give zero.
At nine cycles without a metric term a tree keeps a higher
trace and the loop cannot reach eleven. Fewer cycles miss even
by a tree. The [bracket count](cycle-quotient.md#the-quotient)
removes the corresponding sources through nine cycles, including
any higher trace at exactly nine. With two fourth traces one
is left after varying the other. Thus only the pure double
cut at $(4,9,1)$ and the single bracket variation of this
fourth trace remain. Denote the latter by $P$. It has
$R=L=19$, $m=1$, $l=0$.

## Lifting the high Clifford error

Temporarily keep $f\ge7$ in the complex. Then
$$
                 E=d_S K_2+P+S
$$
is in this filtration, using $K_2$ after the preceding changes.
The derivative of $P$ has $m=1,l=0$ and preserves $R$. The only
possible high-$f$ output of $d_S S$ has $m=7,l=0$, hence
$R=17$ by the cutoff on $L$. It vanishes by (3). Thus $d_S E=0$,
since it is both in the high filtration and a sum of terms
below it. This argument can be made in centered symbols, where
$f$ gives a direct grading of the vector space. Moreover
$d_S S=0$ since $d_S P$ and $d_S S$ have disjoint $R$.

In degree twenty-seven this high filtration has zero cohomology
through seven vectors. To check this, take highest order $l$
first and then the lowest vector count. At fixed order the
positive gauge action is ordinary splitting, with the momentum
as spectator. The [path calculation](../README.md#the-open-paths)
uses $x,b,c$ singleton, triple and quintuple paths, with at
most five singletons, ten triples and one quintuple. Only
the metric currents remain on cycles. At $h\le4$ the necessary
conditions are
$$
  25-h=x+3b+5c+2s,\qquad m=x+b+c,\qquad
  f\ge7\ \text{odd},\qquad L=2s+m+l\ge17 .
$$
At $L=17$ the open Lie projection leaves only singletons,
so $m\le5$. The [list](eleven-spin.log) above this level is
$$
\begin{array}{c|rrrrrr|r}
 h&x&b&c&s&m&l&L\\\hline
 0&4&3&0&6&7&0&19\\
 0&5&1&1&6&7&0&19\\
 0&5&2&0&7&7&0&21\\
 0&5&4&0&4&9&2&19\\
 1&5&3&0&5&8&1&19\\
 2&5&2&0&6&7&0&19
\end{array}
$$
All have a two-form and at most $1+b+c+l\le7$ extra exterior
factors, counting each momentum index separately. Their point
transport groups vanish by the [rank-four contraction](../marked-scaling.md#point-assertion)
with base weight at least $110-70=40$. All outgoing equations
here have $h\le3$.

At $h\ge5$ do not assume the unrestricted path comparison after
discarding intact matrices. At fixed $a,m,l,h$ the splitting
complex still factors over paths and cycles before taking
permutation summands. Each additional discarded tensor lies in
a single factor. A path still has just the five first jets in
degree one and no cohomology in degree two. Indeed in lengths
one and two there is no intact block. A length-two skew path
is a Lie word after polarizing, and its splitting has Lie degree
one. The only length-three excluded block there has Lie degree
three. Thus the outgoing test on length two is unchanged, also
after the $L=17$ projection. Every cycle still costs at least
two letters. With $x\le5$ first jets the necessary inequalities
on this gauge page are
$$
       2(m-x)\le q-R=25-h-L+l\le m+1-h .
$$
They imply $m\le11-h\le6$, impossible. Taking transport and then
descending the finite order filtration proves the assertion.
Subtract a high-$f$ primitive of $E$ from $K_2$. Its projected
contact is zero by the scalar trace bound.

## A primitive of the low source

Now $S$ is closed without the $f$ cutoff. On a cochain of
degree $n=h+q+2$, take the smallest $n-2-R$, then largest $L$,
then largest $m+l$. These finite filtrations are respected by
$d_S$. Indeed only inserting a singleton or closing a path
can raise $R$ by one, both lowering $l$. The part preserving
all three filtration indices inserts a singleton first jet and
lowers $l$ by one. It is a common nonzero multiple of the
[exterior multiplication and momentum derivative](../spin-reduction.md#removing-the-spinor-derivatives).
This description holds before taking gauge cohomology.

The singleton first jets form a free exterior factor in formal
matchings. Exchanging two paths permutes pairs of exterior ends
evenly and their first jets are odd. None of the excluded
blocks contains a singleton path as a factor within the block,
so this description holds on the quotient. Replace one of
the $x$ first-jet singleton paths by the corresponding momentum,
summing over all its positions with the exterior signs, and
divide by $x+l$ times the common nonzero coefficient. The
anticommutator of the replacement before division and the
leading differential is the Euler operator times this coefficient.
This uses the ordinary evaluation of a momentum derivative on
the same direction. All terms in $S$ have $l\ge1$. Therefore
the leading cycle has the indicated primitive with $R$ lower
by one. The full differential of this primitive has $R\le16$.
It respects negative transpose since the leading replacement
changes $m-l$ by two, with lower transpose terms at lower $L$.

Subtract and iterate. This gives $S=d_S V$ with $R(V)\le15$,
hence $\pi_{11}BV=0$. Add $V$ to $K_2$ in (1).

## The remaining paths

At each fixed vector count the same leading contraction computes
the gauge part without the $f$ cutoff. The subspace $l=x=0$
is preserved by gauge splitting. Indeed a first-jet singleton
does not split, and splitting any other letter does not produce
a singleton path. The quotient by that subspace is acyclic by
the contraction just proved. On the subspace only ordinary
splitting remains.

At $h\le4$ use the open and cyclic comparisons with every
first-jet singleton removed. At $h\ge5$, $l=0$ and $L\ge17$
give $q-R\le2$ in degree twenty-six, and at most three in its
outgoing gauge test. In these lengths every intact higher matrix
on a path has at most one additional letter on the path. The
skew part with one more letter is a commutator and preserves
the higher Lie degree. On a cycle it has at most two additional
letters and gives a higher trace by the short trace test.
Thus at $L=17$ the matrix exclusion adds no further relations
in the needed three degrees. At $L>17$ the path length excess
is at most one even on the outgoing side. The ordinary comparison
therefore suffices in this range as well.

At $L=17$ there is no remaining gauge class, since only
singletons would survive on paths and $2a=17$ is impossible.
Above it the degree-twenty-six conditions
$$
          24-h=3b+5c+2s,\qquad 2s+b+c>17,\qquad
          b+c\ \text{odd}
$$
give
$$
              (h,b,c,s)=(1,1,0,10),(1,0,1,9),(3,1,0,9).
$$
The current and first-jet representatives intertwine point
transport. The first two coefficients are transport closed,
since the pure source at two was removed. The point contraction
eliminates both. At three the equation at four is the triple
equation in free coefficients. The outgoing gauge comparison
at four sees the full triple of $L=19$, since the intact
matrix exclusion starts at five. Once this equation holds,
subtract the representative at three and remove the remaining
gauge boundaries in ascending vector count. Each full pair
boundary changes the projected contact by a boundary by the
[first derivative identity](../spin-contact.md).

Write the pure term at four as $\int\alpha\wedge C_4$ and the
remaining triple as $-4\int\omega\wedge B_3$ in the
[bracket convention](nine-spin.md#the-last-symbol-and-the-two-cuts).
The point equation is $\nabla\omega=\partial\alpha$, where
$\nabla=d_X+\mathcal L_X$ is transport on the coefficient.
With the nine metric currents independent, the [oriented
identity](../oriented.md#the-primitive) pairs the two cuts
modulo a boundary to give just the variation of the total
initial wheel. This pairs the symmetric triple with one first
jet and thus retains a fourth trace. Its projection is zero.
Specializing the metric currents commutes with the differential.
This proves (2).

More generally if the remaining equation has the explicit
additional term $-4\int\omega^\#\wedge B_3$ on the left at
four in the same free coefficients, the point equation is
$\nabla\omega=\partial\alpha-\omega^\#$. The same proof gives
the residue $+\pi_{11}\mathcal W'_R(M_{\omega^\#})$ modulo
boundaries, in the oriented notation. No constraint on a
different, uncomputed four-to-two source is inferred.

Run `python3 -IB eleven-spin.py | cmp - eleven-spin.log` for
the support and contraction tests.
