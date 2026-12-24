# Three middle labels on a single tail

Here $q=16-h$ for $h$ positive vector arguments at determinant nine.
Use the [three-space comparison](six-projective.md). The remaining
one-tail calculation has generator shapes
$$
         (19+t,1+w_1,1+w_2,1+w_3,1^t),
           \qquad 0\le w_3\le w_2\le w_1\le18 .
$$
The three middle labels span a plane $R$ of dimension three.
Use the projective bundle on the reflected component, with
$S_w Z\otimes(\det Z)^{-10}$ on a middle type $w$,
and singleton creation on these labels. The cap joins the
first label and the tail. We prove the required spatial
vanishing on this complex. The identification of its maps
is in the [comparison proof](six-cone.md).

## The simultaneous calculation

Use one even head $1$, three even middle labels $2,3,4$ and an
odd tail $\tau$ in transposed notation. Apply the
[simultaneous cochains](ten-double.md#resolving-both-radical-labels)
of the abelian replacements into $R$ from the head and tail.
Write $K$ for replacements from the head and $P$ for those
from the tail. Twist by $\det K\otimes\det P^*$ and subtract
three from the cochain degree. At the even chain counts
$k_i=0,1$ for $i=2,3,4$, set $k=k_2+k_3+k_4$. At the odd
cochain counts $j_i\ge0$ set $j=j_2+j_3+j_4$. The factors
are $\Lambda^k K$ and $\operatorname{Sym}^j P^*$, besides
the remaining character $\det P^*$. Resolve $1\to\tau$ by
chains of degree $r$. Its action on the replacement cochains
raises $j$ and preserves total character. Use diagonal
character sixteen after identifying the tail with the dual
of the head. The twist has character minus six.

For middle degree $2m=|w|$ and section degree $c$, write
$e$ for excess letters beyond one per open path and $q_c$
for the current degree. With $Q$ the actual number of skew
letters the count equations are
$$
\begin{aligned}
  \#1&=19+t+k+r,& \#\tau&=t-j-r,& \#R&=2m+3+j-k,\\
  Q&=11+t+m+e+q_c,&
  q&=5+m+e+q_c+j-k-r+c .
\end{aligned}                                                     \tag{1}
$$
All cochains are taken at the displayed weights. The full
calculation allows arbitrary integral highest weights $w$ in
decreasing order of even total size.

To check the intended projection, use the ordinary parabolic
cohomology formula before specializing the remaining labels to
the head and tail. It moves positions $i+d_i$, $i=1,2,3$ (middle
positions), to the front for $0\le d_1\le d_2\le d_3$.
On an endpoint diagram $\lambda$ the middle weights are
$w_i=\lambda_{i+d_i}-d_i$. The other rows are increased by
the number of moved positions to their right. Call the resulting
other type $\nu$. Its cohomological degree before shifting is
$d_1+d_2+d_3$. This formula passes to the signed labels by
multilinear specialization.

The one-head, one-tail hook condition and diagonal character
give $\nu_2\le1$, $\nu_1\ge22$. At $w_1\le18$ the first
position cannot move, since otherwise $\nu_1\le w_1+2$.
At $w_3\ge0$ two positions cannot be left before the last
moved one, since the second remaining row would then exceed
one. Thus $d_1=d_2=d_3=1$. The remaining hook has zero
positive lowering homology: the opposite odd replacement has
anticommutator $|\nu|>0$ with this lowering. Its highest
component gives $\nu=(22+t,1^t)$, exactly the stated family.
The harmonic representative has the three cochain labels
of the first head wedged against the middle determinant.
The maximal counts of this head and then of the first four
labels identify the fresh operation with appending a middle
pair, just as for [two middle labels](ten-edge.md#the-full-complex).
The cap is the mixed highest projection, by the same check on
two old positions. Equivalently its adjoint adds the alternating
head–tail tensor on the highest component.

The cap preserves $w$ and singleton multiplication can only
increase each entry. It suffices to prove vanishing on the
full complex in degree $q$, the subcomplex $w_1\ge19$ at
$q+1$, and the quotient $w_3<0$ after $w_1\le18$ at $q-1$.
The last assertion is the [flag calculation](six-flags.md).
These comparisons use the long exact sequence at each fixed
spatial type. At bounded spatial degree the weight calculations
are finite. In fact $Q$ is bounded by the spatial weight and
$19+t+k+r\le2Q$ bounds the head count, so also $t,j,r$ and $m$.

## The unrestricted calculation

Filter first by $j$ and then by $n-m$, for $n$ the number of
middle–middle singleton columns counted with multiplicity.
A lowering that creates such a singleton drops out. The cap
does not use them. Separate the pure columns and their
momenta as in the [binary calculation](ten-cone.md#the-one-axis-test).
The other calculation now carries the ordinary polynomial
action of the middle labels on $2m+3+j-2n$ positions, including
the $k$ chain labels. The odd cochain factors are passive.
Every polynomial irreducible of this total degree contains the
weight $(A,C,D)$ with $A\ge C\ge D$ differing by at most one.
This follows by dominance of its highest weight over the
balanced partition. Use those multiplicities before breaking
the middle symmetry. The spatial support on the pure factor
is bounded by the [five-momentum calculation](six-fresh.md).
The argument uses the bundles before taking their sections.
In particular no separation of the three-space cohomology of
a tensor product is needed.

For clarity, the remaining complex is one of multiplicity
spaces for middle representations, and all its maps are
equivariant. It has no dependence on the frame except for
transporting those representations. Its cohomology therefore
gives the corresponding bundles. The separated pure section
differential is the identity there times the creation map
on the six new columns. This explains why the balanced-weight
test is made only on the other factors.

Use the [seven-dimensional skew block](tail.md#the-seven-dimensional-skew-block)
on $1,2$. Filter by $k_3,k_4$ to omit those two lowerings.
The two exterior columns $13,14$ are passive as in the
[one-column calculation](vector.md#the-remaining-labels).
Write $y$ for their combined size and $V$ for the combined
size of the commuting columns $3,\tau$ and $4,\tau$.
Both latter columns are kept, including their individual
spatial symmetries. Let $M$ count the paths of length at
least two other than the ordinary $12$ doubletons,
$E_0$ their total excess plus $q_c$, $W$ their tail count
and $Z_0$ their combined count of labels $3,4$. Let $H$
count omissions from the two active columns $11,12$ and $d$
be the ordinary doubleton count minus $r$. From (1),
$$
\begin{aligned}
 N&=11-h-c,&d&=N-m-j+k-E_0,\\
 H&=n+y+d+M-W-1-m-j,&
 V&=C+D-k_3-k_4-Z_0-y,\\
 G&=A-k_2+H-5-d,&L&=2M-W-Z_0 .
\end{aligned}                                                     \tag{2}
$$
Here $G$ is the second weight in the skew block including the
marks and $L$ bounds the number of ordinary two-label slots
on those marks. In particular $y\le10$ and
$W+Z_0\ge2M-E_0+q_c$ since an additional doubleton must use
a tail or an extra label.

Negative $d$ would require $H=10$ by the
[paired lengths](tail.md#counts-and-ranks). Solving for $y$
in (2) and using $V\ge0$ gives
$$
  0\le A-k_2\le3-h-c-j-n-(E_0-M+W+Z_0).
$$
The parenthesis is at least both $M+q_c$ and $E_0-M$.
Hence $E_0+q_c\le2(3-h-c-j-n)$ and $A\le4$.
Since $2m+3+j-2n\le3A$, we have $m\le4+n$,
which gives $d\ge1+h+c+j+n$. Thus $d\ge0$ always.
Consequently $j\le2N+k+3$ from the bound on $m$ and
$2m+3+j-2n\ge k$.

## Spatial tests

Use the passive vector list of [the transport calculation](ten-grade.md#transport-with-all-current-derivatives)
at width nine. In particular at six and seven the same
exclusion ranges apply, and the positive linear factors
of degrees $3,5,7$ are included. The coordinatewise lower
bounds on the coefficient types $v$ are printed in the
[record](six-tail.log).

For the skew-block spatial and colour types $\alpha,\gamma$,
put $\Delta=2G-\gamma_1-\gamma_2-L$. Require
$$
 \gamma_2\le G\le\gamma_1+L,\qquad
 (-1)^{k_2}\Delta\le0,\qquad
 |\Delta|\ge\gamma_1-\gamma_2-L .
$$
These are the [ordinary two-label string conditions](vector.md#the-remaining-labels)
with the two entries here numbered from one. The first
paired length is at most sixteen, since the first selected
position is zero or one, and $\alpha_1\le9+h$.

For $s$ two-forms and $b$ four-forms let $q_c=2s+4b$.
Let $u$ be the number of momentum strips in the
[fresh test](six-fresh.md), and put $(p,n_0)=(3,0)$
for $u=0$, $(p,n_0)=(u+1,u+1)$ otherwise. Before the
$u+s+b$ strips, the first $i$ rows have at most
$$
  \sum_{\substack{1\le j'\le i\\\mathrm{rows}}}\alpha_{j'}
   +\min(n-n_0,pi)+\min(y,2i)+V
   +\min(Mi,M+E_0-q_c)+s+b\min(3,i)
$$
boxes. The $i$th row is at most
$\alpha_i+\min(n-n_0,p)+\min(y,2)+V+M+s+b$.
Both estimates allow the entire size $V$ of the two commuting
columns. Horizontal interlacing compares these bounds with
$v_{i+u+s+b}$ and the corresponding prefix of the last
$5-u-s-b$ rows.

The [enumeration](six-tail.cpp) has no positive momentum
position. With no momentum it retains only $13$ profiles
at zero vectors and $5$ at two vectors. All have
$c=n=0$ and $m\le5$. Here there is no pure factor at all,
so a global section would require $w_3\ge10$ by the
[projective weight calculation](six-projective.md#the-four-rows),
contradicting $|w|=2m\le10$. This proves the assertion on the
unrestricted complex.

## The upper endpoint

Test $w_1\ge19$ at $q+1$ before the balanced reduction.
At this stage take the actual highest component for the
middle labels. On its weight with largest count at label two
we have $\#2=w_1+1+j_2-k_2$. The sum of the first two
counts is at most $Q-q_c+15$: only singletons with both
labels among $1,2$ can exceed their length in these counts,
and there are fifteen. Substitute (1) to obtain
$$
          39+j_2-k_2\le38-h-c-j-q_c.
$$
In particular there is no term in the preceding total degree,
even on the spaces of cochains. At equality we must have
$w_1=19$, $h=c=j=q_c=0$ and $k_2=1$.
There are all fifteen singletons of $11,12,22$, and every
other word has exactly its length in labels $1,2$.
Thus only the ordinary doubletons and the singletons from
$1,2$ to $3,4,\tau$ are possible besides the fifteen.

Here one may take the replacement chains and cap before
the fresh differential. At section degree zero only the
kernel is needed, since the preceding total degree is
absent. In this kernel $d\ge0$. Indeed the cap and chains
respect the full middle action at this step, so a cocycle
in the highest component gives a cocycle on the indicated
weight. Choose a nonzero component with maximal
$k_3+k_4$ and keep those chains in its outgoing equation.
Keep also $k_2=1$, the column $22$ and all the mixed
columns to $3,4$, and project to one omission among $11,12$.
This leaves precisely the unmarked skew-block differential
on the ordinary doubletons, the two commuting columns to
$\tau$ and the $1\to\tau$ chain. A joining changing one
of the retained mixed columns gives a different mark.
The equation on these coefficients is therefore the
kernel at $H=0$ of the seven-dimensional block. No
incoming terms can have fewer omissions. Its paired-length
formula requires $d\ge0$.

Thus $m\le12+k\le15$ by (1) at this degree. A global
section of this kernel, which is again a middle
subrepresentation, requires $w_3\ge10$.
But then $2m\ge19+10+10$, a contradiction. This excludes
the upper correction.

Run the integer calculation with Python 3.11 or later and a
C++20 compiler.
~~~sh
python3 -IB six-tail.py | cmp - six-tail.log
~~~
