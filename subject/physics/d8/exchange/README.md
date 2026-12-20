# Three D8 disks on the closed cubic

**[P+C]** In the flat primary model of [the D8 question](../D8.md),
the graph with three ordinary closed propagators has zero
local limit. In the master equation one edge carries the
Batalin–Vilkovisky kernel. With the symmetric heat propagator,
the three possible markings together give the following
**order-$\hbar^2$** local contribution, in the convention of
[the nine-dimensional assembly](../../ninedim/NINEDIM.md)
where an integrated superfield cochain evaluates with $+v_4$,
$$
 \boxed{\displaystyle
 \frac1{1024\pi^8}
 \left(-\frac{\mathcal T_{134}}{144}
       +\frac{\mathcal T_{224}}{192}
       -\frac{\mathcal T_{233}}{48}\right).}
$$
Here $\mathcal T_{rst}$ alternates the two momentum determinants
$[0123][4567]$ times the traces of the first $r$, next $s$
and last $t$ input matrices in that order, without an alternating
factorial. The first term vanishes on traceless fields. The other
two supply the two coefficients of the
[missing triple-trace class](../../../../papers/unified/sections/s17n_nine.tex)
with opposite sign to the physical open contact.

The absolute coefficient assumes the [two-closed-field test and
homogeneous D8 gauge coupling](disk.md). For unspecified couplings
replace the common factor of the three terms by
$g d_0d_2d_3/4$, $g d_1^2d_3/4$, $g d_1d_2^2/4$, respectively.
Here $g/3!$ multiplies the closed cubic and $d_k$ multiplies the
cyclic Hamiltonian of the degree-$k$ primary disk. The
[finite-scale integral](normal.md) fixes the relative heat factor.

For a full unitary stack the rank jump supplies in addition
$N\mathcal T_{44}/(1152\cdot1024\pi^8)$ in symmetric heat.
The four tensors together cancel the open two-loop class.
Changing the two normal boundary values transfers a calculable
part of this cancellation into the open quintic.

The [mixed calculation](mixed.md) includes one and two external
primary closed fields and constructs the corrections before
restricting to commuting matrices. A scalar and a constant
bivector fix the full quintic, even at symmetric heat and rank
one, in this model. The [Poisson test](poisson.md) also gives an
obstruction to a purely open deformation on $U(N)$ for $N\ge3$.

## Order and slot count

Use the string grading of [Costello–Li](https://arxiv.org/abs/1905.09269)
in the discussion of higher loops. For a genus-zero surface
with $h$ boundary circles and $n$ interior insertions the exponent
of the string coupling in the exponential weight is $h+n-2$.
There are three once-punctured disks, one thrice-punctured sphere,
and three closed contractions. Their powers add to
$3\cdot0+1+3\cdot0=1$. The classical open interaction has exponent
$-1$, hence the relative order is two. Equivalently the glued
surface has three boundaries and no remaining closed punctures.
The marking does not change this count.

A disk of arity $r$ couples to a polyvector of degree $r-1$.
After the divergence on the edge, its field at the cubic has
degree $4-r$. Filling the four polyvector directions requires
$r+s+t=8$. Since each disk contributing this way has between
one and four legs, the partitions are precisely those in the box.

## Trace contractions

Use the [closed sources](disk.md#linear-disk) $\Phi_r$,
omitting the coupling factors. The top polyvector coefficient
of three sources, divided by the factorials of identical factors,
is as follows. The first row includes the background source
$\Phi_0=N\eta_1\eta_2\eta_3\eta_4$.

| Open arities | Degrees at the cubic | Symmetry divisor | Result after division |
|---|---|---:|---|
| $0,4,4$ | $4,0,0$ | $2$ | $N\mathcal T_{44}/1152$ |
| $1,3,4$ | $3,1,0$ | $1$ | $-\mathcal T_{134}/144$ |
| $2,2,4$ | $2,2,0$ | $2$ | $\mathcal T_{224}/192$ |
| $2,3,3$ | $2,1,1$ | $2$ | $-\mathcal T_{233}/48$ |

In the first row the two complete differentiations give
$1/(2(4!)^2)$. In the next two rows the complementary
derivative lists fill the first volume and the four-letter
trace fills the second. Moving the polyvectors of the first
source past the differentiated coefficients gives respectively
$-1/(1!3!4!)$ and $1/(2\cdot2!2!4!)$.

In the last row let $I$ be the first two derivative directions.
The first two indices of the middle trace are the complement $L$.
Its third index $j$ must belong to $I$, and the last trace
uses the complement of $j$. The three-letter trace is cyclic
with positive rotation sign. Antisymmetrizing two adjacent
slots in it therefore gives its fully antisymmetrized part.
For $I=(1,2)$, $L=(3,4)$, $j=1$, the lists of the three
polyvector complements are $(3,4),(2),(1)$. The orientation
signs from the three Hodge complements multiply to $-1$,
their concatenation has sign $-1$, and moving the middle
polyvector past the last three coefficients gives $-1$.
Relabelling the four directions preserves the relative sign
since there are two volumes. There are $2!2!3!$ assignments
of the three internally alternating lists in $\mathcal T_{233}$.
The factor is $-1/(2\cdot2!2!3!)$.
[Direct trace calculation](current.log) checks each assignment
type before any matrix trace identity or integration by parts.

The [symmetric heat integral](normal.md#ordinary-graph-and-graph-with-one-marked-edge)
multiplies the ordered cube by $(g/6)(3/12)=g/24$. Equivalently each row with all disks nonempty acquires
$g/4$ times the three disk coefficients. The rank row follows
from the two terms of the [background calculation](normal.md#rank-term).

## Cancellation on the wall

Keep the two homogeneous normal additions $\sigma_1/2$ and
$\sigma_2/2$ on the one- and two-field sources. Their conjugates
get the negatives. Write $n_{\rm L}$ for the incoming flux.
For the [displayed disk and background model](disk.md), the
marked and background contacts have common factor
$+1/(1024\pi^8)$ times the following combination. The last
column is the coefficient of the same tensor in the open
contact with its common factor $-1/(1024\pi^8)$ removed,
modulo classical boundaries. Here $\nu_*$ is the level in
the single-trace wall vertex.

| Tensor | Closed | Open |
|---|---|---|
| $\mathcal T_{44}/1152$ | $N(1-\sigma_1)^2-4n_{\rm L}\sigma_1$ | $N(1+\sigma_1^2)-4\nu_*\sigma_1$ |
| $-\mathcal T_{134}/144$ | $1-\sigma_1^2$ | $1-\sigma_1^2$ |
| $\mathcal T_{224}/192$ | $1+\sigma_2^2-2\sigma_1\sigma_2$ | $1+\sigma_2^2-2\sigma_1\sigma_2$ |
| $-\mathcal T_{233}/48$ | $1-\sigma_2^2$ | $1-\sigma_2^2$ |

The closed column comes from the [three normal endpoint
differences](normal.md#changing-the-boundary-values) and the
rank derivative. The open column is the sum of $o'$ and
$\mathscr Q^{\rm g}_{\mathscr P}/14400$ in the
[open normalization](../roots/README.md#the-equation-with-the-original-signs)
with [induced quintic](quintic.md)
$$
 \mathscr P(X)=2\nu_*\operatorname{tr}X^5
 -5\sigma_1\operatorname{tr}X\,\operatorname{tr}X^4
 +10\sigma_2\operatorname{tr}X^2\operatorname{tr}X^3.
$$
In particular its gradient in the defining trace metric divided
by five is
$$
 2\nu_*X^4
 -\sigma_1\big(4\operatorname{tr}X\,X^3+
       \operatorname{tr}X^4\,\mathbf1\big)
 +\sigma_2\big(6\operatorname{tr}X^2\,X^2+
       4\operatorname{tr}X^3\,X\big).
$$
Contract two copies in one trace against the two volumes
and divide by $1152$. This gives the tree before reduction.
The four bare theta graphs give $o'$. Both reductions can
be verified **as densities** by [seven primitives](wall.json)
in the [first- and second-jet notation](../roots/README.md#an-explicit-primitive-at-arbitrary-rank).
In order `theta, 55, 51, 52, 11, 12, 22` multiply the primitives by
$$
 1,\quad (2\nu_*)^2,\quad 2\nu_*\sigma_1,\quad
 2\nu_*\sigma_2,\quad \sigma_1^2,\quad
 \sigma_1\sigma_2,\quad \sigma_2^2 .
$$
The classical differential of their sum is the open expression
minus its table representative. Multiply the sum itself by
$1/(1024\pi^8)$ to obtain the seven-field correction for this
sector when the two columns coincide. The [replay](primitive_wall.py)
first reduces the dummy indices, then differentiates the concrete
words for every pair of volume permutations, retaining empty
traces. The seven expanded targets have
$1194,174,192,144,132,168,48$ nonzero trace words, respectively.
All seven differences vanish.

Thus with $\sigma_1\ne0$ and $N\ge2$ the rank row
[forces the mean level](quintic.md#the-level-condition).
For $\sigma_1=\sigma_2=1$, $n_{\rm L}=0$, the entire closed
column vanishes. The exchange and mean level give the
[Ramond–Ramond solution](../roots/phase.md). For symmetric heat
$\sigma_1=\sigma_2=0$ the closed column supplies the entire bare
class, and the surviving single-trace tree is exact.
The [even-dimensional identity](even.md) explains why this
transfer to a purely open two-trace coupling stops at $H=4$.

The graph calculation answers the amplitude and order question
in OP-046 for the stated primary couplings. The comparison
includes the bare open sum, the tree of the induced wall
quintic, the closed cubic and the indicated rank terms. It
does not construct the full coupled theory. The primary
identification of the rank jump, the mixed equation in other
sectors and a supersymmetric lift of the wall action are separate
physical inputs or questions. In particular this gives conditional
tests for OP-044 and OP-045.

## Replay

From this directory with Python 3.11 or newer and SymPy,

```sh
set -e
for name in signs current heat primitive_wall dimensions
do
  python3 -B "$name.py" | diff - "$name.log"
done
```

[Signs](signs.log), [disk tensors](current.log),
[heat and mixed coefficients](heat.log), [noncommuting
primitives](primitive_wall.log), [dimension tests](dimensions.log).
