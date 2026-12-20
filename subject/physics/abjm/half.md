# A charged state at half-integral D2 slope

**[P+C]** In the signed index for $U(N+1)_1\times U(N)_1$,
$N\ge2$, take topological charges $(1,-1)$. With $A,B$ the two
flavour traces and $\chi_j$ the symmetric-power character as
in [the equal-rank calculation](positive.md), the **first**
nonzero term is

$$
 \boxed{x^{N+9/2}\chi_{N-1}(A)\chi_{N-2}(B).}
$$

It has multiplicity $N(N-1)$ at unit fugacities.
[The rank transformation](page.md) sends this sector to
$U(N)_3\times U(N)_{-1}$ at charges $(-1,-3)$.
Thus the result for that frame follows under the index duality.
[Direct integration](half.log) checks both quivers independently
for $N=2,3,4$. At $N=1$ in the latter quiver the only flux pair
has gap two. The first term is at $2+3(2+1/2)=19/2$.

In the $(3,-1)$ frame the world-volume degree in [AJTZ
(5.39)](massive.md) is $-1/2$. With [the wrapped charge shifts](page.md)
the two gravity invariants are $11/3$ and $12N+6$ by substitution
in the cubic. The smooth [period branch](periods.md) is available
for $N\ge2$. The signed term grows with $N$. At integral slope the
rectangular scalar has fixed degree at fixed rank difference.
An index term does not by itself identify a particular brane.

## 1. Restricting the fluxes

Use the [finite-rank expansion](magnetic.md) at fixed flux.
Write $i$ for the magnitude of negative flux at node one and
$j$ for positive flux at node two. The absolute sums are
$W_1=1+2i$, $W_2=1+2j$ and $c=1+i+j$.
Let $\delta_p=W_p-r_p$ for node $p$, so $\delta_p$ measures
the loss of nonzero colours at fixed absolute flux. Substituting
$d=-1$ into (1), (2) there shows that to contribute through
$N+9/2$ one needs the following inequalities.

| Zero-block differences used | Necessary condition |
|---|---|
| Both | $\epsilon_0+L+(i+j+\delta_1+\delta_2)/2\le5/2$ |
| First only | $\epsilon_0+L+\delta_1\le2+i-2j$, $i\ge1$ |
| Second only | $\epsilon_0+L+\delta_2\le3+j-2i$, $j\ge1$ |

The positive and negative sums of the cut counts $w$ are
$-s-1$ and $1-s$ with $s=i-j$. Each cut gives $w(w+1)$.
For $s\le-1$ use $w(w+1)\ge2w$ to get $\epsilon_0\ge-4s$.
Only the third row at $s=-1,i=0$ could remain, requiring
$L=0$, but the all-unit fluxes give $\epsilon_0=6$.
For $s=0$ the negative cuts give $\epsilon_0\ge2$.
For $s\ge1$ the first positive cut gives at least
$2(-w-1)$ since $w(w+1)-2(-w-1)=(w+1)(w+2)\ge0$.
Later positive cuts cost at least $2|w|$ from $L$.
Thus $\epsilon_0+L\ge 2s$. At $s\ge2$ only the second row
at $s=2,j=0$ could remain. It needs $\delta_1=0$, so all
fluxes are unit and $\epsilon_0=6$.

For $s=1$, $\epsilon_0+L\ge2$. If $L>0$, then $L\ge2$.
In the second row $\epsilon_0=0$ is necessary since it is even.
The first positive cut would give at least two if node one's
positive fluxes were all units. Hence $\delta_1\ge1$ and $j=0$.
Keeping all the remaining possibilities gives the table below.
Zero entries are suppressed in the flux columns. The last
column gives the amount by which the target exceeds the bound
(1) or (2).

| Differences | First fluxes | Second fluxes | Allowance |
|---|---|---|---:|
| Both | $1$ | $-1$ | $1/2$ |
| Both | $1,1,-1$ | $-1$ | $0$ |
| First | $1,1,-1$ | $-1$ | $1$ |
| First | $2,-1$ | $-1$ | $0$ |
| First | $1,1,1,-1,-1$ | $1,-1,-1$ | $0$ |
| Second | $1,1,-1$ | $1,-1,-1$ | $0$ |

Omit a row if its colours do not fit. At zero allowance
each differing node uses a single missing Schur column. Its
identical vector sources are exterior in the full pair of
colour spaces, hence symmetric on the charged side after the
zero-column alternation. Row two cannot supply the required
two-colour determinant from a symmetric square. In row five the
three positive colours require a determinant from four symmetric
sources and one dual matter index. Contracting the latter leaves
a symmetric cube. In row six the two negative colours would
similarly need a determinant from three symmetric sources and
one dual index. Both projections vanish.

## 2. Two equal and opposite contributions

In rows three and four the two negative colours, one at each
node, require one forward scalar between them. Its character is
$A$. After stable integration at node two the coefficient
$f_+f_-$ of a pair of zero endpoints at node one begins at
$x AB$. Write $V=\mathbf 2_A\otimes\mathbf 2_B$ for this
flavour space and $h_p(V)$ for the character of its $p$th
symmetric power. These pairs use one trace and one inverse
trace of the zero block.

Row four needs two sources on each side of its missing column
of height $N$. The two positive units are now on **one** colour
of flux two. There is no two-colour alternation there. The
remaining $N-2$ pairs carry symmetric flavour, and the single
column subtraction contributes

$$
 -A h_{N-2}(V).
$$

In row three the zero rank is $N-2$. At the lower bound the
subtracted column has height $N-1$. Two ordinary positive
vector sources give a symmetric square on the positive colours
and the determinant projection vanishes. There is precisely
one extra exponent available. The terms that can change this
projection come from the following parts of the last square
in [§1](magnetic.md).

* Use the direct $-S_1 S_1^*$ between the two signs once.
  It replaces two zero-to-source factors and frees one extra
  pair of zero endpoints. The remaining source at each sign
  passes through the zero block. The two positive inputs now
  come from distinct factors. Their determinant has multiplicity
  one. The three minus signs from sources and the subtraction
  give $+A h_{N-2}(V)$.
* Replace one positive $-S_1 Z_1^*$ by
  $+f_+f_- S_1 Z_1^*$. The two positive inputs are again
  distinct, and the contribution is $+A\,\mathrm{ch}(V)h_{N-3}(V)$.
* Add one zero pair, so each side has degree $N$. Besides
  the column the Haar difference subtracts the hook
  $(2,1^{N-2})$. The column still gives zero. The two positive
  vectors need a symmetric pair of zero slots to provide the
  determinant on their charged side. The two negative vectors
  need an alternating pair. The hook yields
  $-A\,\mathrm{ch}(V)h_{N-3}(V)$.

For the last entry let $p=N-2\ge1$. The hook is the sign
representation times the standard representation of the
permutation group on $N$ slots. The latter consists of vectors
of coordinate sum zero. On splitting off two slots it decomposes
into the standard representation on two slots, the standard
one on $p$ slots and a trivial line. Thus fixing a symmetric
pair leaves the sign on $p$ slots. Fixing an alternating pair
leaves the sign times the permutation representation on $p$
slots. The two signs cancel. The permutation representation
marks one slot, giving $V\otimes\operatorname{Sym}^{p-1}V$.
For $N=2$ the latter two entries are absent. The hook
at size two is symmetric and cannot supply the negative pair.

For exhaustiveness, with source units of cost at least one
and zero endpoints charged at $1/2$ each, equality requires
four source units all joined to zero. A direct source pair
uses one extra exponent at fixed zero degree. An additional
pair of sources also costs at least one extra. If all positive
sources still use the ordinary exterior factors against a
column, any extra inverse source gives a symmetric cube times
one dual index, with zero determinant projection. Same-sign
charged adjoints at flux magnitude one start at gap cost two
after the stable subtraction. Corrections on negative colours
or to the zero-to-zero letters alone leave the positive
symmetric square unchanged. This exhausts the single unit of
allowance. Row three consequently cancels row four at every
flavour weight.

## 3. The surviving character

Row one requires degrees at least $N+1,N$ in the two zero
integrals. The half-unit allowance above (1) can raise one
degree by one, or change one vector transfer to matter.

With two vector transfers, the zero degrees must coincide,
so they are $N+1,N+1$. The scalar multiplicities are $N+1$
forward and $N$ reversed. Node one subtracts a column and
node two subtracts a column and a hook. The column-column
term is $\chi_{N+1}(A)\chi_N(B)$. The hook on all $N+1$
forward slots, times the first-node sign, selects the
two-row flavour shape $(N,1)$, with character $\chi_{N-1}(A)$
since the doublet has trivial determinant. On the reversed
side the vector occupies one slot. Restricting the hook to
the other $N$ slots gives the column and hook of size $N$.

At the minimum degrees $N+1,N$ both charged transfers have to
use the first zero block. One is a vector, the other a forward
scalar ending on the negative colour. There are $N$ zero
scalars each way. The vector sign is negative. A direct
charged scalar across the two signs would exceed the allowance.
Adding all terms yields

$$
\begin{aligned}
 &\chi_{N+1}(A)\chi_N(B)
 +\chi_{N-1}(A)\big(\chi_N(B)+\chi_{N-2}(B)\big)
 -A\chi_N(A)\chi_N(B)\\
 &\qquad=\chi_{N-1}(A)\chi_{N-2}(B).
\end{aligned}
$$

Run `python subject/physics/abjm/half.py`.
[The script](half.py) enumerates both flux chambers, including
the three individual nonzero terms in the positive-level frame.
For $N=4$ at $A=3,B=4$ the signed coefficients at $17/2$ are
$315,363,-363$. The absolute-square flux cutoff follows by
dotting the Gauss law with the fluxes as in [the small-rank
calculation](positive.md).
