# The second family at determinant twelve

Use the [simultaneous last-label resolution](../spin-eleven/second.md).
There are two head labels, two odd tails, a last even label $Z$,
and an exterior Clifford degree $2m$. The two- and four-form
current counts are $s,r$. Write $Q$ for the effective gauge degree
after subtracting $2s+4r$ and $N=12+h$ for the spatial exponent
at $h$ vectors. The first calculation has $Q=27-h-2s-4r$.
At fixed $m+l$ the upper extension is tested one degree higher
and the negative quotient one degree lower. The latter uses
[the negative-edge count](../spin-eleven/second.md#negative-edge)
with
$$
             e=28-h-\ell-2s-4r-d-z\ge y+d-15
$$
for $m=-d$, $z=0,1$, $y=\ell,\ell+1$. Thus $d\le4$.
Its open types enter [the same transport test](first.md) as the
other comparison edges.

Take the filtration by the odd last cochain degree $j$.
On the full extension first contract the relative momentum against
the exterior $Z,Z$ singletons. This leaves $l=0$, $m$ positive
odd and no such singleton. At the upper edge instead keep $m$
fixed and the relative strip. In both cases let $k=0,1,2$ count
the even last chains. At symmetric-lowering character $\ell\ge17$
the physical last count and omission budget are
$$
           2m+2+j-k,\qquad
           \beta=Q-19-2(\ell-17)-j .
$$
Thus $\ell\le21$, $j\le9$. The ten head-$Z$ singletons are
exterior. Each additional last label costs at least one, except
for the second end on each $Z,Z$ singleton. Consequently
$2m\le10+\beta$ in the first calculation and
$2m\le10+\beta+\min(5,\beta)$ in the second.
This gives $m=1,3,5,7,9$ after contraction and
$7\le m\le12$ above. At $m=7,8$ the upper strip has length zero
and one respectively, and from nine on it has the required exchange
parity.

## Keeping the creation of a mark

Use the [ordinary marked calculation](../spin-ten/second.md#the-marked-differential).
For a path of length $p$ with $a$ heads its cost is $p-a$,
apart from the fifteen head-head singletons, whose omissions
supply the exterior cochains. Call a mark ordinary here if its
cost is one and it contains no $Z$ end. Such a mark is a tail-tail
singleton, a mixed doubleton or a head-head triple.

First filter by the sum of marked costs **minus** the number of
ordinary marks, keeping the smallest filtration increase. Then
keep fixed the trace singleton degree, and next the number of
odd ends of the other marks plus $k$, before the arrows decreasing
this number. The differential on this page has two parts.

* The rectangular action on the unmarked variables and the
  ordinary marks uses one head-head singleton.
* The joining or lowering on two unmarked factors that creates
  one ordinary mark is also retained.

Indeed a joining of paths other than head-head singletons adds one
to the sum of their costs. Only creating an ordinary mark from the
unmarked factors can offset this increase. A lowering of a head to a
tail also adds one to cost, except for the special head-head
singleton rule. A replacement by $Z$ on those two kinds of unmarked
paths cannot create an ordinary mark. On a head-head singleton it
uses a last chain and creates a head-$Z$ singleton, decreasing
the last filtration count. The rectangular action on other marks
also decreases that count. The two orientations of joining a
trace singleton cancel. This checks the filtration with the
extra endpoint present.

Write $W=E\oplus H$ for five spatial and three traceless directions.
The unmarked polynomial variables are the blocks of $\Lambda^2W$.
The [creation calculation](../twelve/creation.md#the-component-of-the-differential)
identifies the new part with extraction of two factors, their
exterior product, and projection to the traceless mark. In
particular this includes the terms involving the symmetric-lowering
chain variables. The single-mark module $M$ is odd and fits into
$$
 0\longrightarrow M_0\longrightarrow M\longrightarrow
     \Lambda^2 E\longrightarrow0,\qquad
 0\longrightarrow\Lambda^4 E\longrightarrow\Lambda^4 W
           \longrightarrow M_0\longrightarrow0 .
$$
Filter by the number of mixed scalar factors $\Lambda^2E$.
Resolve the remaining exterior powers by the second sequence.
The resolution has factors $\operatorname{Sym}^z\Lambda^4 E$
in degree $-z$ and $\Lambda^u(\Lambda^4W)$.
This follows by the signed permutation projection on the tensor
power of the two-term resolution. Creation lifts by wedge
multiplication in the full exterior factor. With total signs it
anticommutes with the resolution since both insert exterior
generators, and with the rectangular differential by equivariance.
The projection to the original quotient is a quasi-isomorphism
by taking the resolution first at fixed mark number.

Instead keep resolution degree fixed first and take creation
homology before the rectangular differential. The resulting
$GL(W)$ modules are duals of Koszul homology for the four-index
Pfaffians, at exterior degree $u$. The entire Koszul complex at
fixed total polynomial degree is present. Creation changes the
unmarked symmetric degree by $-2$, the exterior degree by one
and the effective gauge degree by one. The last counts, passive
marks, omission degree, and $d+2u$ for unmarked symmetric degree
$d$ are fixed. The diagonal character and spatial projections
are exact and commute with this calculation.

## A bound on Pfaffian homology

Put $S=\operatorname{Sym}(\Lambda^2 W^*)$ and $I$ the ideal of the
four-index Pfaffians. Let $K$ be their Koszul complex.
Every partition of $H_u(K)$, expressed on $W^*$, has at most
$8u$ boxes below its first two rows.

Here are details of the bound. The coordinate ring $S/I$ has only
the paired two-row partitions $(b,b)$. In the Plücker relation on
$i<j<k<l$ the nested pair $(i,l),(j,k)$ has strictly largest sum
of squared interval lengths. Straightening removes this pair.
The remaining monomials have both index sequences nondecreasing
after sorting the pairs. Their diagonal leading terms on the
two-row minors of a generic matrix are distinct, proving the
quadratic initial ideal and the two-row character by the tableau
basis. For the monomial ideal the Taylor resolution has degrees
at most $2v$ in position $v$, by taking least common multiples of
$v$ quadrics. The same bound holds for
$\operatorname{Tor}_v^S(S/I,\mathbb C)$ by the weight filtration
on the variable Koszul complex. This amounts to at most $4v$
boxes.

Tensor a free resolution of $S/I$ with $K$. Taking that resolution
first leaves the zero-differential complex on the Pfaffian
exterior generators over $S/I$. Taking $K$ first gives
$$
            E^2_{v,w}=\operatorname{Tor}_v^S(S/I,H_w(K)).
$$
Every generator of $I$ acts null-homotopically by exterior
multiplication, so $E^2_{0,u}=H_u(K)$. Its limit is a subquotient
of $(S/I)\otimes\Lambda^u(\Lambda^4 W^*)$, with at most $4u$
boxes below the first two rows. The incoming differential of
length $v\ge2$ has source a subquotient of
$\operatorname{Tor}_v^S(S/I,\mathbb C)\otimes H_{u-v+1}(K)$
by the minimal resolution. Tensoring with a partition of size
$4v$ adds at most $4v$ boxes below any fixed row by
Littlewood–Richardson containment. Induction thus gives at most
$8(u-v+1)+4v\le8u$, proving the bound.

## Spatial test

Use zero-based row numbers in the following formulas. Let $H_0$
be the number of omissions, $y$ the number of head-$Z$
singletons, and $b$ the number of $Z,Z$ singletons. On other
passive positive-cost paths record length $p_i$, head count $a_i$
and last count $t_i$. Write $O$ for $u$ plus the number of mixed
scalar doubletons. Then
$$
\begin{aligned}
 y&=2m+2+j-k-2b-\sum_{\text{passive paths }i} t_i,\\
 \beta&=H_0+O+b+\sum_{\text{passive paths }i}(p_i-a_i).
\end{aligned}
$$
In the second equation $z$ cancels because its cost is offset by
its negative resolution degree. Thus one must allow $z$ independently
of $O$ and $H_0$. In particular imposing $H_0\ge z$ would lose
resolution terms.

For a required open spatial type take its complementary partition
at exponent $N$, then add the relative and trace strips. Call
the resulting spectator partition $\tau$. The diagonal character
and spatial weight give the unmarked degree $d$ and the size of
the total spectator partition $\sigma$ as
$$
\begin{aligned}
 d&=5N-|\tau|-\ell+m-y-k-2(O+z)-2b
              -\sum_{\text{passive paths }i}(p_i-a_i+1),\\
 |\sigma|&=|\tau|+4z+2(O-u)+y+b+\sum_{\text{passive paths }i}p_i .
\end{aligned}
$$
For example a physical ordinary mark of length $p$ has half head
minus tail count $p-2$. Its difference from spatial length is two,
also on the resolving factor $\Lambda^4 E$. A passive path contributes
$p_i-a_i+1-t_i/2$ to that difference. Eliminating the last count
gives the first equation above.

Set $n=N-3$ after removing the spatial determinant cube.
A partition $F$ on $W$ and five selected positions
$I_0<\cdots<I_4$ in $0,\ldots,7$ must satisfy
$$
\begin{aligned}
 |F|&=2d+4u,\qquad
 \sum_{\text{rows }i\ge2} F_i\le 8u,\qquad
 F_{2i}-F_{2i+1}\le u\quad (0\le i\le3),\\
 H_0&=\sum_{\text{selected rows }i}(I_i-i),\qquad
 F_{I_i}=n-\sigma_{4-i}+I_i-i .
\end{aligned}
$$
The adjacent bounds follow from adding $u$ exterior four-strips to
a paired partition. The last line is the
[rectangular Kostant formula](../higher/kostant.md#the-finite-test).
Since $H_0\le9$, $I_0\le1$ and $F_0+F_1\le2(n+1)+u$.

In the [enumeration](second.py), $\sigma_i$ is at least $\tau_i$
and, for $i<4$, at least $\tau_{i+1}+z$ since
$\operatorname{Sym}^z\Lambda^4 E=(\det E)^z\operatorname{Sym}^z E^*$.
Add to every lower bound the number of passive length-five paths,
one if $b=5$, and $\max(0,y-8)$ from the two exterior head-$Z$
columns. The three missing entries of $F$ must sum to
$2d+4u-5n+|\sigma|-H_0$. Each is at most the preceding selected
entry, or $F_1+u$ if the first position was omitted. Replacing a
preceding selected entry by its row bound uses at most the number
of earlier omissions as its positive shift. These are the preliminary
inequalities before enumerating the missing entries explicitly.

For the upper edge and the four-current rows also use the earlier
filtration by **full** marked cost wherever needed. It gives the
[paired-row test](../spin-eleven/second.md#spatial-and-colour-calculation)
with the same open type, allowing the trace strip to be chosen
again. Together the tests exclude the upper edge and all four-current
rows. At positive vector degree the remaining terms of this family
have only two or three two-form currents and enter the common
[transport calculation](first.md). The negative quotient was
included separately at the start.
