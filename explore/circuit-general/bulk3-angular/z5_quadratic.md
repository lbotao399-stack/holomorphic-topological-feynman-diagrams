# Every prescribed list from length two recovers five channels

Consider each of the four original bulk3 graphs in the table, with
the fixed preparation of the [first tensor](z5_first.md). Give **each
slot** any prescribed nonzero balanced charge on $8,9,10,11$, and
allow the original edge index in that slot to vary. Repeated edges
are allowed. At every length at least two the resulting coefficient
rows span all five channels
$$
       1,\quad\zeta(3),\quad\zeta(5),\quad\zeta(7),\quad\zeta(3)^2.
$$
This is a coefficient-rank statement over characteristic zero, with
no demand for arithmetic independence. It holds even on the algebraic
closure. Length two is sharp over the reals on each graph.

| First tensor | Second moments | First-rank defects | Real defects | Scalar monomials in second tests | Angular rows |
|---|---|---|---:|---:|---:|
| [82](current_82.json) | [4 tests](squares_82.json) | 1 rational and 9 conjugate | 4 | 185465 | 49978 |
| [90](current_90.json) | [3 tests](squares_90.json) | 10 conjugate | 6 | 199854 | 29283 |
| [96](current_96.json) | [3 tests](squares_96.json) | 10 conjugate | 10 | 151676 | 30554 |
| [127](current_127.json) | [3 tests](squares_127.json) | 10 conjugate | 6 | 89648 | 38923 |

The first tensors on 96 and 127 come from the
[earlier](z5_mixed.md) [calculations](z5_general.md). The new first
tensors on 82 and 90 use the [same exact transfer](z5_first.py),
with unsourced stars at $0,5$ and $0,4$ respectively. Incidence
has rank 33. The last two original slots obey $8(F_{46}-F_{47})=3K$
on 82 and $8F_{47}=3K$ on 90 by the last dipole. Here $K$ denotes
the bare row and slot $3e+j$ uses edge $e$ and balanced basis charge
$j$ with sink 11. The 14 independent integrations per graph give
26 and 17 positive first entries, all others strictly negative.
The [independent geometry check](../../../notes/reviews/2026-12-13-z5-geometry.md)
uses a different affine chart.

## Reduction to the diagonal of the defect locus

Incidence on a nonzero source produces the constant one pointwise.
Thus at any positive length the span includes the first rows of
each prescribed direction. Each graph has exactly ten projective
points of first rank four and rank five elsewhere, as verified below.
Two distinct defective directions give **different** four-spaces.
Otherwise linearity places every first row for their entire joining
line in the same four-space, contradicting finiteness of the defect.
So the sole remaining problem is a repeated copy of the same
projective defect. One nonzero square outside its first span
suffices. It may be taken in any two slots, using their actual
nonzero scalings and constant insertions at all others.

## Resistance derivative at the original graph

Write $Z_e(S)$ for current on edge $e$ under balanced charge $S$.
The original signed density is $D/U^8$ times projective volume,
where $U$ is the tree-complement polynomial. On every graph the last
edge 15 joins two source sites. Denote its resistance by $t$ and
fix any other resistance to one. The [calculation](z5_squares.py)
checks that $D=t^4D_0$ with $D_0$ independent of $t$.

For a spanning two-forest $F$ let $S(F)$ denote the net injection
on the component excluding vertex 11. Put
$$
 H=\sum_F S(F)T(F)\prod_{j\notin F}t_j .
$$
Then $H/U$ is the bilinear effective resistance. Indeed, on adding
a conductance $z$ between two vertices the coefficient of $z$ in
the grounded Laplacian determinant counts two-forests separating
them, with their conductance products. Dividing by the unperturbed
determinant gives the effective resistance by the determinant
lemma. Multiplication by $\prod_j t_j$ converts conductances to
the displayed weights. Polarize using the dipoles with sink 11
and their pairwise differences. Differentiation of the inverse
grounded Laplacian now gives
$$
                Z_{15}(S) Z_{15}(T)=\partial_t(H/U).
$$
Integrating the derivative of $D H/U^9$ eliminates the extra
denominator, giving the identity
$$
 \int \frac{D}{U^8} Z_{15}(S) Z_{15}(T)
 =\frac49\int \frac{D}{U^9}\left(2\partial_t H-\frac Ht\right).
 \tag{1}
$$
Indeed $9\int D H U'/U^{10}=\int D(H'+4H/t)/U^9$. Both $H,U$
are affine in $t$, and $U$ has positive constant and linear
coefficients for positive exterior resistances. The primitive is
zero at zero and infinity.

Here is a termwise convergence check for this use of integration
by parts. For a nonempty proper edge subset $A$ of cycle rank $h$,
every monomial of $D$ with powers $v$ satisfies
$\sum_{e\in A}(v_e+1)>8h$ by the
[original convergence argument](../bulk3-star/README.md#transfer-at-the-original-denominator-power).
The forest complement adds at least $h$ powers on $A$. Division
by $t$ can cost one when $15\in A$. If 15 is a bridge there, removing
it leaves the same cycle rank and costs five powers, and the
singleton test is immediate. Otherwise remove all bridges and
isolated vertices. The remaining subset is a union of complete
chains since the internal vertices are bivalent. The exact minimum
bare surplus on bridgeless proper subsets containing the marked
chain is **two**, on 109, 102, 109, 115 subsets respectively.
This proves strictness for every term of $D H/(t U^9)$ and
$D H'/U^9$. The factor $t U'/U$ lies in $[0,1]$, so the derivative
terms are absolutely integrable as well.

For each forest, raise powers on its complement and lower the
power on 15 by one. Its weight in (1) is $4S(F)T(F)/9$ if 15 is
outside the forest, the negative of this otherwise. At chain
total $R$ the adjusted monomial with powers $v'_j$ gives
$$
 R^{\sum_j(v'_j+1)-1}
 \frac{\prod_j v'_j!}{(\sum_j(v'_j+1)-1)!}.
$$
In particular two omissions on a chain use both increments.
The replay groups the 3340, 3440, 3358, 3246 contributing forests
by their omissions on nonsingleton chains. There are 87 groups
per graph. Both star perimeter divisions, parallel weights and
the [angular reduction](z5_first.md#computation-from-original-edges)
are exact, retaining boundary terms and all simple poles.

## Completing the direct square

Let $d$ be the unit dipole along 15, $Z=Z_{15}$ and $\rho=Z(d)$.
With the other resistances fixed, write $U=P+tQ$. Then
$\rho=P/U$, and $Z(S)/\rho$ is independent of $t$ by the tree
formula. The density $t^4/(P+tQ)^8$ gives $\rho$ a beta law
with parameters $3,5$. Writing $K[\cdot]$ for the signed
integral, we have
$$
 K[\rho Z(S)]=\frac49 K[Z(S)],\qquad K[\rho^2]=\frac16 K .
$$
Express $S=(a,b,c,-a-b-c)$ as $s d+x e_i+y e_j$, where $e_i$
injects at $8+i$ and withdraws at 11. For 82, 96, 127 use
$(s,x,y)=(b,a,b+c)$ and $(i,j)=(0,2)$. For 90 use
$(s,x,y)=(c,a,b)$ and $(i,j)=(0,1)$. With
$Q_{ij}=K[Z(e_i) Z(e_j)]$ from (1), the full square is
$$
 K[Z(S)^2]=
 x^2 Q_{ii}+2xy Q_{ij}+y^2 Q_{jj}
 +\frac89 s K[Z(S)]-\frac16 s^2 K.                  \tag{2}
$$
The last two terms lie in the first span.

On graph 82 its rational defect is $S=d=(0,1,-1,0)$. Instead use
the square on edge 1. In the cycle notation of the first transfer
let $M$ be the resistance matrix and $C_j$ the cycle column at
edge $j$. Routing the dipole directly gives
$Z_1(d)=-t C_1^{\mathsf T}\operatorname{adj}(M) C_{15}/U$.
The adjugate depends only on chain totals. On the chain
$(9,15,13)$, if the bare series power is $R^k$, multiplication
by $t^2$ contributes $30R^2/((k+1)(k+2))$ by the simplex formula.
The resulting 134796 terms at power ten reduce to 46682 scalar
monomials and 14305 angular rows. For $K$, first rows $0,1,3$ at
$d$ and this square, the determinant after positive primitive
scaling of each row is
$$
11952810588001322249504767156241194922973884055552000000000 .
$$
See the [separate inverse check](../../../notes/reviews/2026-12-13-z5-square.md).

## Exact rank certificates

The [rank calculation](z5_quadratic.py) repeats the
[commuting-matrix proof](z5_general.md#directional-rank-theorem)
on each of the four first tensors. Modulo $K$ the five primitive
rows on edges $0,1,3,7,10$ span all rows as linear pencils.
Their three-row minors span the ternary cubics. Their quartic
minors have no zero at infinity in the chosen chart and give a
ten-dimensional coordinate algebra with $u=g(t)$.
For 82 and 90 take $(a,b,c)=(1+t,t+u,u)$ and for 96 and 127
take $(1,t,u)$. These chart variables are independent of resistance
variables. The [receipt](z5_quadratic.json) records the primitive
polynomial of $t$, the coefficients of $g$, and the inertia test
counting real points. On 82 remove the single linear factor
$t+1$, with $g(-1)=1/2$. The remaining factors on the four
graphs have degrees $9,10,10,10$, each irreducible by reduction
at a listed prime. The other two factorizations per graph give
a cycle fixing just one point and a transposition after taking
an odd power. Thus the groups are the full symmetric groups by
double transitivity.

In the displayed channel order take the determinant of $K$,
the directional rows $0,1,3$, and the first three terms of (2)
combined. Evaluation at a single simple residue of each irreducible
orbit gives the following exact tests modulo 1009.

| Graph | $t$ | $u$ | Determinant |
|---:|---:|---:|---:|
| 82 | 552 | 896 | 150 |
| 90 | 28 | 742 | 939 |
| 96 | 135 | 437 | 242 |
| 127 | 868 | 759 | 67 |

All denominators and leading coefficients used here are units at
this prime. Vanishing at any conjugate would imply divisibility by
the primitive factor over the rationals, hence also after reduction
at this prime. The nonzero values exclude that possibility on the
whole orbit. Together with the exceptional rational square, this
proves the assertion at every length.

~~~sh
for i in 82 90
do
    python3 -B z5_first.py "$i" --archive "$archive/$i" | cmp - "current_$i.json"
done
for i in 82 90 96 127
do
    python3 -B z5_squares.py "$i" --archive "$archive" | cmp - "squares_$i.json"
done
python3 -B z5_quadratic.py | cmp - z5_quadratic.json
~~~

The square archive uses subdirectories named htfsq82, htfsq90,
htfsq96, htfsq127 and htf82sq. Add `--resume` to recompute the
scalar reductions and reuse completed angular results with the
same scalar and angular hashes.
