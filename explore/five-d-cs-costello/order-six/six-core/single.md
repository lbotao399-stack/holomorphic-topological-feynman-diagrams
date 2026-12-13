# Six-loop periods on a single two-layer arm

[Graphs 11–54](classification.json) have one arm on the oriented edge
$2\to7$. In the original order the two layers are
$(2,8,1,7)$ and $(8,0,9,1)$. The sources at 10 and 11 lie on the final
two paths from 0 to 9. The ordinary sources at 12 and 13 share a
chain on graphs 14, 20, 37, 41, 49 and 53. They occupy different edges
on the other 38 graphs. The two tables
[single.json](single.json) and [single_mixed.json](single_mixed.json)
give the **integrated original geometric coefficients** for all these
graphs, prior to colour weights and the common heat and determining factors.

For balanced sources $p_0,p_1,p_2,p_3$ at vertices 10 through 13 write
$[p_i,p_j]$ for their two by two determinant. A row
`[i,j,A,B]` of `polynomial` contributes
$$
 [p_0,p_1]^{6-i-j}[p_3,p_2]^i[p_0,p_2]^j
 (A\pi^3+B\pi^5).
$$
The entries of `values` are the resulting rational pairs on all 24
ordered assignments of the four determining inputs. The computation
uses the [original normalization](../k4/original.md). On the open set
$[p_0,p_1]\ne0$ choose the source frame
$$
 p_0=(1,0),\qquad p_1=(-1,1),\qquad
 F=p_2=(c,d),\qquad H=p_3=(-c,-1-d),
$$
where $c=[p_3,p_2]/[p_0,p_1]$ and $d=[p_0,p_2]/[p_0,p_1]$ in the
original frame. The six holomorphic pairs transform by the sixth
power of the determinant. All integrated source monomials have total
degree at most four in $c,d$. The polynomial formula therefore continues
to the entire balanced space, including every vanishing determinant.

## Local reduction

Use the [layer variables](../k4/local.md) $x_i,s_i,u_i$ at depth
$i=1,2$ and downstream tail fractions $m,n,r,s$ at the four sources.
Set $R_1=T_0$, the arm resistance, and
$$
 R_2=\frac{x_1R_1}{1-u_1},\qquad
 h_i=\frac{x_i R_i}{u_i(1-u_i)},\qquad b_1=1,\qquad b_2=1-u_1.
$$
The offset on the first edge is
$Z=(z,y)=(x_1x_2(m-n),s_1+x_1(s_2+x_2 n))$.
The other eight resistances are $T_1,\ldots,T_8$, with the
ordinary source edges first. Hold $T_0=1$ in the positive chart.
Let $C_i$ denote the four cycle coefficients on edge $i$ in a
fundamental basis whose first chords are the marked edges, and set
$$
 G=\sum_i T_i C_i^{\mathsf T}C_i,\quad U=\det G,\quad
 M_{ij}=C_i\operatorname{adj}(G)C_j^{\mathsf T}.
$$
For offsets $o_i$ and particular tree currents $f_i$ put
$$
 U W_i=U(f_i+o_i)-\sum_j M_{ij}T_j(f_j+o_j).
$$
Indeed each injection enters the tree at its downstream endpoint.
Adding the cycle currents to $f_i+o_i$ imposes zero cycle voltage.
The eight core holomorphic forms are the two successive blocks of four
components of
$\sum_i C_i^{\mathsf T}(W_i\,dT_i+T_i\,do_i)$, with the product
divided by $U^2$, by differentiation of the cycle equations.

Write $e=C_0$ and define
$$
 A=e\,d\log(T_0z)-eG^{-1}dG,\qquad
 \Omega=dG\,G^{-1}\wedge dG,\qquad
 \Phi=\frac{M_{00}}{U}+\frac{W_0^x-z}{T_0z}.
$$
The [two local metric rows](../k4/towers/pfaffian.md#reduction-modulo-the-intermediate-holomorphic-forms)
reduce to $\Phi\,du_1\wedge du_2$ in their mutual entry and
$du_i\wedge A_a$ in a mixed entry. This uses only the scalar arm
recursion, independent of the number of core chords. Extracting the two
share differentials leaves the four-form
$$
 \Phi\operatorname{Pf}(\Omega)
 +2\sum_{a<b,\ c<d}\epsilon_{abcd}\,
 A_a\wedge A_b\wedge\Omega_{cd}.
$$
Here $\epsilon_{abcd}$ is the alternating sign on $0,1,2,3$, zero
on repeated indices. The factor two counts the two ways to match
the arm rows with the selected core slots. Their Pfaffian signs agree
after the one-forms are reordered.

The common positive-chart multiplier including the square root is
$$
 \frac{(m-n)^2}{8\sqrt{U h_1h_2}}
 \prod_{i=1}^2 h_i b_i u_i^2 x_i^{i-1}.
$$
On split paths multiply also by $-(1-u_2)/u_2$.
The intermediate pair gives $m-n$, the outer offset differential
gives $x_2(m-n)$ and the final pair gives the stated split rule.
Moving the two local holomorphic pairs ahead of the core blocks takes
nine transpositions. This cancels the sign of the three factors
$-1/2$. The remaining reorderings of whole pairs have positive sign.
The orientation in the original labels is addressed below.

## Exterior coefficient

Choose four time slots $I$ in increasing order out of $1,\ldots,8$
and write $J$ for the increasing complement. In the following formulas
$\Delta_I$ is the determinant of the four rows $C_i$ in that order,
and $\epsilon(I,J)$ the sign of the concatenated permutation.
Write $D_i=UW_i^x$ and $D_0^*=D_0-z(U-T_0M_{00})$.
After the columns $dz,dy$ on chord zero, the time coefficient from
the four-form with denominator $T_0zU^3$ removed is
$$
 \Delta_I\epsilon(I,J)
 \left(D_0^*\sum_{ij\mid kl} M_{ij} M_{kl}
 +2T_0z\sum_{i<j\in I} M_{0i} M_{0j}M_{kl}\right).
$$
The first sum runs over the three pairings of $I$, and in the second
$k,l$ are the remaining indices. Indeed each $dG$ contributes
$C_i^{\mathsf T}C_i\,dT_i$. The two alternating signs from the slots
and the differentials cancel within each pairing.

One more term is necessary because $A$ can supply $dz/z$.
For each $j\in I$ take the ordered triple $(a,b,c)=I\setminus\{j\}$
and $L$ the increasing list $J\cup\{j\}$. Add
$$
 -2\Delta_{(0,a,b,c)}\epsilon((a,b,c),L)
 (-1)^{\mathrm{pos}_L(j)} C_{j,0}D_j
 (M_{0a}M_{bc}+M_{0b}M_{ac}+M_{0c}M_{ab}).
$$
Positions start at zero. Here $dz$ crosses five time columns and
the remaining first row of the holomorphic determinant is expanded
at $j$. Both cases have the same power of $T_0$ after extracting
the holomorphic offset factors and removing the projective cofactor
$T_0$. In particular $T_0^2$ from $dz,dy$ or $T_0$ from $dy$ alone
is exactly accounted for.

### Ordinary tails on a common chain

The offset on edge 1 is $(f,g)=(c(r-s),d(r-s)-s)$.
The four time columns in $J=(a,b,c,d)$ after the first two chords
have been filled yield
$$
 P_{ab}P_{cd}[W_a,W_c][W_b,W_d]
 -P_{ac}P_{bd}[W_a,W_b][W_c,W_d],\qquad
 P_{ij}=C_{i,2}C_{j,3}-C_{i,3}C_{j,2}.
$$
This follows by expanding the two remaining component blocks of two
rows. Only choices with $1\in I$ contribute. The Laplace sign for
$dz,dy$ is negative and that for $df,dg$ positive. Their product
with $\partial(f,g)/\partial(r,s)=-c$ is $+c$.
Each $U[W_i,W_j]$ is expanded in $z,f,zg-yf$ by exact polynomial
division. The [common-chain computation](single_base.py) multiplies
the above time coefficient by the two bracket numerators and removes
one further factor $U$ from the summed result. The output polynomial
has labels giving powers of $z,f,zg-yf$. Its multiplier after the
local factor is $cT_1^2/(zU^6)$.

### Ordinary tails on distinct edges

Edges 1 and 2 have offsets $rF$ and $sH$. Use the two tree flows
from their downstream endpoints to vertex 7 to compute $f_i$.
The three basic brackets are
$$
 [Z,F]=w=zd-yc,\qquad [Z,H]=-w-z,\qquad [F,H]=-c .
$$
The residual holomorphic determinant has the four time columns in $J$
and two columns $F,H$ on chords 1 and 2. Expanding first on the latter
two gives the alternating sum over $(a,b,c,d)$ permuting $J$, with
$c<d$, of
$$
 C_{a,1} C_{b,2} C_{c,3} C_{d,3}
 [F,W_a][H,W_b][W_c,W_d].
$$
The permutation sign is relative to $J$. Grouping the two component
rows of each chord and bringing the columns to order $r,a,s,b,c,d$
each has odd sign. The earlier Laplace sign for chord zero is negative.
The [distinct-edge computation](single_mixed_base.py) removes one
factor $U$ from each bracket and works recursively with the
complement of occupied slots. After inserting the first bracket the
five-column minors are exactly divisible by $U$. After the last
bracket the full determinant has a second factor $U$.
Every division is checked as an equality in the integer polynomial
ring in the nine times. Thus $3+2+3-2=6$ is the final pole order
before the square root. The output labels give powers of $z,c,w,r,s$.
Its multiplier after the local factor is $-T_1 T_2/(zU^6)$.

## Signs and scalar periods

The [orientation check](single_sign.py) selects the two first-path
currents and the four chord currents in a positive integral cycle basis.
Each determinant has absolute value one. For the radial-first chart
each layer determinant is negative, and both layer triples cross eight
resistances. Each subdivision has positive determinant when the
parameters are placed immediately after their chain. The code applies
the two permutations to insert these parameters and restore the original
19-segment order. The product of the cycle and chart signs multiplies
the formulas above. The [direct comparison](single_chart.py) evaluates
three rational points per graph with both original time slots 0 and 18
omitted in turn. It verifies the signed density with the full positive
Jacobian and the determinant $U h_1 h_2$. The three samples are nonzero except for the last sample on graphs
23, 26, 27 and 30, where both evaluations vanish. In the normalized
frame exchanging the first two sources takes $(c,d)$ to $(-c,d+c)$.
For all 22 pairs the check verifies the polynomial identity
$$
 K_{13}(c,d)-K_{13}(-c,d+c)=-3K_{22}(c,d),
$$
where the subscripts give the numbers of segments in the two terminal
paths. The same relation passes on all 528 determining assignments.

After division by $\sqrt{h_1h_2}$ the arm contributes a factor $T_0$.
The [two share integrals](../k4/base.md#integrating-the-remaining-arm-variables)
give $(2/5)(3\pi/8)$ or $(2/5)(-\pi/8)$. For $z^p y^a$ including
the $1/z$ above, integrate the two lead triangles successively by
$$
 (s_i+x_i y_{\rm next})^a\longmapsto
 \sum_{j=0}^a\binom aj\frac{(a-j)!\,y_{\rm next}^j}
 {\prod_{l=1}^{a-j+2}((i+1)/2+p+j+l)}.
$$
The final $y_{\rm next}$ is $n$, and the terminal factor is
$(m-n)^{2+p}$. Here $p\ge-1$ suffices for absolute convergence.
A monomial $m^i n^j$ has moment $1/((j+1)(i+j+2))$ on $0<n<m<1$
and $1/((j+1)(i+1))$ on the split square. The ordinary tails use the
same triangle for a common chain and the square otherwise.

Increase every polynomial time power by one for Schwinger indices
and then add $(1,2,0,\ldots,0)$ or $(1,1,1,0,\ldots,0)$ respectively.
All nine indices are positive integers summing to 26.
The [odd-dimensional three-point formula](../../../circuit-general/three-point-periods/README.md)
at $13/2$ gives the rational coefficients of $\pi^2,\pi^4$. It tests
convergence on each canonical index tuple, including tuples whose
orbit sum is zero. Adding the share factor gives precisely the two
channels in the tables.

## Size and exact source span

Counting once per pair, before any sum over graph indices, the tables give

| Ordinary tails | Pairs | Time and offset monomials | Distinct time powers | Scalar orbits |
|---|---:|---:|---:|---:|
| Common chain | 3 | 9,285 | 4,341 | 2,594 |
| Distinct edges | 19 | 641,925 | 66,860 | 31,755 |

For all 44 kernels the support in the normalized frame is contained
in $c^2$ times the polynomials of total degree at most two in $c,d$.
The orientation script also verifies exact rational row ranks in the
twelve coefficient slots, six monomials each with both powers of
$\pi$. The ranks are six for the common-chain family and twelve for
the distinct-edge family. Consequently the latter already spans the
whole indicated space with both period channels independently.
Equivalently, the rational span of the uncoloured kernels consists of
$$
 [p_0,p_1]^2[p_2,p_3]^2
 \left(\pi^3 Q_3+\pi^5 Q_5\right)
$$
where $Q_3,Q_5$ are arbitrary rational homogeneous quadratic polynomials
in $[p_0,p_1],[p_3,p_2],[p_0,p_2]$. In particular the two period
channels occur independently at any fixed balanced rational assignment
with both pair determinants nonzero.

## Arbitrary words of prescribed directions

Fix balanced rational sources with $[p_0,p_1][p_2,p_3]\ne0$.
Prescribe any ordered list of nonzero rational linear functionals on
the two holomorphic current directions. A word picks an original edge
in each position, applies its prescribed functional to that current
and multiplies the results. Edges may repeat. At **every length**,
including zero, the resulting integrated geometric kernels span
exactly $\mathbb Q\pi^3+\mathbb Q\pi^5$ over the rationals. For
sharpness it already suffices to vary the 38 distinct-edge graphs
and use only edges incident with vertex 10 or 11.

**Upper bound.** Apply the [recursive current lift](../k4/currents.md#all-nineteen-currents).
On a directed block with total injection $P$ and offset $O$,
assign $O$ to the initial terminal and $P-O$ to the final one.
For each spanning tree of the core, take zero flow on omitted edges
and the injection sum on the initial side of the cut on each tree edge.
Given this tree flow on a block, subtract $O$ to obtain the entering
current. Reconstruct the original segments by adding the injections
along each chain. On a parallel pair with entering current $Y$,
offsets $O_L,O_R$ and first-path share $u$, send
$u(Y+O_L+O_R)-O_L$ into the first branch and the balance into the
second. These are affine operations in the tree flow with polynomial
coefficients in the local fractions.

Weight each lifted tree flow by the product of resistances outside
the tree and divide the sum by $U$. The [exact lift](single_currents.py)
checks Kirchhoff conservation on every original vertex for each tree
and the four cycle voltage equations on the weighted numerator as
polynomial identities. Together with the equal-voltage condition in
each parallel pair this identifies the result with the original
current by uniqueness. The [receipt](single_currents.json) includes
47,208 incidence checks and 5,016 direct comparisons with the original
nineteen-edge solution.

For a word of length $j$ the denominator becomes $U^{13/2+j}$.
Each of the $j$ tree complements adds a unit power on its four
edges. In any proper nonempty subset of edges a tree omits at least
the cycle rank of the subset, since the retained edges form a forest.
Thus the strict convergence inequalities persist and the total
Schwinger degree is $26+4j$. All powers are still integers. Local
fraction monomials only raise exponents by nonnegative integers.
With additional share powers $u_1^a u_2^b$ the two beta factors are
$$
 \mathrm B(5/2+a,1)
 \begin{cases}
 \mathrm B(5/2+b,1/2)&\text{on a common final path},\\
 -\mathrm B(3/2+b,3/2)&\text{on split final paths}.
 \end{cases}
$$
Their product lies in $\mathbb Q\pi$. The remaining lead and tail
moments stay rational. The same three-point formula as above gives
$\mathbb Q\pi^2+\mathbb Q\pi^4$ for the scalar period, proving the
upper bound for each individual word.

**Sharpness.** For each prescribed functional $\ell$ choose
$i\in\{0,1\}$ with $\ell(p_i)\ne0$, possible because $[p_0,p_1]\ne0$.
For the current $Y_e$ in the original edge direction, conservation at
the bivalent vertex gives the pointwise identity
$$
 1=\frac{\sum_{e\text{ out of }10+i}\ell(Y_e)
             -\sum_{e\text{ into }10+i}\ell(Y_e)}{\ell(p_i)}.
$$
Insert one copy for each position and expand the product. Every bare
kernel is now a rational combination of integrated words of the
specified length and directions on its own graph. The fixed-source
bare rank above supplies both channels, completing the proof.

## Replay

Run in this directory with Python, python-flint, NetworkX and the
dependencies of the original density computation.

~~~sh
python -B single.py > /tmp/common.json
python -B single_mixed.py > /tmp/distinct.json
cmp /tmp/common.json single.json
cmp /tmp/distinct.json single_mixed.json
python -B single_sign.py
python -B single_currents.py > /tmp/six-current-check.json
cmp /tmp/six-current-check.json single_currents.json
~~~
