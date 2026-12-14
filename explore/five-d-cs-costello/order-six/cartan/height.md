# A common five-loop factor and the signs of 31 more disks

The 31 previously unsigned [disks](disk_map.md) with a triangle
on either side of their unique cut have strict **individual** signs.
In the notation $T[i]$ for the full oriented disk integral including
$\pi^{-3}$, the [exact sign computation](height.json) gives

| Sign of $T[i]$ | Disk indices |
|---|---|
| Negative | 489, 500, 663, 766, 947, 954, 957, 989, 1001, 1054, 1230, 1232, 1242, 1533, 1588, 1691, 1718, 1751, 1756, 2116, 2150, 2151, 2230 |
| Positive | 486, 505, 568, 661, 1073, 1508, 2057, 2263 |

These signs hold **at every positive vector of the fifteen remaining
segment lengths** after the three-variable triangle calculation and
the indicated finite averages of isomorphisms. With the
[twelve marked disks](disk_split.md), [disk 1385](disk_map.md) and
[disk 1055](three_cut.md), this settles all 45 supported disks having
a cut. There are 52 more supported disks on thirteen irreducible
classes. Individual signs alone do not decide the sign of the sum.

## A null vector on every fixed-current fibre

Use the [triangle conventions](star.md#reading-the-result). Denote
the individual resistances by $t_e$, the cycle rows by $C$, column
$e$ by $C_e$, the metric by $G=C\operatorname{diag}(t)C^{\mathsf T}$
and its determinant by $U$. Let $I_e$ be the two-component harmonic
current, so its divergence (outgoing minus incoming) at slot $i$
is $-p_i$, with $p_i=(1,0),(0,1),(-1,-1)$ in order. There are
unique vertex potentials $a_v$ satisfying
$$
 a_{\mathrm{tail}(e)}-a_{\mathrm{head}(e)}=t_e I_e,
 \qquad [p_i,a_{\mathrm{slot}(i)}]=0 .
$$
Indeed the cycle laws first give potentials up to translation.
Choose the second component zero at the first slot, the first
component zero at the second. Summation by parts gives
$\sum_i[p_i,a_{\mathrm{slot}(i)}]=-\sum_e[I_e,t_eI_e]=0$,
proving the third condition. Here brackets denote the determinant
of two rows.

The edge value $z_e=[I_e,a_{\mathrm{tail}(e)}]$ is unchanged using
the other endpoint. Its divergence is zero even at the slots, hence
$z=C^{\mathsf T}u$ for a unique column $u$. This column is a null
vector of the curvature matrix
$\Omega=-dG\,G^{-1}\wedge dG/2$ on the common kernel of the current
differentials, at any loop number.

In fact, for tangent vectors $b,c$ fixing the currents to first
order, write $a_b,u_b,G_b$ for directional derivatives. Then
$$
 (G_bu_c-G_cu_b)
 =\sum_e C_e\big(b_e[I_e,a_{c,\mathrm{tail}(e)}]
                    -c_e[I_e,a_{b,\mathrm{tail}(e)}]\big)=0 .
$$
The expression in parentheses is the difference of the vertex
function $[a_b,a_c]$ across the edge, since the differences of
$a_b,a_c$ are $b_e I_e,c_e I_e$. Choosing $c=t$ gives $G_bu=Gu_b$
by homogeneity. Consequently
$u^{\mathsf T}G_bG^{-1}G_c=u_b^{\mathsf T}G_c=u_c^{\mathsf T}G_b$,
as claimed.

## Polynomial factorization

Return to five loops. Let $\Phi$ denote the column of five signed
Pfaffian minors multiplied by $\Theta_5/\sqrt U$ in
[equation (1)](star.md#reading-the-result), divided by the oriented
radial volume $\iota_t(dt_1\wedge\cdots\wedge dt_{15})$. This is
the scalar coefficient **before** changing segment lengths to
positions. Set
$$
 J_e=U I_e,\quad A_v=U a_v,\quad
 Z_e=[J_e,A_{\mathrm{tail}(e)}],\qquad
 P_e=4U^{15/2}C_e^{\mathsf T}\Phi.
$$
The column of signed Pfaffian minors after wedging with $\Theta_5$
is parallel to $u$ wherever $u\ne0$. If the ten current
differentials are dependent the wedge is zero. Otherwise it suffices
to restrict the curvature entries to their common kernel, since
the wedge annihilates the other terms. In a basis with first vector
$u$, the first curvature row and column vanish there. Thus only
the first signed minor can survive, and multilinearity of the
Pfaffian returns the indicated direction in the original basis.
Hence $P_i Z_j=P_j Z_i$ identically.

All $P_e$ are integer polynomials, homogeneous of degree 22. To see
this directly apply the [five-cycle pole bound](fold.md#five-loops-with-a-distinguished-square-root)
before integrating any positions. Multiplying the two holomorphic
blocks by $-G$ costs $U^{-2}$. Singular ordinary columns use a
common set of five one-forms, and singular curvature entries consume
two per pole, leaving at most five more poles in total. This applies
to every constant insertion $C_e$. Taking the radial coefficient
costs no pole since any edge can be used as section. The two
curvature halves are cleared by the 4, and $U$ is primitive, so
Gauss's lemma gives integrality. Equivalently in the
[position determinant](fractions5.md#chart-and-polynomial-part),
the product of three marked lengths cancels the change-of-variables
Jacobian. The resulting expression is $U^5/T_k$ times a signed
sum of products of two pairings and seven averaged currents, using
path $k$ as radial section. It scales with degree $25-1-2=22$.
Take any one path total $T_k$ to infinity keeping the split fixed.
$U$ is affine in this total, the pairings stay bounded and so do the
[unit currents](lift.md#recovering-the-polynomial-numerator).
Thus each $P_e$ has degree at most four in any path, counting
**both** segments together on a marked path. A higher leading
homogeneous part would survive a generic positive split.

The [integer calculation](height.py) constructs $U$ and $J$ by
enumerating cotrees and routing the two unit currents on each
complementary tree, with weight the cotree monomial. The sum has
the required divergence multiplied by $U$. Its voltage law is
checked directly by constructing $A$ along fixed paths and checking
$A_{\mathrm{tail}(e)}-A_{\mathrm{head}(e)}=t_eJ_e$ on every edge.
$U$ itself follows by Cauchy–Binet from the fundamental cycle basis.
On each of the three active geometries the fifteen $Z_e$ have
greatest common divisor one over the integers and degree 11.
On every single or double path at least one $Z_e$ has degree at
least two in the corresponding variables. The proportionality
therefore gives
$$
                      \boxed{P_e=W Z_e}
$$
with a **single integer polynomial** $W$ of degree 11, of degree
at most two on each path. Indeed a reduced denominator would divide
every $Z_e$. The degree bounds follow by additivity under products.

| Triangle quotient | Cotrees | Terms of $W$ | Nonzero coefficient range | $W(1,\ldots,1)$ | $W(1,2,\ldots,15)$ |
|---|---:|---:|---:|---:|---:|
|97|1,035|2,524|−6 to −1|−4,158|−28,075,987,098,792|
|204|948|8,006|1 to 18|16,488|9,834,779,155,500|
|232|912|393|3 to 3|1,179|2,126,233,592,640|

## Sign tests for the physical velocities

Use each disk's [one-corner velocity](disk_map.md#matching-forms-with-their-signs),
averaging over its isomorphisms and checking the sum in its parent
class before the cut. For each of the 31 disks the quotient has
one of two types. Write $D$ for the signed denominator after the
triangle calculation.

* For [three nonzero flags](star.md#terms-with-three-flags), let $i,j$
  be the first two incident edges taken **outward** at vertex $v$,
  including the corresponding signs on $J,Z$. Exactly one of the
  vectors $w_l$ is nonzero. The determinant identity
  $$
   Z_i[w_l,I_j]-Z_j[w_l,I_i]
       =\frac{[J_i,J_j]}U [w_l,A_v]
  $$
  gives the radial density
  $$
        \frac{(M+M_l)W}{16D U^{15/2}}
                    \frac{[J_i,J_j]}U [w_l,A_v] .
  $$
  $M+M_l$ is strictly positive by its defining simplex integral.
  The replay checks exact division and a single strict sign on
  the nonzero coefficients of each of the two polynomial factors
  following the fraction.
* For [a pair](star.md#terms-with-a-pair), with the stored weights
  $b_e$ and positive effective resistance $r$, the density is
  $$
          \frac{128 W}{45045D\sqrt{r}\,U^{15/2}}
                    \sum_e b_e t_e Z_e .
  $$
  The polynomial sum also has nonzero coefficients of a single sign
  in every case.

The positive common factor $\pi^{-3}$ is suppressed in these
densities. For comparison the replay includes the seven previously
known marked **class sums**, recorded with null disk index. In those
rows both nonzero vectors give the same polynomial $[w,A_v]$, hence
the same sign. For each polynomial in a row the receipt gives the
number of nonzero terms, least and greatest nonzero coefficients
and value at ones. The sign of $D$ is absorbed into the first
factor. The products including $W$ are negative on quotients 97
and 204 and positive on 232. Integrability follows from the
original convergent disk integrals and the finite transport and
cut calculations.

## Reconstruction and replay

Use the path order in the receipt. The last path is unmarked and
fixed at one. For each remaining unmarked path take lengths
$1,2,3$. On each marked path take successive segment lengths
$(1,1),(1,2),(1,3),(2,1),(2,2),(3,1)$. These give invertible
evaluation matrices on quadratics in one variable and total
quadratics in two variables respectively. The tensor grid has
$3^8 6^3=1417176$ points per graph and prime.

For the contraction use the outgoing downstream flag at the first
mark. With $R=I^{\mathsf T}\operatorname{diag}(t)I$, summation by
parts gives $a_{\mathrm{slot}(1)}=(-(R_{11}-R_{12}),0)$ in
one-based coordinates. Consequently $Z_e/U^2$ in this orientation
is $(R_{11}-R_{12})$ times the second component of that path's
averaged current. For the energy one may pair a particular routing
with the harmonic current since their difference is a cycle flow.
Using path averages for both factors requires adding
$T x(1-x)$ at the first mark to $R_{11}-R_{12}$, because the
variance on each split is $T x(1-x)p_i^{\mathsf T}p_i$.
Only the first momentum gives a nonzero correction to this
difference. This explains the [field calculation](height.cpp),
where the numerator is the signed position determinant times
$U^3$ after cancelling $U^2$ against the height. The path
permutation sign is applied once in Python. Each inverse of the
chosen height is checked in the field.

Use the [same three primes and modular products](cube_sign.md#exhaustive-interpolation-and-uniqueness)
as for the marked cube. Leading positive cycle minors are at most
$48^5$ by the diagonal bound. Twice the inverse evaluation matrices
have integer entries of magnitude below 32, so all products for
each interpolation step fit signed 64-bit arithmetic since
$6\cdot32\cdot2^{48}<2^{63}$. The three centred coefficient arrays
must agree. Restore the section exponent by homogeneity and check
it lies between zero and two. Their absolute coefficient sum is
less than 20000 on each graph. On the grid the candidate thus has
magnitude at most $20000\cdot3^{11}$. For the true value, the
nonzero integer $Z_e$ has magnitude at least one. In the chosen
section each determinant expands into 288 signed summands with
three pairings of pairs per summand. Each pairing and each current
component has magnitude at most one. There are at most 384 cotrees
on the suppressed graphs and each path length is at most four, so
$$
               |W|\le |P_e|\le 3\cdot288(384\cdot4^5)^5 .
$$
The sum of the two bounds is below the product of the primes.
This proves equality on the grid over the integers, then equality
of polynomials. The digest uses signed little-endian eight-byte
coefficients, unmarked paths varying fastest in path order, then
marked paths in slot order, with exponent tuples given by the node
tuples minus one.

Use the [triangle](star.md) and [trivalent](soft.md) streams and a
C++17 compiler.

~~~sh
python3 -B height.py /tmp/star.jsonl /tmp/cartan-six.jsonl | cmp - height.json
~~~
