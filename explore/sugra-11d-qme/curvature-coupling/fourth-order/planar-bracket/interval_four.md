# The fourth-order ordered interval

Use [the Wilson prescription](endpoint.md#endpoint-prescription) at $\sigma_2=0$, $\eta=\sigma_3$ and $[p,q]=1$. A graph with $L$ probes and $\ell$ bulk cycles costs $\eta^h$, $h=\ell+L-1$, before projecting its word and correcting its bulk vertices. Below all interval signs are for adding to the symmetric line coefficient to obtain the bulk coefficient. At $\eta^4$ the two-cycle and series-parallel terms in this conversion, in $s^6 V^2$ units, are
$$
 \underbrace{\frac{40993968564427}{54293929350254531437500}}_{h=2}
 +\underbrace{\frac{1392224658064841}{307592345937239620444687500}}_{
    h=4,\ L=2,\ \text{series-parallel}} .
$$
The [second term](interval_sp.md) consists of two graphs. Adding [the seven tetrahedral pairs](interval_k4.md), [four pairs with both ghosts on one edge](interval_pairs.md) and [31 pairs on three distinct edges](interval_distinct.md) gives all 44 two-probe integrals at $h=4$. The [three-probe calculation](interval_collision.md) integrates all six graphs with $h=L=3$. The [parallel layer](interval_angles.md) gives graphs 4 and 22 at $h=4,L=3$, including both radial boundary terms. For the other 35 three-probe graphs a [scalar reduction](interval_family.md) eliminates the two real rows. The four-probe tree at $h=3$ and $35+13+1=49$ integrals at $h=4$ remain. The [degree-thirteen line result](quantum.md) is independent of these computations. The [all-order relation](interval_all.md#the-degree-thirteen-coefficient) fixes the sum of all shifts and the negative remainder of the 50 outstanding integrals from the difference of the bulk and line coefficients. The individual integrations give an independent test.

## Word projections

Let $W_{L,j}$ multiply $T(\sum_{\mathrm{probes}\ i}k_i)$ in the symmetric length-one part at $\eta^j$ of the ordered product of $T(k_i)$, latest first. Translation acts by a derivation and preserves symmetric length, so it suffices to compute the coefficient of $t_{0,0}$. The [bidegrees](comparison.md#equivariant-projections) give degree $L-1+3j$ in each coordinate. For monomials $w$ of those total degrees, evaluate the [adjacent swap algorithm](quantum.md#single-brane-determination) with depth $L-1+j$, dividing by the factorial of each individual exponent. Indeed every ordered replacement at power $\eta^i$ changes length by $i-1$. The replay needs degrees at most eight.

The $h=1$ triangle is already symmetric and contributes zero. Exchange of endpoints still pairs the two assignments if a cubic is corrected. For $h=2$ the two possibilities are as follows.

* Insert $323 A^7/1037836800$ once in place of a bulk area $A$ and keep $W_{L,0}$. This uses the [two-loop multiplier](endpoint-stokes.md).
* Keep the bulk areas and use $W_{L,2}$. Here $W_{2,2}(x,y)=[x,y]^7/14515200$. For three momenta $x,y,z$ put $A=[x,y], B=[y,z], C=[z,x]$. For $i+k+l=2+3j$, the coefficient of $A^i B^k C^l$ is
$$
 \frac{(-1)^{k+l}}{(i+l)!(i+k)!k!l!}
 [\eta^j t_{0,0}]\, t_{i+l,0}\,t_{0,i+k}\,t_{k,l}.
$$
Indeed take $x=(1,0),y=(0,1),z=(-B,-C)$ and restore homogeneity.

Using [the square and tree moments](endpoint.md#heat-integral-and-signs), these two contributions before multiplying by $1536^2$ are respectively
$$
 \frac{7531195873}{18884778171950186496000000},\qquad
 -\frac{17640092731}{223943095000591110144000000}.
$$
At $h=3$ use $W_{L,1}$. The two-letter entry vanishes. Already at three letters the adjacent jump is nonzero,
$$
 W_{3,1}(x,y,z)-W_{3,1}(y,x,z)
 =\frac{A^3}{4320}(AB+AC+6B^2-14BC+6C^2).
$$
At $h=4$ use only $W_{L,0}$.

## Folded kernel including time order

The $N=2h+2-L$ bulk vertices carry $p,q$ at distinct vertices. The other case gives collinear currents elsewhere. The $E=N+h$ edges include one pendant per probe, directed toward the probe. Use the [short-cycle exclusions](../../../../line-defects/m2-fusion/kernels.md#transverse-selection) and exclude two probes at the same vertex as in the [tree selection](path-heat.md#selection-and-currents). Keep $p,q$ labelled, divide by automorphisms allowing permutations of the probes, and sum all time orders.

Use the grounded incidence matrix $D$ with tail positive. Write $C$ for the cycle matrix of the folded graph with the first $\ell$ rows $C_0$ the internal cycles. Choose the last $L-1$ rows so that their pendant columns are minus the identity followed by a column of ones. For positive edge times $t_e$ let
$$
 M=C\operatorname{diag}(t)C^{\mathsf T},\quad
 U=\det M,\quad S=\det(C_0\operatorname{diag}(t)C_0^{\mathsf T}),\quad
 B=\binom{0}{1_{L-1}},\quad g=(B^{\mathsf T} M^{-1} B)^{-1}.
$$
Here $1_{L-1}$ is the identity, $S=1$ for no internal cycles, and $U=S\det g$. Let $y_e$ be the two Kirchhoff currents with sources $p,q$, with probe momenta $k_i$ the pendant currents. Let $A_v$ be the determinant of the first two incoming momenta at vertex $v$ in flag order. Stack the two holomorphic row blocks in coordinate order,
$$
 K=\binom{C\operatorname{diag}(y^1)}{C\operatorname{diag}(y^2)}.
$$
Use time differences $b$ relative to the last probe, distributed as a centred Gaussian of covariance $2g$. At these times form the ordered projection $W_{L,4-h}$, putting the last probe at time zero. Set
$$
 m=C^{\mathsf T} M^{-1} B b/2,\qquad H=-C^{\mathsf T} M^{-1} C/2.
$$
In the following determinant replace products of distinct $m_e$ by their Wick sums, with each pair replaced by $H_{ef}$. The negative sign arises from the off-diagonal entries of the conditional covariance of edge differences. Use edge zero as projective pivot. A bare graph at $h=3,4$ contributes
$$
 \frac{\epsilon}{|\operatorname{Aut}|}
 \int_{t_0=1}\!\prod_{e>0} dt_e\,
 \frac{\prod_v A_v}{(4\pi)^{\ell/2}U^2\sqrt S}\,
 \mathbb E_b\!\left[
 W_{L,4-h}\,
 \operatorname{Wick}_H\det
 \binom{C_0\operatorname{diag}(m)}{K}_{\widehat 0}\right] .       \tag{1}
$$
The hat deletes column zero. No additional factorial occurs.

To fix $\epsilon$, complete $D$ by signed chord columns $R$ so that $CR=1_h$. Let $P$ be the sign taking the list of probe heads in label order followed by all bulk flags to edge pairs (tail, head) followed by $p,q$. Then
$$
 \epsilon=P\det[D,R]\,
 (-1)^{\binom{N+1}{2}+NE+\binom h2+\ell+1+\binom L2+L-2}.
$$
Here are the sign and scale checks. In the [component argument](path-heat.md#heat-numerator-and-orientation) let $v$ count vertices with three odd masks. There are $N+2v$ odd bulk masks and $L-2$ odd probe masks, hence $h+v$ odd edge pairs. In addition to the ordinary permutation sign, the coefficient versus form correction has exponent
$$
 (h+v)+\binom L2-1+N(L+1)+3\binom N2+v
       +N(L-2)+\binom{L-2}2
 = h+\binom{N+1}2\pmod 2 .
$$
For increasing time permutation $\pi$ the ordinary sign is $P(-1)^{\binom L2}\operatorname{sgn}\pi$. Moving bulk columns first, eliminating them and grouping by coordinate gives $(-1)^{NE+\binom h2}\det[D,R]$. Adding the radial column in position zero replaces the real entry by $Bb/2$ before scaling, and kills both holomorphic entries of that column. Any pairing on that column vanishes by symmetry of $dM$ in the skew row pair. Expanding along it and the interior times gives $(-1)^\ell$ times the determinant of $b$ followed by the interior variations, which is $-\operatorname{sgn}\pi$ at separation one. Finally the coupling and Wilson expansion supply $(-1)^{h+L-2}$.

With original times $\lambda t_e$ the radial factor is $1/(2\lambda)$, the remaining real rows cost $\lambda^{-\ell/2}$ after scaling probe times by $1/\sqrt\lambda$, and the remaining constant is $(4\pi)^{-h/2}$ as in the [path calculation](path-heat.md#measure-and-order-sum). The measure in scale and $L-2$ interior times becomes $d^{L-1}b$ by the same radial Jacobian. Normalizing the Gaussian gives (1).

## Absolute convergence and census

For a proper nonempty set $J$ of short edges put $s=|J|$. Let $h_J,\ell_J$ count cycles supported there in the folded and internal graphs. Write $r_J$ and $r^0_J$ for the ranks of columns on $J$ of $C$ and $C_0$. Choosing a pivot outside $J$ shows that
$$
 s>2r_J+r^0_J
$$
forces zero by the column rank of (1). The same bound before the radial expansion follows by the radial identity. The replay checks every subset. Each graph passing the bound has a nonzero mean determinant at the recorded positive point before applying $W$ or summing orders.

| $h$ | $L$ | Candidates | Passing the bound |
|---:|---:|---:|---:|
| 3 | 2 | 9 | 7 |
| 3 | 3 | 6 | 6 |
| 3 | 4 | 1 | 1 |
| 4 | 2 | 70 | 44 |
| 4 | 3 | 42 | 37 |
| 4 | 4 | 15 | 13 |
| 4 | 5 | 1 | 1 |

Order times by size with largest one. In the variable given by the ratio of consecutive times, with $J$ the shorter prefix, the log-measure exponent is bounded below by
$$
 s-2h_J-\ell_J/2-r_J^0/2.
$$
Indeed greedy spanning trees bound $U,S$ below by chord monomials with these cycle counts. The currents are bounded by the tree averages. Each real row selection uses independent $C_0$ columns. Gaussian moments and absolute pairings cost at most $t_e^{-1/2}$ per such column, since
$$
 M^{-1}B g B^{\mathsf T}M^{-1}\le M^{-1},\qquad
 C_{\cdot e}^{\mathsf T}M^{-1} C_{\cdot e}\le 1/t_e .
$$
All lower bounds are positive except on an internal four-cycle at $h=4,L=2$, using all three real columns there. At least one column then carries a mean. The means obey zero voltage around the square. Their absolute currents on the square are bounded by a fixed multiple of the sum of the incident outside absolute currents, by conservation and the positive resistance average fixing the circulation. Thus that column costs at most the inverse square root of the next larger time in moments. This gains $1/2$ in the exceptional ratio. The [finite replay](interval_four.log) checks the improved strict bounds and compares the determinant of means with direct flag-mask sums at 962 ordered points. This also justifies removing upper heat windows after rescaling at separated endpoints.

## Two probes at four loops

For $h=4,L=2$ let $v=C^{\mathsf T}\operatorname{adj}(M) B$ and $k=C^{\mathsf T}\operatorname{adj}(M) C$. Expand the determinant in (1) using $UK$ in place of $K$. In each term the three real columns $i,j,l$ have product $m_i m_j m_l$. Denote the replacements by
$$
 D_3:\ v_i v_j v_l,\qquad
 P_3:\ v_i k_{jl}+v_j k_{il}+v_l k_{ij}.
$$
The projection is $[k_1,k_2]\operatorname{sgn}(b)/2$ with $k_1,k_2$ the probe momenta. Since $g=U/S$, the two moments of $|b|$ and $|b|^3$ are $2\sqrt{g/\pi}$ and $8g^{3/2}/\sqrt\pi$. Include $[k_1,k_2]$ as the ninth vertex area. Before the graph sign and divisor the projective density is
$$
 -\frac{\prod_{i=1}^{9} A_i}{2(4\pi)^2\,t_0 U^{23/2}}
 \left(\frac{P_3}{S}-\frac{2D_3}{S^2}\right).
$$
In a general projective chart divide by $t_0$ to turn the minor into the scalar density. The two separate cleared polynomials are
$$
 \widetilde P=\frac{P_3}{t_0 U^6},\qquad
 \widetilde D=\frac{D_3}{t_0 U^7}.
$$

To prove divisibility, the radial contraction of the $v$ row in $C_0$ is zero. In the paired rows it duplicates a column of $C_0$, also zero. Thus both minors are divisible by the pivot. At a generic zero of $U$ in a single edge variable use the [rank-one pole argument](../../../../../deepen/o3/higher_orders/four_loop_reduction/). The singular holomorphic rows of $K$ use at most four one-forms, the entries of $dM$ applied to the null direction. The order-zero part of $v$ uses one of these forms per real row, that of the rank-one matrix $k$ uses two per pair. With three such rows at most one singular holomorphic row remains. Taking a higher term of $v$ frees one row at cost at least one power of $U$. Taking a higher term of $k$ frees two at cost at least one. Thus the poles with $K$ are at most one for $D_3$ and two for $P_3$. This proves the displayed powers with $UK$. The degrees after division are 13 and 12 respectively for $\widetilde P,\widetilde D$.

Add one positive length $\lambda$ in series on either probe edge. Its new Kirchhoff polynomial is $U+\lambda S$. Integrating $1$ and $\lambda$ against $(U+\lambda S)^{-31/2}$ gives $2/(29 S U^{29/2})$ and $4/(29\cdot27 S^2 U^{27/2})$. Consequently the pair contribution equals
$$
 -\frac{29\epsilon}{4(4\pi)^2|\operatorname{Aut}|}
 \int\!\Omega_{13}\,
 \frac{(\widetilde P-27\lambda\widetilde D)\prod_{i=1}^{9}(U A_i)}
      {(U+\lambda S)^{31/2}} .                                  \tag{2}
$$
Here $\Omega_{13}$ is positive projective volume including $\lambda$. The numerator has degree 49. Each $U A_i$ is polynomial by the bordered Kirchhoff determinant. The two terms converge separately by the preceding sector argument for three means and for one mean with one pair. Each collected monomial therefore passes the [lowest-degree test](../../../../circuit-general/three-point-periods/). The [graph matching](interval_four.log) places all 44 terms on 29 of the fifty four-input graphs. Thus (2) uses exactly the [bulk scalar map](soft_core.md#the-two-rational-coordinates) and takes values in $\mathbb Q+\mathbb Q\pi^2$. The [total in $s^6V^2$ units](interval_distinct.md) includes both terms in (2) with their relative sign. The remaining four-cycle terms split as $37+13+1=51$ at $L=3,4,5$.

Run with python-flint, SymPy, NetworkX, a C++20 compiler and GMP.

~~~sh
python3 -IB interval_four.py | cmp - interval_four.log
python3 -IB interval_collision.py | cmp - interval_collision.log
python3 -IB interval_sp.py | cmp - interval_sp.log
python3 -IB interval_k4.py | cmp - interval_k4.log
python3 -IB interval_pairs.py | cmp - interval_pairs.log
python3 -IB interval_distinct.py | cmp - interval_distinct.log
~~~
