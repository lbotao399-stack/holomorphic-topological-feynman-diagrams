# Wilson pairs with three distinct marked edges

The last 31 graphs in the [two-probe interval](interval_four.md#two-probes-at-four-loops) contribute
$$
 \frac{24131151565446707265424128305588147471928180973}
 {106914401925345205085003853344788687500000}
 -\frac{15405793221599039096653147758043785457}
 {673661880466402365199613952000000}\,\pi^2
$$
to the coefficient of $s^6V^2$ at $[p,q]=1$. Adding the [series-parallel](interval_sp.md), [tetrahedral](interval_k4.md) and [same-edge](interval_pairs.md) values gives the complete $h=4,L=2$ shift
$$
 \frac{2631774292901588899113296357848314912875694859}
 {11254147571088968956316195088925125000000}
 -\frac{47885002831025095385706387509621044871}
 {2020985641399207095598841856000000}\,\pi^2 .
$$

## The two Wick terms

Edge $e$ carries the Wilson root and $f,g$ the ghosts. Their respective remaining fractions $b,c,d$ range independently in $(0,1)$. The [graph numbers](interval_four.md#two-probes-at-four-loops) refer to the extension with two marks on $e$. In the table the coefficient includes orientation, distinct exchanges of the ghosts and automorphism division at fixed ghosts.

| Core | Graph numbers | Coefficient |
|:---|:---|---:|
| Prism | 11, 12, 28, 34 | $1$ |
| Prism | 13, 15, 16, 17, 27, 29, 30, 31, 33 | $2$ |
| Prism | 14 | $1/2$ |
| $K_{3,3}$ | 39, 43 | $-1$ |
| $K_{3,3}$ | 40, 41 | $-2$ |
| $K_{3,3}$ | 44 | $-1/2$ |

Use the [core matrix and projected paths](soft_double.md#currents) $C,W,V^{ij}$, total lengths $T_i$ and determinant $U$. The determinant-one cyclic labelling puts $P=(1,0),R=(0,1),-P-R$ at the three respective marks. The starting current times $U$ on edge $i$ has components
$$
 A_i=V_i^{eg}-bT_eW_{ie}+dT_gW_{ig},\qquad
 B_i=V_i^{fg}-cT_fW_{if}+dT_gW_{ig}.
$$
At an unmarked vertex take the first two incoming flags in edge order. Negate the components at a tail. At a head add $U$ times any momentum on that edge. For the two incoming pairs the scaled area is $(A_iB_j-B_iA_j)/U$. The scaled areas at the three marks are
$$
 B_e,\qquad -A_f,\qquad A_g-B_g.
$$
Write $Z$ for the product of these nine scaled areas.

Use pivot $e$. For the real columns $I=(x,y,z)$ in increasing order, let $J$ be the five remaining edges in increasing order. Form eight columns with cycle part taken in order $(e,f,g,J)$ and planar part
$$
 P,\quad R,\quad -P-R,\quad (A_j,B_j)_{j\in J}.
$$
The horizontal columns use the starting currents, since pieces from the offsets can be removed by subtracting vertical columns. Divide the determinant of the eight tensor products in coordinate-major order by $U$ and multiply by $\operatorname{sgn}(e,I,J)\det C_{e,I}$ to obtain $F_I$. In the [fourteen-pairing expansion](soft_common.md#the-additional-factor-in-the-bare-numerator), at least one bracket in each product uses two horizontal columns, hence supplies this $U$. The three vertical columns have already removed $U^3$. This gives
$$
 \begin{aligned}
 \widetilde D&=
 \sum_{\substack{I\ \mathrm{real\ columns}}} F_I
 \frac{W_{xe}W_{ye}W_{ze}}{T_e U^3},\\
 \widetilde P&=
 \sum_{\substack{I\ \mathrm{real\ columns}}} F_I
 \frac{W_{xe}W_{yz}+W_{ye}W_{xz}+W_{ze}W_{xy}}{T_e U^2}.
 \end{aligned}
$$
The two divisions after summation are exact. The common orientation of both terms follows from comparison with the signed twelve-edge formula at two nonzero points per representative.

## Exact moments

For $B=T_e\partial_{T_e}U/U$ the density before the table coefficient is
$$
 \frac{T_eT_fT_g Z}{(4\pi)^2 U^{31/2}}
 \left( \frac{T_e^2\widetilde D}{B^2}
              -\frac{T_e\widetilde P}{2B}\right).
$$
Use the [root beta law](interval_k4.md#conditioning-one-edge). For a monomial of $Z\widetilde D$ or $Z\widetilde P$ store the eight powers $m_i$ with $i\ne e$. Both degrees after the explicit length factors are $53$. Hence the full root exponent is $k=51-\sum_{\substack{i\ne e\\\text{core edges}}}m_i$, and
$$
 \alpha_e=k+1,\qquad
 \alpha_i=m_i+1+\mathbf1_{i\in\{f,g\}}\quad(i\ne e).
$$
The scalar weights after removing $29/(64\pi^2)$ are $27/(k(k-1))$ and $-1/k$ respectively.

The [three-tail calculation](interval_tails.cpp) multiplies four areas into the cleared determinant. For each remaining length monomial let $v_{ijk}$ denote its coefficients in $b^ic^jd^k$. Store its moments against every possible remaining tail power $(l,m,n)$,
$$
 \sum_{\substack{i,j,k\ \mathrm{tail\ powers}}}
 \frac{v_{ijk}}{(i+l+1)(j+m+1)(k+n+1)} .
$$
This is three successive integer matrix products after clearing the denominators. Multiplying a subsequent area by its term of tail powers $(u,v,w)$ takes the moments at $(l+u,m+v,n+w)$. The ranges shrink with each remaining area. At the last step only the constant moment is needed. Each addition and moment pass has an absolute integer bound. If the bound for a stored array exceeds signed 64-bit range the calculation repeats in 128 bits.

The [replay](interval_distinct.py) compares both outputs on each graph with direct moments in $b,c,d$ and symbolic $T_e$ at nonroot lengths $2,4,\ldots,256$ in the stored order. The [angular calculation](angular.py) applies the [prism and bipartite scalar maps](soft_pairs.md#scalar-integration-and-controls). Both are independently checked against the individual period at $(6,7,8,7,6,7,7,7,7)$. The [receipt](interval_distinct.log) has 540,231,255 monomials before scalar grouping. Individual entries are in $\eta^4$ units. The conversion to $s^6V^2$ multiplies by $1536^2$.

Use a C++20 compiler with 128-bit integers, GMP, python-flint, NetworkX and SymPy.

~~~sh
python3 -IB interval_distinct.py | cmp - interval_distinct.log
~~~
