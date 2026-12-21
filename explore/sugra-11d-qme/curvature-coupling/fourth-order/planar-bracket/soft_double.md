# Finishing the four classes with a paired hard edge

Use the [physical cubic coefficient](soft_core.md) before $(384Vs^3/\pi)^2$. On the three-input graph the single hard mark is on edge $e$ and the other two are on $f$. The [two-pair integrals](soft_pairs.md) already include a soft mark on $e$ when that placement contributes. On $f$ a third vertical column vanishes since all three would be multiples of the same cycle column tensored with vectors in a plane. Here the soft edge $g$ differs from $e,f$.

| [Class](soft_sites.py) | $(e,f)$ | $g$ orbits | Automorphisms | Flag sign | New slots |
|---:|:---:|:---|---:|---:|---:|
| 16 | $(1,3)$ | $0,2,4,5,6,7,8$ separately | 1 | $1$ | 8 |
| 18 | $(1,4)$ | $(0,6),(2,5),(3,8),(7)$ | 2 | $1$ | 4 |
| 29 | $(0,1)$ | $(3,4),(5,7),(6,8)$ | 2 | $-1$ | 4 |
| 30 | $(0,5)$ | $(1,3),(2,4),(6,7),(8)$ | 2 | $-1$ | 6 |

In class 29 both orders on $e$ and the placement $g=2$ have zero linear and quadratic bare coefficients, by polynomial division in the [replay](soft_double.py). In the table use the orbit size divided by the three-input automorphism count. Equivalently, for each orbit sum the reciprocal four-input automorphism counts over its possible soft slots. This equality is checked on each orbit.

The placements in the table contribute
$$
 \begin{aligned}
 &\frac{13359817300927346323181740677207427753}
 {8191410620977198535644090738750579200000000}\pi^2\\
 &\quad-\frac{40230340800029480421295299643}
 {243451039571627562439060488192000000}\pi^4<0 .
 \end{aligned}
$$
Adding the [previous 86 slots](soft_pairs.md) gives
$$
 -\frac{269685799368481741622780655656149}
 {602974650053529520474353385259520000000}\pi^2
 +\frac{3998037305665663573723873}
 {88224379448963302262675865600000}\pi^4<0 .
$$
The two signs follow respectively from the lower and upper bounds $31415926535<10^{10}\pi<31415926536$ obtained in [the prism](soft_prism.md) and [paired](soft_pairs.md) calculations. This covers 108 of 200 slots, or 24 of 34 three-input classes. The remaining six prism and four bipartite classes have three distinct hard edges.

## Currents

Keep the cycle matrix $C$, determinant $U$, matrix $W$, planar momenta $P,R,Q=(q,r)$ and mark fractions of [the paired calculation](soft_pairs.md#polarizing-the-bare-polynomial). Labels $6,7,8,9$ now carry $\tau Q,P-\tau Q,R,-P-R$ at remaining fractions $a,b,c,d$, with $0<a,b<1$ independently and $1>c>d>0$. Let $s^{ij}$ be the oriented unit path from the head of edge $i$ to that of edge $j$, and put
$$
 V^{ij}=Us^{ij}-W\operatorname{diag}(T)s^{ij},\qquad
 B_i=T_fW_{if},\qquad D_i=T_e W_{ie}.
$$
The projected starting currents, with $\delta=c-d$ and $\chi=dr+\delta q$, are
$$
 \begin{aligned}
 A_i&=V^{ef}_i-bD_i,\qquad
 L_i=2V^{ge}_i-2aT_g W_{ig}+2bD_i,\\
 U y_i&=(A_i+dB_i)P-\delta B_iR+\tfrac12\tau L_i Q .
 \end{aligned}
$$
Indeed the three mean offsets on $e,f,g$ are $b(P-\tau Q),-dP+\delta R,a\tau Q$. At the head of an edge add $U,-U$ to $A_e,A_f$ respectively, and $2U,-2U$ to $L_g,L_e$ respectively. At a tail negate the three entries to get the incoming current.

For two currents use
$$
 Y_{ij}=\frac{B_iA_j-A_iB_j}{U},\qquad
 X_{ij}=\frac{A_iL_j-L_iA_j}{U},\qquad
 Z_{ij}=\frac{B_iL_j-L_iB_j}{U}.
$$
Then
$$
 U[y_i,y_j]=\delta Y_{ij}+\tfrac12\tau(rX_{ij}+\chi Z_{ij}).
$$
Use the first two incoming flags in edge order at each of the six unmarked vertices, writing $Y_v,X_v,Z_v$ for these entries. In horizontal columns use starting currents.

## Six-column determinant

Use pivot $f$. An increasing Pfaffian tuple $I=(i_1,i_2,i_3,i_4)$ excludes $f$. With $H$ the four remaining edges in increasing order the weight is
$$
 \begin{aligned}
 &\frac{\operatorname{sgn}(f,I,H)\det C_I}{U^3 T_f}\\
 &\qquad\times\big(W_{i_1i_2}W_{i_3i_4}+W_{i_1i_3}W_{i_2i_4}
                  +W_{i_1i_4}W_{i_2i_3}\big).
 \end{aligned}
$$
The two $f$ columns fill both planar slots along $c_f$, with determinant $[R,-P-R]=1$. Their quotient leaves six columns indexed from zero in the list $(g,e,H)$. The planar entries $w_j$ in these slots are $\tau Q,P-\tau Q$ followed by the four scaled currents $U y_i$. Four vertical factors of $U$ canceled from the denominator $U^7$.

For a three-element subset $J$ of the slots let $m_J$ be the determinant with first column $c_f$, followed by the three cycle columns in $J$ in list order. The coefficient of $\prod_{j\in J} w_j^1\prod_{k\notin J}w_k^2$ is
$$
 \operatorname{sgn}(J,J^c)m_Jm_{J^c}
$$
by expansion in the two groups of three rows. Express the determinant as a linear combination of products of three brackets with pairings
$$
 (01,23,45),\quad (01,25,34),\quad (03,12,45),\quad
 (05,12,34),\quad (05,14,23).
$$
In a pairing the same coefficient is the product of $\mathbf1_{i\in J}-\mathbf1_{j\in J}$ over its pairs $ij$. The replay solves five independent rows of this integer system with determinant of absolute value one and checks all twenty rows. Both sides have exactly three entries in each planar coordinate. This verifies the expansion even if an edge label repeats.

For the vertical entries $w_0,w_1$ and the horizontal entries use
$$
 \begin{aligned}
 {}[w_0,w_1]&=-\tau r,\\
 {}[w_0,Uy_i]&=-\tau(rA_i+\chi B_i),\\
 {}[w_1,Uy_i]&=-\delta B_i+\tfrac12\tau\big(r(2A_i+L_i)+2\chi B_i\big),\\
 {}[Uy_i,Uy_j]&=U\left(\delta Y_{ij}+\tfrac12\tau(rX_{ij}+\chi Z_{ij})\right).
 \end{aligned}
$$
Write $G_0,H_0,J_0$ for the coefficients after multiplying these products by the Pfaffian weights and summing, so that the resulting polynomial through second order is
$$
 \tau\delta^2rG_0+\tfrac12\tau^2\delta r(rH_0+\chi J_0).
$$
The putative $\tau\delta^2\chi$ and $\tau^2\delta\chi^2$ coefficients vanish by exact polynomial calculation at the midpoint. Every bracket product contains at least one horizontal pair, so one $U$ cancels before accumulation. Division by $T_fU^2$ is exact after accumulation. The bare numerator $4U^{11/2}D$ in the original lengths has the **negative** of this orientation in all four classes, as fixed by comparison at nonzero rational data for every nonvanishing placement.

## The integral

The soft area and the vertical soft column both start at first order in $\tau$. Hence only one further derivative enters. The only dependence on $a$ is affine through $L$, and the $a$ integral is exactly evaluation at $1/2$.

After multiplying the six unmarked areas, the three polynomials $\mathcal P,\mathcal R,\mathcal T$ are obtained by starting at $(G_0,H_0,J_0)$ and applying, at each vertex $v$,
$$
 (p,h,j)\longmapsto (pY_v,\ hY_v+pX_v,\ jY_v+pZ_v).
$$
The scaled soft area is $\tau S$, with $S=-rA_g-\chi B_g$. For the other three scaled areas the values and twice the derivatives at zero are
$$
 \begin{aligned}
 &(-\delta B_e,\ -A_f-dB_f,\ A_f+cB_f-U),\\
 &\big(r(2A_e+L_e)+2\chi B_e,\ -q L_f,\ (q-r)L_f\big).
 \end{aligned}
$$
Write $M,2\dot M$ for the corresponding value and twice the derivative of their product. With $P_{\rm flag}$ the table sign, the numerator for one placement is
$$
 \begin{aligned}
 -\frac{P_{\rm flag}}{4|\operatorname{Aut}\Gamma|}
 \sum_{\substack{Q\\\mathrm{cyclic\ orders}}}
 rS\Big\{&\delta^8\mathcal P
       \big(2\dot M+8(2q-r)M\big)\\
 &+\delta^7(r\mathcal R+\chi\mathcal T)M\Big\}.
 \end{aligned}                                                    \tag{1}
$$
Here $\Gamma$ is the three-input graph. The [centering correction](soft_pairs.md#centering-and-the-two-orders-of-a-pair) has doubled with the derivatives. The factor two from odd hard orders cancels this doubling.

The moment of $b^i c^j d^k$ is $1/((i+1)(k+1)(j+k+2))$. The three polynomials have degree at most eight in $b$ at the midpoint. Collecting the moments in (1) leaves 89 quartic weights of common denominator $9989179200$ before the displayed sign and divisor. For the monomial with length powers $k_i$ restore the Jacobian $T_eT_f^2T_g$ by using
$$
 \alpha_i=k_i+1+\mathbf1_{i=e}+2\mathbf1_{i=f}+\mathbf1_{i=g},
 \qquad \sum_{\substack{i\\\mathrm{core\ edges}}}\alpha_i=62 .
$$
Collect $T_g$ into each numerator before summing placements of a class. The $T_f$ powers remain eight through twelve. The [same scalar formulas](soft_pairs.md#scalar-integration-and-controls) apply. For the bipartite core each simultaneous column permutation of the three rows relabels the three terminals.

The [replay](soft_double.py) verifies 81 bare and area comparisons and 27 alternating six-assignment comparisons at $a=3/7$. For each placement representative it also interpolates the three polynomials at fixed lengths, then integrates (1) directly before the expansion by powers of $T_f$. Both bipartite orderings are checked against the individual period map. The [receipt](soft_double.log) counts 41,595,032 monomials and includes the four contributions after sign and automorphism division.

~~~sh
python3 -IB soft_double.py | cmp - soft_double.log
~~~
