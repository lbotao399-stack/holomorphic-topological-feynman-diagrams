# The three four-loop graphs with two pairs of marks

Use the [physical cubic coefficient](soft_core.md) for $F(x)=x$, before $(384Vs^3/\pi)^2$. In the [four-input census](../../../../../deepen/o3/higher_orders/four-loop-graphs.json) the marks $6,7$ lie on core edge $e$, and $8,9$ on $f$. The flag sign is the shuffle from edge order to the incoming flag triples.

| Graph | Core | $(e,f)$ | Flag sign | Automorphisms | [Three-input class](soft_sites.py) |
|---:|:---|:---:|---:|---:|---:|
| 32 | prism | $(1,3)$ | $1$ | 2 | 16 |
| 35 | prism | $(1,4)$ | $1$ | 4 | 18 |
| 42 | $K_{3,3}$ | $(0,5)$ | $-1$ | 4 | 30 |

Together these graphs contribute
$$
 \begin{aligned}
 &-\frac{32807812273070554619195453212074861473}
 {8191410620977198535644090738750579200000000}\pi^2\\
 &\quad+\frac{790351781472952503874417900093}
 {1947608316573020499512483905536000000}\pi^4<0.
 \end{aligned}
$$
Adding the [previous twenty three-input classes](soft_prism.md) gives
$$
 \begin{aligned}
 &-\frac{500691143686710905386094584832241527}
 {240923841793447015754237962904428800000000}\pi^2\\
 &\quad+\frac{3280815189568971262400403768317}
 {15580866532584163996099871244288000000}\pi^4<0 .
 \end{aligned}
$$
For both signs use $10^{10}\pi<31415926536$ by taking nine and four terms in the alternating series in $16\arctan(1/5)-4\arctan(1/239)$. The combined sum covers 86 of 200 graph and soft-slot choices. The three classes in the table still require soft placements on other edges.

## Centering and the two orders of a pair

Use $P=(1,0)$ and $R=(0,1)$. Give the soft input and its partner on $e$ the momenta $\tau Q,P-\tau Q$, respectively, and use $R,-P-R$ on $f$. The three cyclic hard orders give $Q=(q,r)$ in $\{(-2,-1),(1,-1),(1,2)\}$. Let $a,b$ be the fractions of edge $e$ remaining from the soft mark and its partner to the head. On $f$ use remaining fractions $1>c>d>0$. Put
$$
 x=a-b,\qquad \delta=c-d,\qquad
 \chi=dr+\delta q,\qquad u=\mathbf1_{a<b}.
$$
Both $a,b$ run from zero to one. When their order reverses, the assignment sign and the determinant of their two vertical columns change sign together.

To center the hard triple, apply $L=I+\tau Q(2/3,-1/3)$ to the chosen family at $\tau/\det L$. Indeed
$$
 \det L=1+\tau(2q-r)/3,\qquad
 LQ=(\det L)Q,\qquad
 LP=P+2\tau Q/3,\qquad LR=R-\tau Q/3 .
$$
Each hard momentum now has the common shift $-\tau Q/3$. The determinant weight is fourteen. Hence the cubic coefficient in this family must include $4(2q-r)$ times its quadratic coefficient, since $(14-2)/3=4$. The [alternating centered quadratic vanishes](soft_k4.md#the-ten-areas-and-the-soft-extraction), so the resulting alternating cubic is the physical one. The three odd hard orders supply a factor two, and the automorphism interchanging $(6,7)$ with $(8,9)$ supplies another two after integration. These cancel the Pfaffian divisor four. The flag sign and the automorphism divisor in the table remain.

## Polarizing the bare polynomial

Take the positive cycle matrix $C$ of the core in the census edge order and write $c_i$ for its columns. With total lengths $T_i$ put
$$
 G=C\operatorname{diag}(T)C^{\mathsf T},\qquad
 U=\det G,\qquad
 W=C^{\mathsf T}\operatorname{adj}(G)C .
$$
For the particular unit flow $s$ along a path from the head of $e$ to the head of $f$ let
$$
 B_i=T_f W_{if},\qquad D_i=T_e W_{ie},\qquad
 A_i=U s_i-\sum_{\substack{j\\\mathrm{core\ edges}}}W_{ij}T_js_j-bD_i .
$$
Projection off the cycles gives the starting current $y_i$,
$$
 U y_i=(A_i+d B_i)P-\delta B_iR-\tau x D_i Q .
$$
Indeed the offsets of the mean from the starting current on $e,f$ are $bP+\tau xQ$ and $-dP+\delta R$. At an unmarked vertex use incoming currents. At the heads of $e,f$ first add $U,-U$ respectively to $A_e,A_f$. At a tail negate all three entries $A_i,B_i,D_i$.

For a pair of currents $i,j$ write
$$
 Y_{ij}=\frac{B_iA_j-A_iB_j}{U},\qquad
 X_{ij}=\frac{D_iA_j-A_iD_j}{U},\qquad
 Z_{ij}=\partial_bY_{ij}=\frac{D_iB_j-B_iD_j}{U}.
$$
Their area times $U$ is
$$
 U[y_i,y_j]=\delta Y_{ij}+\tau x(rX_{ij}+\chi Z_{ij}) .
$$
For each of the six unmarked vertices $v$ take the first two incoming flags in edge order, giving $Y_v,X_v,Z_v$.

In the Pfaffian expansion take $e$ for the projective pivot. For each increasing four-tuple $I=(i_1,i_2,i_3,i_4)$ excluding $e$ and containing $f$, let $H=(i,j,k,l)$ be the remaining edges in increasing order. Put
$$
 \begin{aligned}
 w_I&=\frac{\operatorname{sgn}(e,I,H)\det C_I}{U T_e}
 \big(W_{i_1 i_2}W_{i_3 i_4}+W_{i_1 i_3}W_{i_2 i_4}
                         +W_{i_1 i_4}W_{i_2 i_3}\big),\\
 m_{ij}&=\det(c_e,c_f,c_i,c_j),\\
 G_0&=\sum_{\substack{I\\\mathrm{Pfaffian\ columns}}}
 w_I\left(m_{ij}m_{kl}Y_{ik}Y_{jl}-m_{ik}m_{jl}Y_{ij}Y_{kl}\right).
 \end{aligned}
$$
Here use starting currents on $H$. Let $H_0$ be the derivative of this quadratic expression under $Y\mapsto Y+tX$ at $t=0$. The derivative under $Y\mapsto Y+tZ$ is $G_0'=\partial_b G_0$. With $D$ the bare projective density in the original thirteen lengths, one obtains
$$
 4U^{11/2}D=
 \tau r\delta^2 G_0+
 \tau^2 r x\delta\,(rH_0+\chi G_0')\pmod{\tau^3}.
 \tag{1}
$$

To derive (1), the vertical columns of the four marks are the cycle columns tensored with their momenta, each multiplied by its total length. Their length factors give the positive Jacobian $T_e^2T_f^2$, accounted for separately. Both planar slots of $c_e,c_f$ are occupied, so a horizontal column on $f$ would vanish and the remaining cycle directions form a two-dimensional quotient. In a horizontal time column one may subtract the vertical contributions to its mean current, leaving its starting current. The determinant in the quotient expands by the two planar coordinates. In terms of the projected minors, collecting the two brackets gives the displayed difference in $G_0$ by the Plücker identity. The vertical determinants give $[\tau Q,P-\tau Q][R,-P-R]=-\tau r$. The remaining orientation is a constant sign, fixed on each graph by the nonzero [thirteen-edge check](soft_pairs.py). In the [cleared density](soft_core.md#the-remaining-polynomial) the four vertical columns supply $U^4$, the two horizontal brackets supply $U^2$ and the denominator is $T_e U^7$. This leaves the denominator of $w_I$. Expanding the two horizontal brackets now gives (1).

## Four fractional integrals

Multiplication by the six unmarked areas gives the polynomials
$$
 \mathcal P=G_0\prod_v Y_v,\qquad
 \mathcal R=H_0\prod_v Y_v+
 G_0\sum_{\substack{v\\\mathrm{unmarked\ vertices}}}
 X_v\prod_{w\ne v}Y_w ,
$$
of degrees at most eight and seven in $b$. Write $A=A_e(0),\ F=A_f(0)$ for the values at $b=0$. The scaled soft area is $\tau S$ with
$$
 S=-r(A-bD_e+uU)-\chi B_e.
$$
The scaled areas of the other marks at zero and their derivatives in $\tau$ are
$$
 \begin{aligned}
 &(-\delta B_e,\ -F+bD_f-dB_f,\ F-bD_f+cB_f-U),\\
 &\big(r(A-bD_e+(1-u)U-xD_e)+\chi B_e,\ xD_f q,\ xD_f(r-q)\big).
 \end{aligned}
$$
These follow from $-U[y,p]$ at a mark of momentum $p$ with incident current $y$. For their product write $M,\dot M$ for its value and derivative at zero. The cubic numerator before the table factors and Jacobian is
$$
 \sum_{\substack{Q\\\mathrm{cyclic\ orders}}}r S
 \left\{\delta^8\mathcal P\big(\dot M+4(2q-r)M\big)
 +x\delta^7(\chi\mathcal P'+r\mathcal R)M\right\}.
 \tag{2}
$$
On each ordering region the moment of $a^i b^j c^k d^h$ is
$$
 \frac{1}{(i+j+2)(h+1)(k+h+2)}
 \begin{cases}
 1/(j+1)&u=0,\\
 1/(i+1)&u=1 .
 \end{cases}
$$
After these moments the coefficients of the $b$ powers of $\mathcal P,\mathcal R$ carry 81 distinct quartic monomials in $(A,F,B_e,B_f,D_e,D_f,U)$, with common denominator $19978358400$.

## Scalar integration and controls

The numerator integrated over the fractions has degree 49 in the nine lengths. Its powers of $T_f$ range from eight to twelve. For a monomial of powers $k_i$ restore the Jacobian by using
$$
 \alpha_i=k_i+1+2\mathbf1_{i\in\{e,f\}},\qquad
 \sum_{\substack{i\\\mathrm{core\ edges}}}\alpha_i=62 .
$$
In a fixed $T_f$ power the replay stores seven exponents and recovers $k_e$ by homogeneity. It uses the [three-point scalar formula](../../../../circuit-general/three-point-periods/) at pole $31/2$.

* For the prism the integer stars have index rows $(1,2,5),(4,3,8)$ in the core ordering. The three direct powers $\alpha_0,\alpha_6,\alpha_7$ act on distances $d_2,d_1,d_0$, respectively, each giving $(\alpha_i-1)!$ times its distance to power $-2\alpha_i$.
* For $K_{3,3}$ use rows $(0,3,4),(1,5,7),(2,6,8)$ with position powers $31/2-\alpha_i$. Transposing the three-by-three array interchanges the two vertex sets, so either orientation gives the same scalar. Row permutations relabel the integrated vertices.

Collect the Laurent products at perimeter two before taking the [angular moments](soft_prism.md#a-shifted-three-point-integral). The replay checks that the resulting distance exponents are all greater than $-31$. The [absolute convergence argument](soft_core.md#the-two-rational-coordinates) applies to the scalar expansion before grouping.

The [replay](soft_pairs.py) compares both bare coefficients and all ten area factors at each of three velocities per graph with the original thirteen-edge formula. It then checks both soft orders against the six hard permutations per order. At fixed $T$ a separate calculation interpolates $\mathcal P,\mathcal R$, expands (2) before taking moments, and checks the sum of all five powers of $T_f$. One scalar per graph is also compared in both rational channels against [the individual period map](soft_core.py). Across 33,775,472 monomials the [receipt](soft_pairs.log) records the three contributions with the flag and automorphism factors included.

~~~sh
python3 -IB soft_pairs.py | cmp - soft_pairs.log
~~~
