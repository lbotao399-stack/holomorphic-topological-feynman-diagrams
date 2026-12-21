# Three hard edges meeting at one vertex

[Class 33](soft_sites.py) has only one graph and soft-slot choice, graph 45 with label 9 soft. Its [physical cubic coefficient](soft_core.md) before $(384Vs^3/\pi)^2$ is
$$
 \frac{106395780135134967132992971327843}
 {24426056425779552334030519078800000000}\pi^2
 -\frac{41009791765230679811888467}
 {92921510762218292892401664000000}\pi^4<0 .
$$
Adding the [previous 24 classes](soft_double.md) gives
$$
 \frac{210964069204244886562937606852407}
 {53974712920392668073151837555200000000}\pi^2
 -\frac{15897123068501776752691455529}
 {40142092649278302529517518848000000}\pi^4<0 .
$$
For both signs substitute the lower bound on $\pi$ given by twelve and five terms respectively in the alternating series for $16\arctan(1/5)-4\arctan(1/239)$. These 25 classes cover 109 of 200 slots. The [last nine classes](soft_distinct.md) give the full sum.

## A common position factor

Take the core edges in order $01,03,05,12,14,23,25,34,45$, oriented as written and numbered from zero. Use the [cycle matrix and projected inverse](soft_pairs.md#polarizing-the-bare-polynomial) $C,W$ with $U$ the cycle determinant. The three marks, at absolute distances $X_i$ from vertex zero on edges $i=0,1,2$, carry the momenta
$$
 P_0=(1,0),\qquad P_1=(0,1),\qquad P_2=(-1,-1)
$$
at zero soft momentum. Choose the variation $P_0-\tau Q$ with $Q=(q,r)$ in the [three-velocity orbit](soft_pairs.md#centering-and-the-two-orders-of-a-pair). The soft mark on edge 3 carries $\tau Q$. Use its midpoint by the [affine dependence](soft_sites.md#derivation). Define
$$
 \begin{aligned}
 A_i&=W_{i0} X_0-W_{i2} X_2,\qquad
 B_i=W_{i1} X_1-W_{i2} X_2,\\
 L_i&=2(T_0-X_0)W_{i0}+T_3 W_{i3}.
 \end{aligned}
$$
At order zero take the particular current $-P_i$ from vertex zero to each mark. In the variation add $-\tau Q$ from mark zero to vertex 1 and then to the soft mark. Subtracting the cycle projection gives the scaled horizontal entries
$$
 (A_i,B_i)+\tfrac12\tau L_i Q,\qquad i\ne 0 ,
$$
using the head currents with pivot zero. At order zero the scaled entry on edge zero at its head is also $(A_0,B_0)$.

Write $Z_v$ for $U$ times the incoming area at each of the nine nonsoft vertices at order zero. Use the first two flags in edge order. At vertex zero the incoming entries are $UP_i-(A_i,B_i)$, and at mark $6+i$ one has $Z_{6+i}=[P_i,(A_i,B_i)]$. The soft area times $U$ is $\tau S_Q$ with $S_Q=qB_3-rA_3$.

The cycle columns at vertex zero add to zero. Thus $W_{i0}+W_{i1}+W_{i2}=0$, giving
$$
 \begin{aligned}
 H&=X_0 X_1+X_1 X_2+X_2 X_0,\\
 A_i B_j-B_i A_j&=H(W_{i0}W_{j1}-W_{i1}W_{j0}).
 \end{aligned}
$$
Consequently $Z_1,\ldots,Z_5$ each have a factor $H$. Let $D_o=\prod_{v=1}^5(Z_v/H)$. The [replay](soft_common.py) checks that $D_o$ is a polynomial of degree ten in $T_3,\ldots,T_8$ alone.

## The additional factor in the bare numerator

Write $I=(i_1,i_2,i_3,i_4)$ for the increasing Pfaffian columns in edges 1 through 8 and $J$ for their increasing complement there. As in [the six-column calculation](soft_double.md#six-column-determinant) take the weight
$$
 \operatorname{sgn}(0,I,J)\det C_I
 \big(W_{i_1i_2}W_{i_3i_4}+W_{i_1i_3}W_{i_2i_4}
      +W_{i_1i_4}W_{i_2i_3}\big) .
$$
After extracting the explicit soft power $\tau$, form the eight-column determinant. Its columns are planar entries tensored with the corresponding cycle columns, in the order $(0,1,2,3,J)$. The first four planar entries are $P_0-\tau Q,P_1,P_2,Q$ and the last four are the scaled horizontal entries above. Divide the weighted sum by $U^3 T_0$. This is the cleared bare density $4U^{11/2}D$ divided by $\tau$, with orientation fixed by the direct check.

For the determinant use the fourteen noncrossing pairings of eight positions, multiplying four planar brackets for each pairing. The replay matches the coefficient on every choice of four first-coordinate slots, all seventy equations, using a fourteen-row minor of determinant of absolute value one. The unique noncrossing pairing joining each vertical to a horizontal has coefficient zero. Indeed only it can contribute when the four vertical slots all use the first coordinate, and $\det(c_0,c_1,c_2,c_3)=0$. Hence every surviving pairing contains a horizontal bracket divisible by $U$.

Write $D_Q$ for twice the coefficient of $\tau^2$ in $4U^{11/2}D$. The computation takes the derivative of each bracket product after extracting $\tau$, divides by $U^2 T_0$ after canceling one $U$, and verifies the polynomial identities
$$
 [\tau](4U^{11/2}D)=0,\qquad H\mid D_Q .
$$
In particular no centering correction or derivative of the nine other areas enters. Define
$$
 G=\sum_{\substack{Q\\\mathrm{cyclic\ orders}}}
 S_Q\frac{D_Q}{H}.
$$
The graph flag sign and the sign for placing the soft label last are both negative. The odd hard orders cancel the divisor two in the quadratic Taylor coefficient. The three-input automorphism count is twelve, with six equivalent soft edges. Equivalently the four-input graph has two automorphisms, both fixing label 9. Including the Pfaffian divisor four and the soft fraction Jacobian gives the integral
$$
 \frac18\int \frac{\Omega(T)\, T_3 D_o}{U^{31/2}}
 \int_{0<X_i<T_i}
 H^6 G Z_0 Z_6 Z_7 Z_8\,dX_0\,dX_1\,dX_2 .
$$
Here $\Omega(T)$ is positive projective volume in the nine lengths.

## Exact moments

Expand $G Z_0 Z_6 Z_7 Z_8$ by powers $X^k$ first. Its 70 position coefficients contain 16,138,280 length monomials. Each receives the weight
$$
 \sum_{\substack{h_0+h_1+h_2=6\\h_i\ge0\ \mathrm{trinomial\ terms}}}
 \frac{6!}{h_0!h_1!h_2!}
 \prod_{i=0}^2 \frac{T_i^{k_i+7-h_i}}{k_i+7-h_i},
$$
where $h_i$ counts the factors of $H$ omitting $X_i$. After removing $T_0T_1T_2$, these terms have degree 39 with common denominator $5867769600$. Store eight powers, restoring the ninth by homogeneity.

In the bipartite scalar use index rows $(0,1,2),(3,5,6),(4,7,8)$. Sort the three powers on the first row and simultaneously permute the other two rows' columns, including $T_3$ before the permutation. The still unmultiplied $D_o$ is alternating in these columns, checked on all six permutations. Apply the sign before multiplying it back. This gives 137 first-row triples and 4,931,775 monomials. Apply [the bipartite scalar formula](soft_pairs.md#scalar-integration-and-controls) with indices equal to powers plus one, restoring the three removed lengths.

The [receipt](soft_common.log) includes the bare and area checks and the three direct alternating checks in thirteen lengths. At fixed lengths the replay also computes the three position moments by direct expansion, checks the column sorting by summing over six permuted evaluations, and compares both channels of a scalar against [the individual map](soft_core.py).

~~~sh
python3 -IB soft_common.py | cmp - soft_common.log
~~~
