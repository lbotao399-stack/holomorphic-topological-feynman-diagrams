# Three internal cycles on one side of a two-link cut

This calculation covers the right fragment of **69** six-loop targets with a two-link cut, four distinct marked paths and a simple completed six-vertex side. Its outputs are the exact signed local forms and two determinant cancellations before scalar integration. The [verifier](local.py) works on [the stream after the original diamonds](../diamonds/README.md#replay), testing the digest first. It removes each candidate pair of links, requires two internal marks on each component of sizes four and six and matches the larger component to one of three templates. The seven cases with a parallel closing edge belong to [a separate calculation](parallel.md).

## Ordering and slots

Use sockets $0,1$ in the right fragment. All eight edges go from smaller to larger endpoint in these **local labels**, in the following order.

| Template | Completed graph | Eight ordered edges | First permutation to standard scalar order |
|---|---|---|---|
| h | Prism with triangle edge removed | 02, 03, 12, 14, 25, 34, 35, 45 | 0, 2, 8, 6, 7, 5, 4, 1, 3 |
| v | Prism with vertical edge removed | 02, 03, 14, 15, 23, 24, 35, 45 | 0, 1, 4, 2, 3, 7, 8, 5, 6 |
| k | Complete bipartite on two triples | 04, 05, 12, 13, 24, 25, 34, 35 | 0, 1, 8, 4, 5, 2, 6, 7, 3 |

The new closing edge $01$ occupies position 8. The [receipt](local.json) contains all 12, 12 and 72 permutations to the [standard scalar orders](../../../circuit-general/cores/cores.py). Apply a permutation by reading the local exponent vector at its nine entries. Among all graph matches choose the lexicographically least tuple comprising the template and ordered marked indices $i<j$, the eight directed edges in original labels, the two original external slots and the socket pair. These are exactly the four values returned by `geometry(index)`. A slot is the vertex number minus 10. All 69 targets reduce to 19 choices of template and marked indices.

Let $t_e$ denote the total resistance on local edge $e$ and $r,s$ the downstream fractions for $i,j$ respectively. The split lengths on the first marked path are $t_i(1-r),t_i r$, in that order, and likewise on the second. Ordered segment coordinates follow the edge order, with both segments adjacent. To put the fractions after the eight totals, $r$ crosses $7-i$ totals and $s$ crosses $7-j$. Thus the sign converting the original local segment coefficient to the total-then-tail coefficient after dividing by the positive Jacobian $t_i t_j$ is $(-1)^{i+j}$. This is the local orientation. The permutation from the complete nineteen-segment graph and the full cycle basis sign belong to the global calculation.

## Currents and two forests

Use the frame with sources $p_2=(1,0),p_3=(-1,-1)$ at the two marks. Net outgoing internal currents at the sockets are $Y=(x,y)$ and $P-Y$ respectively, with $P=-p_2-p_3=(0,1)$. A positive injection means outgoing minus incoming edge flow. For arbitrary sources with $\delta=[p_2,P]\ne0$, where brackets denote two-column determinants, take $x=[Y,P]/\delta$ and $y=[p_2,Y]/\delta$. The voltage components $(V,W)$ below give $V p_2+W P$ in that basis. Both angular coefficients are multiplied by $\delta^3$ because the holomorphic forms contain three pairs of components.

Construct a spanning tree by scanning the eight ordered edges and adding each edge that connects distinct components. For each skipped edge, in order, take its positive direction followed by the tree path back. Write $c_e$ for the resulting three-entry row on edge $e$ and $g_e$ for its signed incidence on the tree path from socket zero to socket one. Define
$$
 C=\sum_e t_e c_e^{\mathsf T} c_e,
 \qquad k=\sum_e t_e c_e^{\mathsf T}g_e,
 \qquad B=\det C,
 \qquad M_{ef}=c_e\operatorname{adj}(C)c_f^{\mathsf T}.
$$
The crossing numerator and two-forest polynomial are
$$
 H_e=B g_e-\sum_f M_{ef}t_fg_f,
 \qquad F=\sum_e t_e H_e g_e.
$$
Indeed the crossing cycle has length $\sum t_e g_e^2$ before eliminating the internal cycles. After elimination the length is $F/B$.

For each marked path add the injected momentum to the signed tree path from its downstream endpoint to socket one. Also add that momentum times its downstream fraction on the marked path itself. Let $u_e$ be the sum of these two vector prescriptions. The source voltage numerator and the eight mean current numerators are
$$
 (V,W)=\sum_e t_e H_e u_e,
 \qquad D_e=H_eY+B u_e-\sum_f M_{ef}t_fu_f.
$$
These expressions solve the three internal voltage equations in each component. In particular the voltage from socket zero to socket one is $(FY+(V,W))/B$. The tree routes and harmonic current keep their displayed signs even when an edge was reversed relative to its census labels.

## Exterior coefficient

Use
$$
 b=\mathrm dk-\mathrm dC\,C^{-1}k,
 \qquad \Omega=\mathrm dC\,C^{-1}\wedge\mathrm dC.
$$
Let $H$ denote the wedge of the six internal voltage forms, with all three cycles in the first component followed by all three in the second component. In segment lengths their matrix column is the current tensored with $c_e^{\mathsf T}$, with cycles in that order. The two radial forms are
$$
 H\wedge(\Omega_{12}\wedge b_3-\Omega_{13}\wedge b_2+\Omega_{23}\wedge b_1),
 \qquad H\wedge b_1\wedge b_2\wedge b_3 .
$$
The subscripts here run from one to three. Radial means that contraction with the vector scaling all segment lengths gives zero, by the internal voltage equations and the displayed definitions. Omit $\mathrm dt_0$ in the chart of totals and fractions and divide the coefficient by $t_0t_it_j$. The resulting two scalars are $L/B^a$ and $Q/B^3$.

Here is the full polynomial test for these claims. Write $J(e,v)$ for a column with successive blocks $v_1c_e^{\mathsf T},v_2c_e^{\mathsf T}$. The time columns of $H$ are $J(e,D_e)/B$. The fraction columns are $t_iJ(i,p_2)$ and $t_jJ(j,p_3)$. Choose three indices $l<m<n$ from $1,\ldots,7$. Write $I$ for the ordered complement within these seven. Form
$$
 E_{lmn}=(-1)^{l+m+n-6}
 \det(c_l,c_m,c_n)
 \det\Big((J(e,D_e))_{e\in I},J(i,p_2),J(j,p_3)\Big).
$$
The first determinant uses rows and the second uses columns. The sign moves the three chosen indices past the remaining time columns. The last two columns together cross an even number of slots. Expanding $b$ and $\Omega$ gives
$$
 \begin{aligned}
 t_0 B^{6-a} L&=\sum_{l<m<n} E_{lmn}
      (M_{lm}H_n+M_{ln}H_m+M_{mn}H_l),\\
 t_0 B^4 Q&=\sum_{l<m<n} E_{lmn} H_l H_m H_n.
 \end{aligned}
$$
Each of the three mixed terms has a plus sign since the order of the one-forms changes together with the row permutation. The script verifies exact polynomial divisions over the integers. The minimal power $a$ is two on template v and on k with marked pair $(0,2)$, three elsewhere. Neither final numerator is divisible by $B$. In time variables $L,Q$ have degrees $3a-2,8$. The degree of $L$ in $x,y$ is at most two and $Q$ is independent of $x,y$. In fact changing $Y$ adds multiples of the three $b$ forms to the holomorphic rows. With one $b$ already present only two more can survive, and with all three present none can. Thus restoration of the general source frame is polynomial, including at $\delta=0$.

The independent test uses all ten actual segments in a grounded Laplacian. It computes the unit crossing and both source currents from the seven non-ground incidence columns. It obtains the second angular coefficient by a nine-row determinant and the first by summing determinants with two rows of $\mathrm dC$ and one of $b$. It omits a variable segment, includes its radial sign and the chart sign above, and checks all six polynomials at three rational points per template and placement.

## Two powers of the determinant cancel after closing the side

Homogenize $B^{3-a}L$ to a quadratic $l(z,x,y)$ by inserting $z$ in the missing degrees of $x,y$. Define $p=(F,-V,-W)$. The four polynomials below have integer coefficients.
$$
 (R_0,R_1,R_2)=\frac{\nabla l(p)}B,
 \qquad K=\frac{l(p)+3BFQ}{B^2}.
$$
They have time degrees $8,8,8,9$ and are returned by `completed(marks)`. These cancellations reduce the degrees needed in the two completed scalar integrals. In particular for scalars $A,G,U_1,U_2$ and $q=(G,U_1,U_2)$ the first coordinate of $A p+B q$ is $A F+B G$. Then
$$
 \boxed{l(Ap+Bq)+3AB(AF+BG)Q
 =B^2\big(A^2K+A(R_0G+R_1U_1+R_2U_2+3GQ)+l(q)\big).}
$$

**Proof.** Add a fourth cycle with the row $g$ and an extra resistance $\gamma$ in its diagonal entry. Its augmented metric $N$ has determinant $D=F+B\gamma$. Allow an arbitrary voltage offset giving crossing equation
$$
 Y=(B(U_1,U_2)-(V,W))/D.
$$
The mean currents obtained directly from this four-cycle system have denominator $D$ only. In $H\wedge\operatorname{Pf}(\mathrm dN\,N^{-1}\wedge\mathrm dN)$ take the coefficient containing $\mathrm d\gamma$ last, omitting $\mathrm dt_0$ and making the same radial normalization as above. No irreducible factor of $B$ can occur in its reduced denominator. Indeed $\gcd(B,F)=1$ on each of the three templates by the polynomial check, and $B$ is coprime to the individual time variables.

Subtract $C^{-1}k$ in the three internal directions from the fourth cycle, freezing that change of basis at the point. Its determinant is one. The transformed metric has diagonal blocks $C,D/B$. Write $T=D/B$. The internal entries of the skew matrix become $\Omega_{ij}+b_i\wedge b_j/T$ and the part of entry $i4$ containing the last differential is $b_i\wedge\mathrm d\gamma/T$. The three matchings therefore give
$$
 \frac1T\left(\frac L{B^a}+\frac{3Q}{TB^3}\right)
 =\frac{l(D,BU_1-V,BU_2-W)+3BDQ}{B^2D^3}.
$$
The coefficient computed before the shear proves divisibility of the numerator by $B^2$. Comparing the constant and linear terms in $\gamma,U_1,U_2$ gives the four divisibilities. The displayed homogeneous formula follows by expansion. The script also verifies each division directly and forms $K$ by Euler's quadratic identity.

## Reproduction

Use the sparse stream produced by the [diamond assembly](../diamonds/README.md#replay). For a stream saved as `/tmp/htf-diamonds-pass.jsonl`, run

~~~sh
python -B local.py /tmp/htf-diamonds-pass.jsonl
python -B local.py /tmp/htf-diamonds-pass.jsonl --controls
~~~

The first command regenerates the polynomial identities and compares every coefficient with the receipt. The second reads the recorded polynomials and reruns the grounded tests and determinant divisions in the last section. To regenerate the file use `--write`, or `--resume` after an interrupted write. The stored order is $B,F,V,W,L,Q$. A term is its signed integer coefficient followed by the powers of $t_0,\ldots,t_7,r,s,x,y$.
