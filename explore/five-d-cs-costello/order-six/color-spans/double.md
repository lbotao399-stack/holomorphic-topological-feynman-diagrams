# A double source divisor for a bubble and a marked chain

Consider a six-loop graph with four external slots. Slots 0,1 lie, in order, on a three-segment path parallel to a direct edge. Replace the parallel paths and their two outer leads by one edge. Slots 2,3 lie on a different three-segment chain, replaced by its total length. The remaining graph has twelve lengths and five cycles. For these hypotheses the original signed density at each positive point is divisible, as a polynomial in balanced sources, by
$$
                   [p_0,p_1]^2[p_2,p_3]^2 .
$$
Here $[p_i,p_j]$ is the determinant of the two source vectors. The assertion concerns the empty current word. Among the targets in [the rank check](counts.json) it applies to
$$
 70,\ 105,\ 145,\ 201,\ 211,\ 215,\ 302,\ 344,\ 350,\ 352,\ 392,\ 418 .
$$
The first eleven account for three independent linear identities each. The last has a smaller span and needs a further argument.

## Coordinates and exterior factors

Use a determinant-one frame with $p_0+p_1=(0,1)$, initially on the dense locus where this is possible and both determinants are nonzero. Use the [single-layer formulas](../k4/local.md) with bubble share $u$, parallel fraction $x$, outgoing lead fraction $h$, and downstream tail fractions $m,n$. Let $T_e$ be the reduced length on that edge and $T_f$ the total length of the second marked chain, with tail fractions $v,w$. The voltage offsets, including the total lengths, are
$$
 (U,Y)=T_e\big(x(mp_0+np_1)+h(p_0+p_1)\big),\qquad
 (V,S)=T_f(vp_2+wp_3).
$$
In particular $U=T_e x(m-n)[p_0,p_1]$ and $V=-T_f(v-w)[p_2,p_3]$.

The mixed Pfaffian row of the one added cycle contains $du$ in every entry. The corresponding pair of holomorphic rows therefore gives the two tail differentials with determinant $[p_0,p_1]$ times a source-independent factor. Indeed the sheared differential modulo $du$ is $u(p_0\,dm+p_1\,dn)$. With these tails fixed, the two further Jacobians, from $(x,h)$ and $(v,w)$ to the offsets, are
$$
 T_e^2(m-n)[p_0,p_1],\qquad T_f^2[p_2,p_3].
$$
Thus the source factor already extracted is $[p_0,p_1]^2[p_2,p_3]$.

Write $e,f$ for the cycle rows of the two reduced edges, $C$ for the matrix of all cycle rows in edge order, and $G=C^{\mathsf T}\operatorname{diag}(T)C$. The transverse and longitudinal chord currents satisfy
$$
 G I^x=-e^{\mathsf T}U-f^{\mathsf T}V,\qquad
 G I^y=-e^{\mathsf T}Y-f^{\mathsf T}S-C^{\mathsf T}\operatorname{diag}(T)k
$$
where $k$ is a fixed longitudinal particular flow. The net sources on the two edges are opposite and purely longitudinal. The holomorphic block wedges all ten entries of
$$
 \begin{aligned}
 H_x &= e^{\mathsf T}dU+f^{\mathsf T}dV+dG\,I^x,\\
 H_y &= e^{\mathsf T}dY+f^{\mathsf T}dS+dG\,I^y+
                           C^{\mathsf T}\operatorname{diag}(dT)k.
 \end{aligned}
$$
These are $-G\,dI^x,-G\,dI^y$, respectively. The local metric calculation uses the same two-by-two block multiplication at any core dimension. After extracting $du$ the remaining Pfaffian is a signed sum of one entry of
$$
 A=e\,d\log U-eG^{-1}dG
$$
wedged with two entries of $\Omega=dG\,G^{-1}\wedge dG$. Indeed $d\log(T_ex)=d\log U$ at fixed tails and fixed sources. All factors omitted here depend only on the original lengths. Fix projective scale on any reduced edge distinct from the two marked edges. There remain eleven length differentials and four offset differentials.

## A missing direction on each coordinate face

Multiply the remaining exterior coefficient by $U$, replacing $A$ by the polynomial row $e\,dU-UeG^{-1}dG$. This coefficient is now polynomial in the four independent offset coordinates. Evaluation below means evaluation of the coefficients, retaining all four differentials.

* At $U=0$ the polynomial row is $e\,dU$. On the common kernel of $H_x,H_y,dU$, for $V\ne0$ the first current equation gives
  $fG^{-1}dG=f\,dV/V$.
* At $V=0$ the polynomial row is $-f\,dV$ modulo $H_x^{\mathsf T}$. On the common kernel of $H_x,H_y,dV$, for $U\ne0$ the equation gives
  $eG^{-1}dG=e\,dU/U$.

In either case denote by $g$ the edge with nonzero transverse offset and by $g$ also its cycle row. Vary $T_g$ at unit speed, keeping other lengths and the other edge's offsets fixed. Give its own transverse and longitudinal offsets the respective velocities
$$
                    -gI^x,\qquad -(gI^y+k_g).
$$
Then $dG$ on this tangent is $g^{\mathsf T}g$. Direct substitution puts the tangent in the specified kernel. Contraction of $\Omega$ with this tangent vanishes there, since $gG^{-1}dG$ is a multiple of $g$. If the eleven imposed one-forms are dependent the whole wedge vanishes immediately. Otherwise the kernel has dimension four and the two remaining two-forms have a common nonzero null direction. Their degree-four product vanishes as well.

Consequently the polynomial coefficient contains $UV$. Dividing back by $U$ leaves a factor $V$, which supplies the second $[p_2,p_3]$ in the original coordinates. On each chart where one component of $p_0+p_1$ is nonzero the determinant-one frame can be chosen with denominators only in that component. Neither bracket divides that denominator, so the divisibility holds in the original polynomial ring.

## Rank consequence

The two blocks of six holomorphic rows give determinant weight six under changes of source frame. After removing the divisor the residual polynomial is homogeneous quadratic in $[p_0,p_1],[p_2,p_3],[p_0,p_2]$. For example, on the locus $[p_0,p_1]\ne0$ take the first two vectors as a basis. The remaining normalized coordinates are ratios of brackets and the expression has the indicated weight. The three brackets are independent coordinates there. A negative power of the first bracket cannot remain, since on its zero locus the other two still vary freely by taking $p_1$ proportional to $p_0$ and varying $p_2$.

For the determining momenta in [the original convention](../k4/original.py), omit the four placements with either determinant zero and identify the exchange of labels 0 and 1. On the eight remaining placements in order
$$
 0213,\ 0231,\ 0312,\ 0321,\ 2013,\ 2031,\ 3012,\ 3021
$$
the three brackets above take the successive values
$$
 (1,2,1),\ (1,-2,-2),\ (-2,-1,1),\ (-2,1,1),
 (-1,2,1),\ (-1,-2,0),\ (2,-1,-2),\ (2,1,0).
$$
The common squared divisor is four. Evaluating the six quadratic monomials on these rows gives a matrix annihilated on the left by
$$
 \begin{pmatrix}
 -1&1&-2&2&-3&3&0&0\\
 1&-2&-1&-1&1&0&2&0\\
 -5&2&-1&-5&3&0&0&6
 \end{pmatrix}.
$$
These independent relations hold pointwise, hence also after integration. They bound the graphwise rank by five. For the first eleven indices the [independent nonzero minors](README.md) attain that bound before integration.
