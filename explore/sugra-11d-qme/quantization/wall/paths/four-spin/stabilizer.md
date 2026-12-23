# A joint Taylor bound for the rank-four stabilizer

At determinant nine take point transport with $s>0$ copies of one closed two-form $D$, $r=0,1,2$ copies of the closed four-form $C_4$, and a passive polynomial tensor. Nonlinear fields act trivially on the tensor and by Lie derivative on both currents. Write $Q$ for raw gauge degree and $j$ for the cohomological degree being tested. The passive size is
$$
                    Q-2s-4r+\ell.
$$
Allow a tensor summand with a symmetric strip of length $\ell+1$, and arbitrary other columns. In the absence of such a strip set $\ell=0$. The following relative point groups vanish, with all current jets and any linear subquotient on the passive tensor.
$$
\begin{array}{c|c|c}
 j&Q&\text{allowed additional strip}\\\hline
 1&17&\ell\ge0\\
 1&18&\ell\ge0\\
 2&16&\ell=0\\
 2&17&\ell\ge0
\end{array}
$$
The same assertion holds at $r=3$ in the absence of the additional strip. The group is taken relative to traceless linear fields. We also use the absolute stabilizer calculation in degrees below $j$.

## Truncating the four-form derivatives

Polarize the four-forms and write $d$ for the sum of their Taylor orders $d_i$. Write $C_4=\iota_Y\Omega$ with $\Omega$ the fixed volume and $Y$ an unrestricted divergence-free field. Each order-$d_i$ symbol is contained in $\operatorname{Sym}^{d_i}E\otimes E^*$, with $E$ the first derivative space, after removing its volume. Use all $r$ strips of lengths $d_i$ and, when present, the passive strip of length $\ell+1$. Their tensor product has at most $r+1$ rows and its diagram must be contained in the full covariant diagram. The target for the latter lies in the rectangle $((9-r)^5)$ with $j+r$ boxes added, one for each upper field slot. Therefore
$$
             d+\ell+1\le(9-r)(r+1)+j+r                             \tag{1}
$$
when the passive strip occurs. Without that strip the stronger bound is $d\le(9-r)r+j+r$. Here the volume conversion is essential to the estimate at two four-forms. The bound uses the sum of the first $r+1$ rows.

For each passive summand restrict the coefficient complex in every degree to the terms with $d$ at most this upper bound. This is a subcomplex since origin-fixing nonlinear transport can only decrease $d$. Every invariant $j$-cochain already belongs to it. An origin-fixing change of coordinates on the four-form jets preserves the same truncation by the chain rule. Thus the upper bound remains valid throughout the moving-frame calculation. The currents $D$ are untruncated.

## The stabilizer

Restrict to rank four of $D(0)$. The omitted set has codimension three. The terms before linear projection are free over the ten constant skew coordinates, including after the truncation, so [restriction is injective](../marked-scaling.md#point-assertion) through degree two. Apply the [moving frame](../../isotropy.md#the-stabilizer-of-a-constant-form) with $D$ constant. As in the [one-spectator calculation](../coupled-nine/open.md#stabilizer-weights), each additional ordinary covariant index has principal weight two. The base Euler contraction discards nonzero de Rham weight. On the remaining stabilizer cochains use $h$ horizontal Hamiltonian fields and $v$ vertical fields with horizontal coefficient. These fields fix the origin. Let $s'$ be the sum of the polynomial degrees of their Hamiltonian functions and vertical coefficients. The Taylor order of the fields is $s'-h$. The second frame grading gives
$$
 Q+\ell+d+s'-h=45+h+v,
 \qquad
                     s'-2h-v=45-Q-\ell-d.                       \tag{2}
$$
The volume conversion $C_4=\iota_Y\Omega$ gives exactly the same degree, counting four covariant slots at order zero. The action on passive tensors is by the Jacobian. The grading of (2) acts trivially on the constant-form base, so (2) holds also on intersections and for every stabilizer degree $h+v\le j$ contributing to the comparison.

Thus
$$
                         4\le s'-2h-v\le29.                        \tag{3}
$$
Indeed the upper bound is $45-16=29$. At $r=2$ with a passive strip, (1) gives $d+\ell\le22+j$. The lower bound in (2) is then four for both $Q=17,j=2$ and $Q=18,j=1$. For $r=3$ without the strip, $d\le21+j$, leaving at least five. All other cases also give stronger bounds.

## The finite test

Filter by $d$ first. Only the linear field action remains on the four-form jets in an associated piece. Filter next by the number of vertical ghosts as in the [relative stabilizer calculation](../coupled-nine/open.md#the-relative-ranks). The vertical actions on coefficient tensors, including the linear shears, now drop out. The preserving differential consists of the brackets of horizontal Hamiltonians and their action on vertical coefficients. It increases $h$ by one and $s'$ by two. Thus (3) is preserved. The linear symplectic action can be treated by taking invariants, since its positive cohomology vanishes in degrees one and two. Consequently one needs Hamiltonian polynomial degrees at least three and vertical polynomial degrees at least one.

Degree zero is excluded by (3). In degrees one and two test **all** symplectic types on the ghost polynomial factors. If their dominant weight is $(a,b)$, $a\ge b\ge0$, then $a+b\le s'$ by the tensor degree. No constraints from the passive coefficient are needed. The [rank calculation](lattice-pair.py) uses the same [symplectic character](../coupled-nine/open.py) and [evaluation matrices](../coupled-nine/open.cpp) with the character series extended through degree 35. It allows $4\le s'-2h-v\le31$, including (3). At each nonzero middle multiplicity the rank lower bounds add to that multiplicity over each of the primes 1009 and 1013. The [record](lattice-pair.log) gives
$$
\begin{array}{c|r|r|r|r}
 h+v&\text{sectors}&\text{middle}&\text{incoming}&\text{outgoing}\\\hline
 1&56&56&0&56\\
 2&6083&40341&56&40285 .
\end{array}
$$
The two maps compose to zero over characteristic zero, so the bounds prove exactness. These calculations are uniform in the coefficient multiplicity of each symplectic type. They therefore apply also after the linear projections enforcing the divergence and permutation conditions. This gives zero on each remaining stabilizer and base term in total degree at most $j$. The injective support comparison proves the absolute assertion at degree $j$ on polynomial jets. A relative cocycle exact there is relatively exact by restricting its primitive to nonlinear fields and projecting to the traceless-linear invariants. This proves the claimed point calculation.

Run `python3 -IB lattice-pair.py | cmp - lattice-pair.log`.
