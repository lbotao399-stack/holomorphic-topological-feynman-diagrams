# Removing a triangle on either side of the cut

Start from the [three trivalent equations](shift.md) after subtracting
the 188 integrated polynomials. **All 694 graphs with a triangle in the
rooted completion reduce to 62 five-loop graphs.** The triangle can lie
on either side of a three-edge cut. Integrating three variables gives
elementary weights on the same five-loop form in both cases. The
remaining equations for $c_2,c_4,c_6$ use the following numbers of
scalar integrals.

| Graphs | Dimension | Rank 1 | Rank 2 | Rank 3 | Integrals | With sixth power |
|---|---:|---:|---:|---:|---:|---:|
| 598 six-loop | 17 | 42 | 543 | 13 | 1,167 | 14 |
| 62 five-loop | 14 | 2 | 57 | 3 | 125 | 3 |
| Total | | 44 | 600 | 16 | **1,292** | **17** |

On each five-loop graph add the elementary weights before integrating.
The ranks count the simultaneous velocities as specified below. They
give sufficient numbers of integrals. The three coefficients remain
unevaluated.

## Reading the result

From this directory run

~~~sh
python3 -B star.py --rows /tmp/star.jsonl | cmp - star.json
~~~

Use equation (1) of [the shifted formula](shift.md#formula), replacing
the finite column by `finite` in [star.json](star.json). Its three entries
in the basis $1,\pi^2,\pi^4$ have floors after multiplication by $10^{14}$
equal to $-87699798151,-39798353223,-11380312933$. The same alternating
arctangent bounds apply.

Keep the overall factor $1/(6\pi^3)$ on the sum of integrals. The first
598 lines are six-loop lists with the [same conventions](soft.md#explicit-six-loop-formula)
as before, using three rows in order $2,4,6$. The remaining 62 lines are
five-loop objects. For these the ordered oriented edges, the ordered
three slots with momenta $(1,0),(0,1),(-1,-1)$ and the five cycle rows
$C$ are explicit. Use incoming tail momenta, with the given external
momenta incoming as well.

Write $u$ for the 15 positive resistances on a five-loop graph, $G$
for its cycle metric $C\operatorname{diag}(u)C^{\mathsf T}$, and
$\Theta_5$ for the two ordered blocks of five current differentials
in the [usual convention](README.md#definition-of-the-three-point-integrals).
Let $\Omega=-dG\,G^{-1}\wedge dG/2$. Delete row and column $j$ to
form $\Omega_{\widehat j}$. For a weight column $V$ of length five,
the form to integrate with the usual projective orientation is
$$
 \frac1{\sqrt{\det G}}\sum_{j=1}^5(-1)^{j+1} V_j
            \operatorname{Pf}(\Omega_{\widehat j})\wedge\Theta_5 .        \tag{1}
$$
Compute $V$ by adding the following terms, each divided by its own
`signed_denominator`. No further sign or graph factor is required.
Do this for each of the three rows in order $2,4,6$.

### Terms with three flags

Each nonzero flag is the one-based edge index signed outward at
the vertex of attachment. Denote the corresponding signed cycle
columns by $l_a,l_b,l_c$, the signed incoming tail momenta by
$h_a,h_b,h_c$, and the three resistances by $u_a,u_b,u_c$.
If the third flag is zero it is an external slot, so $l_c=0$ and
$u_c$ is absent. Put
$$
 A=-l_b,\qquad B=l_a,\qquad P=-h_b,\qquad Q=h_a .
$$
When all three resistances are present, use for each $i$ among $a,b,c$
$$
 M_i=\pi\sqrt{u_i}-
 2\sqrt{u_i}\sum_{j\ne i}
 \frac{1}{\sqrt{1+u_j/u_i}}\arctan\sqrt{\frac{u_k(u_i+u_j)}{u_i u_j}},
                                                                    \tag{2}
$$
where $k$ is the third index. With the third flag absent take
$$
 M_c=0,\qquad
 M_i=\pi\sqrt{u_i}\left(1-\sqrt{\frac{u_i}{u_a+u_b}}\right),
 \qquad i=a,b .
$$
Write $M=M_a+M_b+M_c$. Use the three entries $w_a,w_b,w_c$ of
the current row of `vectors` and form
$$
 R=\sum_{i=a,b,c}(M+M_i)w_i .
$$
The contribution to $V$ before division is
$$
                  \tfrac14\left(A[R,Q]-B[R,P]\right).                \tag{3}
$$
Brackets are the two-dimensional determinant.

### Terms with a pair

The two zero-based vertex indices in `pair` are two of the three
slots. Let $r$ be the effective resistance between them on this
five-loop graph. Equivalently $r$ is the minimum energy at unit
current between these terminals, with zero injection at the third.
For the current row $b_e$ of `weights`, the contribution before
division is
$$
           \frac{512}{45045\sqrt r}\sum_e C_e u_e b_e .              \tag{4}
$$

## Proof for a triangle away from the root

Use the [cut theorem](soft.md#a-minimum-cut-restriction). The triangle
has at most one external slot. Write its vertices in increasing order
$a,b,c$ so that only $c$ can carry this slot. Direct its edges
$e_a=b\to c,e_b=c\to a,e_c=a\to b$. Give them resistances
$T\xi_a,T\xi_b,T\xi_c$, with positive $\xi_i$ of sum one. For the
cycle basis take the oriented triangle first and lift the quotient
cycles with zero current on $e_c$. The lifts have columns $A,B$
at $e_a,e_b$. Indeed with the three outward flags as above, the
triangle currents $K_i$ satisfy $K_a-K_c=P$, $K_b-K_c=Q$ by
conservation.

The triangle is a star for the outer flow, with resistance
$g_i=T\xi_j\xi_k$ on arm $i$. This follows by minimizing the weighted
sum of the three squared currents over the common additive circulation.
Increase each crossing resistance by its $g_i$ to obtain $u_i$.
An external arm adds constant energy and is omitted. Thus the outer
currents depend only on $u$. The change of variables gives precisely
$$
          0<T<\min_{i\text{ present}}\frac{u_i}{\xi_j\xi_k}.
                                                                    \tag{5}
$$

Shear the lifts by subtracting $L_j$ times the triangle, with
$L=\xi_a A+\xi_b B$. In these coordinates the metric is
$\operatorname{diag}(T,G)$. In the **frozen** basis at a point the
differential is
$$
  \begin{pmatrix}dT&T\,dL^{\mathsf T}\\T\,dL&dG\end{pmatrix}.
$$
Only the first Pfaffian row can supply $dT$. Its entry in column $j$
of the outer block supplies $-dT\wedge dL_j/2$. For the holomorphic
blocks the remaining inner differential is $-P\,d\xi_a-Q\,d\xi_b$,
since $K_c=-\xi_a P-\xi_b Q$. The insertion in this row is
$-\sum_i\xi_i w_i$ by the inverse metric formula. An insertion in
the outer block leaves both inner differentials, already using
both shape directions and killing $dL_j$. For the same reason the
$dL\wedge dL$ term in the outer curvature cannot contribute.

Moving the second inner differential next to the first crosses five
outer rows. This minus sign cancels the minus of the first Pfaffian
entry. With the inner variables first the result is (1) with weight
$$
 \frac{dT\,d\xi_a\,d\xi_b}{2\sqrt T}
  \left(A[\textstyle\sum\xi_iw_i,Q]-B[\textstyle\sum\xi_iw_i,P]\right)
                                                                    \tag{6}
$$
before the orientation correction below.

### The three moments

Set $m(\xi)=\min_{i\text{ present}}\sqrt{u_i\xi_i}$.
On the simplex use the measure
$d\lambda=d\xi_a\,d\xi_b/\sqrt{\xi_a\xi_b\xi_c}$. Let $M_i$
be the integral of $m$ over the sector where $i$ gives the minimum.
Use zero for an absent sector. Then
$$
 \int \xi_i m\,d\lambda=(M+M_i)/4 .                              \tag{7}
$$
To see this, lift to $x_j=s\xi_j$ with measure
$\prod_j e^{-x_j}x_j^{-1/2}dx_j$. Integration of the homogeneous
minimum gives the radial factor $\Gamma(2)=1$. Inserting $x_i$
gives $\Gamma(3)=2$. Integration by parts in $x_i$ gives
$M/2+M_i/2$ since $x_i\partial_i m$ equals $m/2$ on sector $i$
and zero elsewhere. The minimum is continuous on the interfaces,
and all endpoint terms vanish.

To evaluate $M_i$, substitute $x_j=y_j^2$ on the positive orthant.
Integrating $y_i$ from zero to the sector boundary gives
$$
 4\sqrt{u_i}\int_{y_j,y_k>0}
 e^{-y_j^2-y_k^2}
 \left(1-e^{-\min(u_jy_j^2,u_ky_k^2)/u_i}\right)dy_jdy_k .
$$
For the second term on the side where $j$ gives the minimum,
replace $y_j$ by $y_j\sqrt{1+u_j/u_i}$. The Gaussian integral
is the Jacobian times half the sector angle measured from the
$y_k$ axis. In fact the transformed coordinate divided by $y_k$
runs from zero to $\sqrt{u_k(u_i+u_j)/(u_i u_j)}$. This is exactly the arctangent in (2). With no third
flag there is just one quadrant for the second term. Integrating
(6) in $T$ by (5) now yields (3) by (7).

When the third flag is absent $A=B$ and $Q-P=-h_c$. In the
physical velocities $[w_a,h_c]=[w_b,h_c]$ on all 149 such graphs,
as checked on all seven rank powers. Consequently (3) uses only
$[3w_a+w_c,h_c]$, independently of the ratio of the two outer
resistances. In particular 100 graphs of rank two in the
[previous shift](shift.md) need just one direction after this
integration.

## Proof for a triangle through the root

The five-loop region has an external slot $z$. Denote the other
two external slots in increasing order by $x,y$. The triangle in
the completion consists of $x,y$ and the root. Use the actual
oriented edges $e_a=y\to u$, $e_b=v\to x$, $e_c=x\to y$, where
$u,v$ here denote the attaching vertices in the region. The
remaining 15 edges are the five-loop graph. Write $p_x,p_y,p_z$
for the prescribed momenta and $d=[p_x,p_y]$.

For the three terminals $u,v,z$ the minimum energy in the region
is the sum of their squared injections times $g_a,g_b,g_z$,
respectively. The coefficients are nonnegative. Indeed the reduced
conductance matrix obtained by eliminating the interior vertices
has nonpositive off-diagonal entries, since each elimination adds
nonnegative pair conductances. Its triangle of conductances
$k_{ij}$ has equivalent star arm at $i$ given by
$k_{jl}/(k_{ij}k_{il}+k_{ij}k_{jl}+k_{il}k_{jl})$, with $j,l$
the other two terminals. This is verified by the same minimum
energy identity. The denominator is positive by connectedness.
In particular $g_a+g_b=r>0$.

Keep the five-loop resistances fixed and use
$$
 T=t_a+g_a+t_b+g_b+t_c,\quad
 (\xi_a,\xi_b,\xi_c)=\frac1T(t_a+g_a,t_b+g_b,t_c) .
$$
The three currents now satisfy
$$
 K_a=K_c-p_y,\quad K_b=K_c+p_x,\quad K_c=\xi_a p_y-\xi_b p_x .
$$
Thus the terminal inputs $q_u=-K_a,q_v=K_b$ have
$q_u+q_v=-p_z$ and $[q_u,q_v]=-\xi_c d$.

For each $i=u,v$ take the five-loop harmonic current
$E_i=F_i+C^{\mathsf T}Y_i$ at unit injection at $i$ and minus
one at $z$, with fixed routing $F_i$. Close the first cycle
through the region by $F_v-F_u$. In the frozen orthogonal frame
it passes through the region by $E_v-E_u$. With $s$ the lengths
of the region, the metric is again $\operatorname{diag}(T,G)$.
Its off-diagonal differential column is
$$
  B=C\operatorname{diag}(ds)(E_v-E_u)=G(dY_u-dY_v).
$$
The last equality follows by differentiating the two voltage
equations. The two first holomorphic rows give
$dK_c^1\wedge dK_c^2=d\,d\xi_a\wedge d\xi_b$. Both are needed
since no other row has shape differentials in this frame.
Indeed the inner rows in the region are exactly
$dY_u q_u+dY_v q_v$, as the variation of $K_c$ was absorbed in
the harmonic crossing. Their insertion is
$-G^{-1}C\operatorname{diag}(s)w$.

The first Pfaffian row must now supply $-dT\wedge B_j/(2T)$.
All further $B$ factors vanish since nine of the ten holomorphic
differentials in the region are already used. Wedging the first
$B_j$ with the contraction evaluates it on the inserted velocity.
To express this in unit terminal coordinates, write a velocity $w_e$
as $w'_u q_u+w'_v q_v$. Its difference of coefficients equals
$-[w_e,p_z]/[q_u,q_v]$. Hence the wedge gives
$$
 [q_u,q_v]^4\sum_e C_{je}s_e[w_e,p_z]\ \Theta_5(u,v),
$$
where $\Theta_5(u,v)$ uses the unit terminal inputs in order $u,v,z$.
The exponent is five from the volume and minus one from solving
for the difference. The same reordering of the two first rows as
in (6) cancels the Pfaffian minus. This leaves $d^5$ times
the following scalar integral.
$$
 \int_r^\infty\frac{dT}{2T^{3/2}}
 \int_{\xi_a>g_a/T,\ \xi_b>g_b/T,\ \xi_a+\xi_b<1}
         (1-\xi_a-\xi_b)^4\,d\xi_a\,d\xi_b
 =\int_r^\infty\frac{(1-r/T)^6}{60T^{3/2}}\,dT
 =\frac{512}{45045\sqrt r}.
$$
The last integral uses $r/T$ as variable. This proves (4) after
restoring orientations. In both triangle calculations the starting
[sector regularity](README.md#proof-by-one-soft-external-leg)
gives absolute integrability. The changes of variables are bijective
on the open domains specified, and the displayed inner integrations
are of the combined forms.

## Assembly and orientation

The [replay](star.py) takes the [unshifted residual velocities](shift.py)
after removing all 188 solved graphs. Write $v_i$ for rank power $i$.
Use the same shift construction for the finite parts and velocities,
now with
$$
 \left(
 v_2-\tfrac{47}{54}v_0+\tfrac19v_3+\tfrac{80}9v_5,\quad
 v_4-\tfrac7{108}v_0-\tfrac1{18}v_3+\tfrac59v_5,\quad v_6
 \right).                                                      \tag{8}
$$
The output velocities and denominators both contain the clearing
factor 108. Index 1308 vanishes under this shift by the cut tests.

For each of the 694 cases identify the remaining graph with a common
representative by full graph isomorphism, allowing permutations of the
three slots. Give the three triangle lengths first, then the canonical
order of the 15 remaining lengths. Use the permutation sign $\eta$
of this order in the original graph. Use the first cycle above, then
the five canonical cycles, lifting the latter as specified for (3).
Write these rows in the original edge order and directions and let
$\epsilon$ be the sign of the original reduced incidence determinant
with those cycle rows appended. The replay verifies conservation and
the absolute determinant against the number of trees each time.

There is one further minus sign. Both changes to the chart
$T,\xi_a,\xi_b$ followed by the remaining lengths have positive
Jacobian, with the full radial vector acting by scaling $T$ and the
remaining lengths. Contracting the ambient volume by this radial
vector on an outer projective section places the outer contraction
after three inner variables. Thus the sign multiplying the formulas
is $-\epsilon\eta$.

For (3) use the linear map taking canonical external momenta to the
assigned ones. Its determinant is $\pm1$. Transport velocities by
its inverse. The bracket and the five-loop volume together give
the sixth power of this determinant, hence no sign. For (4) keep
$[w_e,p_z]$ in the physical coordinates, reversing $w_e$ where the
canonical edge direction is reversed. The extra sign is
$d^5$ times the parity of $u,v,z$ in canonical slot order since
$\Theta_5(u,v)$ transforms by the fifth determinant power. All
these signs enter the signed denominators. No orientation changes
are needed when combining the terms of a common graph.

## Counts and optimality in the indicated encoding

The [cut test](soft.md) gives 586 graphs without a region, 389
unmarked triangles, 149 marked triangles, 13 regions of three
loops and 156 regions of five loops. The 694 triangle cases use
the following multiplicities on the 62 remaining graphs.

| Terms on one graph | 4 | 6 | 7 | 8 | 9 | 10 | 11 | 14 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Graphs | 1 | 2 | 2 | 13 | 9 | 2 | 1 | 32 |

For the rank count start with the rational seven-column matrices
of admissible velocities used in [shift.py](shift.py). On marked
triangles the rows in order are the direct velocity and the two
path velocities, all paired against the external momentum. Both
path edges run opposite the triangle convention and have the
same transverse component. Replace these three rows by the first
minus three times the second using (7). On every other graph retain
the original matrix. To count jointly on a five-loop graph,
concatenate the matrices of its terms vertically. A dependence of
columns then holds in every summand, hence also after integration.
This gives the table at the top. It does not use possible additional
cancellations between the elementary functions (2) and (4).

For clarity, one can first count separately on each of the original
1,293 graphs after just the marked replacement. The optimum there
is 2,366, attained with the first two rows of shifts on powers
$0,3,5$ equal to $(-1,1,-25/7)$ and $(-7/120,-1/10,-13/140)$.
Here is a finite proof for both counts using the same
[minor relaxation and intersection search](shift.md#proof-of-optimality).

* Before grouping, 235 graphs exclude any nonzero shift at power six
  by comparison with 38 graphs using that power. The starting count
  for the two-condition search is $2\cdot1293+38$. The second group
  has 35 automatic savings. The searches on systems of rank one and
  of rank at least two are empty at thresholds 5 and 15 respectively.
  Thus the second group saves at most 53. To reach 258 savings the
  first group needs 205. Of its 14 intersections only one can reach
  the target. It has 218 savings. Imposing the two remaining minor
  identities leaves the unique point displayed above, with 40
  further savings.
* After grouping, 135 matrices exclude a shift at power six against
  just 17 using it. The starting count is $2\cdot661+17$. The second
  group has no intersection of weight five. To reach 47 savings the
  first needs 43. There are seven intersections, only three of which
  can reach 47, with first weights $44,45,45$. None can reach 48
  even with the minor variables free. Equation (8) realizes 47, hence
  the minimum is $1339-47=1292$.

The minimum refers to simultaneous constant shifts and the stated
velocity matrices. It gives no lower bound on the number of independent
periods.
