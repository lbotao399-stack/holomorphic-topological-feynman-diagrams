# Four occupied traces and a closed three-vector

Use the [calibrated disk bracket](README.md#the-two-disk-vertex). This calculation lifts a projection of the **bare** rational ten-cochain. It does not fix the physical coefficient of a quantum vertex before solving for the lower open and closed corrections.

## The projection

Choose three distinct even diagonal projectors $E_{11},E_{22},E_{33}$, followed by the same three. Their momenta in this interleaved order are $u_1,u_2,u_3,v_1,v_2,v_3$, all in a common two-plane. In the last four slots take matrices $B_1,\ldots,B_4$ in a disjoint even block, at momenta $q_1,\ldots,q_4$ balancing the other six. For a pair of momenta write
$$
 D_j(u,v)=(-1)^j\det(u,v,q_1,\ldots,\widehat q_j,\ldots,q_4),
 \qquad 1\le j\le4 .
$$
The hat omits a slot. Define $\operatorname{STr}$ here by averaging the defining trace over all $4!$ orders of the four even matrices. On this plane the four $D_j$ coincide since the sum of the $q$'s lies in the plane. If $u,v$ are dependent they all vanish.

The complete bare projection is
$$
 O_3=\frac{1}{720}\operatorname{STr}(B_1 B_2 B_3 B_4)
                         \prod_{i=1}^{3}D_4(u_i,v_i).
$$
Indeed the six bivalent momentum columns fill the six cycle rows in the plane. All remaining columns then see only the quotient by the plane. The determinant is separately linear in those six momenta and alternates on each equal-colour pair after exterior polarization. On a plane this supplies the three two-by-two determinants. In a basis of that plane the remaining coefficient is exactly the [83-graph detector](../ce/README.md#direct-evaluation-with-three-paired-projectors), with six cyclic traces of coefficient $1/4320$. This proof also covers singular choices by polynomiality. All occupied traces are nonempty, so the result holds for a balanced supermatrix stack with the specified even block. Central decoupling of the bare cochain permits the unshifted projectors.

In particular with the standard input pairs $(e_1,e_2)$ and $q_1,q_2,q_3=e_3,e_4,e_5$ in order, the choice $B_j=E_{44}$ gives $1/720$. All inputs commute. This value cannot be changed by a pure gauge $Q_0$ variation. Classical mixed primitive diagrams vanish here by the [face count](README.md#which-geometric-loops-could-cancel-the-two-parts).

## A local tree correction on the plane

Take one closed primary three-vector $\mu$ and eight open slots. Use two unordered pairs carrying defining two-letter traces and four more slots carrying the symmetrized four-letter trace. For the latter momenta put
$$
 L_j(\mu)=(-1)^j\mu(q_1,\ldots,\widehat q_j,\ldots,q_4).
$$
Normalize the closed input by the polarized four-open disk. Its alternating mean of the four $L_j$ contracts with an ordinary two-open disk of momenta $u,v$ to give $-D_4(u,v)$ at six-point conservation. This is the $-1$ coefficient of the fixed $2+4$ channel. In general the closed kernel carries $u+v$, so the same contraction replaces each $L_j$ by $-D_j(u,v)$. Indeed the antisymmetrized one-derivative disk gives $v-u$ and $(u+v)\wedge(v-u)=2u\wedge v$. The single factor from this wedge is already fixed by evaluating the six-point bracket. This step uses only the primary divergence kernel.

For the two pairs $(u',v'),(u'',v'')$ at the new vertex take the following replacement for that four-open disk tensor, with coefficient $x$ in the same scale:
$$
 \frac{x}{24}\sum_{\substack{i,j,k\in\{1,2,3,4\}\\\text{distinct omissions}}}
      L_i(\mu)D_j(u',v')D_k(u'',v'').
$$
Multiply by the three trace factors. Sum over the distinct partitions of the eight letters, with the sign of bringing the two pairs before the four other inputs. The formula already alternates within each pair and among the four other inputs, and is symmetric under exchange of pairs. All eight open slots are differentiated. Its derivative count is $3+5+5=13$ before sewing. The two derivatives supplied by the other disk and the closed propagator give the required fifteen. This is a local polynomial coupling with three boundaries and a closed input.

On the stated projection each trace must have its own colour block. The two-open disk can use any of the three projector pairs. Bringing the pairs together in the order $(1,4),(2,5),(3,6)$ has sign $-1$. Each further exchange of pairs is even. Thus the negative bracket coefficient and this permutation give a positive product. All 24 summands coincide on the plane. The corrected coefficient of the three determinants times the symmetrized trace is
$$
                 \frac1{720}+3x=0,\qquad x=-\frac1{2160}.
$$
This coefficient is for the displayed preimage of the bare term. Other representatives and contributions from previously corrected quantum interactions can redistribute it. The [replay](lift.py) checks the signs on 60 plane configurations, of which 40 are nonzero. It gives $1/720-1/720=0$ on commuting projectors and $1/4320-1/4320=0$ on the directed four-cycle.

## The spectator in the eleven-input equation

On the [directed five-cycle test](../ce/README.md#the-eleven-wave-differential) the two nonclassical insertions separate as
$$
 Q_0 O_3=-1/72,\qquad Q_2 O_1=1/72,\qquad Q_1 O_2=0 .
$$
To compute the middle number, four occupied faces are needed. The single trace in $O_1$ has at most three. In the split trace the two words must be in different ribbon components, as in the [rank bound](README.md#why-the-rank-reconstruction-terminates). With the root removed the theta graph is connected, so one word consists entirely of spectators. The five-cycle cannot supply it since the other word must receive at least two spokes. Only a projector pair can be isolated. The remaining four-valent trace has coefficient $+1$ in $O_1$ for that pair, times a symmetrized trace.

For a root with $r$ spokes, fix the third pair in the last two slots. Its placement and two orders give $(6-r)!/(4-r)!$ against the spectator divisor $(6-r)!$. The other two pairs give two assignments and four orientations, and the five-cycle has five possible starts. Traverse the ribbon cycles of each of the $2^9$ cubic orders and six cyclic orders at the remaining trace. Include only lengths $2,2,5$. With the factor three for choosing the spectator pair, the multiplier before the momentum and external sign sum is
$$
               \frac{3}{6(4-r)!\,|\operatorname{Aut}(\Gamma,\mathrm{root})|}.
$$
The [calculation](spectator.py) uses the full [joint theta moments](../sl2/insertion.py) for each of the seventeen rooted graphs. Their sum is $1/72$. The last Ward term then follows from the bare integrated Stokes identity. Independently, bracketing the five-cycle inputs in the new tree contact gives $+1/72$ by the same five nonzero pairs that give $-1/72$ in the bare term. [Root values](spectator.log) · [Tree variation](lift.log).
