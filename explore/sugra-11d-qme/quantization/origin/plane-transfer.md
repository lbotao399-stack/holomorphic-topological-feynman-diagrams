# The grounded differential at every nonlinear normal index

Fix any solved Ward prefix of the [calibrated theory](../uniform.md) and the [grounded ordinary differential](../grounded-contact.md) through that prefix. The [planar calculation with constant field strengths allowed](../unrestricted-plane.md) has an extension to arbitrary local insertions. There are three conclusions.

1. On ordinary regular cochains the grounded differential descends to the family $X=x(w,z)$, $F=\iota_{My}\nu_3$ for any traceless $M$. The induced operator on the plane is fixed by the scalar binary series and the heat kernels. It fixes the coefficients in $M$. Its order-$j$ term raises Hamiltonian cochain degree by one and planar weight by $4j$.
2. On the [completed invertible slices](physical-pencil.md#a-fixed-slice-with-only-three-supports) with three normal supports, the differential transfers to the normal and plane algebra after the shift residue. Its order-$j$ term has differential order at most $1+2\lfloor j/3\rfloor$ in the jet letters. **It never decreases the normal index $R$.**
3. At fixed $R$, set the normal linear ghost to zero after taking this associated graded. The differential is precisely the ordinary nonlinear normal differential plus the plane operator in part 1, acting on every normal coefficient. This includes the full spectral parameters at the special points. The statement at fixed $R$ allows terms of larger normal index in the actual differential.

The last statement concerns the restriction of the associated graded. Cohomology involving the linear ghost requires a further test. In particular a leading frame-free test of an actual obstruction must use this quantum plane complex. This does not imply that its cohomology vanishes.

## Restriction to a plane with fixed linear background

Use the unit coupling and the hard polarization bases of [the Ward computation](../unrestricted-plane.md#ward-actions-with-nonplanar-currents). Ground a loop contact at the distinguished insertion, with $d$ contracted root flags. On an ordinary cochain use independent jet coordinates. A graph term in normal order differentiates in those $d$ slots, with coefficients supplied by the other vertices. In the coefficients set $X=x(w,z)$ and $F=\iota_{My}\nu_3$, keeping all derivatives of the insertion itself.

Let $n>0$ be the even loop number, $j$ the perturbative order including $3n/2$ for the loop factor. Write $a$ for the number of plane vectors and $m$ for the number of background first jets in the coefficient. Thus $a+m=2j+1+d$. If $a=0$ all plane current rows of the heat form are zero. Otherwise the plane momenta at internal flags are generically nonzero. Indeed the root absorbs the total source and the [simple path argument](../unrestricted-plane.md#ward-actions-with-nonplanar-currents) applies with that vertex as one endpoint.

Put $t$ equal to the sum of the exterior degrees of the $d$ root polarizations. For each other vertex let $h$ count the hard flags and $t_*$ their sum of exterior degrees, as in the four-input calculation. Every excess $h+t_*-6$ is nonnegative and even. Let $e$ be their sum. Since the $6n+1$ edges pair complementary exterior degrees,
$$
 e=2(6n+1)-d+a+3(6n+1)-t-6(5n+1)
   =a-d-t-1,\qquad m=2j-t-e .
$$
The vertices other than the insertion have total order $j-3n/2$. Their normal-momentum homogeneities sum to $2j-3n+e/2$ by [the two scalings](../unrestricted-plane.md#saturation-and-the-absence-of-higher-bivalent-vertices). The heat determinant requires an additional $3n$. The rooted evaluations of differentiated fields have nonnegative normal homogeneity since the bases use denominators only in the plane momenta. The available number of normal momenta is $m$. Therefore
$$
                     2j-t-e\ \ge\ 2j+e/2 .
$$
It follows that $t=e=0$, and the root consumes no normal momenta. All its differentiated slots are planar Hamiltonians at normal position zero with no normal derivatives. Its uncontracted slots are simply restricted. This proves descent of the operator to the stated ordinary quotient. In particular it annihilates the ideal of the family modulo that ideal, even at the first positive loop order where it is not a derivation.

There are exactly $3n$ ordinary bivalent marks. As in [the shear calculation](../unrestricted-plane.md#the-shear-at-a-three-flag-vertex), the remaining nonroot tensors are the scalar three-flag tensors on their own normal jets. The root uses just the planar tests in the original grounded formula. This prescription and the original graph weights determine the operator from the scalar series without a choice of the higher bulk representatives. The tree terms descend by [Hamiltonian tangency](../unrestricted-plane.md#the-binary-response-on-the-linear-background). Hence this statement holds for the entire solved prefix. We denote the descended differential by $D_{\rm plane}$.

The equality $a=d+1$ gives the claimed change of planar cochain degree. The normal matrix has block weight zero under the [scaling with spatial weights two and three](physical-pencil.md#which-fixed-slice-degrees-can-occur). The increment $12j$ in block weight therefore gives the planar weight increment $4j$. In particular the first changes to classical Poisson fusion are the two Moyal terms with multipliers $d_M[p,q]^3$ and $3d_M^2[p,q]^5/10$, where $d_M=-\operatorname{tr} M^2/2$. At order three the grounded two-loop term must also be included on products of letters.

## A filtration on every ambient field

Write $E_P=w\partial_w+z\partial_z$, $\omega=dw\wedge dz$ and $\eta=\iota_{E_P}\omega/2$. Decompose the fields by plane Taylor degree and assign the following costs to their coordinate functions. We call the first three types soft. The vector $T(y)$ is arbitrary and $Y(y)$ is divergence-free.
$$
\begin{array}{c|c|c}
 \text{soft field}& \text{cost}&\text{geometric plane weight}\\ \hline
 F=\iota_Y\nu_3&0&0\\
 X=(T,-(\operatorname{div}_y T)E_P/2)&1&0\\
 F=d(b(y)\eta)&2&2
\end{array}                                                       \tag{1}
$$
For plane homogeneous degree $l\ge1$, use the four hard types
$$
\begin{array}{c|c|c}
 \text{hard field}& \text{cost}&\text{geometric plane weight}\\ \hline
 X=x_H,\quad \deg_P H=l&1&l-2\\
 F=d\alpha,\quad \alpha\ \text{normal},\quad \deg_P\alpha=l&2&l\\
 X=(T,-(\operatorname{div}_y T)E_P/(l+2)),\quad\deg_P T=l&3&l\\
 F=d(2b\eta/(l+2)),\quad\deg_P b=l&4&l+2
\end{array}                                                       \tag{2}
$$
Here $d$ in fields is spatial exterior differentiation, and $x_H$ is the plane Hamiltonian field of $H$, with arbitrary normal dependence. These give independent coordinates. Subtract the indicated lift of the normal component of a vector to leave a planar Hamiltonian field. For a closed two-form first remove its plane area by the displayed primitive. The mixed part is then integrated in the plane to a normal potential of positive plane degree by polynomial exactness, leaving a closed normal form independent of the plane. The soft types are exactly the scalar summands for the physical plane $SL_2$. All four hard types of degree $l$ carry nontrivial binary forms of degree $l$.

Use the additive filtration by at least a given cost. Each coefficient of the grounded differential raises cost by **at least one**. We give the details for arbitrary jets, since this inequality must survive changes of representatives.

### At vertices with plane sources

Take soft fields as in (1) and hard waves in the four bases of the [nonplanar Ward calculation](../unrestricted-plane.md#ward-actions-with-nonplanar-currents), of costs $1+t_i$ for exterior degrees $t_i$. A hard wave of degree $t_i$ is a sum of coordinate directions of cost at most $1+t_i$. Conversely such waves and lower-cost types span the corresponding jets in (2). For plane Hamiltonians and normal potentials use the Taylor coefficients of exponential waves. For the other two types first match the normal vector or plane-area component and then subtract the remainder of lower cost. Only generic nonzero plane momenta are needed to span any finite jet space. Thus a bound proved by these tests implies the coordinate bound.

A normal Ward generator lowers the cost in (1) by one. It kills the first type. The second gives a purely normal two-form. The third gives the second type with $T=b b_0$ for the generator $f=\iota_{b_0}\nu_3$. Its compensating plane component is $-b_0(b)E_P/2$, where $b_0(b)$ is the derivative along the constant vector $b_0$. With at least one hard flag, a vertex tensor invariant under these actions has
$$
                t_*+s\ge3 ,
$$
where $s$ is the total cost of its soft inputs. Indeed work at a fixed total $t_*+s$ and take the least soft cost with a nonzero tensor. The Ward equation there reduces to annihilation by the three diagonal hard contractions, since the terms with smaller soft cost are zero. This requires at least three hard exterior degrees in that component. Also $h+t_*+s$ is even by the even number of vector slots. With $h\ge2$ this gives
$$
                     h+t_*+s\ge6 .                               \tag{3}
$$

Here the affine dependence on the plane coordinates in (1) may differentiate the currents in the heat formula. To justify (3) in that case, keep the soft plane Fourier variables until the end. A constant or linear polynomial plane dependence is a delta or a first derivative of delta at zero plane momentum, with the two parts of each lifted field used together. Normal dependences can first be tested on exponentials, using a generic normal covector and taking finite Taylor spans. Every Ward identity at a vertex holds with its internal momenta given by the current functions, for arbitrary smooth multipliers of the soft input momenta near the point of evaluation. In fact the identity is polynomial after conservation, with errors only in divergences and exact potential directions. The soft distributions obey the same divergence and closedness equations by multiplication by momentum. Potential lifts exist on a nonzero normal-momentum chart. The hard Ward matrices in the moving bases are constant as the currents vary. Consequently (3) holds as an identity of distributions on the soft momenta of that vertex, with all other soft momenta as parameters. In contracting the graph the transverse projection is legitimate with the same multipliers, by exact potential invariance on the opposite side. Multiplying by the other smooth vertex tensors and the heat form and then taking the remaining soft derivatives preserves the zero. These assertions may be checked on the dense open set of nonzero internal plane currents and then extended on the original polynomial contraction. No differentiation of the heat integral is needed.

If at least one hard external wave is present, the root absorbs its compensating momentum. Use (3) on all other vertices, including those with no hard external wave. Their internal flags are hard. In the tree bracket the other vertex has the edge and at least one hard external wave, as required. Let $C_{\rm out}$ be the sum of the tested external costs away from the root. The total weight on both ends of every edge is five. With $d,t$ as in the first calculation this gives
$$
             C_{\rm out}-(d+t)\ \ge\ 6(5n+1)-5(6n+1)=1 .         \tag{4}
$$
The cost removed by differentiating at the root is at most $d+t$. In a derivative on a soft coordinate the inequality is strict. In fact a normal two-form coordinate needs at least a potential flag, a normal vector needs a degree-two flag, and an area coordinate needs a degree-three flag. Thus the cost-one increase at a loop contact never differentiates a soft coordinate.

### Outputs with no hard wave

Use just the two homogeneities of the operators. Let $A$ be geometric plane weight, the last column in (1) and (2), and $w_F$ form count. On an order-$j$ term
$$
                          \Delta A=2j+\Delta w_F .
$$
Indeed the full geometric weight is half the principal weight plus $5w_F/2$. The plane accounts for two fifths of its increment by special-linear equivariance. On a single letter the cost minus one plus $w_F-A$ is zero in (1) and $2-l\le1$ in (2). If all output coefficients are soft, the cost increase is therefore at least
$$
                            4j+1-d
$$
using the ordinary degree increment $2j+1$ and at most $d$ differentiated letters. This is strictly greater than one for $j>0$ by $d\le1+2\lfloor j/3\rfloor$. At $j=0$ the same conclusion of at least one follows directly. The soft fields are the plane-invariant subspace preserved by $Q$. Its three outputs there have costs one, two and three respectively by the classical transport and square-of-form terms. A hard output on soft inputs vanishes by equivariance. This completes the filtration proof.

In particular at every $j>0$ the part raising the cost by exactly one is **linear over the soft coordinate algebra**, with the graded sign. This follows from strictness in (4) on differentiating a soft coordinate, including the one tree edge, and strictness for soft-only coefficients. At $j=0$ the cost-one part preserves the soft algebra. The classical soft outputs in (1) use only soft fields at this cost.

## Transfer by regular operators

Complete at a fixed semisimple point of an invertible spectral chart, retaining its full local parameters. Use the [fixed-slice projection](physical-pencil.md#a-fixed-slice-with-only-three-supports) with shift variables $s,\tau$, normal linear ghost $z$, higher normal vector and form modes $U,\Xi$, spectral matrix $M$ and plane field $x$. The variables $s,M,\Xi$ have cost zero, $\tau,z,U,x$ cost one. The slice projection preserves the cost on its nonzero terms. Its image on the soft algebra uses just the normal and shift variables. On this slice the classical differential raises cost by exactly one.

First split off the regular kernel pairs of the projection, using the [regular splitting construction](physical-higher.md#transfer-through-the-grounded-two-loop-operator). We record the choices needed to preserve the new filtration. In the linearization at the point **every** nonzero arrow raises cost by one. On the soft fields the first equation is transport of the background by $T$, and the normal vector receives the background multiplied by the plane-area coefficient. On hard fields the linear arrows on tests have costs $4\to3\to2\to1$: the area lift gives the lifted normal vector $bMy$, the normal vector gives a normal potential by contraction with the background, and a normal potential gives the Hamiltonian with function its evaluation on $My$ up to sign. These follow directly from $QX=-X\cdot\partial X+*(F\wedge F)/2$ and $QF=-\mathcal L_XF$. In particular the lifting coefficients $1/(l+2)$ match on the first arrow. The arrows on coordinates are reversed. The soft linear comparison has acyclic kernel separately, since taking the trivial representation of the plane $SL_2$ in the linear comparison is exact.

Choose homogeneous linear pair bases $r_i,q r_i$, with $q$ this linear differential, and equivariant sections of the linear projection. Complete to regular pairs $r_i,Qr_i$ with the same leading costs and correct the section by increasing order in deviations. Every defect of the chain identity on a letter of cost $c$ has cost at least $c+1$. The kernel contraction sending $q r_i$ to $r_i$ divided by pair count decreases cost by one, so each correction respects the filtration. For a soft letter the part of minimum cost can be taken in the soft algebra at every step. Indeed its defect at minimum cost uses only the soft algebra, and the contraction there stays soft. The kernel lifts themselves can be kept in that algebra at minimum cost by the same correction of their projected images. Thus the coordinate change and its inverse preserve the filtration, with an independent soft change on the associated graded. All steps preserve the block weight and excess of the [two original gradings](physical-pencil.md#which-fixed-slice-degrees-can-occur). The center $M$ has cost zero, so expansion there does not affect these arguments.

Use the three original support coordinates $v,Qv$ as literal lifts of the corresponding slice coordinates as in that splitting. On the slice replace $\tau$ by $Ds=zs-\tau$, where $D$ here denotes its classical differential. The three pairs $s,Ds$ are independent of all remaining coordinates in the split differential. Their support ideal is the same as that of $v=M s+\Xi(s)$ by invertibility of $M$ at the point. They too are soft pairs. In the split coordinates write
$$
             Q=Q_{\rm red}+\sum_{i\text{ in the pairs}} b_i\partial_{a_i},\qquad
             Qa_i=b_i,\qquad Qb_i=0 .                             \tag{5}
$$
The sum includes the kernel and shift pairs. The remaining algebra uses $M,z,U,\Xi,x$ and $Q_{\rm red}$ is the tensor sum of its normal and planar differentials.

We next eliminate **all** pair dependence from the positive-order operators before taking any Laurent residue. Work with regular finite-order differential operators, writing all coefficients on the left. Pair count includes occurrences of $a_i,b_i$ in coefficients and of $\partial_{a_i},\partial_{b_i}$ in derivative monomials. For the differential $[Q,-]$ the pair part acts linearly on this normally ordered expression, by (5) on coefficients and by
$$
         \partial_{b_i}\longmapsto(-1)^{|a_i|}\partial_{a_i},
              \qquad \partial_{a_i}\longmapsto0
$$
on derivative symbols. Here $|a_i|$ denotes parity. Use the graded derivation of the commutative symbol space reversing the two arrows on coefficients and on derivative symbols, with the same signs, then divide by positive pair count. Call this contraction $H$. It does not increase differential order. Its anticommutator with the pair part is identity off count zero. The remaining commutator $[Q_{\rm red},-]$ anticommutes with it, since it uses independent variables. Thus the full anticommutator is identity off count zero. The contraction reduces the minimum cost increase by one and preserves linearity over soft coordinates on the minimum-cost symbols that contain no soft derivatives.

At order $j>0$ suppose all earlier positive-order terms are independent of the pairs and use no pair derivatives. The part $E_j$ of the current coefficient of positive pair count satisfies $[Q,E_j]=0$ by the square-zero identity at that order. Conjugate the differential by $\exp(\lambda^j H E_j)$ on the left and its inverse on the right. This removes $E_j$ and only changes higher orders. A graded commutator of orders $u,v$ has order at most $u+v-1$, by cancellation of the top symbols. Hence the [grounded order bound](../grounded-contact.md#grounding-at-the-insertion) persists since
$$
 (1+2\lfloor i/3\rfloor)+(1+2\lfloor j/3\rfloor)-1
                        \le 1+2\lfloor(i+j)/3\rfloor .
$$
The conjugating operator has cost increase at least zero. At minimum cost it is linear over the soft algebra. This property persists in higher coefficients since the minimum-cost part of $Q$ preserves the soft algebra. More explicitly, a commutator of a soft-linear operator with the classical differential is soft-linear at the indicated cost because the derivative of a soft factor is soft there.

The constructions are coefficientwise in the perturbative parameter. For infinitely many Taylor coordinates each coefficient on a prescribed derivative tuple is a regular formal series using finitely many jets at each fixed deviation order. The pair homotopy changes a derivative index only to its own partner. In a composition of bounded-order operators one may work to fixed output precision, using only the finitely many jets appearing to that precision increased by the order of the left operator. These observations justify the contractions and conjugations in the completion. They extend to finite poles at each order by the quotient rule, so apply on the localization complexes. Taking the supported residue in the three shift pairs and ordinary contraction of the regular pairs now leaves a differential
$$
                 P=Q_{\rm red}+\sum_{\substack{j>0\\\text{perturbative orders}}}\lambda^j P_j
$$
through the solved prefix. It agrees with the undeformed comparison at order zero. The positive-order terms annihilate the unit, as the splitting and the contraction on derivative symbols preserve positive derivative count.

## The normal index and the coefficientwise plane operator

On a reduced word let $C$ be its cost, the total number of $U,z,x$ letters. Let $w$ be the planar Hamiltonian weight and let $3R$ be the sum of normal Taylor order minus one on the nonlinear letters of either parity. This agrees with the [ordinary index](resonances.md#positive-weights-and-the-plane-constant) on invariant words. Before taking invariants the definition can give rational numbers. The block weight and excess of this word are
$$
                         6R+3w,\qquad 6R+2w-C .
$$
The increments for $P_j$ are $12j,8j-1$. Therefore
$$
                  \Delta w=4j-2\Delta R,\qquad
                  \Delta C=1+2\Delta R .                          \tag{6}
$$
The cost inequality gives $\Delta R\ge0$, and parity makes this increment integral.

At $\Delta R=0$, $P_j$ for $j>0$ is linear over the soft algebra, so differentiates only $x$. Since it preserves $R$, its coefficients cannot contain $U$ or $\Xi$, whose individual indices are strictly positive. It may contain $M$ and $z$. In particular the ideal generated by $z$ is stable on this associated graded, also under the classical differential. After setting $z=0$ the positive-order terms act solely on the plane, with coefficients in $M$.

To identify the resulting operator, restrict **regular** coordinates to the original plane family, before imposing the shift support. In the split coordinates this sets all pairs and $U,\Xi,z$ to zero. The original regular operator descends to this family by the first part of the proof. The conjugations above leave its projected value unchanged. Indeed all coefficients of derivative monomials containing any pair derivative vanish on that family by descent, as one sees by testing on coordinate products. Terms of positive pair count without a pair derivative already have a pair coordinate in their coefficients. The homotopy on coefficients and derivative symbols preserves vanishing of these operator terms after projection. Thus every conjugating map induces the identity on the family, inductively at all orders. A term of positive $\Delta R$ applied to functions of $x,M$ alone vanishes on this restriction. Hence the operator at fixed index and $z=0$ is exactly $D_{\rm plane}$ on the planar part and the ordinary normal differential on the remainder.

For example, after this projection an existing nonlinear normal class cannot be removed by an order-one term from a larger index. At the same index its first outgoing test is insertion of $d_M[p,q]^3$ on the planar letters alone. A term from a smaller index can still enter through the higher-index part of the transferred operator. On the original completed problem the possible first nonzero coefficient must be studied together with these earlier equations. Exactness of the full local complex remains open.

Run `python3 -IB plane-transfer.py | cmp - plane-transfer.log` for the [incidence, grading and pair-sign checks](plane-transfer.log).
