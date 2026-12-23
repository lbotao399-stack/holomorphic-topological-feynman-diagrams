# The scalar five-dimensional equation for unrestricted Ward vertices

Use the [strict calibrated problem](uniform.md) at unit cubic coupling and the canonical sign of the [unit curvature calculation](../curvature-coupling/third-order/#signs-and-dependence-on-the-second-order-primitive). For **every** solution through a finite order in $B'$, its planar binary response through that order is the [unique scalar solution](../curvature-coupling/fourth-order/planar-bracket/all-orders.md). Here $B'$ requires the ten Ward equations and differentiation of each vector. Constant field strengths and linear vector jets may occur at arbitrary higher vertices. By the [matching theorem](uniform.md#a-common-tower-of-representatives), extension of a given initial prefix in $A'$ can always be tested with these Ward representatives when the prescribed prefix already satisfies the Ward equations.

More precisely, the scalar projection of the first unsolved residual is independent of **all** choices of the solved Ward coefficients with the same $J$. The scalar component can be subtracted at every order by the [strict lift](../curvature-coupling/fourth-order/planar-bracket/quotient.md). The equations for the remaining interaction still include all nonlinear normal modes.

## The binary response on the linear background

Split the space into a plane with volume $dw\wedge dz$ and a normal three-space with coordinates $y$ and volume $\nu_3$. Use the [planar conventions](../curvature-coupling/fourth-order/planar-bracket/#closure-on-these-fields) on
$$
                    X=x(w,z),\qquad F=\iota_{My}\nu_3 ,
$$
where $x$ is any planar Hamiltonian vector field and $M$ any traceless matrix. For a Ward interaction $S_j$ of order $j$ let $V_j$ be its evolutionary Hamiltonian derivation on $X,F$. We claim that $V_jF=0$ and $V_jX$ is a planar Hamiltonian field independent of $y$, bilinear in $x$.

Every normal constant two-form $f=\iota_b\nu_3$ has Ward action zero on these fields. Its action supercommutes with $V_j$ by the [two orientations of the pairing](../curvature-coupling/fourth-order/#the-ten-constant-two-form-actions) and the Ward equation. In particular
$$
                 f\wedge V_jF=0,\qquad d\iota_{V_jX} f=0
                 \qquad\text{for every }b .
$$
Here $d$ is spatial exterior differentiation. Thus $V_j F$ is purely normal and, by closedness, independent of the plane. The mixed part of the other equation makes the normal vector output independent of the plane. Its normal derivative matrix $A$ satisfies $(\operatorname{tr} A)1_3-A=0$, hence $A=0$. A local polynomial in jets of a free planar Hamiltonian killed by the total plane derivatives is independent of those jets, by examining the highest jets first. This eliminates the form output by its odd vector count. The constant normal vector is zero since a generic diagonal $M$ has a diagonal stabilizer with no fixed vector, and the expression is polynomial in $M$. The remaining plane field is divergence-free.

For this output take the potential variation with a plane covector. Let $m$ be the number of remaining form factors and $l$ the number of undifferentiated ones in a monomial after moving derivatives off the variation. All background form factors have orders zero or one. The normal covector excess must be three times the determinant exponent, so
$$
        3m-l=3(j+m/2),\qquad
        m=2j+2l/3,\qquad \#x=2-2l/3 .
$$
The case $l=3$ has no plane input and cannot give a plane vector. Consequently $l=0$, $m=2j$. On two planar exponential Hamiltonians of momenta $p,q$ the output multiplies the classical Hamiltonian vector at $p+q$ by an alternating polynomial in the two momenta. Indeed the planar transverse polynomial vector at $p+q$ is a polynomial multiple of the vector dual to $p+q$ by the syzygy of its two coordinates. Invariance and the plane weight then give the order-$j$ binary multiplier
$$
             c_j(M)[p,q]^{2j+1},\qquad [p,q]=p_wq_z-p_zq_w ,
$$
with the common sign of the classical response. Here $c_j$ is a degree-$2j$ conjugation invariant, hence a polynomial in $d=-\operatorname{tr}M^2/2$ and $V=(\operatorname{tr}M^3)^2$. In these conventions $c_0=1$, $c_1=d$. The tree brackets restrict to the ordinary scalar Jacobi expression since each Hamiltonian derivation is tangent to the family and fixes $M$.

## Ward actions with nonplanar currents

Consider a contact with $n=2r>0$ loops and the [four hard external inputs](../curvature-coupling/fourth-order/planar-bracket/reduction.md) of three planar Hamiltonians and one plane potential. Take the latter as the test of the vector output, eliminating its momentum by conservation. Represent each normal background first jet by the term linear in $q$ of
$$
                    F=\iota_v\nu_3\,e^{q y},\qquad q(v)=0 .
$$
The traceless rank-one matrices $v\otimes q$ span the traceless matrices. In the computation **keep all normal momenta** until the final coefficient extraction. In particular a soft form at a higher vertex may initially supply a normal momentum to a different vertex or to the heat form.

At a vertex count its internal flags and its hard external inputs together, calling their total $h$. All other flags are normal background forms. Every nonzero contact has $h\ge2$ at each vertex by the zero for a leaf. A hard momentum $p=(u,v')$ consists of a plane covector $u$ and normal covector $v'$. First use nonzero $u$. Choose a planar vector $w_0$ with $u(w_0)=1$ and put $\ell=\iota_{w_0}(dw\wedge dz)$. Thus $[u,\ell]=1$. In the transverse vector space and potential quotient use these four types of hard flags, with their exterior degrees:
$$
\begin{array}{c|c|c}
 \text{degree}&\text{hard test}&\text{normal exterior representative}\\ \hline
 0& u_p=(u_z,-u_w)&1\\
 1& \text{normal potential }\alpha&\alpha\\
 2& (-v'(t)w_0,t)\ \text{for a normal vector }t&\iota_t\nu_3\\
 3& \text{plane potential }\ell&\nu_3 .
\end{array}                                                       \tag{1}
$$
All vector tests are transverse and the four potential directions are independent modulo $p$. The normal Ward action kills each soft form separately. On the hard tests it is precisely contraction by $b$ on the right column. For degree one this follows from $(f\wedge p\wedge\alpha)^\sharp=\alpha(b)u_p$. For degree two use $-\iota_t f=\iota_b\iota_t\nu_3$. In degree three
$$
                 (f\wedge p\wedge\ell)^\sharp=(-v'(b)w_0,b).
$$
Use opposite $w_0$ for the opposite momentum. The lifted normal vector pairs to zero with $\ell$, and $u_p$ pairs to zero with every normal potential. Thus the edge pairs precisely degrees adding to three, with the same matrix as on planar currents. The computation on these spaces gives the full contraction since a longitudinal vector term pairs to zero with the opposite exact-shift invariant potential variation, as in [the transverse replacement](../curvature-coupling/fourth-order/planar-bracket/fifth.md#the-three-remaining-flags).

For fixed soft waves and hard momenta the hard tensor is killed by the three independent diagonal contractions, including the alternating slot signs of [the exterior convention](../curvature-coupling/fourth-order/planar-bracket/#normal-polarizations-and-the-ward-sign). Equivalently its representing exterior multivector contains all three diagonal vectors as factors. Therefore its total hard exterior degree $t_*$ is at least three, with a single possible polarization tensor at equality. For the classical cubic this uses the Ward identity on transverse slots. If $j$ is the vertex order, its number of soft flags is $m=2j+3-h$. Writing $n_i$ for the number of hard flags of degree $i$, its odd form count gives
$$
                  t_*=n_1+2n_2+3n_3\equiv h\pmod 2.
$$
In particular every vertex obeys $h+t_*\ge6$.

The assumption on the plane projections of the currents loses no graph. If all hard external inputs are at one vertex the plane sources are zero and the plane current rows vanish. Otherwise remove graphs with a [bridge or cut vertex](grounded-contact.md#grounding-at-the-insertion). For two different hard vertices any edge lies on a simple path between them. Indeed in a two-connected graph the edge and an added edge joining these vertices lie on a common cycle, by the two disjoint paths theorem. Extend the path to a spanning tree and let all other conductances tend to zero. A source pair on the endpoints then gives a nonzero current on that edge. Thus for generic times and balanced plane momenta every edge has nonzero plane projection. All resulting contracted identities extend by continuity. Collinear projections at individual vertices will be included below.

## Saturation and the absence of higher bivalent vertices

There are $5n+2$ vertices and $6n+1$ edges. The four hard external flags have total degree three. Hence
$$
 \sum_{\text{vertices}}(h+t_*)
      = 2(6n+1)+4+3(6n+1)+3=6(5n+2).
$$
Every vertex saturates its inequality. The only possibilities are $(h,t_*)=(2,4),(3,3)$. There are exactly $3n$ of the first kind, since $3(5n+2)-(2(6n+1)+4)=3n$.

Under common scaling of all plane momenta, scale $w_0$ and $\ell$ inversely. The degree of the tensor in (1) is
$$
          2D+2n_0-2n_3=4j+h+2-t_*,
          \qquad D=j+(m+n_1+n_3-1)/2 .
$$
Indeed the determinant character is $D$. Relative to geometric transformation of the fields under this scaling, the plane vector $u_p$ contributes two extra units and the plane potential $\ell$ two fewer. The lifted vectors in degree two transform geometrically. The degree under common scaling of **normal momenta only**, keeping the normal soft polarizations $\iota_v\nu_3$ fixed, is
$$
          3D-2m-n_1+n_2=2j+(h-6+t_*)/2=2j .                      \tag{2}
$$

For $h=2$ the two hard flags must be internal and their plane momenta are opposite. The same scaling of these collinear covectors is realized by an $SL_2$ transformation, choosing $w_0$ on the dual eigenline and $\ell$ accordingly. Thus the homogeneity $4j$ forces zero for $j>0$. Only the $3n$ **classical** normal marks survive. The classical two-flag tensor has no dependence on normal momenta apart from the extracted soft field strength. This follows either directly from the two classical variations or from (2), since its dependence is polynomial in normal momenta. In the three-potential vertex vary two flags first to keep the remaining external potential as the soft field strength.

## The shear at a three-flag vertex

At $h=3$ the equality $t_*=3$ gives the classical exterior tensor times a scalar. A volume-preserving shear on covectors
$$
                    (u,v')\longmapsto (u,v'+Bu)
$$
fixes all soft waves and their fields. The normal potential and plane vector in (1) stay fixed. The lifted normal vector changes, relative to the new lift, by a plane vector transverse to $u$. The plane potential changes by a normal potential. Each correction **lowers the exterior degree by two** and thus vanishes in the degree-three test. The tensor is consequently unchanged under the shear with hard polarizations expressed in their respective bases.

For two independent hard plane momenta choose $B$ to set both their normal components to zero. The third normal momentum then equals the negative sum of the soft momenta at that vertex. This proves independence of the routing of normal momenta. It holds for collinear plane momenta too, by extending the identity between the original tensor and its evaluation with normal momenta $0,0,-\sum q$ from generic plane momenta. One may choose $w_0$ regularly on a chart for each nonzero plane momentum. The vertex identity requires conservation at this vertex alone.

Now (2) uses exactly $2j$ powers of the momenta of the $m=2j$ local soft fields. Each has only one power available after the field strength is extracted. Every one must therefore be used at this vertex in the desired coefficient. No other vertex can supply a missing power, and no power of these soft momenta remains for the heat determinant. Including the Taylor factor $1/(2j)!$, the value on two planar vectors and the test potential is exactly the binary coefficient already computed from $V_jX$. Hence the three-flag tensor in every polarization is the original scalar cubic tensor with multiplier $c_j(M)[p,q]^{2j+1}$. The normal degrees in (2) also show why an undifferentiated $F$ in a higher density causes no extra terms in this result.

## Consequence for the obstruction

Only the classical marks can feed the $3n$ normal rows of the heat determinant. Their individual soft derivatives occupy the split-time columns of [the normal determinant calculation](../curvature-coupling/fourth-order/planar-bracket/reduction.md#removing-the-normal-insertions). All other factors have just been shown to take the same values as in that calculation. The edge orientation, the heat and spinor determinants, the sums over placements and the Taylor divisors are therefore unchanged. Their product supplies $(\det M)^n(\det L)^3$, with $L$ the period matrix, giving the same scalar five-dimensional parameter
$$
                     \hbar_5^2=-\frac{(\det M)^2\hbar^2}{64\pi^6}.
$$
This proves the scalar reduction for arbitrary Ward vertices. With $\lambda^3=\hbar^2/(14\,155\,776\pi^{10})$ the [scalar recursion](../curvature-coupling/fourth-order/planar-bracket/all-orders.md#recursion) fixes every binary coefficient successively. In particular every solved Ward prefix has those coefficients. On a singular matrix they sum, through the solved orders, to the Moyal series with parameter squared $24\lambda d$. The quantum terms on an invertible matrix are retained.

Take a first unsolved order $k$ and fix any strict relative lift of the required scalar coefficient at $k$. Adding its classical differential cancels the scalar response of the residual for every lower Ward choice. Any remaining Ward correction that solves the equation must have zero binary response, by the injectivity of the scalar cubic change for $k\ge2$. Thus the same prescribed binary part can be imposed at all cutoffs. The argument does not impose two vector derivatives or a differentiated form on the unknown kernel.

For the limit of this reduction, keep soft normal fields but change the hard test. If it has $H$ hard external flags of total exterior degree $T_*$, the sum of the nonnegative even excesses $h+t_*-6$ is $H+T_*-7$. At $H+T_*=9$ the only possible new vertex types are $(2,6),(3,5),(4,4),(5,3)$, with at most one per graph. The first still vanishes by collinear scaling, of weight $4j-2$. The other three are the first types requiring additional information. For example six hard flags with one plane potential and five planar vectors permit such a vertex. The scalar response alone does not settle this test.

Run `python3 -IB unrestricted-plane.py | cmp - unrestricted-plane.log` for the [arithmetic checks](unrestricted-plane.log) of (1), the shears and degree counts.
