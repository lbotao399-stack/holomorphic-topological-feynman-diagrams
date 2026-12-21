# Four-point diagrams on the E-string tensor branch

Take even background currents on a flat complex threefold. Use the [six free slots](../../../subject/physics/m5/M5_HEAT.md#six-slots) on each separated five-brane. Write $X$ for a holomorphic vector field, $A$ for the residual $\mathfrak{sl}_2$ current and $G$ for an $\mathfrak e_8$ current. The free fields are neutral under $G$. The [magnetic sources](usp.md) use the charge convention of the five-dimensional calculation, extended from the maximal-rank rotation algebra by the invariant quadratic form. Use the [positive worldvolume descent sign](../../../subject/physics/m5/inflow.md#twisted-free-field-check). The background fields have no internal propagators.

For incoming holomorphic covectors $p_0,\ldots,p_3$ adding to zero put $\Delta=\det(p_0,p_1,p_2)$ in volume order. For a homogeneous quartic let $\operatorname{pol}$ take the coefficient of the four independent wave parameters, without division. With these conventions the four-current value including the centre of mass is
$$
  \frac{\hbar\Delta}{(2\pi\mathrm i)^3}
   \operatorname{pol}\left[
       \frac{Q}{24}(n^2+s c_3-c_2 n)
       +\frac12\sum_{\substack{1\le j\le Q\\\text{orthonormal brane metric}}}
              \left(x+\frac{s^2-c_2}{2}+(j-1)n\right)^2
                      \right].
$$
Here $s,c_2,c_3$ are the three elementary symmetric functions of the tangent matrix $-\partial X$, in the [threefold restriction](estring.md#holomorphic-restriction). The remaining arguments are
$$
 u^2=\tfrac12\operatorname{tr}_2 A^2,\qquad
 n=s^2/4-u^2,\qquad
 x=-\tfrac1{120}\operatorname{Tr}_{248}G^2 .
$$
The last sign follows because the Chern character uses $\exp(\mathrm i F)$ for the scaled anti-Hermitian curvature $F$, so $G$ represents $\mathrm iF$. The factor multiplying the tree is fixed by the [tensor-branch normalization](../../../subject/physics/m5/branch.md#tensor-branch-charges) and the [five-dimensional magnetic sources](usp.md). No overall coupling is estimated from the four-wave equations.

## Two free wheels

The unary symbol on a wave with vector coefficient $v$, covector $p$ and current $A$ has three blocks at incoming momentum $k$,
$$
 \left(k(v)+p(v)/2\right)1_2+A,\qquad
 (k+p)(v)1_3-v\otimes p,\qquad (k+p)(v).
$$
For each cyclic order take the successive incoming shifts starting at zero and subtract their barycentric mean on the edge-time simplex. Multiply the matrices with the last site on the left. The first trace gives the hypermultiplet. Subtract the middle trace from the last for the tensor. There are six orders with slot zero fixed, each with factor $1/(2\cdot3!)$ for a normalized simplex average. The first divisor is the self-pairing and the second is the simplex volume. The antisymmetrization sign cancels the determinant sign.

The [replay](ewheel.py) uses the [35-node exact degree-four rule](../../../subject/physics/m5/heat.py) for this product of four affine symbols. Set $p_0,p_1,p_2$ to the coordinate covectors. Taking three independent vector and three independent current components at every site gives $6^4=1296$ components for each trace. Denote $p_1(T)=s^2-2c_2$, $p_2(T)=c_2^2-2s c_3$. After stripping the common factor and polarizing, the two rows agree componentwise with
$$
 \begin{aligned}
 I^{\rm free}&=\frac{7p_1(T)^2-4p_2(T)}{5760}
                             -\frac{p_1(T)u^2}{48}+\frac{u^4}{24},\\
 I^{\rm tensor}&=\frac{n^2+s c_3-c_2 n}{24}-I^{\rm free}.
 \end{aligned}
$$
There are 76 and 36 nonzero entries respectively. Linear covariance covers every independent momentum triple. The identity extends to the dependent triples by polynomiality. Dropping exactly one hypermultiplet wheel removes the decoupled centre.

## Two linear vertices

Use the [one-form Hamiltonian](../../../subject/physics/m5/M5_GS.md) $h_\beta=\int\beta\wedge B$ for the two-form field $B$. For each brane let the symmetric bilinear form be the polarization of the measured $dH_j$, with its diagonal value unchanged. On waves $i,k$ with vector coefficients $v_i,v_k$ it gives
$$
 (dH_j)_{ik}=
 -\frac{\operatorname{Tr}_{248}(G_iG_k)}{120}
 +\frac{p_i(v_k)p_k(v_i)+j p_i(v_i)p_k(v_k)}{4}
 -\frac{j-1}{2}\operatorname{tr}_2(A_i A_k).
$$
Indeed $c_2=(s^2-\operatorname{tr}((\partial X)^2))/2$. Use the antisymmetric potential
$$
 \beta_{ik}=-2(dH_j)_{ik}(p_k-p_i)
           =-4(dH_j)_{ik}p_k\pmod{\mathbb C(p_i+p_k)}.
$$

To see closure, send a vector field and its two currents to $(X,-\partial X,A,G)$ in vector fields acting on three current algebras. This is a Lie map since
$$
 -\partial[X,Y]=-X(\partial Y)+Y(\partial X)
                         +[-\partial X,-\partial Y].
$$
For an invariant pairing $b$ on the current algebra the one-form $b(U,\partial V)$ is skew modulo exact one-forms. The cyclic sum of $b([U,V],\partial W)$ equals $\partial b(U,[V,W])$ by invariance. Lie derivatives commute with $\partial$. The potential is the pullback of this cocycle with multiplier $-4$. Exact one-forms vanish on $\partial B=0$. The [jet homotopy](../../../subject/physics/m5/M5_HEAT.md#the-classical-coupling-requires-higher-currents) lifts the remaining linear defect to the central top form, so it does not enter the square.

For the three signed partitions the Poisson bracket gives
$$
 \begin{aligned}
 &\sum_{\substack{ik|lm=01|23,\,02|13,\,03|12\\\text{pair partitions}}}
   \operatorname{sgn}(iklm)
          \det(\beta_{ik},p_l+p_m,\beta_{lm})\\
 &\qquad=-16\Delta\big((dH_j)_{01}(dH_j)_{23}
        +(dH_j)_{02}(dH_j)_{13}+(dH_j)_{03}(dH_j)_{12}\big)\\
 &\qquad=-2\Delta\operatorname{pol}((dH_j)^2).
 \end{aligned}
$$
Multiplying by the squared linear coupling $-\hbar/(4(2\pi\mathrm i)^3)$ gives the indicated positive half square. A linear matter vertex cannot occur on a loop of quadratic matter vertices. Distinct branes have zero mutual brackets.

## Separating the sources

On the root $\mathfrak{sl}_2$ of [the branching test](k3.md#one-wall-before-the-charge-constraint) one has $x=-\operatorname{tr}_2G^2/2$. Use the diagonal matrix with entries $1,-1$ on every displayed current. In vector slots use the indicated coordinate vectors, dual to the ordered momentum frame. The bare exchange and its summed contribution after stripping $\hbar\Delta/(2\pi\mathrm i)^3$ are

| Slots | Vector coefficients | Bare at brane $j$, $\Delta=1$ | Sum with coupling |
|---|---|---:|---:|
| $G,G,G,G$ | | $-48$ | $12Q$ |
| $X,X,G,G$ | $e_1,e_2$ | $4j$ | $-Q(Q+1)/2$ |
| $X,X,G,G$ | $e_2,e_1$ | $4$ | $-Q$ |
| $A,A,G,G$ | | $-16(j-1)$ | $2Q(Q-1)$ |
| $A,A,A,A$ | | $-48(j-1)^2$ | $2Q(Q-1)(2Q-1)$ |

The [component test](ewheel.log) uses all 729 independent triples for the cocycle and all 6561 balanced quadruples for the square, with the additional three components in that root subalgebra. Two and three distinct $j$ values suffice by degrees one and two. The invariant-pairing proof covers the full gauge algebra. The comparison is on the stated even background algebra and uses no odd extension.
