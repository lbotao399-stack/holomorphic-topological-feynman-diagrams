# The positive vector equation in the rank-one overlap test

Use the [restriction-compatible quotient](one-image.md) on the essential-cubic open $X$ and its restriction to $S$. The positive vector equation improves the bound from $226$ to
$$
             \dim\operatorname{im}\big(H^{15}(X)\to H_{\rm low}^{15}(S)\big)
                    \ \le\ 21+21+4+78=124 .
 \tag{1}
$$
Thus at least $1516-124=1392$ directions of the [overlap test](one-overlap.md) cannot occur by restriction from $X$. The bound concerns the same three lengths as before.

## The fourth-degree equation

Retain $Y,W,\mathfrak n,A,B,B',G,L$ from the [four-dimensional character calculation](one-image.md#a-four-dimensional-character-calculation). In particular $A$ omits the coefficient $Q_0$ of $z^3$, $B'$ restores it, and $L$ is the space of fourth-degree tests annihilating $z^4$. An ordinary fourth-degree slot in the scalar row has coefficient module $A_{11,4}\otimes L$.

For $g\in G$ write $Z$ for the corresponding vector on the four variables, with $Zz=u z^2$ and $\operatorname{div}_y Z=-u z$. The omitted $x$ component is $-uzx$. The [variation of the fourth-degree potential](one-overlap.md#the-fourth-degree-test) gives the map on functionals
$$
             \Phi_Q(F)(g)=F(ZQ+2u z Q).
 \tag{2}
$$
For the full cubic and full fourth power this is shear-equivariant since $z$ and the component $u$ are shear invariant. For $F$ in the test kernel $L$ it is independent of the omitted cubic coefficient provided $F$ is. The target can be included in the full $G^*$ coefficients, since the wedge directions act trivially in (2).

Let $c$ represent a class in $H^1(\mathfrak n,A_{11,4}\otimes L)$ of $z$ weight eight in the $SL(Y)$ invariants. To survive the first positive vector differential it is necessary that
$$
                    \Phi_Q(c)=d_{\mathfrak n} v
                    \quad\text{in } A_{12,4}\otimes G^* ,
 \tag{3}
$$
where $d_{\mathfrak n}$ is the shear differential. In fact (2) is the only preserving substitution on the scalar row with a positive vector. Neither the low excesses nor the cubic base has an order-zero variation by this vector. Brackets of the vector with translations increase the length, and the bracket with the shears is included in the coefficient action in (3). The no-test rows have zero contribution to this projection. After taking translation cohomology there are no remaining columns with an unsaturated translation. Thus the first equation with a positive vector is exactly (3) on the indicated projection, up to a common sign. If a primitive is initially taken over $X$, inclusion into the full $G^*$ and extension of sections of the translation quotient give the polynomial $v$, as in the [translation calculation](one-image.md#the-four-translation-equations). Exactness of a global one-cocycle in the sheaf complex already gives a global degree-zero primitive since it starts in degree zero.

In $B'_{11,4}\otimes\operatorname{Sym}^4 W$ one has
$$
                     c=d_{\mathfrak n} F
$$
for a unique $F$ in the given invariant weights. First cohomology vanishes by the [pure fourth-power argument](one-image.md#one-fourth-degree-test). Zeroth cohomology would require $(7,7,7,8)$ in the full module, with no contribution from the shifted first cohomology by (5) there. Put
$$
                         h=\partial_{Q_0}F,\qquad p=F(z^4).
$$
Both are shear invariant, because the original $c$ omits both of the restored coordinates. The pair $(h,p)$ determines the class. If both vanish, $F$ is already a primitive in $A_{11,4}\otimes L$. Changing $c$ by a boundary there leaves the pair unchanged.

By (3), $\Phi_Q(F)-v$ belongs to the single line in $B'_{12,4}\otimes G^*$ from the [quadratic vector calculation](one-image.md#one-quadratic-vector). Its generator is $u\,p_{\rm rad}$, with $p_{\rm rad}$ the copy of $(\det W)^7$ in that calculation. Differentiating in $Q_0$ gives, for a scalar $b$,
$$
                \Phi_Q(h)(g)+5u\,p
                    =b\,u\,\partial_{Q_0}p_{\rm rad}.
 \tag{4}
$$
Indeed $Z(z^3)+2u z^4=5u z^4$ and $v$ is independent of $Q_0$. In particular $h$ annihilates $ZQ$ for every homogeneous quadratic vector $Z$ on the four variables satisfying $Zz=0$ and $\operatorname{div} Z=0$. Given $h$, equation (4) leaves at most one more dimension for $p$ by taking $u=1$.

## Two traces

On the space of all forty homogeneous quadratic vectors on the four variables the map
$$
                     Z\longmapsto(Zz,\operatorname{div}Z)
$$
is onto the quadratics and linear polynomials. Prescribe the $z$ component first and integrate the remaining divergence in one $y$ direction. By the vanishing just obtained there are unique tensors $\psi,a$ with
$$
                        h(ZQ)=\psi(Zz)+a(\operatorname{div}Z)
                         \qquad\text{for every }Z .
 \tag{5}
$$
The divergence here uses all four variables. These tensors are shear invariant, since the map is equivariant and $h$ is invariant. The quadratic trace $\psi$ belongs to $B'_{11,4}\otimes\operatorname{Sym}^2 W$ at weight six. The linear trace $a$ belongs to $B'_{11,4}\otimes W$ at weight five. The extra unit of weight for $\psi$ comes from evaluation on $z$. Both calculations take $SL(Y)$ invariants.

By [the two exact sequences and the nilradical weights](one-image.md#a-four-dimensional-character-calculation), the multiplicities are
$$
 \begin{array}{c|c|r}
       & \text{highest weights before and after the }\rho\text{ shift}
           &\text{dimension}\\\hline
  \psi &(7,7,7,6),\ (7,7,7,8)&39\\
  a &(7,7,7,5),\ (7,7,7,7)&38 .
 \end{array}
$$
For each row tensor the corresponding full modules with the indicated symmetric power of $W$. There is no shifted first-cohomology contribution in these scalar weights.

## Why a tensor with zero traces vanishes

The remaining possibility in (5) would be a functional annihilating the fourth-degree part of the Jacobian ideal of a four-variable cubic. We give a degree argument over $B'$ so that the quadratic dual and its apolarity relations are retained.

For a smooth cubic the map
$$
                \mathcal D_Q: Z\longmapsto ZQ
$$
from the forty quadratic vectors to the thirty-five quartics has rank $34$. The four gradient quadrics form a regular sequence and the kernel consists of the six skew gradient relations. The same rank holds at a generic singular cubic. The discriminant is irreducible by the incidence of a marked singular point, and the [replay](one-traces.py) verifies rank $34$ at
$$
                     Q=z(y_1^2+y_2^2+y_3^2)
                         +y_1^3+y_2^3+y_3^3 .
$$
The point $[0:0:0:1]$ is singular and the gradients are independent. The rank bound from the six relations is saturated by reduction modulo $1009$. Thus the locus where the rank or gradient independence fails has codimension at least two in the cubic space.

On the rank-$34$ locus with independent gradients fix volume forms on the two coefficient spaces. Let $\kappa(Q)$ be the exterior product of the six skew relations in a fixed order. A generator of the one-dimensional annihilator is
$$
    \tau_Q(P)=
       \frac{\operatorname{vol}_{35}
                  (\mathcal D_Q Z_1,\ldots,\mathcal D_Q Z_{34},P)}
            {\operatorname{vol}_{40}
                  (\kappa(Q), Z_1,\ldots,Z_{34})} .
$$
Choose the $Z_i$ so that the denominator is nonzero. The quotient is independent of the complementary basis because both determinants change by the same factor. This is a regular nowhere-zero generator on that open, homogeneous of cubic degree $34-6=28$.

The good locus still has complement of codimension at least two in $\operatorname{Spec}B'$. To check this, project to the full cubic $Q$. The fibre is the annihilator of its four derivatives and $z^2$ among the ten quadratic dual components. Its dimension is five except when some nonzero derivative direction gives a multiple of $z^2$, allowing zero. For a fixed projective direction the map from the twenty cubics to the ten quadratics is onto, so the exceptional cubic locus has dimension at most $20-9+3=14$. Even with fibres of dimension nine its inverse image has dimension at most $23$. The whole incidence is a complete intersection of dimension $25$ by (3) and (4) of the [preceding calculation](one-image.md#the-four-translation-equations). Off the exceptional set it is a vector bundle, hence irreducible and smooth there. It follows that the incidence is integral and satisfies the depth condition for extension of regular functions across this codimension-two complement. The additional rank failure on the ordinary five-dimensional fibres also has codimension at least two.

If $\psi=a=0$, write $h=g\,\tau_Q$ on this good locus. The coefficient $g$ is regular there and extends to $B'$ by the preceding paragraph. It would have cubic degree $10-28=-18$, impossible in this nonnegatively bigraded quotient. Hence $h=0$.

Thus (5) embeds the possibilities for $h$ into spaces of combined dimension $39+38$. Equation (4) leaves at most one further parameter. The resulting bound for the fourth-degree contribution is
$$
                            39+38+1=78 .
$$
Combining with the three no-test rows and the zero vector row proves (1).

Run `python3 -IB one-traces.py | cmp - one-traces.log` with the [character script](one-image.py) in the same directory.
