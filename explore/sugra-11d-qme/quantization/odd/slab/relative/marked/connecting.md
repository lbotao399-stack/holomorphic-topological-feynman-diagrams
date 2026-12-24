# The scalar class and the pure-vector change

Use [the marked-vector identification](README.md#identification) at relative degree one. All cochains here are relative to the traceless linear fields. The marked vector $Y$ is defined by $\iota_Y\Omega=F\wedge F/2$ with the fixed volume $\Omega$. Write $X$ for the odd vector ghost, subscripts $0,1$ for Taylor orders and $\partial_i$ for total differentiation in the $i$th coordinate.

## The connecting map

Write an integrated degree-one coefficient as $Y_0^i J_i$, moving every derivative off the marked vector by parts. Here $J_i$ has eight strict ghosts of total excess sixteen. For a strict scalar $S_0$ of excess fifteen on the same eight slots, changing $J_i$ by $\partial_i S_0$ has no effect since $Y$ has zero divergence. The gradient map on these scalar cochains is injective by [translation exactness](README.md#identification). The strict differential $b$ is the bracket on the positive jets with orders at least two. On a scalar invariant it commutes with total differentiation. Indeed the unrestricted bracket conserves total momentum. Its part of order one in an omitted vector is the action of a traceless linear field and vanishes on the invariant. The order-zero part has order at most one after multiplication by the total momentum, and strict order is at least two. On $Y_0^i J_i$ transport of the mark, after integration by parts, likewise has order at most one in the omitted vector. Hence the strict differential is $b$ on the four-index coefficients and their five-index relations. Closure in their quotient is equivalent to
$$
                   bJ_i=\partial_i S,\qquad bS=0 .
$$
Here $S$ has nine strict ghosts of total excess fifteen. The second equation follows by applying $b$ and using injectivity. Changing the lift of $J$ changes $S$ by $bS_0$. This is the connecting map $\delta$ to the five-index cohomology.

## The translation lift

Put $\theta=X_0$, $T=\theta^1\cdots\theta^5$ and $T_i=\partial T/\partial\theta^i$ with the left exterior derivative. Contractions with $T_i$ use the ordered translation frame. Thus $\theta^j T_i=\delta^j_i T$. Use the coefficient of $T$ on the left for the integrated projection, omitting its common degree sign.

For the ordinary Chevalley–Eilenberg differential $d$ on relative cochains omit $X_1$. Then $d\theta=0$, $dY_0^i=-\theta^j\partial_jY^i$ and the differential on strict coefficients is $b-\theta^j\partial_j$. The two-term expression
$$
                K=T Y_0^i J_i-T_i Y_0^i S
$$
is closed. In fact
$$
 \begin{aligned}
 d(T Y_0^i J_i)&=-T Y_0^i\partial_i S,\\
 d(T_iY_0^i S)&=-T(\partial_iY^i) S-T Y_0^i\partial_i S .
 \end{aligned}
$$
Its top coefficient is the required integrated class. This proves the lift directly, including the term with four translations.

The [Euler insertion](README.md#the-residual-test-after-pure-vector-changes) $IY_0=-\theta$ gives $IK=5 T S$. Let $e[S]=[T S]$ in degree fourteen and weight ten of the relative cohomology without a mark. This is well defined since $d(TS_0)=-T b S_0$. It is the map taking a strict scalar expression into its integrated class. Let $D$ replace one odd vector by the even mark. Consequently
$$
                  I=5e\delta,\qquad e\delta D=2
$$
on marked and pure cohomology respectively. The second identity uses $ID=10$ on the pure class. The sign in these formulas is for the same choice of left translation coefficient in both degrees.

Here $\partial_*$ is the map on strict cohomology induced by the gradient. Exactness of the sequence of the five-index coefficients, the four-index coefficients and their quotient gives $\operatorname{im}\delta=\ker\partial_*$.

It follows that the marked class can always be changed by the pure-vector generator $D(T S)/2$. Subtract this term and include the induced change of the higher physical primitive. The new scalar connecting class is
$$
                 [S]-\tfrac12\delta D e[S]
                \in \ker e\cap\ker(\partial_*).
$$
In particular a scalar class detected injectively by integration on $\ker(\partial_*)$ causes no further obstruction. More precisely, if the four-index degree-eight group vanishes, the connecting map identifies the marked cohomology modulo pure changes with this intersection. Indeed $\delta$ is then injective with image $\ker(\partial_*)$, and the two displayed identities split off the pure changes. No injectivity of integration on the full scalar complex is required.

## Return to the physical coefficient

In the left-translation convention,
$$
                     D(T S)=T_iY_0^i S-T D S .
$$
Thus subtracting $D(T S)/2$ in the ordinary complex adds $d_2 S/2$ on integrated symbols. For the [power-seven change](../#ranks) take $Z=-S/2$ as the strict integrated pure-vector generator. For a simultaneous generator $Z+Z_2$ with two-form primitive $Z_2$, subtract $Q(Z+Z_2)$ from the current ten-input interaction $A$. The first three components become
$$
  A_0,\qquad A_2-d_2Z-d_0Z_2,\qquad A_4-d_2Z_2 .
$$
Here $d_0 Z=0$. Add to the power-fourteen primitive the term
$$
  \frac6{2^{32}\pi^{20}}\left(
   \{A,Z+Z_2\}-\tfrac12\{Q(Z+Z_2),Z+Z_2\}\right).
$$
Here $A$ is the interaction just before this change. When $Z$ is present, the correction to the [first three equations](../../../retained.md) may already start at one field strength. Keep that component as well. For successive changes apply the formula to the updated interaction each time.

The two-term lift and the splitting are due to `mt_orbit_review`. The [joint rank calculation](bracket/) proves that the four-index class at eight slots and the scalar intersection at nine slots both vanish.
