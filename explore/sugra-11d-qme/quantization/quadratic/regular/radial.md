# The radial restriction at order seven

The image of a **relative** class on the regular frame in absolute degree $23$, weight $55$, has dimension at most **13**. Here relative refers to all $\mathfrak{sl}_5$ linear insertions before passage to the moving frame, or to $K$-basic cochains in that frame. The [physical calculation](physical.md) uses the relative quotient and retains the lower nonrelative terms.

## Comparing the two frame complexes

Use the [regular frame](puncture.md) and a connection on the fixed jet complex $B$ for $K=SO_3\times\mathbb G_m$. Take the rotation projection of the linear ghost together with the torus connection of [the absolute calculation](frame.md). Write $\beta$ for the rotation curvature, $\Omega$ for the torus curvature and $s=\operatorname{tr}_3(\beta^2)$. The horizontal differential is the projection of the full differential to zero connection letters. It fixes both curvatures by Bianchi and has square given by curvature action, hence zero on invariants.

In moving coordinates relative cochains are $K$-basic in $B$, since the left action removes the frame forms as in [the relative supported calculation](../../odd/rank-three.md#taking-the-relative-frame-before-separating-the-translations). The absolute complex is the simultaneous $K$-basic part of $\Lambda\mathfrak{sl}_5^*\otimes B$. The map from the first to the second is modeled by adjoining exterior generators with
$$
 D e_3=s+8\Omega^2,\qquad D e'_5=\Omega^3,\qquad
 D e'_7=D e'_9=0 .
 \tag{1}
$$
To prove the comparison use the trace transgressions from the flat frame connection to the jet connection and the [same changes of generators](frame.md#a-cartan-presentation). In the target subtract the jet connection from the full Maurer form. Its components are horizontal and together with horizontal jets freely generate the horizontal algebra before taking $K$ invariants. Filter by degree outside the twenty-four resulting exterior letters. The preserving differential is the Lie algebra differential on these letters with the horizontal jets as spectators. Indeed differentiating the difference gives its negative square, a connection action and minus the curvature. The connection action cancels on invariants. The curvature substitution raises the outside degree by two and the horizontal jet differential raises it by one.

The preserving cohomology is therefore the invariant horizontal jets tensored with the scalar cohomology of $\mathfrak{sl}_5$, since $K$ is connected and reductive. The leading transgressions are the pure-gauge generators of this cohomology, with the invertible changes of scale in (1). Filtering the source by degree outside the exterior generators proves comparison, with bounded width in each degree. The map is the identity on the relative terms. In particular the same comparison works on the quotient of absolute by relative cochains.

## The supported curvature

In the [horizontal pair calculation](../../odd/rank-three.md#the-supported-pairs-and-the-curvature-term) keep both $l,t$ regular. Replace the remaining triplet of horizontal constant forms by $\beta$. Its derivative at the origin sends $dx^i\wedge dy$ to rotation about the $i$th axis by wedging with $dz\wedge dq$. Modulo odd coordinates the joint constant-form block is invertible along the formal slice, including the three shear directions. The twenty-two normal equations have the same invertible block after setting the constant forms to zero. Thus the supported coordinates have the same radical and include the three entries of $\beta$.

Use the remaining supported and ordinary pairs as in the cited calculation. Ordinary pair coordinates are a first member and its actual horizontal differential, and the whole ideal is stable by curvature action. At $\beta=0$ choose the scalar lift of [the ordinary action](../../odd/regular.md#the-scalar-differential). Every comparison is over the curvature polynomials, taking their images on the successive quotients. The supported residues are killed by both members of each removed pair. The comparison for (1) follows by filtering by the exterior generators. Alternatively filter first by excess of the poles in $\beta$, on which the preserving step sets $\beta=0$ in all the other formulas. Each term uses finite poles. For the other completions and weights the [regular bounds](puncture.md#a-common-frame-for-the-triangle) apply at each such step.

The remaining coordinates besides $\beta$ are rotation scalars. Thus on regular coefficients before passing to the Laurent quotient the curvature dependence uses $s$ alone. Denote the resulting scalar differential by $D_s$ and torus curvature by $\Omega_s$. At $s=0$ these are precisely $D_0,\Omega_0$ of [the absolute comparison](frame.md#eliminating-pairs-with-rotation-curvature). On invariant supported coefficients the relative complex becomes
$$
 \mathcal L=\bigoplus_{m\ge0}v_m C,\qquad
 s v_0=0,\quad s v_m=v_{m-1}\quad(m>0),\qquad
 \deg v_m=-3-4m .
 \tag{2}
$$
Here $C$ uses all negative scalar constant-form powers and regular $l,t$, omitting the torus letter. The $v_m$ include the three support shifts for the rotation variables. Indeed under the differential pairing with polynomials in three dual variables the invariants are powers of the squared radius. In an orthonormal identification $s=-2\beta\cdot\beta$ acts by minus twice the Laplacian. The $m$th power divided by $(-2)^m(2m+1)!$ then gives (2). This is a module over the regular algebra. No two supported coefficients are multiplied.

Write $E$ for the scalar excess $\sum e$ and $n$ for scalar exterior count. The [weights](pairs.md#weight-bounds-and-filtrations) give
$$
                 E-2T+n=0\pmod4 .
$$
Each coefficient of $s^i$ in $D_s$ increases $E$ by $4i-1$ at fixed $T$ and acts by a derivation, extended by the quotient rule. Thus it changes $n$ by one modulo four and can lower it by at most one, so it increases it by at least one. Similarly each coefficient of $\Omega_s$ has exterior count two modulo four and hence at least two. This uses no curvature-independent lift of the scalar action.

## Eliminating the first transgression

Let $\sigma$ be the nilpotent zero of $s+8\Omega_s^2$ as in [the formal substitution](frame.md#the-two-even-substitutions). Multiplication by $s+8\Omega_s^2$ on (2) is surjective with kernel
$$
             \kappa C,\qquad \kappa a=\sum_{m\ge0} v_m\sigma^m a .
$$
Indeed the multiplier is a unit times $s-\sigma$. Its kernel follows by comparing consecutive coefficients. To lift $v_m a$ under $s-\sigma$ use $\sum_{j\ge0}v_{m+1+j}\sigma^j a$. Both sums terminate by nilpotence. Bianchi gives $D_s(s+8\Omega_s^2)=0$, so the kernel is stable, and its differential by comparison of the $v_0$ term is $D_\sigma$.

In particular the complex with only $e_3$ adjoined is computed by the inclusion of $e_3\kappa C$, with the usual suspension sign. The quotient pairs the remaining $e_3$ terms isomorphically with $\mathcal L$ by the displayed multiplier. This proof continues to hold after adjoining the other three generators by their finite filtration. The degree-five transgression in (1) becomes $D e'_5=\Omega_\sigma^3$. Since $\sigma$ has exterior count at least four, $D_\sigma-D_0$ increases the count by at least five.

The map from $\mathcal L$ to absolute cohomology factors through the complex adjoining only $e_3$. For a class $e_3\kappa a$ to come from $\mathcal L$ in this intermediate complex it is necessary and sufficient that
$$
                           D_s\psi=\kappa a
                           \quad\text{in }\mathcal L.
 \tag{3}
$$
This follows by comparing coefficients of $e_3$ in a boundary. An upper bound on this intermediate image is enough even if later transgressions have a kernel.

## The count-seven test

Take $T=11$. The [ordinary ranks](ranks.md) in counts $3,11,15$ are exact. Thus a closed $a$ may be chosen with no terms below count seven, and two such classes with the same ordinary count-seven class agree. For the latter statement remove the count-seven boundary by $D_\sigma$ and use exactness successively at the higher counts. The filtration is finite.

In (3) the primitive at $v_m$ has scalar excess $4T-4-4m$ and exterior count two modulo four. Indeed the removed residues and scalar support contribute seven to degree minus principal weight, and $v_m$ contributes $-3-4m$. The primitive has degree $T+8$. The count-two cohomology vanishes at $m=0$ by the incoming rank at count three. At $m>0$ the normalized count-two space is empty. At count six the normalized space is empty for $m\ge4$. To see these bounds use (9) of [the normalized calculation](pairs.md) with $h=1-4m$, which gives respectively $V=1-b-2m$ and $V=7-b-2m$. A normalized word always requires either $b\ge1$ or $V\ge1$.

At count two remove the highest radial level by subtracting the differential of an ordinary primitive placed there. Continue downwards. At count six only the positive levels can contribute to a nonzero class of the count-seven part of $a$, since the level-zero term maps by $D_0$ to an ordinary boundary. The [small replay](test_stage.log) gives the following bounds.

|$m$|Incoming space|Middle|Target|Incoming rank|Outgoing rank|Upper bound|
|---:|---:|---:|---:|---:|---:|---:|
|1|50134|89365|87418|37339|52026|0|
|2|1687|2721|2042|1296|1413|12|
|3|0|3|2|0|2|1|

More explicitly, in the count-seven equation the highest positive level gives an ordinary cocycle at count six. Subtracting a full $D_s$ boundary of its primitive if exact changes only terms below it or higher exterior counts. Thus the space of possible outputs modulo ordinary boundaries grows by at most the displayed cohomology dimension at each level. The same argument discards every higher level for each finite input. This proves the bound $0+12+1=13$.
