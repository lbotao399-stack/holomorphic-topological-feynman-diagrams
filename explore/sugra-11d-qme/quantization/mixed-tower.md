# The rotational restriction on the relative image

Let $T>0$ be odd. Work at weight $5T$ and degree $T+12$ on the map-rank-four open with support at the constant two-form $f=0$. We consider the image of the relative complex in the absolute one. In the [regular scalar test](mixed-gluing.md) the only possible exterior counts are $2,6,10,\ldots$.

**The component with two exterior coordinates vanishes in this image for every $T$.** For the other components there is a necessary finite tower with at most $(T-3)/2$ positive levels for $T\ge3$. We obtain it by retaining the rotation curvature in the mixed frame. The statement does not assume that the scalar lift is independent of this curvature. Such an assumption would fail by the [rotational lift calculation](mixed-rotation.md).

Use the regular scalar complex $C$ of [the nonlinear action](mixed-moment.md), including nonnegative powers of $a=h_{0,2}$. Write $C^n(e)$ for the subspace at $\sum S=5T$ with $n$ exterior coordinates and $\sum e=e$, using the [weight table](mixed-support.md). The scalar differential $D_0$ raises $n$ by one and lowers $e$ by one. In $H^n(C;e)$ the incoming degree has excess $e+1$.

## Rotation curvature and ordinary pairs

Consider first the absolute complex at the fixed representative of the [mixed frame](mixed-support.md#the-supported-pairs-at-the-fixed-representative), with support on $(f,n_{\rm nor})$ only. Here $n_{\rm nor}$ labels the $22$ regular normals. Use $K=SO_3$ for the connected rotations. The extra finite component acts trivially in the character used, as in the mixed calculation.

Use the rotation part $\lambda$ of the linear ghost as connection. Its curvature is $\beta=D\lambda+\lambda^2$, identified with a three-vector by the volume of the three rotating coordinates. Write $U=\beta\cdot\beta$ in the orthonormal frame. The horizontal differential $D_H$ on covariant coordinates is obtained by projecting the total differential to $\lambda=0$. It annihilates $\beta$ and its square is the infinitesimal action of the curvature, up to the sign of the left action. In particular it squares to zero on invariants.

Split off the tangent formal pairs as in the fixed-frame calculation. Their de Rham Euler homotopy is $K$-equivariant and anticommutes with the infinitesimal frame insertions, since the contractions on forms anticommute and the rotation action is linear on these coordinates. Use $D_H$ for the remaining supported pairs there, except for the three rotation ghosts. For those three replace the partners by $\beta$. This changes the coordinate formulas only by terms in the exterior connection ideal, and preserves the supports. Thus the other pairs consist of the four mixed constant forms with their odd differentials, the three shear ghosts with their even differentials, and the $22$ normal pairs. The residue of each whole representation is horizontal and invariant. It is closed, since the new square terms are linear combinations of the partner coordinates and the top Laurent residue is killed by the supported coordinates and by the odd top factors. For the comparison filter first by Laurent excess in the three $\beta$ coordinates. Multiplication by $\beta$ lowers this excess. On the preserving page the square terms disappear and the supported pair comparison is exactly the ordinary one. In particular the relative and absolute comparisons can be made compatibly. The total degree minus weight contributed by the removed pairs is eight.

After these pairs there is a family on which all the remaining horizontal vector equations vanish at zero vector ghost. For $P$ as in the scalar calculation set
$$
 R_P=q+zy+P(q,y),\qquad L=\beta\cdot x,\qquad
 F_{\beta,P}=dz\wedge dR_P+dL\wedge dW .
$$
Choose $W$ by $W|_{y=0}=0$ and
$$
 (R_P)_q W_y-(R_P)_y W_q=1 .
$$
In independent coordinates $z,R_P,y$ solve the equation for $q$ as $q=Q(z,R_P,y)$. Then $W=\int_0^y Q_R(z,R_P,t)\,dt$, followed by substitution of $R_P$. This exists formally since $P_q$ is divisible by $y^2$. In particular $W-y$ starts at order at least three. The first jet of $F_{\beta,P}$ is unchanged from the scalar family. Moreover
$$
 \frac12 F_{\beta,P}\wedge F_{\beta,P}
    = dz\wedge dq\wedge dL\wedge dy
$$
gives just the prescribed linear rotation, taking the rotation identification with this orientation. The mixed constant components, normal equations and shear equations all vanish. This verifies the zero-vector condition, including the tangent constraint. At $U=0$ in the invariant scalar algebra the comparison below uses the slice at $\beta=0$.

We give details of the ordinary pair elimination since the exterior count is important. At $\beta=0$ the remaining linear differential is the mixed adjoint calculation with the indicated pairs removed. Split into scalar homology coordinates $h_{j,r},c_{p,s}$ and ordinary pairs equivariantly for $K$. Choose coordinates adapted to the known nonlinear scalar lift at $\beta=0$ and to the family $F_{\beta,P}$ at zero vector ghost. Concretely start with the scalar form slice plus $dL\wedge dW$, and the scalar vector lift linear in $c$. Add a fixed $K$-stable transverse complement to these parametrized coordinates on the remaining jets. The map is a formal chart by its linearization. For each ordinary linear pair choose its first coordinate $u$ in the transverse complement and replace the second by $D_Hu$. The linear change at the origin is invertible. The ideal of these pairs is stable because $D_H^2u$ is the rotation action on $u$. Both coordinates vanish on the scalar lift at $\beta=0$, since that lift is a map of complexes. They also vanish on the zero-vector family at every $\beta$, by the preceding wedge identity.

Projection by the ordinary pair ideal is a comparison. On filtering by the Laurent excess of $\beta$, the preserving term is simply the $\beta=0$ ordinary comparison tensored with the corresponding finite rotation module. The ordinary comparison follows from the remaining letter filtration and linear adjoint homology. These arguments do not require infinite Laurent tails. On every finite pole bound one first takes the $\beta$ filtration, and passes to the union. At fixed excess before pair projection all positive jets have strictly positive excess except the single first-jet parameter $a$, whose exponent is bounded by the scaling character. The remaining negative-excess exterior factors are finite. Thus the formal changes are finite in the relevant degrees at each pole bound.

The unpaired cochain coordinates are rotation scalars. Hence the horizontal differential on them has the form
$$
 D(U)=D_0+\sum_{\substack{i\ge1\\\mathrm{curvature\ powers}}} U^i D_i ,
 \qquad D_i \colon C^n(e)\longrightarrow
       \bigoplus_{\substack{l\ge0\\\mathrm{exterior\ increments}}}
          C^{n+1+4l}(e+4i-1).
$$
Indeed $\beta$ has degree two, weight and $S$ zero. The only invariant in its polynomial algebra needed as generator is $U$. The zero-vector family excludes a constant term in the differential of an exterior coordinate. Parity then requires at least two exterior factors there and at least one in the differential of a commuting coordinate. Finally $2S-e$ on each scalar letter is one modulo four for exterior letters and zero for commuting letters. This gives precisely the displayed increments. At fixed $S=5T$ the scalar space before including $U$ is finite even without specifying $e$. All commuting scalar letters have strictly positive $S$, as do all but finitely many exterior ones.

## The radial tower

The supported horizontal coefficient in the three rotation variables is the invariant all-negative Laurent row, shifted by three. Under the differential pairing its invariants are the radial polynomials in the three dual variables. Multiplication by $U$ acts by their Laplacian. If $v_0$ is the top residue of degree $-3$ including support shift, and $v_m$ is the $m$th power of the squared dual norm divided by $(2m+1)!$ in the pairing, then
$$
 Uv_0=0,\qquad Uv_m=v_{m-1}\quad(m\ge1),\qquad
 \deg v_m=-3-4m .
$$
This is a module statement. No products of supported coefficients are used. The horizontal complex after projection is therefore
$$
 \mathcal L=\bigoplus_{m\ge0} v_m C,\qquad D=D(U).
$$

For the passage to absolute cochains adjoin the degree-three rotation transgression $\eta$ with $D\eta=U$. Its normalization is obtained by rescaling the quadratic trace transgression, since in the rotation representation $\operatorname{tr}(\beta^2)=-2U$ in matrix notation. The relative-to-absolute map is modeled by
$$
 \mathcal L\longrightarrow \mathcal L\otimes\Lambda(\eta).
$$
Indeed before the pair projections the identical comparison with horizontal cochains follows by filtering by degree outside the three connection ghosts. The rotation cohomology consists of the invariants tensored with the unit and the degree-three trace primitive, and multiplication by the transgressing cochain realizes both pieces of this comparison. The filtration has bounded width. The pair projections just proved commute with multiplication by $U$, so the same cone comparison holds afterwards.

Cochain multiplication by $U$ on $\mathcal L$ is surjective with kernel $v_0C$. The inclusion $\eta v_0 C$ in the cone is a comparison since its quotient pairs the remaining $\eta$ terms isomorphically with $\mathcal L$ by $U$. This is also the original absolute scalar comparison. On the top rotation residue the curvature-linear term of the transgression vanishes and its cubic term is a nonzero multiple of the three rotation ghosts. The difference between $D\lambda$ and $\beta$ is killed by these three ghosts. Thus one recovers exactly the top supported rotation pairs, up to a fixed nonzero normalization.

An absolute scalar class $\alpha$ of interest is represented here by $\eta v_0\alpha$. It comes from horizontal cohomology in this frame if and only if $v_0\alpha$ is exact in $\mathcal L$. This follows by comparing the coefficient of $\eta$ in a primitive. Explicitly, there must be a finite system
$$
 \boxed{\displaystyle
 D(U)\sum_{\substack{m\ge0\\\mathrm{radial\ levels}}} v_m\psi_m
       =v_0\alpha,\qquad
 \psi_m\in\bigoplus_{\substack{q\ge0\\\mathrm{exterior\ counts}}}
     C^{1+4q}(4T-3-4m). }
$$
The degree follows from the shift eight, $\deg v_m=-3-4m$, and the primitive degree $T+12-4$. The [gluing comparison](mixed-gluing.md#gluing-and-the-relative-image) shows that this fixed-frame condition is necessary for the relative image on the full rank-four open. No claim of a global horizontal lift from the tower alone is made.

## Exterior degree one of the ordinary scalar complex

The map
$$
 H^1(C;e)\longrightarrow H^1(C[a^{-1}];e)
$$
is injective at every excess. Indeed an exterior-degree-zero Laurent cochain with highest pole $a^{-m}$, $m\ge1$, has leading coefficient a polynomial in the other commuting variables. In its differential the pole of order $m+1$ is that coefficient times
$$
 -6m\,c_{2,0}\,h_{0,3},
$$
by the [transverse coordinate calculation](mixed-moment.md#the-transverse-coordinate). No other term contributes there. Thus if its differential is regular it had no pole.

In the localized scalar complex at exterior count $n$ the only possible classes are
$$
 c'_{p_1}\cdots c'_{p_v}(dr/r)^\epsilon,\qquad
 \sum p_i=T,\qquad n=v+\epsilon,\qquad
 e=4T-3v-\epsilon ,
$$
where the $p_i$ are distinct nonnegative integers, $T+v$ is even, $\epsilon=0,1$, and $r^4=2a$. These are the nondegenerate vertical letters and the Laurent de Rham class of the [punctured frame](mixed-gluing.md#the-punctured-frame).

For clarity, this comparison also preserves exterior count. Work at $P=a y^2$ and one spatial vector order $i$ at a time. The linear space of scalar vector lifts together with variations of the potential is spanned by the bare generators $p+2s=i+2$. Their polynomial lifts extend to nonzero $a$ because the scaling fixes the possible power of $a$ in each component. They remain independent since the planar Hamiltonian recovers its prescribed bare part. Every invariant potential variation of order $i+1$ is attainable by the nondegenerate odd adjoint vanishing followed by averaging. Their number is $\lfloor(i+1)/2\rfloor$. The stabilizer in rotation-invariant vectors has one dimension for even $i$, zero for odd $i$. Indeed the nondegenerate adjoint representatives are the vertical fields and there is no extra invariant exact vector, since an averaged closed form uses only $dz,dy,dq$ and wedges to zero with this pencil. These dimensions sum to $\lfloor i/2\rfloor+1$, the number of bare generators. In particular the differentials of all normal potential coordinates are independent exterior coordinates. Split off the normal potential coordinates and their differentials as ordinary pairs, retaining $a,Da$. Their formal contraction is bounded at fixed excess and scaling since every normal potential has positive excess. On the remaining base the moving nondegenerate coordinates trivialize the stabilizer and give the ordinary Laurent differential in $r$. The change of vector coordinates and the addition of the Maurer–Cartan term are linear in the exterior letters. The deck action supplies the stated parity.

At exterior count one and $T>0$ the only possibility is $c'_T$ at $e=4T-3$. Consequently
$$
 H^1(C;4T-3-4m)=0\qquad(m\ge1).
$$

## Removing the two-exterior projection and bounding the levels

In the tower consider the exterior-one component of $\psi_m$, starting with the largest $m>0$. It is $D_0$-closed, and hence $D_0$-exact by the preceding result. Subtract the differential of a primitive at that radial level from the entire tower input. No higher level changes. The same step works successively downwards, since every $D_i$ raises exterior count by at least one. Thus no positive level needs an exterior-one component. The exterior-two part of $\alpha$ is now the $D_0$ differential of the exterior-one part of $\psi_0$. This proves its vanishing in cohomology.

To bound the remaining levels take the largest positive $m$ in a tower of minimal length. A surviving component of $\psi_m$ must be nonzero in $H^n(C;e)$ for some $n=1+4q\ge5$, $e=4T-3-4m$. If its localization is nonzero then $v=n$, $\epsilon=0$ and $m=3q$. The distinct $p_i$ require $T\ge n(n-1)/2$. In particular $m\le (T-3)/2$.

Otherwise the class is the differential of a Laurent cochain of count $n-1$ and excess $e+1$ with at least one negative power of $a$. Denote by $D_l^{\max}$ the sum of the $l$ largest values of $25-8p-12s$ over distinct $p\ge2,s\ge0$. On each exterior coordinate $2S-5e$ has exactly this value. On each commuting coordinate other than $a$ it equals $12-12j-4r\le0$. A strictly negative power of $a$ contributes at most $-4$. A necessary condition is therefore
$$
 10T+4\le 5(4T-2-4m)+D_{n-1}^{\max} .
$$
The top four exterior values are $9,1,-3,-7$ and the next values are negative. Hence $D_{n-1}^{\max}\le0$ and $m\le(T-3)/2$ for odd $T$. At $T=1$ no positive level is needed. The surviving higher exterior sectors at arbitrary $T$ require further calculation.

[Replay](mixed-tower.py) checks the radial normalization, the grading bounds and the first positive-level exterior-one ranks at $T=3,5$, $1\le m<T$ with the [regular differential](mixed-regular.py). The rank rows list $T,m$, the three dimensions and the two modular ranks.
