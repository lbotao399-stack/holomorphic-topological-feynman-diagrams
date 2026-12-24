# Two scalar exterior letters on every mixed pencil

At every $k\ge7$ put $T=2k-3$. Every global absolute class of principal weight $5T$ and degree $T+12$ with support on $F_0=0$ has **zero scalar exterior count two** in the regular mixed frame on the map-rank-four open. This holds in all three [possible frame degrees](mixed-low.md), $h=0,12,16$. It uses no equations for lower interactions.

The proof keeps the first-jet coefficient of $zy$ regular down to zero. It only controls the image from this larger chart. It does not require vanishing of the scalar kernel defined independently at $l=1$.

## An absolute scalar complex with one supported coefficient

For each $h$ take the [ambient frame operation](mixed-frame-image.md#the-order-of-restriction) before restricting, projecting onto the chosen monomial in the group primitives of degrees $5,7,9$. The remaining absolute class has degree
$$
                  d=T+12-h,\qquad \text{weight }5T.
$$
Its restriction to the fixed representative at $l=1$ computes exactly the corresponding coefficient of the mixed frame by the [intrinsic projection](mixed-frame-image.md#an-intrinsic-projection). This operation works on the supported complex, including products of primitives.

Restrict that class to the [regular three-square chart](quadratic/regular/puncture.md#a-common-frame-for-the-triangle) at
$$
 dz\wedge d(q+lzy+t y^2),\qquad q=\tfrac12\big((x^1)^2+(x^2)^2+(x^3)^2\big).
$$
Impose the additional common-factor support on the twenty-two normals by the [off-integrable comparison](mixed-gluing.md#the-two-restrictions-at-the-mixed-orbit). The chart retains polynomial $l$ including zero, with formal $t$. Apply the fixed-frame restriction, forgetting simultaneous horizontality and all extra group forms. In particular the torus ghost $A_{1,0}$ is **retained**. The two compensated weights of the representative are $S=5T$, $P=0$, for the scalings $(2,3,1),(1,-1,-2)$ of $(x^i,y,z)$. One may take an invariant representative before restricting, as in the [moving frame](mixed-support.md#a-moving-frame-for-absolute-cochains).

Remove the sixteen tangent pairs, the three supported translation pairs in $x^i$, the six supported rotation and shear pairs and the twenty-two supported normal pairs. This is [the regular frame comparison](quadratic/regular/frame.md#eliminating-pairs-with-rotation-curvature) at zero auxiliary arguments before projecting out the torus ghost. On the remaining jets use the [scalar differential](odd/regular.md#the-scalar-differential) with every vector parameter present. Write
$$
 \begin{aligned}
 R&=q+H(z,y),&H&=\sum_{v\ge0,\,w\ge1}Y_{v,w}z^vy^w,\\
 a(z,R)&=\sum_{v,w\ge0} A_{v,w}z^vR^w,&
 D(z,q)&=\sum_{v,w\ge0}D_{v,w}z^vq^w .
 \end{aligned}
$$
The sums run over the indicated Taylor monomials. The $Y$ commute and both vector families are exterior. Write $f=Y_{0,1}$ for the remaining scalar constant-form coordinate, $l=Y_{1,1}$ and $t=Y_{0,2}$. Let $C$ denote the polynomial scalar complex before supporting $f$ and $\delta$ its differential. In the supported calculation use
$$
                     L=C[f^{-1}]/C
$$
with one support shift. The scalar exterior count $n$ is the number of $A,D$ letters. The differential always increases $n$ by one. Indeed the scalar forms wedge to zero and the lifted vector is linear in the exterior parameters. Denote by $e$ the principal weight minus ordinary degree before the remaining support shift, using [the three weights](odd/regular.md#the-triplet). Thus $\delta$ preserves $S,P,e+n$. The three supported translations contribute six to degree minus weight and the other paired residues zero. The required component on $L$ has
$$
             e=5T-d+7=4T-5+h .
$$

We will need $n=3$. All calculations below take the same homogeneous piece
$$
              S=5T,\qquad P=0,\qquad e+n=4T-2+h .             \tag{1}
$$
They are finite even on the localization. In fact $3S-P$ on the three types of letters is respectively
$$
  A_{v,w}:\ 5(v+2w-1),\qquad
  D_{v,w},Y_{v,w}:\ 5(v+2w-2).
$$
Only finitely many exterior letters have nonpositive value. The only commuting letter with nonpositive value is $f$ of value zero, whose signed power is fixed by $P(f)=-3$. Thus completion after passing to the scalar complex adds nothing. This also bounds all filtrations below. The relevant part of the support exact sequence, **before** the remaining support shift, is
$$
 H^2(C[f^{-1}])\longrightarrow H^2(L)
 \longrightarrow H^3(C)\longrightarrow H^3(C[f^{-1}])
 \longrightarrow H^3(L)\longrightarrow H^4(C).
                                                               \tag{2}
$$

Here each superscript in (2) counts scalar vector letters. We need vanishing of $H^3(C[f^{-1}])$ and of the **outgoing** ordinary group $H^4(C)$.

## Inverting the last constant

Use $a,D,H$ as above. Over $f\ne0$ replace every $D_{v,w}$ for $w\ge1$ by $\delta Y_{v,w}$. In fact the variation from that vector before the cochain minus sign is
$$
        \frac{(3/2)_w}{(w+1)!}\,z^v\partial_y H^{w+1},
$$
by the [coefficient calculation](quadratic/regular/pairs.md#a-coefficient-formula-for-the-nonlinear-action), with the rising factorial. Its first term by total Taylor degree is $(3/2)_w f^{w+1} z^v y^w/w!$. Thus the replacement is invertible and triangular at every Taylor order. Set $Y_{v,w},\delta Y_{v,w}$ to zero except for $f,\delta f$. The discarded coordinates are ordinary exact pairs. Filtering by their number proves the projection is a comparison by the Euler contraction on each positive pair degree. Finiteness follows from (1).

In the quotient $H=fy$. The [lift equations](odd/regular.md#the-scalar-differential) for the combined differential on spatial functions, $\delta+X$, give
$$
 (\delta+X)z=a(z,R),\qquad
 (\delta+X)R=-\int_0^R\partial_z a(z,s)\,ds + fD(z,0).
$$
The parameter variation cancels the part of $XR$ depending on $y$ separately. The two right sides describe an arbitrary Hamiltonian vector field on $z,R$, since $a$ and $f D(z,0)$ are independent. Squaring the combined differential on $z,R$ gives precisely the ordinary planar ghost differential on these coefficients. Thus the quotient is the absolute planar complex tensored with Laurent de Rham forms on $f\ne0$.

The two de Rham classes $1,\delta f/f$ both have $3S-P=0$. A planar Hamiltonian monomial $z^iR^j$ contributes $5(i+2j-3)$ to $3S-P$, by the preceding weights also for $j=0$. Cartan insertion of $z\partial_z-R\partial_R$ contracts all parts except equal total $z,R$ exponents. On that part $3S-P$ is $15/2$ times the planar weight. Equation (1) therefore selects weight $2T$. At exterior count three only absolute planar degrees two and three enter. These vanish by the [low-degree result](planar-six.md) and the linear-field filtration, since relative degree zero has no positive weight. The differential and the comparisons preserve the grading, so vanishing also holds at the specified $e+n$.

## Ordinary scalar cochains

Take $T\ge15$. For an ordinary monomial let $b$ count the $D$ letters, $L_Y$ the $Y$ letters, and $m$ the sum of the second indices on the exterior letters. Write $V$ for the sum of all first indices and $W$ for the sum of the second indices on the $Y$ letters. The [weight identities](quadratic/regular/pairs.md#weight-bounds-and-filtrations) at $n=4$ in (1) give
$$
 V=3-b+\tfrac h2,\qquad W=T+1+b-\tfrac h2,\qquad
 m-L_Y=\tfrac{T-1}{2}+\tfrac h4.
$$
In particular $W>0$ gives at least one $Y$ letter and $m\ge8+h/4$.

Filter first by at least $L_Y$ commuting letters and then by at least $b$ letters of type $D$ on the preserving complex. These are finite filtrations. In the [linear part of the scalar action](../curvature-coupling/fourth-order/pencils/RANK3.md#positive-coefficient-count) only $A_{v,0},D_{v,0}$ act on the commuting coefficients. The latter action increases $b$. The remaining vector bracket is the semidirect product of the fields of the $z$ line with an ideal consisting of
$$
 E_i(p)\quad(i\ge1),\qquad B_j(p)\quad(j\ge0).
$$
Here $E_i(p)$ means the vector test with $a=(i+1)e^{pz}R^i$ and $B_j(p)$ the test with $D=e^{pz}q^j$. The exponential records Taylor coefficients polynomially in the frequency $p$. In this notation the fields of the $z$ line are $E_0(p)$. The ideal acts trivially on the commuting coefficients and has brackets
$$
 \begin{aligned}
 [E_i(p),E_j(r)]&=((i+1)r-(j+1)p)E_{i+j}(p+r),\\
 [E_i(p),B_j(r)]&=((i+1)r-(j+\tfrac12)p)B_{i+j}(p+r),\\
 [B_i(p),B_j(r)]&=0.
 \end{aligned}                                                    \tag{3}
$$
These follow by substituting the exponentials in the two monomial brackets. The $E_0$ bracket has the same formula when defined.

Take the translation $A_{0,0}$ first, filtering by the number of other vector slots. On the coefficient symbols its differential is multiplication by the sum of the $z$ frequencies up to sign. For a remaining field of the $z$ line retain positive powers of its frequency, as its constant term has been extracted. Indeed translation differentiates every other argument with projection off the extracted translation. For a $Y$ letter the action is the same total derivative. The multiplication is injective. Use one of the labelled $Y$ slots to eliminate its frequency in the cokernel. This gives unrestricted independent polynomial frequencies for all arguments of (3), with any other frequencies as parameters. Retaining symmetries of the slots is exact by averaging. More explicitly, one can first label the $Y$ slots having fixed second indices, quotient by the total frequency and then average any primitive over the permutations preserving the labels' types. The ideal (3) does not act on the $Y$ slots. The positive powers required on the remaining fields of the $z$ line are unaffected.

There is just one translation row. Filter it by the number of other fields of the $z$ line. On the preserving pieces the remaining boundary is (3) on at most three ideal arguments. Terms including the action on the translation itself introduce another field of the $z$ line. No piece with zero ideal arguments is possible since $m>0$. In the calculation for the ideal the total index is $m$, the number of $B$ slots is $b$, and the homogeneous frequency degree $d_z$ in those slots is at most $V$.

## One and two ideal arguments

In degree one, splitting index $m$ off $E_1$ in (3) proves injectivity, since the bracket factor is a nonzero polynomial. For two $B$ slots use the cocycle equation on $E_i(p),B_j(q),B_k(r)$. Specialize $(i+1)r=(k+\tfrac12)p$. This leaves just the bracket in the first two slots, testing $B_{i+j}(p+q),B_k(r)$ at independent frequencies. Since some output index is positive, this forces the entire cochain to vanish.

For $E,E$ or $E,B$ denote the last species by $Z$, put $\gamma=1$ or $1/2$ respectively and let $c_i(p,q)$ be the value on $E_i(p),Z_{m-i}(q)$. The equation on $E_i(p),E_j(q),Z_k(r)$, $i+j+k=m$, is
$$
 \begin{aligned}
 0={}&((i+1)q-(j+1)p)c_{i+j}(p+q,r)\\
 &+((i+1)r-(k+\gamma)p)c_j(q,p+r)\\
 &-((j+1)r-(k+\gamma)q)c_i(p,q+r).
 \end{aligned}
$$
At $p=q=0$ we get $c_j(0,r)=(j+1)c_1(0,r)/2$ for every $j$ which can occur here, by taking $i=1$. Subtract the boundary with coefficient $c_1(0,r)/(2r)$ on $Z_m(r)$, initially as a rational identity. For the remainder the equation at $q=0$ reads
$$
                       p c_{i+j}(p,r)+r c_i(p,r)=0.
$$
The choices $(i,j)=(1,1),(1,2),(2,1)$ give $c_1=c_2=c_3=0$ and $i=1$ gives all the others. The primitive is polynomial since the bracket factor $(i+1)r-(m-i+\gamma)p$ is not divisible by $p+r$.

## Three ideal arguments of positive frequency degree

Balance the three frequencies, setting $p+q+r=0$. This is a quotient complex because every bracket conserves their sum. We first prove that a balanced cocycle of degree $d_z>0$ is a boundary. Let $C(X_i(p),Y_j(q),Z_k(r))$ denote its value, with $X,Y,Z$ here marking the species $E,B$ only. Indices of $E$ start at one and indices of $B$ at zero. Write $\lambda(X_i)=i+1$ or $i+1/2$, respectively. Always $i+j+k=m$.

Suppose there is at least one $E$ slot. For $\ell\ge1$ define
$$
       C(E_\ell(0),X_i(p),Y_{m-\ell-i}(-p))=b^\ell_i p^{d_z}.
$$
Order the other two species with $E$ before $B$. Subtract a two-cochain boundary to arrange $b^1_i=0$ for all $i$. In detail a primitive with value $a_i p^{d_z-1}$ on $X_i(p),Y_{m-i}(-p)$ changes $b^1_i$ by
$$
             2(a_{i+1}-a_i)+\mathbf1_{d_z=1,\ X=E}
                                 (m+\gamma)a_1,                  \tag{4}
$$
with $\gamma$ as above for the last species. We use the cyclic bracket sign in a two-cochain boundary. For mixed species start at $a_1=0$. When the last term is absent solve the first difference and average with the required symmetry $a_{m-i}=(-1)^{d_z}a_i$ for equal species. For three $E$ slots at $d_z=1$ the endpoint condition $a_{m-1}=-a_1$ gives
$$
             (m-3)(m+2)a_1=\sum_{i=1}^{m-2}b^1_i .
$$
The recurrence then has the required antisymmetry by reflection, since $b^1_i=b^1_{m-1-i}$.

The equation on $E_1(0),E_\ell(0),X_i(p),Y_j(-p)$ now makes $b^\ell_i$ independent of $i$. Terms with three zero frequencies vanish by $d_z>0$. Thus after inserting $E_\ell(0)$ into the four-slot equation the three terms involving that argument give, after division by $\ell+1$,
$$
 p\,C_{i+\ell,j,k}+q\,C_{i,j+\ell,k}+r\,C_{i,j,k+\ell}
                    =F_\ell(i,j,k),\qquad i+j+k=m-\ell.           \tag{5}
$$
The subscripts preserve the three species and frequencies. Here $F_1=0$ and $F_\ell$ is affine in the indices: the remaining terms use one linear bracket factor times an insertion independent of the split of the remaining indices. If all three slots are $B$, (5) holds with every $F_\ell=0$.

On the index triangle use $i,j$ as coordinates with $k=m-i-j$ and let $\Delta_i,\Delta_j$ be forward differences there. Equation (5) at $\ell=1,2$ gives
$$
        (p\Delta_i+q\Delta_j)C=0,\qquad
        (p\Delta_i^2+q\Delta_j^2)C=F_2 .
$$
Over the frequency fraction field every second difference is therefore affine. For instance the coefficient multiplying $\Delta_i^2 C$ in the second equation after eliminating $\Delta_j$ is $p(p+q)/q$. All fourth differences vanish where defined. Newton interpolation on the triangle extends $C$ to a polynomial of degree at most three in the indices, with polynomial frequency coefficients since its initial differences are polynomial. The extension respects alternation by uniqueness.

The four-slot cocycle equation now has index degree at most four. Its index simplex at fixed sum $m$ has side $m-4+b\ge4$. By the same interpolation it holds identically on the affine hyperplane of that sum. In particular one can insert $E_0$ using (3). The independence of $b^\ell_i$ from $i$ continues to $\ell=0$, since the first difference is a polynomial of degree at most two vanishing on the whole admissible triangle of differences. Write $b^0_i=\beta$.

The insertion of $E_0(0)$ is itself a balanced two-cocycle: in (5) its action is multiplication by $p+q+r=0$. On two $B$ slots this implies $\beta=0$ by the equation on $E_i(p),B_j(0),B_k(-p)$, since only the first bracket contributes. For $E,E$ or $E,B$ use the two-cochain equation above with $r=-p-q$ and $c_i(p,q)=\beta p^{d_z}$ on balanced pairs. The coefficient of $j$ with $k=m-i-j$ is
$$
               -\beta p\big((p+q)^{d_z}-p^{d_z}-q^{d_z}\big).
$$
Hence $\beta=0$ for $d_z>1$. When $d_z=1$, subtract a further polynomial boundary whose primitive has value $\beta/(m+1+\gamma)$ on $E_0(0),Z_m(0)$. Its other two terms at the insertion cancel by translation balance. For equal species extend this primitive as a multiple of the difference of indices, and for mixed species as a constant. This makes the insertion zero while preserving the extended cocycle identity.

Finally differentiate that identity on
$$
                 E_0(t),\ X_i(p),\ Y_j(q),\ Z_k(r-t)
$$
at $t=0$. The derivative of the insertion on two arguments is a balanced polynomial two-cochain: assigning the compensating $-t$ to either argument gives the same value since the insertion at zero is identically zero. The three brackets with the first argument give
$$
 \left(p\partial_p+q\partial_q-1-
                  \lambda(X_i)-\lambda(Y_j)-\lambda(Z_k)\right)C
                  =(d_z-m-4+b/2)C .
$$
The extra $-1$ comes from the frequency $r-t$ in the last bracket. All remaining terms give a boundary of the differentiated insertion. The scalar multiplier is nonzero by $d_z\le3-b+h/2$, $m\ge8+h/4$, $h\le16$. This proves exactness on balanced symbols.

## Returning to independent frequencies

Lift a balanced primitive to polynomials of degree $d_z-1$ in the two independent frequencies, averaging for alternation. After subtracting its boundary the original cocycle is divisible by the total frequency. The quotient is a cocycle because multiplication by total frequency is injective and commutes with the differential. Induction on $d_z$ therefore reduces to **unbalanced** degree zero.

At degree zero write $C$ as an alternating array of indices. Evaluate the cocycle equation with one nonzero frequency. The following calculations use $m\ge8$.

* For three $E$ slots put $a_{jk}=C_{m-j-k,j,k}/((j+1)(k+1))$. Taking the first of four frequencies nonzero gives
$$
 a_{kl}-a_{jl}+a_{jk}=0\qquad(j+k+l\le m-1).
$$
Thus $a_{jk}=g_k-g_j$ for $j+k\le m-2$, with $g_j=a_{1j}$. On a triple of indices $i,j,k\ge2$ of sum $m$, cyclic symmetry gives
$$
 (i+1)g_i+(j+1)g_j=(i+j+2)g_k
$$
and both cyclic permutations. Thus all three values coincide and $g_2,\ldots,g_{m-4}$ are equal by taking one index two. For $k=1$, $i,j\ge2$, the same displayed equation still holds by comparing the two expressions with first index at least two. Since $g_1=0$, taking $i=3,j=m-4$ gives zero for the common value and $i=2,j=m-3$ gives $g_{m-3}=0$. The only further possible value is $g_{m-2}=0$ by repetition. Every triple has an index at least two.

* For $E,E,B$ write $C_{i,j;k}$ in this species order. Taking only the $B$ frequency nonzero on $E,E,E,B$ gives
$$
  C_{i,j;k}=(i+1)(j+1)(g_j-g_i)\qquad(k\ge1)
$$
by the same triangle identity, now with sum of the three $E$ indices at most $m$. Take $g_1=0$. With only the first frequency nonzero on $E_i,E_j,E_l,B_k$ we obtain
$$
 -(j+1) C_{i+j,l;k}+(l+1)C_{i+l,j;k}
                       -(k+\tfrac12) C_{j,l;k+i}=0 .
$$
For $k\ge1$, $l=1$, put $G_j=(j+1)g_j$. Then
$$
                G_{i+j}=G_{i+1}-(m-j+\tfrac32)g_j
                         \qquad(i+j\le m-2).
$$
At $(i,j)=(1,2),(1,3),(2,2)$ this gives $4g_3=(7/2-m)g_2$ and $(m-3/2)g_3=2(m-1/2)g_2$. Hence $g_2=0$ and the recurrence at $i=1$ gives zero through $g_{m-2}$. At $k=0$ the previous equation now makes $C_{m-j,j;0}/(j+1)$ constant for $1\le j\le m-2$, hence zero by antisymmetry.

* For $E,B,B$ take the third frequency nonzero on $E_i,E_j,B_k,B_l$. The equation is
$$
              (i+1) C_{j;i+k,l}=(j+1) C_{i;j+k,l}.
$$
Thus $C_{i;k,l}=(i+1)g_l$ for $k\ge1$. At $k,l\ge1$ antisymmetry and $k=1$ give zero. Taking just the first frequency nonzero on $E_i,E_j,B_k,B_0$ for $k\ge1$ yields $-(j+1)(i+j+1+k+1/2)g_0=0$.

* For three $B$ slots take only the first $B$ frequency nonzero on $E,B,B,B$. The one contributing bracket forces every value with a positive index to vanish.

This proves $H^4(C)=0$ in (1), hence $H^3(L)=0$ by (2).

## Returning to the mixed representative

The preceding vanishing applies to the **fixed** regular scalar restriction, with no torus ghost omitted. We describe why its count-three projection gives the required count-two projection at $l=1$.

Keep the polynomial $l$ line in the formal chart, as in the [common frame](quadratic/regular/puncture.md#a-common-frame-for-the-triangle). The formal linearizations for the sixteen tangent coordinates, the twenty-two normal equations and the nonscalar supported pairs are invertible everywhere along that line. Indeed their determinants at $t=0$ are semi-invariant polynomials in $l$ of nonzero constant term, hence constant. All changes of variables can use these same choices near $l=1$. The invariant representative and its fixed projection thus restrict to the completion there. At the scalar stage every relevant homogeneous coefficient is polynomial by (1).

One may first keep all rotation-scalar jets instead of choosing either form of scalar coordinates. Explicitly after the common supported pairs restrict to jets fixed by $SO_3$. The equations preserve this locus by equivariance. The scalar restriction is a comparison: the omitted ordinary pairs have no linear adjoint homology by the [linear calculation](../curvature-coupling/fourth-order/pencils/RANK3.md#linear-homology-at-lt0) at zero and the [mixed calculation](mixed-three.md) at one. Equivalently, choose first members of the ordinary pairs in the nontrivial rotation summands and take their actual differential as second members. They vanish on the fixed jets. Their linear pairing is invertible at zero and at one by the same weight argument on each Taylor block. Projection contracts them by ordinary pair count. The scalar chart with potential $H$ then uses the [remaining scalar pairs](odd/regular.md#removing-pairs). Their linear comparison extends along the $l$ line as well: at fixed Taylor order and $t=0$ its determinant at zero is nonzero and has torus weight zero. Here the linear comparison includes the free scalar parameters and their chosen complements together. Use the formal inverse in $t$ and higher deviations. At fixed support powers the substitutions require only finitely many coefficients in the supported variables, as in the common frame comparison.

On the rotation-scalar jets every closed two-form uses only $dz,dy,dq$. Indeed the other possible term $g\iota_{E_x}\nu_3$, with $E_x$ the radial vector and $\nu_3$ the three-volume in $x$, satisfies $3g+2qg_q=0$ by closure and is zero. Consequently every pair of such two-forms wedges to zero. The differential is homogeneous of degree one in vector count. All scalar charts just described preserve that count. The potentials depend only on form parameters and each lifted vector is linear in the vector parameters. The connection change of an ordinary frame coordinate depending on forms adds its differential, also linear in vectors. Thus both projections from the common scalar jets respect the grading, and so do their inverses on cohomology.

Near $l=1$ remove $l-1,\delta l$ as an ordinary pair by the torus direction of nonzero weight $-5$. This has no count shift. The additional supported pair relative to the regular calculation is $f,\delta f$, since the $z$ translation acts on $f$ with coefficient $-l$ by [the translation formula](quadratic/regular/pairs.md#the-three-operators-on-the-coefficients). Its residue $(\delta f)/f$ has one vector letter. After this step one may use the [mixed scalar lift](mixed-moment.md), keeping $t$ regular. Its comparison is on the same remaining scalar jets by the [fixed representative argument](mixed-support.md#the-supported-pairs-at-the-fixed-representative). Therefore the incoming count is exactly one higher than the outgoing count. In particular $H^3(L)=0$ removes every count-two projection obtained by the ambient operation above. This reasoning uses no extension of a primitive in the reverse direction from $l=1$.

At $T=11$ use the [global projection](mixed-frame-image.md#remaining-tests) and [two-exterior comparison](mixed-laurent.md), and at $T=13$ use [the eighth-order calculation](mixed-eight.md). These give the same assertion in the two smaller cases. This completes the restriction for every $k\ge7$.

## Endpoint checks

As an independent check at $T=15$, take the first index $m=8+h/4$ at each of the three frame degrees. For each number of $B$ slots in a triple take frequency degrees zero and $3-b+h/2$. The [replay](mixed-three-square.py) works with ordinary Taylor monomials directly in (3), doubling the boundary to clear the denominator. It verifies the two successive boundaries compose to zero over the integers and computes both ranks modulo $1009$. For example at $(h,m,b,d_z)=(16,12,1,10)$ the [ranks](mixed-three-square.log) give $2160=119+2041$. The proof for all indices and intermediate frequency degrees is the polynomial argument above.

Run `python3 -IB mixed-three-square.py | cmp - mixed-three-square.log`.
