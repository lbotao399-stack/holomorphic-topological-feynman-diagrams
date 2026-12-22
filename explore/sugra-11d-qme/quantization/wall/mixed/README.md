# Six common currents and one closed four-form

At determinant order eight, take six symmetric closed two-form arguments $F$ and one arbitrary closed four-form. Count two derivatives for a two-form and four for the four-form, with $40+j$ derivatives in all at vector degree $j$. Use positive vector jets, the divergence-free vector differential $d_X$ and holomorphic integration by parts, as in the [point comparison](../isotropy.md). Then
$$
 H^j(d_X)=0\qquad (0\le j\le3).
$$
The four-form is not required to be a product of the common currents. The argument uses the first possible support degree on the rank-two locus. It does not give the corresponding degree-five result with five common currents.

## The point complex and its supports

Write the four-form as $\iota_V\Omega$ for the volume $\Omega$. Its closedness imposes exactly $\operatorname{div}V=0$. Integrate by parts off $V$. The resulting coefficient is a point one-form modulo spatial gradients. Indeed the momentum of this one input is eliminated by conservation and its sole remaining relation is multiplication by that momentum. This is a presentation by a cokernel, so the tensor product and quotient require no flatness assumption. The induced action is the Lie derivative for vector fields fixing the point. The terms from the vector value cancel by total transport, and the Jacobian term on $V$ gives the covector action. Linear traceless fields are retained.

Use the two-term coefficient complex
$$
 \Omega^0\xrightarrow{d}\Omega^1
$$
in degrees $-1,0$, with spatial exterior differentiation $d$ on the jets. Its kernel on polynomials is zero here. For instance a translation-invariant function of jets is independent of the highest jets by varying the next derivatives in one fixed direction, and induction leaves only constants. The same argument uses the [surjectivity for closed jets](../../../curvature-coupling/fourth-order/affine/GLOBAL.md#rank-defects) and free divergence-free vector jets, or applies to each polarized slot by momentum multiplication. The degree-zero term takes $24+j$ Taylor derivatives on $F,X$ beyond extraction, the scalar term one fewer. For general linear coordinates $g$, with pullback on inputs, the one-form therefore transforms with the character $(\det g)^7$ in addition to covector pullback. The dilation exponent after removing the output index is
$$
 (24+j)-j+2\cdot6-1=35.
$$
The scalar term has the same character. This uses special-linear invariance, available by exactness of taking invariants at fixed polynomial weight. Spatial differentiation commutes with the action. On vector ghosts this includes differentiating their Taylor coefficients with the usual positive-jet convention. Equivalently on formal functions with the base point allowed to vary, the Lie derivative commutes with $d$, and removal of the transport term induces the indicated action on covectors.

On the rank-four open for $f=F(0)$ both terms are acyclic for vector cohomology. Use the [rank-four frame fixing the point](../isotropy.md#the-stabilizer-of-a-constant-form). The target tensor is transported in that frame too. The compensating scaling for a uniform coordinate dilation by $s^2$ has effective horizontal weights zero and vertical weight ten. The horizontal Hamiltonian ghosts have weight zero, the vertical ghosts $-10$ and there are no differentiated scalar slots. A scalar or covector output contributes zero or $-10$ after removing its pullback. Thus the weight $70$ cannot occur after the base Euler contraction. Equivalently filter the covectors by the horizontal subspace fixed by vertical shears and then take the vertical quotient. The same calculation holds on chart intersections.

The rank-two locus has codimension three. Delete the origin and the rank-two locus where the spatial derivative of $D$, given by $\iota_D\Omega=F\wedge F/2$, has rank less than three. Their codimensions are ten and at least six by the [rank count](../../../curvature-coupling/fourth-order/affine/GLOBAL.md#rank-defects). Support there begins at total degree at least five even with the shift $-1$. It suffices to work with support on the remaining rank-two locus. Take termwise support first, using the localization complex on three regular normal equations, then spatial differentiation and the point differential. The support row is in degree three and consists of all-negative Laurent terms in the three equations. These computations are local in finitely many jet coordinates and commute with adjoining higher jets.

Here spatial exterior differentiation is exact on support in exterior degrees zero and one. In fact at highest excess pole order the symbol is exterior multiplication by
$$
 \sum_{i=1}^3 \xi_i\,d n_i
$$
for any regular normal equations $n_i$, identifying the normal derivatives of the simple pole with monomials in $\xi$. The three spatial covectors are independent. The Koszul complex of the three polynomial variables is exact below exterior degree three, including the zero-polynomial-degree assertion when no preimage is possible. Subtract the highest primitive and descend in pole order. Consequently the scalar-to-covector map is injective on this row and its cokernel embeds by $d$ into supported two-forms. There are no groups below total degree three. In degree three any class injects into a **global invariant closed spatial two-form on this support**, without positive vector ghosts. Indeed the remaining vector and cover degrees are nonnegative and their sum has to be zero. The embedding just used commutes with both differentials.

## The normal symbol

Represent a supported form, on a jet family with transverse zero surface, by its spatial normal derivatives of the simple pole along that surface. This identification follows by using $n_i$ as three spatial coordinates and taking their formal Taylor expansion in the normal directions. The symbol with normal derivative order $k$ is a polynomial of degree $k$ in the conormal covector, times the simple pole. Here and below simple poles transform by the inverse normal determinant, with the support orientation included. The construction detects a section. At the highest pole the change from the $n_i$ to any other spatial normal coordinates has invertible linear part on this locus, and descending detects all lower poles. Conversely, all transverse jets can be tested by formal Taylor families. The distributions used below are just this Laurent notation, with $\delta$ denoting the simple pole in the three spatial normals. In particular $z_i\partial^\alpha\delta=-\alpha_i\partial^{\alpha-e_i}\delta$.

Infinitesimal point invariance gives covariance under volume-preserving formal coordinate changes fixing the point. The linear part integrates by connectedness and the positive-order changes by finite jets. The same identity at each point gives covariance of the supported spatial expression. In constructing the expression one must expand its coefficients in the normal directions too. This commutes with the change of coordinates by the Taylor chain rule. It suffices to work generically where the derivative $B$ of $D$ restricted to $\ker f$ is invertible. Indeed the support module on the regular rank-two locus has a finite pole filtration on each section with locally free pieces there. A section zero generically vanishes also along the transverse determinant divisor.

Normalize the graph and its area as in the [full-chart argument](../../../curvature-coupling/fourth-order/affine/CHART.md#covariance-and-the-normalized-surface), so the zero surface is $z=0$ and its area is $dp\wedge dq$. At the background
$$
 F_B=dp\wedge dq+\iota_{Bz}(dz_1\wedge dz_2\wedge dz_3)
$$
take the first nonzero Taylor tensor, with $m$ variation slots over generic traceless $B$. Use arbitrary horizontal functions in the slots, without imposing momentum conservation. Such a tensor exists for a nonzero rational expression on the normalized jets, since the independent potential coefficients there vary freely. Lower variations vanish as entire supported forms, including their normal derivatives.

The [infinitesimal orbit argument](../../../curvature-coupling/fourth-order/affine/CHART.md#the-first-nonzero-variation) applies before taking any horizontal quotient. Differentiating covariance with one fewer variation kills each orbit slot because the action on all lower output tensors is zero. In detail, horizontal potentials are removed by horizontal contraction with $dp\wedge dq$, correcting divergence vertically, which increases the vertical potential order. The remaining vertical vector polynomials are taken modulo brackets with $Bz$ of vertical divergence-free polynomials. In a diagonal eigenframe the surviving slots are
$$
 (z_1z_2z_3)^a\sum_i E_i z_i\partial_{z_i},\qquad
 a\ge0,\qquad \sum_i E_i=0.
$$
Write $R$ for the sum of the slot indices $a$. The projection in this eigenframe is independent of the eigenvalues and still kills the off-diagonal slots at distinct nonzero resonant eigenvalues by regularity.

Use descending $R$. For a fixed tuple choose the highest normal derivative order $k$ in a nonzero output on these modes. The diagonal determinant-one vertical torus fixes the inputs. If an output component has vertical exterior indices in a set $S$, its normal derivative multi-index must therefore be
$$
 \alpha=(r,r,r)+\sum_{i\in S}e_i,\qquad k=3r+|S|,\qquad r\ge0.
$$
Indeed the weights from the covectors are the opposite of those from the normal derivatives. Closedness at the highest order means exterior multiplication by the conormal variable gives zero. A purely horizontal highest term is impossible. With one vertical index the symbol is a horizontal covector wedged with the conormal variable, times $(\xi_1\xi_2\xi_3)^r$. With two vertical indices the entries are multiples of $\xi_i\xi_j(\xi_1\xi_2\xi_3)^r$ for $i<j$.

Vertical dilation by $t$ gives output exponent
$$
 3\cdot7-3-k+|S|=18-3r.
$$
The background scales with exponent three and a slot with exponent $3a+3$. The background degree is $6-r-R-m$. Horizontal dilation and division of the form by the horizontal area then give total horizontal derivative count
$$
 2\cdot7-2\cdot6+(2-|S|)+2(6-r-R-m)+2m
   =16-|S|-2(r+R).
$$
For the horizontal covector in the first case, test its $dp$ component. The number of $q$ derivatives is $7-r-R$ by the diagonal horizontal action. In the second case both horizontal counts are $7-r-R$. Thus $r+R\le7$. The same bound on the highest term starts the descending induction.

## Companion coordinates

Use the [companion family and the two independent tests](../extension.md#companion-coefficients)
$$
\begin{aligned}
 F &=dp\wedge(dz_1+c\,dq)+d(\varphi\,dq+\psi\,dz_3),\\
 \varphi&=z_1z_2+bz_2^2/2-z_3^2/2+\sum b_a(p,q)z_2^{3a+2},\\
 \psi&=-z_2^2/2+\sum g_a(p,q)z_2^{3a+2}.
\end{aligned}
$$
The zero graph is still $z=0$. In the normalized coordinates $P=cp+z_1z_2+bz_2^2/2-z_3^2/2$, $Q=q+z_1/c$, $Z=(z_1/c,z_2,z_3)$ the two variations project onto independent diagonal directions at each mode, up to larger $R$. The omitted corrections vanish by the induction. The normalized eigenvectors are multiples of $(-1/\lambda_i,1,\lambda_i)$. At top normal order one may use just the linear normal change of coordinates, since every lower term in the chain rule has fewer normal derivatives. In particular testing the monomial $\partial_{z_2}^k\delta$ evaluates the conormal symbol on a covector nonzero on every eigenaxis. In the one-vertical case the $dp\wedge dz_2$ component detects the $dP$ coefficient. Horizontal determinant-one changes then detect the entire horizontal covector. In the two-vertical case the $dz_2\wedge dz_3$ and $dz_1\wedge dz_2$ components suffice. The conormal wedge condition excludes the third component there, and each eigenframe coefficient is recovered because all three conormal entries are nonzero.

The tested coefficients are regular at $b=c=0$. In the raw companion family the surface equations $D^q,D^{z_2},D^{z_3}$ have linear terms $z_2,z_3,z_1+bz_2$ with determinant a unit, and the constant form has $dp\wedge dz_1$ coefficient one. This uses the section on the full regular rank-two support, before inverting $\det B$. In particular no singular factor from the normalized eigenframe is used to infer regularity.

Give $(p,q,z_1,z_2,z_3)$ weights $(0,-1,5,1,3)$ and divide the pulled-back form by the fifth power. The output exponent of the tested coefficient is
$$
 8\cdot7-5\cdot6-9-k+e=17-k+e
$$
where $e$ is the weight of the indicated exterior pair. The $-9$ comes from the simple pole, the $-k$ from the chosen normal derivatives. With $l$ tests of type $b_a$ the slots contribute $3R-4l-(7-r-R)$. Thus the coefficient in $b,c$ is regular of positive-grading weight $N$ as follows, with $\deg b=4,\deg c=6$.
$$
\begin{array}{c|r|r|l}
 & k & e & N\\\hline
 dp\wedge dz_2 & 3r+1&1&4(R+r-l)-24\\
 dz_2\wedge dz_3 & 3r+2&4&4(R+r-l)-26\\
 dz_1\wedge dz_2 & 3r+2&6&4(R+r-l)-28
\end{array}
$$
Since $R+r\le7$, the only possible monomials are $1,b$ in the first row, none in the second and $1$ in the third. Each coefficient has at most one monomial. It is enough to test at $(b,c)=(7,6)$, where the spectrum is $(2,1,-3)$.

## The output at resonance

The field $Z=z_2^2\partial_{z_1}$ in the diagonal eigenframe preserves the background. In its infinitesimal covariance equation, its action on a diagonal input gives an off-diagonal mode and hence zero after projection. For $r\ge2$ use the action on the **output**. On $\partial^\alpha\delta$ it gives
$$
 \alpha_2(\alpha_2-1)\partial^{\alpha+e_1-2e_2}\delta ,
$$
while the only nonzero action on a coordinate differential is $dz_1\mapsto 2z_2\,dz_2$. Both contributions lower normal order by exactly one. For a one-vertical symbol the diagonal coefficients of this action are all nonzero, with only a possible off-diagonal entry from $dz_1$ to $dz_2$. For the two-vertical symbol, in the order $12,13,23$, the diagonal entries are $(r+1)r,r(r-1),(r+1)r$ with only the $13$ to $23$ extra entry. Thus the action is injective at the top order, since lower output terms cannot contribute there. Covariance forces its vanishing.

If $r\le1$, each surviving monomial requires $R-l\ge6-r\ge5$. Use [the input resonance](../extension.md#a-single-resonance-suffices) in decreasing $l$. Namely insert an off-diagonal slot of exponent difference $a(1,1,1)-(-1,2,0)$ in a positive mode $a$. The entire tensor with this slot is zero, so there is no output action in the covariance equation. The bracket with $Z$ spans the trace-zero plane for $a\ge2$ and supplies the direction $e_2-e_1$ for $a=1$. In the remaining case all positive modes are one and at least one is of type $g_1$ since $R>l$. The $b_1$ test there already vanishes. Its projected direction kills the derivative of $\operatorname{tr} B^3$ whereas $e_2-e_1$ has derivative $-9$. Together they span both directions.

These arguments eliminate the tested top normal coefficient at the specialization, hence identically by the monomial bound. They apply to all polarized horizontal derivatives. Descending in top order and then in $R$ leaves no leading Taylor tensor. Therefore the supported form is zero, proving the asserted cohomology vanishing.

Run `python3 replay.py` for the weights and resonance actions.
