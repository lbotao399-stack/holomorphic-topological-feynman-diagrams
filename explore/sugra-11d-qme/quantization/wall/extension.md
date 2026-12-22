# Extending a partial primitive in form count

Work in the [ordinary polynomial complex](../../curvature-coupling/fourth-order/affine/) of divergence-free vector jets $X$ and closed two-form jets $F$. Write $d_0X=-X\cdot\partial X$, $d_0F=-\mathcal L_XF$ for the differential preserving form count $w$, and $d_2$ for the part replacing one vector by two forms. Let $P$ be principal weight, with Taylor letters $X_j,F_j$ of weights $2j-2,2j-1$. The vector degree $h$ in this note is the ordinary Chevalley–Eilenberg degree in vector ghosts, including the five translations in the top translation term. In a support calculation include the support and Čech degrees in $h$.

For $P=5p$, $p\ge2$ an integer, in the absolute complex and relative to the traceless linear fields,
$$
 H^h(d_0)_{P,w}=0
 \quad\begin{cases}
 h\le7,\quad w>0,\\
 h=8,\quad 0<w\le p+6,\quad w\equiv p\pmod 2 .
 \end{cases}
$$
In particular the first three odd-weight cases include $(P,w)=(15,7),(25,9),(35,11)$. The proof uses the companion family and a single resonance. The pole orders and binary-string argument of the earlier scalar calculation are unnecessary in this range.

## Reduction to a scalar

Use [the rank-four frame](../../curvature-coupling/fourth-order/affine/RANK4.md) and [the rank-two support comparison](../../curvature-coupling/fourth-order/affine/GLOBAL.md). The first requires $P+5w>0$. On the rank-two stratum let $f=F(0)$ and $\iota_D\Omega=F\wedge F/2$ for the fixed volume $\Omega$. The support starts at codimension plus the rank of the spatial derivatives of the selected normal equations. Thus the origin of the space of constant two-forms contributes only at $h\ge10$. The bad ranks of $dD$ and the singular part of the determinant divisor contribute only at $h\ge11$. On its smooth transverse part the only possible coefficient through $h=8$ has weight $-w$, excluded by $P$. On the open where the vertical derivative $B=(dD)_0|_{\ker f}$ is invertible, the three normal pairs consume degree six. At $h=6$ a remaining scalar would have weight $-w$. At $h=7$ translation in the two graph directions removes the positive ghost term, and varying the independent non-graph functions then dividing by $w$ removes the closed horizontal one-form. These arguments use only $P\ne-w$ and $w>0$. In particular they apply at $P=0$ when $w>0$, also at $P=-5,w=3$. At $P=-5,w=5$ the claim through $h=5$ alone follows from the support shift and $P+5w>0$.

At $h=8$ the term with one horizontal translation and one positive ghost would have weight $-w-2$. The term with two positive ghosts has zero translation kernel. The remaining scalar is the normal residue of the five-translation coefficient modulo horizontal divergences. It suffices to test the image from each full rank-two chart, before the determinant inversions, by the preceding vanishing on intersections through $h=7$. These are exactly the reductions of the [full-chart proof](../../curvature-coupling/fourth-order/affine/CHART.md). They involve absolute cochains throughout.

## Companion coefficients

Use the normalized graph of that proof in coordinates $(x_1,x_2,z_1,z_2,z_3)$ with volume $dx_1\wedge dx_2\wedge dz_1\wedge dz_2\wedge dz_3$. Write $\nu_3=dz_1\wedge dz_2\wedge dz_3$. At the constant background
$$
 F_B=dx_1\wedge dx_2+\iota_{Bz}\nu_3
$$
take the first nonzero Taylor tensor of the scalar modulo horizontal divergences over generic traceless $B$. Its $m$ slots have independent horizontal momenta subject to conservation. The infinitesimal orbit calculation in the full-chart proof leaves only vertical modes with associated vector fields
$$
 (z_1z_2z_3)^r\sum_{\substack{1\le i\le3\\\mathrm{eigenaxes}}} E_i z_i\partial_{z_i},\qquad
 E_1+E_2+E_3=0,\qquad r\ge0 .
$$
Put $R$ equal to the sum of the mode indices in the $m$ slots. The determinant exponent is $k=(P+5w)/10=(p+w)/2$. Removing the five translations increases this exponent by one. The vertical residue removes three powers under common vertical scaling. The degree in the background eigenvalues is therefore $k-R-m$. Scaling the horizontal plane and dividing the form by its area factor gives horizontal momentum degree
$$
 2(k+1)-2w+2(k-R-m)+2m=2(p+1-R).
$$
Each horizontal axis contributes $p+1-R$. Thus $R\le p+1$ and $m=0$ cannot contribute.

Use the [companion form](../../curvature-coupling/fourth-order/affine/CHART.md#companion-forms-and-the-remaining-modes)
$$
 \begin{aligned}
 F&=dx_1\wedge(dz_1+c\,dx_2)+d(\varphi\,dx_2+\psi\,dz_3),\\
 \varphi&=z_1z_2+bz_2^2/2-z_3^2/2+
              \sum_{\substack{r\ge0\\\mathrm{modes}}} b_r(x_1,x_2)z_2^{3r+2},\\
 \psi&=-z_2^2/2+\sum_{\substack{r\ge0\\\mathrm{modes}}}g_r(x_1,x_2)z_2^{3r+2}.
 \end{aligned}
$$
Here $b,c$ are constant parameters and the two types of functions are polarized independently, with one finite list at a time. In the normalized volume frame the background matrix is
$$
 B=\begin{pmatrix}0&-1&0\\0&0&1\\c&b&0\end{pmatrix},
 \qquad \operatorname{tr}B^2=2b,\quad \operatorname{tr}B^3=-3c .
$$
The two tests span the diagonal directions at every mode up to corrections of strictly higher total $R$. Indeed their vertical leading vectors in the normalized coordinates $Z$ are $(3r+2)Z_2^{3r+1}e_3$ and $(3r+2)Z_2^{3r+1}e_1$. In an eigenframe with eigenvectors $(-1/\lambda_i,1,\lambda_i)$, projection onto the three diagonal terms multiplies each component by the same nonzero multinomial coefficient. Normalizing the volume changes these by a common unit. The images of $e_3,e_1$ span the trace-zero plane since they span the kernel of $dZ_2$. The shear $z_1\mapsto z_1+x_2$ makes the chart unit $c+1$ and normal Jacobian determinant $\pm(c+1)$. Covariance of the conserved-momentum symbol under this shear, proved before the determinant inversions, makes each companion coefficient regular at $b=c=0$.

Give the coordinates weights $(0,-1,5,1,3)$ and divide the pulled-back form by the fifth power of the scale. Then $b,c$ have weights $-4,-6$, while $b_r,g_r$ have weights $3r-4,3r$ before horizontal derivatives. The residue has weight
$$
 8(k+1)-5w-(5+1+3)=4p-w-1 .
$$
For $l$ slots of type $b_r$ the horizontal derivatives and the slots supply $3R-4l-(p+1-R)$. Regularity now implies the coefficient is a polynomial in $b,c$ of positive-grading weight
$$
 N=4(R-l)-5p+w,\qquad \deg b=4,\quad\deg c=6 .
$$
Indeed the Taylor series at the origin can contain only monomials of this single weight. Under $R\le p+1$ and $w\le p+6$, one has $N\le10$. For $N\ge0$ there is at most one monomial, from the list
$$
 1,\quad b,\quad c,\quad b^2,\quad bc .
$$
Also $N\ge0$ implies $R-l\ge p-1\ge1$.

## A single resonance suffices

Proceed in decreasing $R$, then decreasing $l$ for fixed modes. The higher-mode corrections to the companion tests already vanish at this step. Specialize the eigenvalues to $(2,1,-3)$, so $(b,c)=(7,6)$ and **every** monomial in the list is nonzero. All projection denominators are units there. The vector $z_2^2\partial_{z_1}$ centralizes the diagonal matrix at this resonance. By covariance it acts trivially on the leading tensor after summing the actions on the slots. For clarity take
$$
 \alpha=(-1,2,0),\qquad
 \beta=r(1,1,1)-\alpha,\qquad
 Y=z^\beta\sum_{\substack{1\le i\le3\\\mathrm{eigenaxes}}}v_i z_i\partial_{z_i},
 \qquad (\beta+\mathbf 1)\cdot v=0 .
$$
The inserted $Y$ has zero diagonal projection. It remains zero at resonance by regularity from generic diagonal matrices. Thus the contributions acting on other slots vanish. The bracket on this slot has diagonal coefficient
$$
 (r+1)v-(\alpha\cdot v)e_1 .
$$
When $r\ge2$ this map is onto the trace-zero plane, since its only possible kernel is along $e_1$ and $\beta_1+1=r+2$. When $r=1$ take $v=e_2$, giving a polynomial $Y$ and direction $2(e_2-e_1)$.

If any slot has $r\ge2$, every component therefore vanishes at this specialization. Otherwise there are precisely $R$ slots of mode one. Since $R>l$, one of them is of type $g_1$. In that slot the $b_1$ test vanishes by the induction on $l$. Its diagonal direction is proportional to the eigenvalue variation of the background in $b$, by the common projection factors above. It annihilates the derivative of $\operatorname{tr}B^3=-3c$. The derivative on $e_2-e_1$ is $3(1^2-2^2)=-9$, so the two vanishing directions are independent. Hence the $g_1$ component also vanishes. Since each coefficient was a single monomial times a polynomial in the conserved momenta, vanishing at $(7,6)$ is identically vanishing. This completes both inductions.

The contradiction removes the first nonzero Taylor tensor. As in the [horizontal primitive](../../curvature-coupling/fourth-order/affine/CHART.md#the-unrestricted-horizontal-primitive), rationality gives vanishing Euler derivatives in all variables other than the graph and area. The area Euler derivative must be constant. At $w=1$ its principal weight $P+5$ is nonzero since the scalar has weight $P+4$ after removing the two horizontal translations and the area has weight $-1$. At larger $w$ use its form count $w-1$. Scaling the non-graph functions and dividing by $w$ gives the primitive. The nested support triangles prove absolute vanishing. The first possible nonzero relative degree would survive in the absolute linear-field filtration, proving relative vanishing in the same range.

## The missing tail of a difference

Suppose the difference of two choices is closed through $w=p+2$ in ordinary degree $p+11$ and principal weight $5p$, where $p\ge2$. Include all lower counts of the same parity. The next equation is
$$
 d_0 C_{p+4}=-d_2 C_{p+2}.
$$
Its right side has vector degree $p+12-(p+4)=8$ and is closed by $d_0d_2+d_2d_0=d_2^2=0$ and the preceding equations. The scalar result supplies $C_{p+4}$. At $w=p+6,p+8,p+10,p+12$ the right sides have degrees $6,4,2,0$. The last is identically zero by vanishing in degree zero. This extends the difference to a full cocycle.

For $p=3$, a difference of nine-field third primitives through five forms therefore extends through seven and nine forms. At these counts the translations shift the integrated degree by five, since the form syzygy order $2w$ alone exceeds five. Equivalently work entirely on ordinary cochains after taking the top translation product. The [degree-fourteen vanishing](../../curvature-coupling/third-order/uniqueness/ambiguity.md) makes the extended difference exact. Projecting the resulting primitive back to the original counts proves agreement there up to a boundary. At $p=5,7$ the same extension treats the tails starting at nine and eleven forms respectively. Extension alone does not assert uniqueness in those degrees.

## Arithmetic replay

Run `python3 -IB extension.py | cmp - extension.log` here. The [calculation](extension.py) checks the eigenframe, the two projected directions and the resonance bracket. Its finite weight enumeration supplements the inequalities above.
