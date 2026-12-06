# A genus-one linking measurement on a curved D3 family

In the flat fivefold action and the componentwise puncture prescription, the difference of two genus-one linking measurements is $N/12$ times the second derivative of a scalar on a moving D3 brane. A normal scalar linear in the original affine coordinates can have nonzero response. The brane displacement can be computed independently by matrix factorization.

## The bulk residue

Let $z_1,z_2$ be the tangent coordinates and $w_1,w_2,w_3$ the normal coordinates with volume $dw_1\wedge dw_2\wedge dw_3$. Use a mixed background $B=z_1 b_1(w)+z_2 b_2(w)$, where the two holomorphic germs $b_1,b_2$ vanish at the origin and have independent differentials there. The flux is $NF\,\partial_{z_1}\wedge\partial_{z_2}$ with the unit Laurent representative $F=(w_1w_2w_3)^{-1}$. Write $P$ for the additional holomorphic normal scalar.

Use the repository's compact annular sources $D((-t)^r\chi\tau_z\eta_w)$ at levels $r=1,2$. Here $D$ is the free bulk differential, $\chi$ is the normal cutoff, and $\tau_z\eta_w$ supplies the tangent point test and the rank-three normal polyvector. The four copies of $B$ carry their Taylor factorial. In the level-one experiment multiply the same smooth flux leg by $P$ before evaluation. The level-two source belongs to the extended descendant theory. [Source, orientation and puncture prescription](../README.md#two-compact-linking-sources-with-the-flux-varied-on-its-own-leg)

At the tangent origin every undifferentiated mixed field at a classical pentagon root vanishes. Of the fifteen choices of root partners at level two, only $P$ and the flux survive together. Deleting $P$ at that root gives the level-one graph with the composite flux leg. The two scalar classical descendant weights are $2!/2!=1!/1!$. The internal propagators and source orientation agree at a common regulator. With four labeled mixed fields and one oriented puncture edge the correspondence pairs $4!\,5\cdot2=240$ terms after $14\cdot240$ zero terms. The same multiplication holds for every defined componentwise choice of additional puncture lines. A shorter cycle has $4\ell>5(\ell-1)$ relative odd factors for length $\ell<5$ and vanishes. Flux corrections to the scalar lifts exist since $b_iF$ vanishes in local Laurent cohomology. The rank count excluding graphs with those lifts is independent of the scalar polynomials. Smooth radial tangent smearing evaluates the holomorphic root dependence at zero. These are the hypotheses of the matched graph calculation. Independent defect counterterms and the quantum Ward completion of an individual measurement remain open. [Graph count and regularization](../README.md#difference-of-two-genus-one-linking-measurements)

For the contact, the Euler derivatives of the genus-one action at vanishing positive-level fields are $\det(\partial^2 A_0)/24$ and $A_0\det(\partial^2 A_0)/24$ at levels one and two respectively. In the five-coordinate Hessian at $z=0$, write $J_{\mu i}=\partial_{w_i}b_\mu$ for the mixed block. Define the normal vector $v$ by $\iota_v(dw_1\wedge dw_2\wedge dw_3)=db_1\wedge db_2$. Its three components are the oriented two-column minors of $J$. Expanding the first two rows and columns gives, for a normal Hessian $S_{ij}$,

$$
\det\begin{pmatrix}0&J\\J^{\mathsf T}&S\end{pmatrix}=v^i v^j S_{ij}.
$$

Here $i,j$ label normal coordinates. The component indices contract with the two derivative slots. The flux bivector factors out. The unit residue extracts $w_1^{-1}w_2^{-1}w_3^{-1}$ with the chosen volume. In the source notation $\mathcal M_r$ for the level-$r$ measurement, the difference is therefore

$$
\begin{aligned}
&\mathcal M_2(B^4,P;NF)-\mathcal M_1(B^4;NPF)\\
&=\frac{N}{24}\operatorname{Res}
 v^iv^j\left(F\,\partial_i\partial_jP+P\,\partial_i\partial_jF
                     -\partial_i\partial_j(PF)\right)\\
&=-\frac{N}{12}\operatorname{Res}\,v^iv^j(\partial_iP)(\partial_j F)
 =\frac{N}{12}\left.\partial_j(v^iv^j\partial_iP)\right|_{w=0}.
\end{aligned}
$$

The residue of a Laurent derivative vanishes coefficientwise. Also $\partial_jv^j=0$, since $d(db_1\wedge db_2)=0$. The last expression is $N v^j\partial_j(v^i\partial_i P)(0)/12$. The term differentiating $v$ measures bending of the curve and persists for a linear $P$. [Genus-one action in worldsheet units](../../iib-bcov/README.md)

## Independent moving-brane calculation

On the curve $b_1=b_2=0$, take the local parameter $s$ starting at the origin and satisfying $db_1\wedge db_2\wedge ds=dw_1\wedge dw_2\wedge dw_3$ along the curve. The rank hypothesis gives this parameter by ordinary one-dimensional integration. For example, when the minor in columns 1 and 2 is nonzero, solve both equations for $w_1,w_2$ as functions of $w_3$ and integrate $ds=dw_3/\det J_{\{1,2\}}$. Hence $dw^i/ds=v^i$ on the curve. The bulk difference is

$$
\frac{N}{12}\left.\frac{d^2}{ds^2}P(w(s))\right|_{s=0}.
$$

The parameter is fixed by the original normal volume and the two background functions. The value is invariant under a reparametrization of the two equations whose Jacobian determinant is one. It vanishes on their ideal, since $P(w(s))$ is identically zero there.

For the regular D3 at $w(s)$, use the three exterior multiplications $E_i$ and contractions $H_i$ of the repository's normal Koszul factorization. Coordinatewise divided differences express $B$ as a sum of $w_i-w_i(s)$ times functions divisible by the tangent ideal $(z_1,z_2)$. Pairing the former with the contractions and the latter with the exterior multiplications gives an odd differential $D_s$ with $D_s^2=B\mathbf1$ and $\{D_s,E_i\}=(w_i-w_i(s))\mathbf1$. Thus the scalar acts in endomorphism cohomology by $P(w(s))\mathbf1$. The identity survives because the differential vanishes at $z=0,w=w(s)$. This computes the open scalar without a bulk loop coefficient as input. [Regular D3 displacement convention](../README.md#regular-d3-displacements-on-the-critical-line)

Take $b_1=w_1-w_3^2/2$, $b_2=w_2$. The equations and volume give $w(s)=(s^2/2,0,s)$. The explicit factorization is

$$
D_s=(w_1-s^2/2)H_1+w_2H_2+(w_3-s)H_3
      +z_1E_1+z_2E_2-\tfrac12 z_1(w_3+s)E_3 .
$$

Its square is $z_1(w_1-w_3^2/2)+z_2w_2$ times the identity. In particular $[w_1]=s^2\mathbf1/2$ in the brane algebra. For $P=w_1$ the open first derivative is zero and the second derivative is one. The bulk normal vector has components $(w_3,0,1)$ and gives the measured difference $N/12$. The scalar $w_3^2/2$ gives the same value. The defining relation $w_1-w_3^2/2$ gives zero.

The two calculations compare a flux-linear genus-one measurement with a regular-brane scalar jet. The boundary supercharge in the planar and one-handle trace channel and the finite-rank fortuitous state require different external observables.

## Replay

The checker expands the five-coordinate determinant by all permutations, extracts the three Laurent residues separately, and solves the two independent brane equations through second order in every regular coordinate chart. Seven full action evaluations use the unfactored Hessians. The curved example also checks the square and three anticommutators on the eight-dimensional exterior algebra. [Exact results](checks.json)

~~~sh
python3 explore/twisted-holography-N4/curved-linking/check.py
~~~
