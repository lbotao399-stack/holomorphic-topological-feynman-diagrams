# Local Heisenberg current and the improved stress tensor

Use coordinates $z_1,z_2,z$ on $\mathbb C^3$ and the volume $dz_1\wedge dz_2\wedge dz$. Take a spin basis $u,v$ with $\epsilon(u,v)=1$. With nonzero transverse weights $x,y$, deform by the odd section
$$
 O=\ell\otimes u,\qquad
 \ell=xz_1 dz_2-yz_2 dz_1,\qquad
 \partial\ell=(x+y)\,dz_1\wedge dz_2.
$$
At $x=y=1/2$ this is [Raghavendran–Williams (3.17)](https://arxiv.org/abs/2210.07910v1). The [odd bracket](M5_HEAT.md) vanishes since $\epsilon(u,u)=0$ and $\ell\wedge\partial\ell=0$. The linear shift on $(O,O)$ also vanishes. All calculations below are local on the line $z_1=z_2=0$.

To identify the weights, take $V=xz_1\partial_{z_1}+yz_2\partial_{z_2}$. Contracting the holomorphic volume with $V$ gives $\ell\wedge dz$. The vector part and the divergence term of the odd bracket give
$$
 [O,-dz\otimes v]
 =\left(V,-\frac{x+y}{2}\operatorname{diag}(1,-1)\right).
$$
Thus the compensated transverse rotation is exact for the odd differential. Adding the line rotation $tz\partial_z$ with its compensating spin action below gives spin eigenvalues $\pm(t-x-y)/2$. These are precisely the [neutral weights](inflow.md#chiral-reduction). The two weights in $E$ are $-x-y,-t$.

## Surviving jets

Write $\phi=uF+vG$. For the closed-field action $R_O$ the sequence on holomorphic jets is
$$
 vG\ \longmapsto\ B=-\partial(\ell G),\qquad
 B\ \longmapsto\ u\,\frac{\ell\wedge B}{dz_1\wedge dz_2\wedge dz}.
$$
The image in $uF$ is the ideal $(z_1,z_2)$. Indeed choose the first two components of the vector representing $B$ arbitrarily and integrate their negative divergence in $z$ to choose the third. This gives closed $B$. The surviving current is $J(z)=F(0,0,z)$.

The kernel of the second arrow consists of
$$
 B=h\,\ell\wedge dz+k\,dz_1\wedge dz_2,\qquad
 (V+x+y)h+\partial_z k=0.
$$
The first arrow sends $G$ to $(h,k)=(\partial_zG,-(V+x+y)G)$. On $z_1^i z_2^j$ for nonnegative integers $i,j$, the eigenvalue of $V+x+y$ is $(i+1)x+(j+1)y$. Thus the other two cohomologies vanish on formal jets whenever these eigenvalues are nonzero. At a resonance the corresponding $G$ and $k$ classes are constant along the line. In particular $y=-x$ is resonant. The current and its bracket below still exist there.

## Compact representatives and their bracket

Use [the linear observables](M5_GS.md) $h_\psi+h_\beta$. Here $\psi$ is a doublet and $\beta$ is a one-form. On their coefficients the odd differential sends
$$
 \psi\longmapsto \ell\epsilon(u,\psi),\qquad
 \beta\longmapsto -u\,\frac{\ell\wedge\partial\beta}{dz_1\wedge dz_2\wedge dz}.
$$
Use transverse Dolbeault coefficients on the left. The odd differential crosses a coefficient of Dolbeault degree $q$ with sign $(-1)^q$. Holomorphic derivatives below act on holomorphic slots. For each transverse coordinate labeled by $i=1,2$ take a smooth compact cutoff $\chi_i(z_i,\bar z_i)$ equal to one near zero. Put
$$
 \chi=\chi_1\chi_2,\qquad
 \eta=\frac{\chi_2\bar\partial\chi_1}{xz_1}dz_1
     +\frac{\chi_1\bar\partial\chi_2}{yz_2}dz_2,\qquad
 g=\frac{\bar\partial\chi_1\wedge\bar\partial\chi_2}{xy z_1z_2}.
$$
All ratios are smooth. The three transverse identities are
$$
 \iota_V\eta=\bar\partial\chi,\qquad
 \bar\partial\eta=g\ell,\qquad
 \ell\wedge\eta=-\bar\partial\chi\,dz_1\wedge dz_2.
$$
For a line test function $f$ write $f'=\partial_z f$. The pair
$$
 \psi_f=u\chi f'+vgf,\qquad \beta_f=-\eta f
$$
is closed for the transverse Dolbeault differential plus the odd differential. Indeed
$$
 \bar\partial\beta_f+gf\ell=0,\qquad
 \ell\wedge\partial\beta_f=-\bar\partial\chi\,f'\,dz_1\wedge dz_2\wedge dz .
$$

In [convention U](../NORMALIZATION.md) one has $\int dz_i\wedge\bar\partial\chi_i/z_i=2\pi i$ for each $i$, by Stokes on the punctured plane. Moving $dz_2$ past the first antiholomorphic differential contributes a minus. Replacing $\chi_i$ by $\chi_i^2/2$ gives the second integral.
$$
 \int dz_1\wedge dz_2\wedge g=-\frac{(2\pi i)^2}{xy},\qquad
 \int dz_1\wedge dz_2\wedge\chi g=-\frac{(2\pi i)^2}{4xy}.
$$
Thus multiplying the pair by $-xy/(2\pi i)^2$ represents the current tested against $f$. More explicitly, shrink both cutoffs by replacing $z_i$ by $z_i/s$ in their arguments. As $s$ decreases to zero, $\chi,\eta$ vanish distributionally and the last doublet coefficient becomes the normalized transverse delta function after scaling. To see independence of $s$, replace $\bar\partial$ throughout the cutoffs by $\bar\partial+ds\,\partial_s$. The same three identities hold. Integrating the $ds$ coefficient of the closed pair is the chain homotopy. Its transverse $L^1$ norm is bounded uniformly for $0<s\le1$ since the largest scaling factor is $s^{-4}$ and the support volume scales by $s^4$.

Take a second test function $h$. Before the common normalization, the doublet and two-form bracket densities, with holomorphic volume suppressed, are
$$
 \begin{aligned}
 -\epsilon(\psi_f,\psi_h)&=\chi g(fh'-f'h),\\
 -\beta_f\wedge\partial\beta_h&=2\chi g f h'.
 \end{aligned}
$$
The second minus comes from moving the second degree-one Dolbeault coefficient across the first odd observable. Terms differentiating $\eta$ transversely have three transverse holomorphic slots and vanish. After integration by parts the channels are equal for these coincident cutoffs. With [independently supported cutoffs](radial.md#distinct-smooth-transverse-cutoffs) the split can change by the entire answer in either channel. Their sum on normalized representatives is
$$
 \left(-\frac{xy}{(2\pi i)^2}\right)^2
 \left(-\frac{(2\pi i)^2}{xy}\right)\int dz\,f h'
 =-\frac{xy}{(2\pi i)^2}\int dz\,f h'.
$$
The same result follows by shrinking only the second pair to the delta representative. The remaining pairing is the first $u$ component against $v$ at the origin.

Put $J=\partial_z\varphi$ on a line disk, with $\varphi$ a scalar potential defined up to a constant. The reduced bracket above corresponds to the potential pairing $(2\pi i)^2\partial_z/(xy)$. Indeed two variational derivatives $-f',-h'$ against its inverse give $xy\int dz\,f'h/(2\pi i)^2$. The scalar kinetic operator is then $(2\pi i)^2\partial_z\bar\partial/(xy)$. In $e^{S/\hbar}$ the covariance is minus $\hbar$ times its inverse. The derivative at the first insertion cancels $\partial_z^{-1}$, and the receiver derivative of the line propagator is
$$
 \partial_w\left(-\frac{1}{2\pi i(z-w)}\right)
 =-\frac{1}{2\pi i(z-w)^2}.
$$
One contraction thus gives the Heisenberg level $\kappa$ in the original field normalization,
$$
 \left.J(z)J(w)\right|_{\rm sing}=\frac{\kappa}{(z-w)^2},\qquad
 \boxed{\kappa=\frac{\hbar xy}{(2\pi i)^3}} .
$$

## The affine action

A line vector field $X=f(z)\partial_z$ preserves $O$ together with $A=\tfrac12 f'\operatorname{diag}(1,-1)$ in the chosen basis. Indeed the half-density factor of $O$ contributes $-f'/2$ and $Au=f'u/2$. The action on $J$ has homogeneous part $fJ'+f'J$. The [two mixed shifts](M5_GS.md) are
$$
 \psi_{XO}\,dz_1\wedge dz_2\wedge dz
 =\partial(\operatorname{div}X)\wedge\partial\ell\,u,\qquad
 \psi_{AO}\,dz_1\wedge dz_2\wedge dz
 =2(\partial A)u\wedge\partial\ell .
$$
Each gives $(x+y)f''u$. The quadratic corrections with $X,O$ vanish because $\ell(X)=0$, and $W$ is Poisson-central.

To fix the sign, let $\alpha,\beta,\theta$ now denote independent odd scalars on the left. Polarize the suspended input $c=\alpha(X+A)+\beta(\theta O)$. The coefficient of $\alpha\beta\theta$ comes from
$$
 \alpha\beta L_2(X+A,\theta O)
 =\alpha\beta\theta h_{\psi_{XO}+\psi_{AO}} .
$$
Thus the background current at unit odd deformation is $J_{X,A}+\lambda h_{\psi_{XO}+\psi_{AO}}$ up to central terms. With $h_\xi=\int\epsilon(\phi,\xi)$ and $\{J,F\}=-R_J F$ for even generators, one has
$$
 -R_{h_\psi} h_\xi
 =\{h_\psi,h_\xi\}=-\int\epsilon(\psi,\xi),
 \qquad R_{h_\psi}\phi=\psi .
$$
The Ward action on the field on the line is consequently
$$
 \delta_fJ=fJ'+f'J+2(x+y)\lambda f'' .
$$

For normal ordering denoted by colons, the stress tensor realizing this action by the residue of $fT$ is
$$
 T=\frac{:J^2:}{2\kappa}-\frac{2(x+y)\lambda}{\kappa}\partial J .
$$
Indeed $\partial J(z)J(w)$ has cubic pole $-2\kappa$, whose residue against $f$ is $-\kappa f''$. Thus
$$
 \left.T(z)J(w)\right|_{\rm sing}
 =\frac{4(x+y)\lambda}{(z-w)^3}
 +\frac{J(w)}{(z-w)^2}+\frac{J'(w)}{z-w}.
$$
In $T(z)T(w)$ the double Wick contraction of the quadratic terms gives $1/2$ at order four. The mixed terms have no fourth pole. The derivative pair gives $\partial_z\partial_w(\kappa/(z-w)^2)=-6\kappa/(z-w)^4$. Therefore
$$
 c_L=1-\frac{48(x+y)^2\lambda^2}{\kappa}
    =1+12\rho^2\frac{(x+y)^2}{xy},
$$
using the [unit-flux transfer](M5_TRANSFER.md). The [vacuum mode calculation](radial.md#central-term-by-modes) recovers the same central term. For $r_G$ orthonormal Cartan fields this gives $r_G+12\langle\rho,\rho\rangle(x+y)^2/(xy)$. At equal weights the improvement adds $48\langle\rho,\rho\rangle$. At opposite weights it vanishes. At resonance this calculation concerns the Heisenberg stress tensor and makes no assertion that the full cohomology consists only of that current.

Run [transfer.py](transfer.py) with Python 3 and SymPy. [Output](transfer.log), [PDF digests](sources.sha256). Signed, Codex tensor-transfer reviewer, independent AI calculation, 2026-12-20.
