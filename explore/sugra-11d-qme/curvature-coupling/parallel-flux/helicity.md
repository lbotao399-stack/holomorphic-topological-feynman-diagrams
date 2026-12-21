# Rotation levels and the spin-one and spin-two equations

For the [magnetic product](ads.md), the two-derivative spin-one and spin-two sectors have nonnegative squared masses. Together with the [scalar bound](mixed.md), absence of a bulk bosonic mass instability is thus equivalent to $12\min(m^2,n^2)\ge p^2$. This is a linearized test, independent of the nonlinear dynamics and of boundary-condition choices beyond the usual bulk mass bounds.

## The rotation current pairing

Write $N_{ij}$ for the integer period on sphere pair $ij$, symmetric in the two labels. Couple the four rotations to $SU(2)$ background bundles on the oriented four-dimensional filling used in [the abelian reduction](levels.md). For sphere $i$ let $V_i$ be the associated oriented three-plane bundle. The sphere bundle has vertical tangent plane $T_i$ with $T_i\oplus\mathbf1=V_i$ after pullback. Its half Euler class $e_i=e(T_i)/2$ integrates to one on the fiber. It is integral for the $SU(2)$ lift, since the two-plane rotates with twice the weight of the fundamental line. In terms of the second Chern class of the doublet,
$$
 e_i^2=\frac{p_1(V_i)}4=-c_2^{(i)} .
$$
Indeed for Chern roots $\pm z$ the adjoint complexification has roots $0,\pm2z$.

The normalized four-form class on this fibration is $\mathcal G=\sum_{\mathrm{sphere\ pairs}\ i<j}N_{ij}e_i e_j$ up to a horizontal shift. All tangent Pontryagin classes are horizontal by the stable splitting. Thus the $X_8$ class has no contribution, and the horizontal shift drops out because the fiber integral of $\mathcal G^2$ is zero. For the cubic, each sphere must occur an odd number of times. The only possible multiplicities are $3,1,1,1$, with six orders of the three incident pairs. Integrating over the fibers gives
$$
 -\frac{2\pi}6\int\mathcal G^3
   =2\pi\int\sum_{\mathrm{spheres}\ i} k_i c_2^{(i)},\qquad
 k_i=\prod_{j\ne i}N_{ij},\qquad
 (k_1,k_2,k_3,k_4)=mnp(1,-1,-1,1).
$$
A mixed term with a single abelian field strength would have five sphere occurrences and integrates to zero. These signs specify the levels in the $+2\pi c_2$ convention on the covering groups. This calculation does not determine a global quotient of the current group or quantum level shifts. The splitting of the local gravitational correction is fixed by any one of the four levels,
$$
 \frac{m^2n^2}{p^4}=\frac{k_i^2}{p^6},\qquad
 \delta c=\frac{\sqrt3\,p}{32}
 \left(20+132\frac{k_i^2}{p^6}-81\frac{k_i^4}{p^{12}}\right).
$$

## Transverse modes

Use $L=1$, the harmonic eigenvalue $\lambda=\sum_{\mathrm{spheres}\ i}\ell_i(\ell_i+1)$ and the internal operators $d,\delta,J$ of [the scalar equations](mixed.md#coupled-field-equations). Write $J^\dagger v=\iota_{v^\sharp} F$ for contraction by the metric dual vector of the internal one-form $v$. On internal two-forms let $W\gamma=*_8(F\wedge\gamma)$. The map $W$ is self-adjoint because both two-forms commute under the wedge.

For a transverse external one-form $A$ take $*_3d_3 A=yA$, so $d_3A=-y*_3A$ and $\nabla_3^2 A=(y^2-2)A$. The squared mass times $L^2$ is $y^2$. To test instability it suffices to take $y\ne0$. A diffeomorphism removes the external symmetrized gradient and the three-form gauge removes the component $*_3 A$ wedged with an internal one-form. The remaining variations are
$$
 h_{\mu a}=A_\mu v_a,\qquad
 \delta A_3=A\wedge\gamma .
$$
The external Ricci equation imposes $\nabla^a v_a=0$ unless $A$ is Killing, which already requires $y^2=4$. The mixed Ricci and flux variations read
$$
 \delta R_{\mu a}=\tfrac12(\lambda-y^2)A_\mu v_a,\quad
 \delta F=-y*_3A\wedge\gamma-A\wedge d\gamma,\quad
 \delta(*_{11}F)= y A\wedge *_8\gamma-*_3A\wedge *_8(d\gamma+J^\dagger v).
$$
In the [eleven-dimensional equations](https://arxiv.org/pdf/2612.29286v1#page=8), the mixed stress is $-A_\mu(2v+Jd\gamma/2)_a$. The two-external-leg Maxwell equation contains the term $-y*_3A\wedge F\wedge\gamma$, and its derivative gives the remaining one-external-leg equation. Hence
$$
 y^2 v=(\lambda-2)v+J(d\gamma+J^\dagger v),\qquad
 y^2\gamma+yW\gamma=\delta(d\gamma+J^\dagger v).                  \tag{1}
$$
At $\lambda=0$ there is no internal one-form and (1) gives precisely the [two abelian mass pairs](levels.md#integral-form-and-propagating-modes), since $-W$ on the sphere areas equals $\sqrt3\,K/p$ with the level matrix $K$.

Use the integrated Hermitian pairing, linear in its second argument. Pair (1) with $v,\gamma$ and add,
$$
 y^2(\|v\|^2+\|\gamma\|^2)+y\langle\gamma,W\gamma\rangle
  =(\lambda-2)\|v\|^2+\|d\gamma+J^\dagger v\|^2 .
$$
The right side is nonnegative since $v$ only occurs for $\lambda\ge2$. This scalar quadratic has real coefficients and nonnegative discriminant for every eigenvector, so $y$ is real. The curl decomposition tests all nonzero transverse vector masses since the squared curl acts by the squared mass on transverse solutions.

For the transverse traceless external tensor $h_{\mu\nu}$ the flux variation vanishes, the Ricci variation is $(-\nabla_3^2+\lambda-6)h_{\mu\nu}/2$ and the stress variation is $-2h_{\mu\nu}$. Thus $(\nabla_3^2+2-\lambda)h_{\mu\nu}=0$ and the spin-two squared mass is $\lambda$ in these units.

## Dipole helicities and a Cartan check

Take degree one on sphere $i$ with harmonic $Y$ and zero on the others. Order the spectators so the incident and complementary fluxes in units of $L^{-1}$ are
$$
 f=(a,b,c)^t,\quad \widetilde f=(a,b,-c)^t,\qquad
 a^2+b^2=c^2=3,\qquad abc=\frac{3\sqrt3\,k_i}{p^3}.
$$
Write $v=V*_2 dY$ and expand $\gamma$ in $Y$ times the four sphere areas with active coefficient $C_0$ and spectator column $C$. Then $d\gamma+J^\dagger v$ has coefficients $C-fV$ on $dY$ wedged with the spectator areas. The active equation gives $y C_0=-\widetilde f^t C$. On the spectator sector $W$ has matrix
$$
 M=\begin{pmatrix}0&c&b\\c&0&a\\b&a&0\end{pmatrix}.
$$
The remaining matrix in $(V,C)$ and its determinant are
$$
\begin{aligned}
 &\begin{pmatrix}
 y^2-6&f^t\\
 2f&(y^2-2)I+yM-\widetilde f\widetilde f^t
 \end{pmatrix},\\
 & y\big[y^7-24y^5+(180-4a^2b^2)y^3
        +16abc\,y^2+(16a^2b^2-416)y-96abc\big].
\end{aligned}
$$
At $k_i>0$ the degree-seven factor has three positive and four negative roots counting multiplicity. Descartes' rule gives these upper bounds, and all seven roots are real and nonzero. At $k_i<0$ the counts reverse. For $k_i=0$ the degree-seven factor becomes $y(y^2-8)((y^2-8)^2-12)$. The gauge above is used only at nonzero helicity.

For the Cartan rotation of azimuth $\varphi$ choose $Y=\cos\theta$ and replace $d\varphi$ by $d\varphi+B$. The closed extension of the unit area form is $\sigma_i-d(YB)$, giving $V=-1,C=-f$ for $A=B$. The Cartan contribution to the filling is $-k_i\int dB\wedge dB/(8\pi)$, since the doublet weights for this angle are $\pm1/2$. Directly, the fiber integral of $(\sigma_i-d(YB))^3/(4\pi)^3$ is $(dB/(4\pi))^2$ by the average $\langle Y^2\rangle=1/3$.

The Einstein kinetic term for this rotation gives the norm of $\partial_\varphi$, and the flux term adds $Y^2 f^tf$. The total average is $\langle\sin^2\theta+6Y^2\rangle=8/3$. Restoring the radius gives
$$
 \frac1{e_B^2}=\frac{8L^2}{3}\frac{\operatorname{Vol}((S^2)^4)}{2\kappa_{11}^2}
 =\frac{L c^{(0)}}{9\pi},\qquad
 \frac{L e_B^2(-k_i/2)}{2\pi}
 =-\frac{9k_i}{4c^{(0)}}=-\frac{3abc}{4}
 =-\frac{f^t M f}{2+f^t f}.
$$
The last ratio comes from restricting (1) to the same rotation. It checks the normalization and sign of the level. Physical dipole masses require the coupled matrix.

Run `python3 -IB helicity.py | cmp - helicity.log` with SymPy.
