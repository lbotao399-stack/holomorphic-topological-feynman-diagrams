# Open boundaries in HT theories: one-loop boundary quantities from thm:bdry

Scripts and logs (this folder): `bdry_bubble.py` (68/68), `bdry_gauge.py` (15/15), `bdry_rows.py` (26/26), `bdry_holo.py` (7/7).
Run: `python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/physics/boundary/<script>.py`.
Block: `bdry_theories_block.tex` (3 pages against the foundations preamble: 0 overfull, prose check passed).
Theorem used: thm:bdry, `subject/foundations/boundary/BOUNDARY.md` (route F = `check_boundary.formula_total`).
Sources: DGP = arXiv 1712.07654 (HTML v2); CDG = arXiv 2005.00083 (HTML v1, sequential equation numbers; the HTML ends at §5.3, so §§6–7 were not read).

## 0. Boundary conditions and η

$$p_e=P_t(u_{e0}-u_{e1})+\eta_e P_t(u_{e0}+u_{e1}),\qquad \eta_e=-1:\ p_e|_{u_{e1}=0}=0,\qquad \eta_e=+1:\ p_e|_{u_{e0}=0}=0\qquad\text{[lit BOUNDARY.md §0]}$$

$$\text{chiral: }e0=\Phi,\ e1=\Psi;\qquad N:\ \Psi|=0\ \Leftrightarrow\ \eta=-1,\qquad D:\ \Phi|=0\ \Leftrightarrow\ \eta=+1\qquad\text{[lit CDG §3.6; DGP (8),(9)] [drv]}$$

$$\text{gauge: }e0=\mathbf A\,(c),\ e1=\mathbf B;\qquad \mathscr D:\ \mathbf A|=0\ \Leftrightarrow\ \eta=+1,\qquad \mathscr N:\ \mathbf B|=0\ \Leftrightarrow\ \eta=-1\qquad\text{[lit CDG §3.6] [drv]}$$

$$\chi_v=(-1)^{{\rm out}(v)}\prod_{e\ni v}\eta_e;\qquad \text{plain integral reached iff }\chi_v=-1\ \ \forall v\in V_b\qquad\text{[lit BOUNDARY.md (B2)]}$$

## 1. (1,1) free chiral on $\mathbb C\times\mathbb R_{\ge0}$

### 1.1 Boundary factor of a cycle

$C_m$: $0\to1\to\cdots\to m-1\to0$, every vertex in $[0,\infty)$, $V_f=\emptyset$ $\Rightarrow$ $m_\partial=N-|V_b|=0$, $G_\partial=1$. [drv]

$$\det B^\sigma=1-\prod_e\sigma_e\in\{0,2\},\qquad \Sigma=\{\sigma:\textstyle\prod\sigma_e=-1\},\quad |\Sigma|=2^{m-1}\qquad\text{[drv]}$$

$$R(C_m;\eta,0)=2^{-m}\sum_{\sigma\in\Sigma}\ \prod_{\sigma_e=-1}\eta_e=\tfrac12\,2^{-m}\Big[\prod_e(1+\eta_e)-\prod_e(1-\eta_e)\Big]\qquad\text{[drv]}$$

$$\eta_e\equiv\eta:\ R=\tfrac\eta2;\qquad \eta\ \text{mixed}:\ R=0;\qquad \text{no image}:\ \det M\equiv0\ (\text{rows sum to }0)\qquad\text{[drv]}$$

[chk] A1, A5: exact $=\eta/2$ for $m=2..7$. A2 uses the literal image forms with the source prescription of §0. For mixed signs the zero applies to the projected sources. Without projection the two-edge cycle with times $(3,1)$ and signs $(+,-)$ gives $1/6$ by the [two Gaussian sectors](../../verification/v12physical/wall.md). A3: $\kappa\neq0$, closed form = route F = quadrature, e.g. `C=0.293934836561 F=0.293934836561 Q=0.293934836561`. A4 = calc:bdry eq:bdrybubble.
Controls: N1 ($\eta=0$) `Q=0.00e+00`; N2 (mixed) `C=0 Q=0.00e+00`; N3 symbolic $\det M=0$; N4 plain sources `plain Q=0.457924+0.075541i closed=0.380069`; N5 $\eta\to-\eta$ flips the sign.

### 1.2 Bubble form

Edges $a=(0,1)$, $b=(1,0)$; hol root $z_0=0$, source $e^{\lambda z_1}$. The fiber convention is $\int f\,[d\bar z_1][du_0du_1]\wedge\omega=(\int f\,d\mu)\,\omega$. This equals the vertex blocks $[du_0][dz_1d\bar z_1du_1]$ with sign $+1$.

$$\omega^{(1,1)}_{\partial}=s\,R(\eta,\kappa)\,\omega^{(1,0)},\qquad s=-1\qquad\text{[drv; chk C1 route F, C2 literal wedge + quadrature]}$$

$$\omega^{(1,0)}=c\,\lambda_1\frac{t_b\,dt_a-t_a\,dt_b}{(t_a+t_b)^2}=c\,\lambda_1\,ds_a,\quad s_a=\frac{t_a}{t_a+t_b},\quad c=-1\qquad\text{[chk C3]}$$

$$K^{(1,0)}=\int_{\mathbb{RP}^1_{>0}}\omega^{(1,0)}=\lambda_1,\qquad K^{(1,1)}_\partial=-\tfrac\eta2\,\lambda_1\qquad\text{[chk C4, C5: }\texttt{K\_3d = -0.500000000000}\ (\eta=+1)]$$

Orientation $\iota_E\,dt_a dt_b$ (CONVENTIONS). htk `polygon(2)` (root 1) gives $-1$ = relabelling sign $(-1)^D$. [chk C4]
$\iota_E\omega=0$, $d\omega=0$. The UV faces of $[\varepsilon,L]^2$ carry $\tfrac\eta2$ and the IR faces carry $-\tfrac\eta2$ (C6). The position-space boundary faces vanish: one $\eta$ on both edges is a Lagrangian b.c. [drv]

### 1.3 Normalization

$$d\big[t^{-1/2}e^{-u^2/t}(du-c\,\tfrac ut\,dt)\big]=\frac{(2c-1)(t-2u^2)}{2t^{5/2}}e^{-u^2/t}\,dt\wedge du\ \Rightarrow\ c=\tfrac12\qquad\text{[chk E1]}$$

$$\int_{S^2}dz\wedge P_3=\oint_{S^1}dz\wedge P_2=-2i\ \Rightarrow\ \kappa_3=\kappa_2\qquad\text{[chk E3]}$$

General $H$: $\int e^{-u^2/t}t^{-1/2}d\mu=1$ for every $t$. Hence $\lim_{t\to0}$ of the heat kernel is $\delta$ with unit weight in each direction, so $(H,1)$ and $(H,0)$ carry the same constant. [drv]

$$\kappa^{\rm tw}_1(\beta\gamma,V)=\frac{\mathrm{Tr}_V}{2\pi i}\quad\text{[lit NORMALIZATION.md §1.6]}\qquad\Rightarrow\qquad \kappa^\partial_1=-\frac\eta2\,\frac{\mathrm{Tr}_V}{2\pi i}\qquad\text{[drv]}$$

$$N:\ \kappa^\partial_1=+\tfrac12\kappa^{\rm tw}_1(\beta\gamma),\qquad D:\ \kappa^\partial_1=-\tfrac12\kappa^{\rm tw}_1(\beta\gamma)=+\tfrac12\kappa^{\rm tw}_1(bc)\qquad\text{[drv]}$$

### 1.4 Comparison

DGP units [lit DGP §2.4]: left Weyl $=+f^2$; 2d $(0,2)$ chiral ($\beta\gamma$) $=-f^2$; CS level $k$ contributes $+k f^2$ for the bulk at $x^\perp\le0$.

| b.c. | ours | DGP | CDG |
|---|---|---|---|
| N | $+\tfrac12\beta\gamma=-\tfrac12f^2$ | $-\tfrac12(f+(\rho-1)r)^2$ (47); $-\tfrac12T_R\mathrm{Tr}f^2$ (51) | — |
| D | $-\tfrac12\beta\gamma=+\tfrac12f^2$ | $+\tfrac12(f+(\rho-1)r)^2$ (47); $+\tfrac12T_R\mathrm{Tr}f^2$ (51) | — |
| N–N interval | $R_{\rm int}=-1$: $+1\,\beta\gamma$ | — | §4.2: $\beta\gamma$ system |
| D–D interval | $R_{\rm int}=+1$: $+1\,bc$ | — | — |
| N–D interval | $0$ | — | — |

The $f^2$ coefficients agree. The $r$ (R-symmetry) terms are not computed. [chk C, B1; lit]
Effective CS level: N $\simeq k=-\tfrac12$, D $\simeq k=+\tfrac12$ (DGP frame). The loop term does not depend on the side. The inflow sign does: for the bulk at $u\ge0$, $k\to-k$. [drv]

Interval, image group $u\mapsto\pm u+2n\ell$ with weight $(\eta_0\eta_\ell)^{|n|}$ and $\eta_0$ at the reflection: [drv]

$$R_{\rm int}=\tfrac12(\eta_0+\eta_\ell)\qquad\text{[chk B1: }\texttt{-1.0000000000}\ (N\!-\!N),\ \texttt{0.0000000000}\ (N\!-\!D)]$$

## 2. 3d $\mathcal N=2$ gauge theory: boundary level shift

Vertices [lit 3dN2 REPORT §0, from CDG (81)–(83)]: $\psi_i c^a\rho_a{}^i{}_j\phi^j$; $\tfrac12 f_{bc}{}^aB_ac^bc^c\to f_{bc}{}^aB_a c_{\rm bg}^bc_q^c$ (background split).
Wick rule [lit 3dN2 REPORT §2.1]: contracted pairs go to the front in edge order with their Koszul sign.

$$W_{\rm chiral}=+\mathrm{tr}_V(\rho_a\rho_b),\qquad W_{\beta\gamma}=+\mathrm{tr}_V(\rho_a\rho_b),\qquad W_{\rm gauge}=-\mathrm{tr}_{\rm adj}(\mathrm{ad}_a\mathrm{ad}_b)=-2h\,\mathrm{Tr}\qquad\text{[chk A1–A4, B1]}$$

The sign does not depend on the letter order in the vertex (A3, A4). The loop letter $c_q$ is odd, so the gauge loop is a supertrace.

$$\Theta^\partial=-\tfrac\eta2\,W\,K^{(1,0)}\qquad\text{[drv, §1.2]}$$

| b.c. | $\eta$ | $\Theta^\partial$ ($\beta\gamma$ units) | DGP units | DGP |
|---|---|---|---|---|
| chiral N | $-1$ | $+\tfrac12\,\beta\gamma(V)$ | $-\tfrac12T_R\,\mathrm{Tr}f^2$ | (51) |
| chiral D | $+1$ | $-\tfrac12\,\beta\gamma(V)$ | $+\tfrac12T_R\,\mathrm{Tr}f^2$ | (51) |
| gauge $\mathscr N$ | $-1$ | $-\tfrac12\,\beta\gamma(\mathrm{adj})$ | $+h\,\mathrm{Tr}f^2$ | (72) |
| gauge $\mathscr D$ | $+1$ | $+\tfrac12\,\beta\gamma(\mathrm{adj})$ | $-h\,\mathrm{Tr}f^2$ | (75) |

[chk C1–C4] $T_{\rm adj}=2h$, $\mathrm{Tr}=\tfrac1{2h}\mathrm{tr}_{\rm adj}$ [lit DGP §2.4]; $T_{\rm fund}=1$ for su(2), su(3) [chk B1].

$$G_k,\ \mathscr D:\quad k_\partial=k+(-h)=k-h\qquad\text{[CS inflow }k\text{: lit DGP §2.4; }-h\text{: drv/chk]}=\text{CDG (11) }\mathrm{KM}[G_{k-h}],\ \text{DGP (75)}$$

$\mathscr N$: $k+h-\tfrac12\sum_{\rm N}T_R+\tfrac12\sum_{\rm D}T_R=0$. Examples: $U(1)_{1/2}+\Phi$ with $(\mathscr N,N)$ and $U(1)_{-1/2}+\Phi$ with $(\mathscr N,D)$ cancel. [chk D1, D2]
CDG §3.6 [lit]: "the gauge symmetry on a Neumann b.c. is anomalous" in the presence of matter or CS terms. This agrees with $\mathscr N=+h\neq0$.

## 3. PLAN §10 rows

### 3.1 One-loop polygon, uniform η, all vertices in the half-space

$$\omega^{(H,T)}_{\partial}(C_m)=s_H\,\tfrac\eta2\,\omega^{(H,T-1)}(C_m),\qquad s_H=(-1)^{H^2(H+1)/2}\ \text{(thm:bdry fiber order)}\qquad\text{[chk D1 }H=1..5\text{, D3; T1 at (1,2)]}$$

$s_1=-1$, $s_2=s_3=s_4=+1$, $s_5=-1$. Conversion to the per-vertex blocks $[d^Hz_vd^H\bar z_vdu_v]$ ($d^Hz_v$ in front): $+1$ (D, combinatorial). [Independent ordered determinant replay](../../verification/v12physical/replay.log) for $H=1,\ldots,6$.

At $T=1$, $\mathcal S_H$ is the colour supertrace polynomial. The ordered coefficient in 10.6 and the ghost-number-one coefficient in [convention U](../NORMALIZATION.md) are related by

$$
\kappa^\partial_H=s_H\,\frac{\eta}{2}\frac{\mathcal S_H}{H!\,(2\pi i)^H}
=s_H\,\frac{\eta}{2}(-1)^{H+1}\kappa_H^{\rm tw},\qquad
\kappa_H^{\rm tw}=\frac{(-1)^{H+1}\mathcal S_H}{H!\,(2\pi i)^H}.
$$

Thus $H=2$ with unit trace gives $-\eta/(16\pi^2)$ in the ordered heat formula. The ghost-number-one conversion supplies another minus. For the [product with the normal de Rham complex](../../verification/v12physical/wall.md#inverse-dolbeault-determinant) and tangential backgrounds independent of the normal coordinate, the normal supertrace gives $-\eta\kappa_H^{\rm tw}/2$. This last identity requires the product-complex assumption.

$$T\ge2,\ \kappa=0:\quad \omega^{(H,T-1)}(C_m)\equiv0\quad(m_r=1\text{ per bulk real direction},\ \langle x\rangle=0)\qquad\text{[chk T0 at (1,2), }m=2,3,4]$$

### 3.2 Poisson sigma model on the upper half plane, wedge, $O(\hbar)$

$$\phi(p,h)=\arg(h-p)-\arg(h-\bar p)\ \Leftrightarrow\ \eta=+1,\ e0=v;\qquad \chi_v=(-1)^2\eta^2=+1\qquad\text{[lit REPORT topological §6] [drv]}$$

The vertex is odd. At $\kappa=0$, thm:bdry gives $c_v=0$, so the plain formula returns $0$ [chk P7]. Route:

$$\int_0^\infty f=\tfrac12\int_{\mathbb R}\mathrm{sgn}(y)f,\quad \mathrm{sgn}\,y=\frac2\pi\int_0^\infty\frac{\sin2\kappa y}{\kappa}d\kappa\ \Rightarrow\ \int_0^\infty f=\frac1\pi\int_0^\infty\frac{d\kappa}\kappa(-2i)R(\kappa),\quad c_v=i\sin2\kappa y\qquad\text{[drv]}$$

$$I_F(t_L,t_R)=-4\pi J(t_L,t_R),\qquad J=\frac{(t_Lt_R)^{-1/2}e^{-1/R}}{2\pi^{3/2}R^{3/2}}\quad\text{[chk P4 at 4 points: }\texttt{-12.5663706144}]$$

$$\int J=\tfrac12;\qquad -4\pi\cdot\tfrac12\cdot\underbrace{\tfrac14}_{c=1\to\frac12}\cdot\underbrace{\tfrac1\pi}_{\text{measure}}=-\tfrac12\qquad\text{[chk P5; drv]}$$

$$|I_{\rm wedge}|=\tfrac12\ \ (\text{area of }\{0<\alpha_L<\alpha_R<\pi\}=\pi^2/2)\qquad\text{[chk P1, P2; BK coefficient 1, lit REPORT §6]}$$

Controls: no image term `0.1250000000`; $\eta=-1$: identically $0$; unfolding as an even vertex `0.00e+00`. [chk P3, P6]

### 3.3 4d CS, $(1,2)$: exchange near a topological boundary

Uniform $\eta$ requires paired letters. A single self-paired $A$ needs a b.c. on separate form components. The Manin triple $\mathfrak g=\mathfrak l\oplus\mathfrak l'$ with $A|\in\mathfrak l$ gives $\langle A_{\mathfrak l}A_{\mathfrak l'}\rangle$ with $\eta=-1$ ($e0=A_{\mathfrak l}$). [drv]
Line 1 runs along $w$ at height $h$ with spectral parameter $z$. Ray 2 runs along $u\ge0$ at $0$.

$$\theta^w\theta^u\theta^{\bar z}\big|_{ds\,du\,dt}:\ \text{direct }\tfrac{\bar z}t,\ \text{image }-\tfrac{\bar z}t\qquad\text{[chk W1]}$$

$$\int_{\mathbb R}ds\int_0^\infty du\Big[\frac1{(s^2+(h-u)^2+|z|^2)^2}-\frac{\eta}{(s^2+(h+u)^2+|z|^2)^2}\Big]=\begin{cases}\pi/|z|^2&\eta=-1\\ \pi h/(|z|^2\sqrt{h^2+|z|^2})&\eta=+1\end{cases}\qquad\text{[drv; chk W3]}$$

$$r_\partial(z,h)=\sum_{\mathfrak l\otimes\mathfrak l'}\frac1z+\sum_{\mathfrak l'\otimes\mathfrak l}\frac1z\,\frac h{\sqrt{h^2+|z|^2}}\qquad\text{[drv]}$$

$\mathfrak l\otimes\mathfrak l'$: $\chi_{\rm ray}=-1$, covered; route F equals the bulk full line, $z\cdot$bulk $=1$ [chk W5]. $\mathfrak l'\otimes\mathfrak l$: $\chi_{\rm ray}=+1$, odd; route F gives `F(+1)=0.00e+00` [chk W6]; value by literal quadrature [W3]. Without the image term: $(\text{full}+\text{strip})/2$ [chk W4].
Lines parallel to the boundary: $dw_1dw_2$ does not occur in $P$, so the exchange is $0$. [drv]

### 3.4 Row table

| row | boundary | first nontrivial order | status |
|---|---|---|---|
| $(1,0),(2,0),(3,0),(4,0),(5,0),(H,0)$ | no real direction | — | not reached: §4 |
| $(0,1)$ TQM, half line | topological | $R(C_m)=\eta/2$, all $m$ [A5] | reached |
| $(1,1)$ 3d $\mathcal N=2$ | N/D, $\mathscr N/\mathscr D$ | §1, §2; $m\ge3$: $K^{(1,0)}(C_m)=0$ | reached |
| $(2,1)$ 5d CS / 5d $\mathcal N=1$ | paired letters | $\kappa^\partial_2=+\tfrac\eta2\,\mathcal S_2/(2(2\pi i)^2)$ | reached (formula); no source comparison |
| $(3,1),(4,1)$ | paired letters | $\kappa^\partial_H=\tfrac\eta2\mathcal S_H/(H!(2\pi i)^H)$ | ordered heat formula |
| $(5,1)$ 11d sugra | paired letters | $\kappa^\partial_5=-\tfrac\eta2\kappa^{\rm tw}_5$ | [RSW slab heat proof](../../../explore/sugra-11d-qme/walls/half.md), [Hořava–Witten source and inflow](../../../explore/sugra-11d-qme/walls/). Full quantum boundary condition open |
| $(H,1)$ | uniform $\eta$ | §3.1 | reached |
| $(1,2)$ 4d CS, 4d $\mathcal N=2$ HT | Manin triple | one loop $=0$ [T0, T2]; exchange §3.3 | reached ($\mathfrak l\otimes\mathfrak l'$); odd channel by quadrature |
| $(0,2)$ PSM | Kontsevich $\eta=+1$ | wedge $\tfrac12$ §3.2 | reached at $\kappa\neq0$ + $\kappa$-integral |
| $(0,3)$ CS with WZW, RW, $(0,4)$ DW | $A_{\bar z}|=0$ type | — | not reached: separate form-component b.c., and the boundary needs a complex structure absent from the $(0,3)$ network |
| defects | ray ending on the boundary | §3.3 | gauge invariance at the endpoint not treated |

## 4. Boundary in a holomorphic direction ($\mathrm{Im}\,z\ge0$)

$$P=\frac{2\bar z\,du-u\,d\bar z}{4r^3}\ \ (\text{mod }dz),\qquad \phi_R(x,y)=x-Ry\qquad\text{[lit 3dN2 REPORT]}$$

$$R\in\{\mathrm{id},\ (z,-u),\ (-z,-u)\}:\quad d'\phi_R^*P=0\ \bmod (dz_x,dz_y)\qquad\text{[chk H1a]}$$

$$R_S(z,u)=(\bar z,u):\ \phi_{R_S}^*dz=dz_x-d\bar z_y\notin(dz),\qquad d'\phi_{R_S}^*P\equiv\frac{3\bar Z^2}{4r^5}d\bar z_y\wedge(du_x-du_y)+\frac{3u\bar Z}{8r^5}d\bar z_x\wedge d\bar z_y\neq0\qquad\text{[drv; chk H1b]}$$

$$\sigma^*dz\in(dz)\Rightarrow\sigma=(f(z),g),\ f\ \text{holomorphic};\quad f^2=\mathrm{id}\Rightarrow f=z\ (\mathrm{Fix}=\mathbb C)\ \text{or}\ f=-z+b\ (\mathrm{Fix}=\{b/2\})\qquad\text{[drv; chk H2]}$$

No HT-compatible involution of $\mathbb C\times\mathbb R$ has $\{\mathrm{Im}\,z=0\}$ as its fixed set. Hence there is no image representation. [drv]

Schwarz image inside the Gaussian: $\mathrm{Re}\,z$ keeps the plain incidence and $\mathrm{Im}\,z$ gets the signed incidence.

$$\min_{z_1}\Big[\frac{|z_1-w|^2}{t_a}+\frac{|z_1-\bar w|^2}{t_b}\Big]=-\frac{(w-\bar w)^2}{t_a+t_b},\qquad \langle z_1\rangle=\frac{t_bw+t_a\bar w}{t_a+t_b}\qquad\text{[chk H3a, H3b]}$$

$$\int e^{-Q+\lambda\cdot z}\frac{d^2z_0d^2z_1}{\pi^2}=(\det A_x\det A_y)^{-1/2}\exp\big(\tfrac14\lambda^T(A_x^{-1}-A_y^{-1})\lambda\big),\quad A_x\neq A_y\qquad\text{[chk H3c: }\texttt{0.170084372095}]$$

The HT class has $A_x=A_y$, which gives $1/\det A$ with no $\lambda$ dependence [chk H3d]. The Schwarz image gives $w^2,\bar w^2$ terms and $\langle zz\rangle_c=\tfrac12(A_x^{-1}-A_y^{-1})\neq0$. The kernel leaves the HT class.

Verdict: obstruction. Replacement: treat $\mathbb C=\mathbb R^2$ as two real network directions. Use the plain incidence in $\mathrm{Re}\,z$ and the signed incidence in $\mathrm{Im}\,z$, with $\Phi=\Phi_x+\Phi_y$ and $U=(\det A_x\det A_y)^{1/2}\prod t$. This is exact but non-HT. Topological boundaries: thm:bdry. The image $(z,u)\mapsto(-z,-u)$ is closed (H1a), but its fixed set is a point, so it gives an orbifold point, not a boundary.

## 5. Observations

- $P_t$ of BOUNDARY.md §0 ($c=1$) is not $d$-closed. The closed slot is $c=\tfrac12$ [chk E1]. $m_\partial=0$ quantities do not depend on $c$. Quantities with dt-forms from real slots scale as $c^{k}$ ($k$ = number of real-slot $dt$; used in §3.2).
- Naming: def:bdry (s04) calls $\eta=+1$ "Neumann" (sign of the scalar image). The physical N of the chiral ($\mathbf\Psi|=0$) is $\eta=-1$ with $e0=\mathbf\Phi$ (§0).
- No disagreement with DGP or CDG in any computed coefficient.

## 6. Open

- R-symmetry terms $(\rho-1)r$, $\pm\tfrac12r^2$ of DGP (47), (72), (75).
- 5d and 11d boundary comparison with sources.
- Odd vertices in thm:bdry as a theorem: the $\kappa$-integral (§3.2) or an auxiliary $\tau$-edge.
- Separate form-component b.c. (3d CS with WZW, self-paired 4d CS).
- The endpoint of a Wilson ray on the boundary.
- Two-loop boundary kernels at $(1,1)$ and $(1,2)$.
- CDG §§6–7 (HTML not available).
