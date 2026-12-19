# Twisted 9d SYM, $\mathfrak{sl}_3$: sign $\epsilon U'$, absolute $(4,1)$ constant, orders $\hbar^3,\hbar^4$

REPO = `/Users/libotao/claude_work/holomorphic-topological-feynman-diagrams` · 2026-12-15 · tags: [chk] script + log here, [drv], [src], [open].
Environment: `PATH=/Users/libotao/MinerU/.venv/bin:$PATH PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:REPO/code`, every job `python3 REPO/subject/atlas/guard.py --rss 1500 --wall 1200 -- python3 <script>`.

## 0. Conventions

$$\theta=(\theta^0,\dots,\theta^H)=(d\tau,d\bar z^1,\dots,d\bar z^H)\ \text{odd},\qquad A(x,\theta)=\sum_SA_S(x)\theta^S\ \text{total-odd},\qquad \kappa=\mathrm{tr},\quad f_{abc}=\kappa(T_a,[T_b,T_c])$$

$$\int_X\Omega\wedge F=v_H\int d^{2H+1}x\,\mathsf B[F],\quad \Omega=dz^1\cdots dz^H,\quad \Omega\wedge d\tau\wedge d^H\bar z=v_H\,d^{2H+1}x,\quad v_H=(-1)^{\binom H2}(-2i)^H=2^H\ (H=2,4)$$

$\mathsf B[F]$ = coefficient of $\theta^0\cdots\theta^H$ ($\theta$'s on the right); several vertices: $\prod_v\mathsf B_v[L_v]=\mathsf B_0\cdots\mathsf B_m[\prod_vL_v]$ ($L_v$ odd, $H$ even).

$$S=\int\Omega\wedge\Big(\tfrac12\kappa(A,QA)+\tfrac16\kappa(A,[A,A])\Big),\quad Q=d\tau\,\partial_\tau+\textstyle\sum_id\bar z^i\partial_{\bar z^i},\qquad (Q+\hbar\Delta)e^{I/\hbar}=0,\quad \Delta_L=\partial_{K_L}$$

$$D^*=-\big(\iota_\tau\partial_\tau+4\textstyle\sum_i\iota_{\bar z^i}\partial_{z^i}\big),\qquad [Q,D^*]=-\Delta_{\mathbb R^{2H+1}}$$

$$K_t=c_0\,k_t(x-y)\prod_{a=0}^H(\theta^a-\theta'^a)\,\kappa^{-1},\quad k_t=(4\pi t)^{-\frac{2H+1}2}e^{-|x-y|^2/4t},\quad c_0=v_H^{-1}\ \ (\text{kernel of }\mathrm{id}\text{ for }\textstyle\int\Omega\,\kappa)$$

$$P_\varepsilon^L=\int_\varepsilon^LD^*K_t\,dt=c_0\int_\varepsilon^L\frac{dt}t\,k_t\sum_a(-1)^aE^a\prod_{b\ne a}(\theta^b-\theta'^b)\kappa^{-1},\qquad E^0=\tfrac{\tau-\tau'}2,\ E^i=\bar z^i-\bar z'^i$$

Wick: odd superfields $i<j$ in a product: $(-1)^{i+j-3}\langle A_iA_j\rangle\cdot(\text{rest})$, kernel in front. $K$ odd ($H+1$ factors), $P$ even.

$$\mathcal O_2=\lim_{\varepsilon\to0}\sum_\Gamma\frac1{|\mathrm{Aut}\,\Gamma|}\sum_{e_*}w_\Gamma\big(K_\varepsilon\ \text{on}\ e_*,\ P_\varepsilon^L\ \text{elsewhere}\big),\qquad \tfrac12\{F,G\}:\ \text{same }K\text{-contraction}$$

Test field and evaluation ($X_m\in\mathfrak h$, $\sum_mp_m=0$, $\xi_m$ odd):

$$A_{\rm test}=\sum_{m=1}^{2H-1}\xi_mX_me^{p_m\cdot z}+X_{2H}e^{p_{2H}\cdot z}\chi(x)\,\theta^0\cdots\theta^H,\qquad \mathrm{ev}(F)=\big[\xi_1\cdots\xi_{2H-1}\textstyle\int\chi\,d^{2H+1}x\big]F[A_{\rm test}]$$

Commuting inputs form a CE cycle, so $\mathrm{ev}(\text{exact})=0$, and the QME at $\hbar^2$ on $A_{\rm test}$ reads

$$\boxed{a^2=-\frac{D_O}{D_Q},\qquad D_O=\mathrm{ev}(\mathcal O_2),\quad D_Q=\mathrm{ev}\big(\tfrac12\{F_j,F_j\}\big),\quad J_1=aF_j,\ F_j=\int\Omega\,\varepsilon^{ijkl}T(A,\partial_iA,\partial_jA,\partial_kA,\partial_lA)}$$

$T=\mathrm{Sym}(\mathrm{tr}X^2\mathrm{tr}X^3)$ ($H=4$). Calibration at $H=2$: $F_D=\frac16\int\Omega\,\varepsilon^{ij}d_{abc}\partial_iA^a\partial_jA^bA^c=\frac13\int\Omega\,d_{abc}\partial_1A^a\partial_2A^bA^c$, $d_{abc}=\mathrm{tr}(T_a\{T_b,T_c\})$ [src Paper II supp_marked (i)].

## 1. Replay and kernel dictionary

| script (copied to `replay_cs/`) | result | peak RSS, wall |
|---|---|---|
| `k41_kernels` | four $K_\Theta$ exact = closed form, $K/(c_0Q)=\pm1$ | 94 MB, 1.0 s |
| `wick_colour` | $C_\Gamma$ = explicit $\mathfrak{sl}_3,\mathfrak{sl}_4$ | 104 MB, 2.6 s |
| `test_complex_5d`, `test_bracket_5d` | $F_{133}+F_{223}=2N^2\beta$; $\frac12\{D,D\}=\frac{F_{223}}{12N^2}+\frac{N^2+4}{2N^2}\beta$ | 5 MB, 0.5 s |
| `o2_9d_slN 9` | $dF_\Gamma=0$, $dj=0$, $\mathrm{rk}[B;Q^*]=37$, $\mathrm{rk}[B;Q^*;o']=38$ | 77 MB, 3.1 s |
| `o2_class_N` | $r=(1,-1,1,-\frac32)$, $[o']=\frac1{6912}[F_{155}]$ | 112 MB, 13.5 s |
| `h8_dims`, `h8_basis` | $\dim C^{6,7,8}=4,37,179$, $\mathrm{rk}\,d=3,34,141$; $H^8=\langle R_{kkkk},R_{44},Q_{23,23},Q_{5,23}\rangle$ | 317 / 63 MB |
| `small_N 2 3` (two primes) | $\mathfrak{sl}_2$: $o'\in B$; $\mathfrak{sl}_3$: $\mathrm{rk}B=13$, $o'=-\frac1{256}Q_{23,23}+d\eta$, residual 0 | 85 / 83 MB, 37 s |
| `cartan_sl3_check` | $Q_{23,23}\vert_C/\det=-20736$, $o'\vert_C/\det=81$ | 101 MB, 1.0 s |

All logs `replay_cs/*_nd.log` equal the cs-class logs (0 diff lines; `small_N`: $S_8=80$ = current default).

[chk `nd_kernels.log`] at three source points each (third: $\lambda_w=0$), $\Gamma$-form = factorial form of thm:thetaT1, and

$$\mathcal K_\Theta(\lambda;0)\big|_{\rm thm:thetaT1}=\texttt{htk.kernel\_exact}=\pi\,(sc_1)_\Theta\,D_\Theta(\lambda),\qquad (sc_1)_{155,245,335,344}=\Big(\tfrac1{5184},-\tfrac1{9072},\tfrac1{10080},-\tfrac1{22680}\Big)$$

$$D_\Theta=[\lambda_1\lambda_2\lambda_3\lambda_4][\lambda_5\lambda_6\lambda_7\lambda_8],\qquad D_{344}=[1234][5678]-[1235][4678]+[1245][3678]$$

$$H=2:\ \mathcal K_{133}=-\tfrac\pi{20}[\lambda_1\lambda_2][\lambda_3\lambda_4],\quad \mathcal K_{223}=\tfrac\pi{30}[\lambda_1\lambda_2][\lambda_3\lambda_4]\quad(\text{thm:omega2T1 Step 4})$$

Labels: `htk.theta`. $w=0$; interior vertices $1..2H$ along paths $A,B,C$; root $u=V-1$; edges in path order; $C$ with $\det[B^{\mathsf T};C]>0$. Prefactor $\frac{2(H+1)!}{(2H+2)!}\prod_k\frac{(2\bar\ell_k)!}{\bar\ell_k!(\ell_k-1)!}$, $\bar\ell_k=H+1-\ell_k$, sign $(-1)^{\binom H2+\ell_1\ell_2+1}$; $H=4$: $\frac{\pi}{15120}\cdot(\frac{35}{12},-\frac53,\frac32,-\frac23)$.

## 2. Route 1: superfield Feynman rules, every factor [chk]

### 2.1 Theta graphs ($n=2$, $N=2H+3$, $V=2H+2$)

$$D_O=\sum_\Theta\frac1{|\mathrm{Aut}\,\Theta|}\;\underbrace{v_H^{V}c_0^{N}}_{v_H^{-1}}\;\underbrace{(-1)^{2H-1}}_{\xi\text{ past }K}\;\sigma_W(\Theta)\;\frac{\tilde R}{(4\pi)^{2H+1}}\sum_{\beta\in S_{2H}}\mathrm{sgn}(\beta)\,C_\Theta(X_\beta)\,\mathcal K_\Theta(p_\beta;0)$$

- $|\mathrm{Aut}|$: $\Theta_{133},\Theta_{223},\Theta_{155},\Theta_{335},\Theta_{344}$: 4; $\Theta_{245}$: 2.
- $\sigma_W=-1$ for all six. This is the parity of vertex-major order $[w;(\mathrm{ext},\mathrm{in},\mathrm{out})_v;u]$ → [pairs in edge order, externals]. $\mathrm{sgn}(\beta)$ reorders the externals.
- Colour:
  $$C_\Theta=\sum f_{abc}(P_A)_{ad}(P_B)_{be}(P_C)_{cf}f_{def},\qquad P=\kappa^{-1}M_{v_1}\kappa^{-1}\cdots M_{v_m}\kappa^{-1},\qquad (M_v)_{bc}=f_{xbc}X_v^x$$
  Full $\mathfrak{sl}_3$ matrices, exact mod 4 primes + CRT.
- Gaussian (root $u$):
  $$\int\prod_{v\ne u}d^{2H+1}x_v\prod_ek_{t_e}=(4\pi)^{-(2H+1)}U^{-\frac{2H+1}2}$$
  $$\langle\tau_e\tau_f\rangle=2(B\Lambda^{-1}B^{\mathsf T})_{ef},\qquad \langle\bar z^i_e\rangle=4t_ey^i_e,\qquad y=t^{-1}B\Lambda^{-1}\lambda$$
  Holomorphic moments factorize.
- Face integrand (heat edge $e_*$, top form at vertex $r$):
  $$\Phi'_{e_*}=(4\pi)^{-(2H+1)}U^{-\frac{2H+1}2}\prod_{f\ne e_*}t_f^{-1}\,S_{e_*,r}(t)$$
  $$S=s_{\rm col}\sum_a(-1)^{\mathrm{inv}(a)}\prod_{d=0}^H\mathrm{pdet}_d\,m_d,\qquad m_0=\tfrac14\langle\tau_f\tau_g\rangle,\quad m_i=\langle\bar z^i_f\rangle\langle\bar z^i_g\rangle$$
  Here $a_f$ is the direction omitted by propagator $f$ (each direction omitted by exactly two), and $s_{\rm col}=(-1)^{\binom V2\binom D2}$. The factorized Berezin sign equals the full $(DV)\times(DV)$ determinant, 60/60 per graph [`nd_face.log`].
- Face constant:
  $$\tilde R:=\frac{(4\pi)^{2H+1}\Phi'_{e_*}}{t_{e_*}D_{\rm htk}(t)}=-256\ (H=2),\qquad 65536\ (H=4)$$
  It is the same on every face $e_*$, every $r$, and every rational point. $D_{\rm htk}$ equals `htk.brute.density` on all faces [`nd_face.log`].
- Orientation: face $\{t_{e_*}=\varepsilon\}$, $t_f\in[\varepsilon,L]$, Lebesgue $\prod_{f\ne e_*}dt_f$; $\sum_e\int\varepsilon D\prod dt_f=\mathcal K^{\varepsilon,L}_\Gamma\to\mathcal K_\Gamma=\int_{\mathbb{RP}^{N-1}_{>0}}\Omega_\Gamma$, orientation of $\iota_E\,dt_0\cdots dt_{N-1}$ (thm:uv).
- No $2\pi i$: $a^2\propto v_H^{-2}$; $\Omega\mapsto c\,\Omega$ gives $a^2\mapsto c^{-2}a^2$; $c=(2\pi i)^{-4}$: $c^{-2}=(2\pi)^8>0$.

### 2.2 Tree

$$D_Q=\tfrac12\,\underbrace{v_H^2c_0}_{v_H}\,(-1)^{2H-1}\sum_{s,s'}(-1)^{s+s'}\sum_{\beta\in S_{2H}}\mathrm{sgn}(\beta)\,\mathsf B_{01}\,v_0(s)v_1(s')\,T(X_{S},T_a)\kappa^{ab}T(T_b,X_{S'})$$

- Leg $s$ of vertex 0 and leg $s'$ of vertex 1 are contracted.
- $v(s)=[\text{momenta on legs }1..4]$, contracted-leg momentum $q=-\sum(\text{externals at the vertex})$.
- $\mathsf B_{01}[K\theta^{\rm top}_{r}]=1$ for $r=0,1$.

### 2.3 Results [chk `nd_assemble.log`]

| $(H,1)$ | $D_O/\det(h\otimes p)$ | $D_Q/\det$ | $a^2=-D_O/D_Q$ | samples |
|---|---|---|---|---|
| $(2,1)$ | $-\frac9{16}\pi^{-4}$ | $16$ | $+\frac9{256\pi^4}$ | 2 |
| $(4,1)$ | $-\frac{81}{64}\pi^{-8}$ | $331776$ | $+\frac1{2^{18}\pi^8}$ | 2 (+2 earlier seeds) |

- $(2,1)$: equals $a^2=\epsilon UN^2/(256\pi^4)$ at $N=3$, $\epsilon U=1$ [src Paper II prop:real-sign]. This calibrates every sign rule above.
- $(4,1)$, cs-class cochains on the same $(h,p)$: $o'\vert_C/\det=81$, $\frac12\{j,j\}\vert_C/\det=-20736$. With $\mathrm{ev}(F_c)=+v_Hc\vert_C$:
  $$U'=\frac{1024\pi^8D_O}{v_Ho'}=-1,\qquad \epsilon=\frac{D_Q}{v_H\frac12\{j,j\}}=-1,\qquad \boxed{\epsilon U'=+1}$$
  With $\mathrm{ev}(F_c)=-v_Hc\vert_C$: $(U',\epsilon)=(+1,+1)$. The product does not depend on this choice.

## 3. Route 2: analytic dictionary [chk `nd_route2.log`]

$$\text{(R1)}\quad \mathrm{pdet}_{e_*,r}(f,g)=(-1)^{e_*-\#(\{f,g\}\cap[0,e_*))}(-1)^{f+g+1}C_{fg},\qquad C_{fg}=C_{1f}C_{2g}-C_{1g}C_{2f}$$

Laplace on $\det[B^{\mathsf T};C]=\ell_A\ell_B+\ell_B\ell_C+\ell_C\ell_A$ (every cotree term $+1$); root move $r\to V-1$: $(-1)^{V-1-r}$. Checked in 630 (each $H=2$ theta) and 4950 (each $H=4$ theta) cases.

$$\text{(R2)}\quad \text{row sort}\times\prod_f(-1)^{a_f}=(-1)^{\mathrm{inv}(a)}\qquad(90/90,\ 113400/113400)$$

$$\text{(R3)}\quad m_0C_{fg}=t_ft_g\,a_{fg},\quad m_iC_{fg}=16\,t_ft_g\,b^i_{fg},\qquad A_{12}=\sum a_{fg}dt_fdt_g,\ \ \psi^i_1\psi^i_2=\sum b^i_{fg}dt_fdt_g$$

$$\Rightarrow\ \tilde R=s_{\rm col}(-1)^{\binom N2+D}16^H=(-1)^{H/2}16^H\qquad(H\ \text{even};\ =\texttt{nd\_face}\ \text{at}\ H=2,4)$$

$$\text{(R4)}\quad \sum_s(-1)^sv(s)=5[x_0x_1x_2x_3],\qquad D_Q=\tfrac12v_H(-1)\cdot25\,(4!)^2\sum_{S_1}\mathrm{sgn}\,[p_{S_1}][p_{S_2}]\,T\kappa^{-1}T=-v_H\cdot\tfrac12\{j,j\}\vert_C\quad(c=120)$$

$$\text{(R5)}\quad \sigma_W=-1\ \text{(independent Grassmann reordering, six thetas)}$$

Assembly with $\sum_\Theta|\mathrm{Aut}|^{-1}\mathrm{alt}(C_\Theta\mathcal K_\Theta/\pi)=\sigma_\Gamma^{-1}o'=-o'$ (cs-class $W^\Gamma=\sigma_\Gamma C_\Gamma$, $\sigma_\Gamma=-1$):

$$D_O=\frac{(-1)(-1)\,2^{16}}{16\cdot4^9}\pi^{-8}(-o'\vert_C)=-\frac{81}{64}\pi^{-8}\det,\qquad D_Q=-16\cdot(-20736)\det,\qquad a^2=\frac1{2^{18}\pi^8}$$

$$N^{(1)}_2=v_H^{-2}(-1)_\xi\,\sigma_W\,\tilde R\,(4\pi)^{-(2H+1)}=\frac1{1024\pi^9}\ (H=4),\qquad -\frac1{64\pi^5}\ (H=2)\qquad[\mathrm{ev}(F_c)=v_Hc\vert_C]$$

$$|G_\Gamma|=\big(2^{H+1}\pi^{H+\frac12}\big)^{-n}|\mathcal K_\Gamma|:\quad (4,1)\ (32\pi^{9/2})^{-n},\quad (2,1)\ (8\pi^{5/2})^{-n}\ [\text{src five-d-cs-i4-check}]$$

Pointwise check of the magnitude formula: $n=2$ [chk]. For $n=4$ the magnitude is [drv: (R3) with the $\tau$ moments' Wick sum = $\mathrm{Pf}$ of $A$] and the sign is [open].

## 4. Sign result

$$\epsilon U'=+1,\qquad a^2=+\frac1{2^{18}\pi^8},\qquad a=\pm\frac1{512\pi^4}\in\mathbb R\quad(e^{S/\hbar}\ \text{BV weight},\ \kappa=\mathrm{tr}\ \text{on}\ \mathfrak{sl}_3)$$

The $\hbar^2$ QME is solvable for $\mathfrak{sl}_3$: $[o'+\frac1{256}Q_{23,23}]=0$ [replayed `small_N`], with $q[j]=a^2[Q_{23,23}]$. Over $\mathbb C$ it is solvable for either sign of $a^2$.

Behaviour of the sign of $a^2$:
- flips under $\hbar\to i\hbar$, and under $\Omega\to e^{i\phi}\Omega$ by $e^{-2i\phi}$;
- does not change under orientation, a real rescaling of $\Omega$, $\kappa\to-\kappa$, or $A\to-A$.

Agrees with subject/physics/d8/D8.md ($\epsilon U'\zeta^2=+1$, $\zeta=-1$) and settles its B2 (absolute $(4,1)$ constant) at $n=2$.

## 5. Orders $\hbar^3$, $\hbar^4$ ($\mathfrak{sl}_3$, $J_1=aF_j$)

### 5.1 Equations

Weights ($U(4)$): $I_k$ has arity $3+2k$ and multidegree $(k,k,k,k)$; the anomaly at $\hbar^k$ has arity $4+2k$. A tight $n$-loop graph has $N=5n+1$, $|V|=4n+2$. Odd $n$ vanishes (S4).

$$\hbar^3:\quad \epsilon\big(-d\,i_3+\{j,i_2\}\big)+o_3^{(2,J)}=0\qquad(\text{arity }10,\ (3,3,3,3))$$

$$\hbar^4:\quad \epsilon\big(-d\,i_4+\{j,i_3\}+\tfrac12\{i_2,i_2\}\big)+o_4^{(2,JJ)}+o_4^{(2,I_2)}+o_4^{(4)}=0\qquad(\text{arity }12,\ (4,4,4,4))$$

S4 removes $n=1,3$ only. $o_3^{(2,J)}$ (two-loop, one $J_1$ vertex) is even-loop and linear in $a$. So $\hbar^3$ is a condition: $[\epsilon\{j,i_2\}+o_3^{(2,J)}]\in H^{10}_{\rm inv,(3^4)}(\mathfrak{sl}_3)$ must vanish modulo $\epsilon\{j,H^7_{\rm inv}\}$. Inputs:
- $H^5_{\rm inv}(\mathfrak{sl}_3)$ at $(1^4)$ is one-dimensional ($T_{23}$).
- $\dim Z^7(\mathfrak{sl}_3)=\dim C^7-13\ge1$ (`small_N`: $\dim C^7_{\rm inv}\ge14$, $\mathrm{rk}B^8=13$), with $\dim B^7(\mathfrak{sl}_3)=\mathrm{rk}\,d_6$ [open].

### 5.2 Graph classes [chk `nd_hbar4.log`]

| class | graphs | data |
|---|---|---|
| $\hbar^3$: $\Theta$ + one $J_1$ | 17 (155: 3, 245: 6, 335: 4, 344: 4) | $J_1$ at a junction (legs $\{A,\partial,\partial\}$ or $\{\partial,\partial,\partial\}$ internal) or at a bivalent vertex ($\{A,\partial\}$ or $\{\partial,\partial\}$); internal $\partial_i$ = current word $y^i_e$ |
| $\hbar^4$: $\Theta$ + two $J_1$ | 74 (15, 25, 18, 16) | junctions occupied 0/1/2: 47/23/4 |
| $\hbar^4$: $\Theta$ + one $I_2$ | 17 | $I_2$: 7 legs, $i_2$ from $\eta$ |
| $\hbar^4$: four-loop pure CS | 4777 | 5 cubic skeletons. Two SP skeletons: 207 + 10 graphs. Non-SP: one-digon skeleton 975, $K_{3,3}$ 759, prism 2826 |
| trees | $\{j,i_3\}$ ($5+9-2$), $\frac12\{i_2,i_2\}$ ($7+7-2$) | need $i_3$ (arity 9), $i_2$ (arity 7) explicitly |

Selection rules used:
- S4 (odd $n$ vanishes);
- a bridge gives $D=0$;
- a cut vertex or bridge between loop blocks gives block-diagonal $M$, so $\rho_2=0$ (figure-eight, dumbbell);
- subgraph bound $|I_S|\ge5\ell(S)+1$, which leaves the theta shapes with $\ell_i+\ell_j\ge6$;
- self-loop skeletons contain a bridge.

### 5.3 Kernels, colour, normalization

- Two-loop: $\mathcal K_\Theta(\lambda;\text{word})$ via `htk.kernel_exact(G, lam, T=1, powers=...)`. The words are the internal $\partial$'s of $J_1/I_2$. Timing: 0.014–0.045 s per exact point, words $\le4$ [chk `nd_hbar4.log`].
- Four-loop: $\mathcal K_\Gamma(\lambda;0)$, a degree-16 polynomial in 12 sources, normalization $G_\Gamma=\pm(32\pi^{9/2})^{-4}\mathcal K_\Gamma$. `htk.brute.density` costs 3.6 s per rational point ($K_{3,3}$, prism pilot). Non-SP graphs need `htk.bulk_kernels` periods $\int\prod t^{\alpha-1}U^{-?}\Omega$ at $(4,1)$; no tables exist.
- Colour: $C_\Gamma$ via path transfer matrices ($\kappa^{-1}M_v$ diagonal in the root basis for Cartan $X_v$), with $T_{23}$ or the $i_2$ tensor at the decorated vertex. Cartan detector: $10!=3.6\cdot10^6$ ($\hbar^3$) or $12!=4.8\cdot10^8$ ($\hbar^4$) assignments per graph, reduced by the cs-class ordered-set-partition grouping.
- Cochain side: $i_2\propto\eta$ (`small_N` solution, explicit in the $\mathfrak{sl}_3$ sampled basis), then $\mathrm{res}_{\mathfrak h}(i_2)$. $i_3$ requires solving in $C^9_{\rm inv,(3^4)}(\mathfrak{sl}_3)$. $\mathrm{ev}(\{j,i_3\})$ depends on $\mathrm{res}_{\mathfrak h}(i_3)$, which is not fixed by the restricted $\hbar^3$ equation ($d\vert_{\mathfrak h}=0$).

### 5.4 Cost table

| step | size | unit cost | fits 1500 MB / 1200 s |
|---|---|---|---|
| $\dim B^7=\mathrm{rk}\,d_6$, $H^7(\mathfrak{sl}_3)$ | $C^6$: 44 formal generators | `small_N`-type sampling, ~1 min | yes |
| $\mathrm{res}_{\mathfrak h}(i_2)$ from $\eta$ | $C^7_{\rm inv}(\mathfrak{sl}_3)\ge14$ | minutes | yes |
| $\hbar^3$ Cartan test: 17 decorated $\Theta$ | polynomial of multidegree $(3^4)$ in 10 sources; bracket space $\le457380$ | 0.02 s/point; $10!$ grouping | per graph yes, total hours (chunk by graph) |
| $H^{10}_{(3^4)}$, $H^9_{(3^4)}$ for $\mathfrak{sl}_3$ | formal $C^{9,10}$ not enumerated | trace-complex generation $\gg$ arity-8 case (3649 generators) | no (estimate) |
| $\hbar^4$ two-loop (91 decorated $\Theta$) | degree 16 in 12 sources; bracket space $\le1.8\cdot10^8$ | 0.02–0.1 s/point | no, without a closed form with words |
| $\hbar^4$ four-loop (4777 graphs) | 20-dim periods at $(4,1)$; 5d analogue: 50 graphs, 5374 periods | 3.6 s/point density; periods unknown | no |
| $\hbar^4$ Cartan sums | $12!$ per graph | — | no |

### 5.5 Reduced problem ($\hbar^4$, $\mathfrak{sl}_3$)

1. Compute $H^7_{\rm inv}(\mathfrak{sl}_3)$ at $(2^4)$, which gives the freedom in $i_2$.
2. Settle $\hbar^3$: is $[\epsilon\{j,i_2\}+o_3^{(2,J)}]=0$ in $H^{10}_{(3^4)}$? The Cartan necessary condition is $\mathrm{ev}_{10}(\epsilon\{j,i_2\}+o_3^{(2,J)})=0$ on $\xi_1..\xi_9$ + one top form. If it holds, solve for $i_3$, with freedom $Z^9_{(3^4)}$.
3. Compute $[\epsilon(\{j,i_3\}+\frac12\{i_2,i_2\})+o_4^{(2,JJ)}+o_4^{(2,I_2)}+o_4^{(4)}]\in H^{12}_{(4^4)}/\epsilon\{j,Z^9\}$.

Graphs and kernels are those of 5.2 and 5.3. Normalization $(32\pi^{9/2})^{-n}$, with $n=4$ sign [open].

## 6. Open items

- $\hbar^3$ as stated in 5.1. S4 does not remove $o_3^{(2,J)}$ or $\{j,i_2\}$.
- $\dim H^8_{\rm inv}(\mathfrak{sl}_3)$: not needed for $\hbar^3$ or $\hbar^4$. Needed instead: $H^7_{(2^4)}$, $H^9,H^{10}_{(3^4)}$, $H^{12}_{(4^4)}$. Not computed.
- Sign of $G_\Gamma/\mathcal K_\Gamma$ at $n=4$, $(4,1)$.

Background questions:
- B1. Real structure: $a\in\mathbb R$ holds for $\mathfrak{sl}_3(\mathbb R)$, $\kappa=\mathrm{tr}$, weight $e^{S/\hbar}$. In an anti-Hermitian $\mathfrak{su}_3$ basis, $T_{23}$ takes imaginary values, so a real $J_1$ requires $a\in i\mathbb R$. Which real structure and weight ($e^{S/\hbar}$, $e^{iS/\hbar}$, $e^{-S_E}$) is intended?
- B2. Which statement does "$\hbar^3=0$ by S4" refer to? S4 kills odd-loop kernels only.
- B3. Dictionary sign $\mathrm{ev}(F_c)=\pm v_Hc\vert_C$ (cs-class $\int\Omega\wedge$ on cochains). It fixes $U'$ and $\epsilon$ separately; $\epsilon U'$ does not depend on it.

## 7. Files, replay (from `subject/physics/ninedim/`, environment of the header)

| script | log | content | peak RSS, wall |
|---|---|---|---|
| `nd_lib.py` | — | graphs, Gaussian moments, htk density, Berezin factorization, pattern sums | — |
| `nd_kernels.py` | `nd_kernels.log` | thm:thetaT1 = htk = cs-class/omega2T1, $H=2,4$ | 94 MB, 1.0 s |
| `nd_face.py` | `nd_face.log` | $\tilde R$ constant; density = htk brute; Berezin = full det | 179 MB, 17.8 s |
| `nd_assemble.py` | `nd_assemble.log` | $a^2$ at $(2,1)$, $(4,1)$; $U',\epsilon$ vs cs-class | 173 MB, 35.6 s |
| `nd_route2.py` | `nd_route2.log` | (R1)–(R5), Route 2 $a^2$, $N_2^{(1)}$ | 89 MB, 6.3 s |
| `nd_hbar4.py` | `nd_hbar4.log` | $\hbar^3,\hbar^4$ graph classes; pilots: four-loop density, two-loop words | 246 MB, 11.5 s |
| `replay_cs/*.py` | `replay_cs/*_nd.log` | cs-class replay (§1) | $\le317$ MB, $\le37$ s |

```
G="python3 ../../atlas/guard.py --rss 1500 --wall 1200 --"
$G python3 nd_kernels.py; $G python3 nd_face.py; $G python3 nd_assemble.py; $G python3 nd_route2.py; $G python3 nd_hbar4.py
cd replay_cs && export LOG_SUFFIX=_nd && for s in k41_kernels wick_colour test_complex_5d test_bracket_5d cartan_sl3_check h8_dims h8_basis o2_class_N; do $G python3 $s.py; done; $G python3 o2_9d_slN.py 9
LOG_SUFFIX=_nd_p1 SMALLN_P=1048573 $G python3 small_N.py 2 3; LOG_SUFFIX=_nd_p2 SMALLN_P=1048571 $G python3 small_N.py 2 3
```

## Follow-up, 2026-12-19

[The heat normalization](../../foundations/bv/heat/README.md) fixes the sign in §5 at every loop order. At four loops the multiplier is $+1/(2^{20}\pi^{18})$ on both of the tested subdivisions and on all other tight graphs. [Replay](../../foundations/bv/heat/heat.log). The [semisimple theorem](../../foundations/bv/heat/semisimple.md) now allows all translation-invariant local first corrections at order two. [Keeping the centre](../d8/roots/README.md) gives a different classification.

[Order three](../d8/higher/README.md) is solvable. The [finite-colour calculation](../d8/higher/three.md) gives $\dim B^7=1$, $H^7=0$, $H^9=\mathbb C$, $H^{10}=0$ in the full invariant quotient at the weights of §5. The four-term representative exhausts the freedom in $i_3$ modulo exact terms.
