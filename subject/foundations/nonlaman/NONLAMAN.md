# Non-Laman Schwinger forms: deficit, position amplitudes, Schwinger dictionary

## 0. Conventions

- Type $(H,T)$, $D=H+T$. $\Gamma$ connected, $|V|$ vertices, $N=|I|$ edges, $n=N-|V|+1$. $k$ fixed (external) vertices, $V_{\rm int}=|V|-k$; root $r$ at $0$.
- $\delta(\Gamma)=D|V|-D-1-(D-1)N$; Laman count $\Leftrightarrow\delta=0$.
- Edge form $P_e$ on $\mathbb R_{>0,t_e}\times X$, total degree $D$; $\theta=dX-c\,X\,dt/t$, $c_{\rm hol}=1$, $c_{\rm real}=\tfrac12$ (closed convention); vertex measure $d^{2H}z\,d^Tu/\pi^{H+T/2}$, holomorphic $dz$ supplied by the vertex.
- $\Omega^{\rm pos}_\Gamma(t;X_F)=\int_{\rm int}\prod_eP_e\,e^{\rm src}$, sources $e^{\lambda_vz_v}$ on non-fixed vertices.
  Implementations: `nl_common.closed_form` (repo `unified/mixed.py`, per-direction rescaling) and `nl_ht.omega_pos` (independent sympy); equal monomial by monomial, `nl_ht_check.log` (a) 48/48.
- $A_\Gamma=\int_{\mathbb R^N_{>0}}\Omega^{\rm pos}_\Gamma$ (fiber integral over $t$, $dt_0\cdots dt_{N-1}$ to the left). $\Omega_\Gamma$ = bulk form ($k=1$, $X_r=0$).
- Projective integral: $\int_{\mathbb{RP}^{N-1}_{>0}}g\,\Omega_0:=\int g\,\delta(1-\sum_{i\in S}t_i)\,d^Nt$, $\Omega_0=\sum_i(-1)^it_i\,dt^{(i)}$ (Cheng–Wu: independent of $S\neq\emptyset$).
- (1,1): $x=(z,\bar z,u)$, $R^2=z\bar z+u^2$, $d=\bar\partial+d_u$ ($z$ a parameter).
  $P=\frac{\sqrt\pi}{4}\,\frac{u\,d\bar z-2\bar z\,du}{R^3}$, $\;zP=-\frac{\sqrt\pi}2\,d\!\left(\frac uR\right)$, $\;dz\wedge P|_{S^2}=-\frac{i\sqrt\pi}2\,dA$, $\;\int_{S^2}dz\wedge P=-2i\pi^{3/2}$ ($S^2$ outward).
- Weight: $x\to\rho x$, $\lambda\to\lambda/\rho$. $A^{(j)}$ := degree-$j$ part in the internal $\lambda$'s; weight$(A^{(j)})=j-N+V_{\rm int}$ (with $dx$ weight 1).

## 1. (P1), (P2)

(P1) $\deg\Omega^{\rm pos}=DN-DV_{\rm int}$ (each integrated vertex absorbs $H$ $d\bar z$ + $T$ $du$ + $H$ $dz$ from the measure $=D$ form degrees)
$\Rightarrow e:=\deg_{dX}A_\Gamma=DN-DV_{\rm int}-N=(D-1)N-D(|V|-k)=D(k-1)-1-\delta$.
$\iota_{\xi^a}\Omega^{\rm pos}=0$ (translations) $\Rightarrow e\le D(k-1)\Leftrightarrow\delta\ge-1$; $e<0\Leftrightarrow\delta>D(k-1)-1\Rightarrow A_\Gamma=0$.

(P2) $k=1$: $\deg\Omega_\Gamma=DN-D(|V|-1)=Dn=N-1-\delta$; $\iota_{E_t}\Omega_\Gamma=0\Rightarrow$ form on $\mathbb{RP}^{N-1}_{>0}$, top $\Leftrightarrow\delta=0$.

Check (`nl_degrees.py`, exact rationals, 2 points per case): simple graphs $|V|\le5$ + multigraphs, 77 graphs, $(H,T)\in\{(0,1),(1,0),(1,1),(2,0)\}$, all $k$, all fixed sets mod Aut: 3184 (P1) cases.

| check | violations |
|---|---|
| top-$dt$ component with $\deg_{dX}\ne e$ | 0 / 3184 |
| total degree $\ne DN-DV_{\rm int}$ or $\iota_{\xi}\ne0$ | 0 |
| top-$dt$ nonzero with $e\notin[0,D(k-1)]$ | 0 |
| (P2) $\deg\Omega_\Gamma\ne Dn$ or $\iota_E\ne0$ | 0 / 308 |
| (P2) $\Omega_\Gamma\ne0$ with $\delta<0$ | 0 |

Nonzero top-$dt$ counts, (1,1) (identical for (2,0)): $k=2$: $\delta=0$ ($e=1$) 19/58, $\delta=1$ ($e=0$) 12/48, $\delta\ge2$ 0/48; $k=3$: $\delta=0,1,2,3$: 17/43, 22/40, 12/31, 2/15.
(0,1), (1,0): $\delta=|V|-2$, $e=-V_{\rm int}$: nonzero iff $V_{\rm int}=0$ (all $k=|V|$ cases nonzero, all $V_{\rm int}>0$ cases zero).
Log: `nl_degrees.log`, `nl_degrees.jsonl`; 83.4 s, peak RSS 41 MB.

## 2. (0,1), $k=3$, $\delta=1$: composite Moyal coefficient

$P_e=t_e^{-1/2}e^{-u_e^2/t_e}\big(du_e-\tfrac{u_e}{2t_e}dt_e\big)$, $u_e=u_{e(0)}-u_{e(1)}$, $V_{\rm int}=0$:
$A_\Gamma=\prod_e\int_0^\infty\!\big(-\tfrac{u_e}{2}\big)t_e^{-3/2}e^{-u_e^2/t_e}dt_e=(-\sqrt\pi)^N\prod_e\tfrac12\,{\rm sgn}(u_e)=:(-\sqrt\pi)^N\hat A_\Gamma$, $e=0$, locally constant on ${\rm Conf}_3(\mathbb R)$.

$f\star g=m\circ e^{\hbar\eta/2}(f\otimes g)$, $\eta=\partial_q\otimes\partial_p-\partial_p\otimes\partial_q$; $\Gamma=(a,b,c)$ = multiplicities of $(01),(02),(12)$:
$$\sum_{a,b,c}\frac{\hbar^{N}}{a!\,b!\,c!}\,\hat A_{(a,b,c)}\,m_3\big[(\eta^{01})^a(\eta^{02})^b(\eta^{12})^c\big](f_0,f_1,f_2)=f_{s_0}\star f_{s_1}\star f_{s_2}\qquad(u_{s_0}>u_{s_1}>u_{s_2})$$
exact through $\hbar^6$, 6/6 orderings; $(f\star g)\star h=f\star(g\star h)$ separately. $\Omega^{\rm pos}=\prod_eP_e$ exactly: 65/65 graphs.
Integrated vertices: $e=-V_{\rm int}<0\Rightarrow A_\Gamma=0$ (§1).
Schwinger side ($\kappa=0$): $\Omega_\Gamma=\rho_{N-2}\equiv0$ for $N$ odd (25/25), $\ne0$ for $N$ even (31/40) $\Rightarrow$ for $N$ odd $\int_\Sigma\Omega_\Gamma=0$ for every chain, while $\hat A_\Gamma=\pm2^{-N}$.
Controls: $\eta\to-\eta$ fails 6/6; $\hat A\to2^N\hat A$ ($c=1$ normalization) fails 6/6.
Log: `nl_moyal.log`; 65 s, peak RSS 165 MB.

## 3. (1,1), $k=2$, $\delta=0$: $\lambda$-bracket $=$ Schwinger kernel

$L_\Gamma(\lambda_a,\lambda):=\int_{S^2}dz\,e^{\lambda_az}\wedge A_\Gamma$ (degree $n$ part).
$A_\Gamma=\sum f_1d\bar z+f_2du$, $(dz\wedge(f_1d\bar z+f_2du))|_{S^2}=(-2iuf_1+izf_2)\,dA$; coefficient $c(t)\bar z^au^b$ of weight $w$ ($w=1$: $d\bar z$, $\tfrac12$: $du$):
$$\int_{\mathbb R^N_{>0}}c\,e^{-S(t)R^2}d^Nt=\Gamma(p)R^{-2p}\!\int_{\mathbb{RP}^{N-1}}c\,S^{-p}\,\Omega_0,\quad p=w+a+\tfrac b2;\qquad \int_{S^2}x_1^{p}x_2^{q}u^{b}dA=\frac{2\Gamma(\frac{p+1}2)\Gamma(\frac{q+1}2)\Gamma(\frac{b+1}2)}{\Gamma(\frac{p+q+b+3}2)}.$$
Result (`nl_dict0.py`, exact at 3 rational points of the simplex per graph, every $\lambda$ monomial): projective densities
$$L\text{-density}(s)=-2i\pi^{3/2}D_\Gamma(s),\qquad D_\Gamma(s)=2^{-n}D^{\rm htk}_\Gamma(s)\quad(\varsigma^{\rm ext}=1)$$
$$\Rightarrow\quad L_\Gamma=-2i\pi^{3/2}K^{\rm pos}_\Gamma=-2i\pi^{3/2}\,2^{-n}K^{\rm htk}_\Gamma,\qquad \frac{L_\Gamma}{L_{\rm edge}}=2^{-n}K^{\rm htk}_\Gamma .$$

| $\Gamma$ ($a=0$, $r$ last) | $n$ | $K^{\rm htk}_\Gamma$ | $L_\Gamma$ |
|---|---|---|---|
| edge | 0 | 1 | $-2i\pi^{3/2}$ |
| triangle | 1 | 0 | 0 |
| diamond_22 | 2 | $\frac\pi3\lambda_a(\lambda_a+\lambda_1+\lambda_2)$ | $-\frac{i\pi^{5/2}}6\lambda_a(\lambda_a+\lambda_1+\lambda_2)$ |
| diamond_33 | 2 | $\frac\pi3\lambda_1\lambda_2$ | $-\frac{i\pi^{5/2}}6\lambda_1\lambda_2$ |
| diamond_32 | 2 | $\frac\pi3\lambda_1(\lambda_a+\lambda_1+\lambda_2)$ | $-\frac{i\pi^{5/2}}6\lambda_1(\lambda_a+\lambda_1+\lambda_2)$ |

Dictionary ($\delta=0$, $k=2$): fundamental class $[S^2]$ with weight $dz\,e^{\lambda_az}$ $\leftrightarrow$ $[\mathbb{RP}^{N-1}_{>0}]$; constant $\int_{S^2}dz\wedge P=-2i\pi^{3/2}$; $2^{-n}$ = $c_{\rm real}=\frac12$ vs htk $c=1$ (one real $dt$ per loop).
$dz\,e^{\lambda z}$ is the Oh–Yagi / CDG $\lambda$-bracket weight; their overall propagator constants not compared.
Controls: $c_{\rm real}=1$ fails 3/3 per graph; $S^2$ orientation reversed fails 3/3 per graph.
Log: `nl_dict0.log`; 3.1 s, peak RSS 104 MB.

## 4. (1,1), $k=2$, $\delta=1$: position amplitudes

Graphs ($a=0$ at $x$, $r$ = last vertex at $0$, internal $v$ with $e^{\lambda_vz_v}$; $\delta=2|V|-3-N$):
path $(01)(12)$; C4_opp $(01)(13)(02)(23)$; paw_t1p $(01)(02)(12)(23)$; C4_adj $(03)(31)(12)(20)$; paw_cp $(03)(01)(02)(12)$; paw_t1t2 $(03)(02)(32)(21)$; path2 $(01)(12)(23)$ ($\delta=2$).

Method (`nl_delta1.py`): top-$dt$ 0-form coefficient of $\Omega^{\rm pos}$, $e^{z h(t;\lambda)}$ expanded to degree $j$, $\rho$-integration as in §3 ($w=0$), projective integral exact on a Cheng–Wu section (path: $\delta(1-t_0-t_1)$; paw: $\delta(1-t_0-t_1-t_2)$, $t_3=s(1-s)y$; C4_opp: $\delta(1-t_0-t_1)$), cross-check exp-sinh quadrature on $t_{N-1}=1$ (rel. err. $\le2\cdot10^{-4}$, truncation-limited).

4.1 Values.
$$A_{\rm path}=-\frac{\sqrt\pi}2\,\frac uR\,\frac{e^{\lambda_1z}-1}{z}\qquad(j=0..4\ \text{exact})$$
$$A_{\rm C4\_opp}=-A_{\rm path}(\lambda_1)\,A_{\rm path}(\lambda_2)\qquad(j=0..3)$$
$$A^{(1)}_{\rm paw}=\frac{\pi}{8}\frac{\lambda_1\bar z}{R^2},\quad A^{(2)}_{\rm paw}=\frac{\lambda_1^2\big(\frac{5\pi}{48}z\bar z+\frac{\pi}{24}u^2\big)+\frac{\pi}{12}\lambda_1\lambda_2\,(z\bar z+u^2)}{R^2},$$
$$A^{(3)}_{\rm paw}=\frac{z}{R^2}\Big[\lambda_1^3\big(\tfrac{11\pi}{240}z\bar z+\tfrac{\pi}{40}u^2\big)+\tfrac{3\pi}{40}\lambda_1^2\lambda_2(z\bar z+u^2)+\tfrac{\pi}{30}\lambda_1\lambda_2^2(z\bar z+u^2)\Big]$$
$A_{\rm C4\_adj}=A_{\rm paw\_cp}=A_{\rm paw\_t1t2}=A_{\rm path2}=0$ (top-$dt$ coefficient $\equiv0$ exactly).
$A_{\rm path}^{(0)}=A^{(0,1)}_{\rm C4}=A^{(0)}_{\rm paw}=0$.

Weight 0 ($j=V_{\rm int}=n+1$), functions on $S^2$:
$$A_{\rm path}=-\tfrac{\sqrt\pi}2\lambda_1u,\qquad A_{\rm C4\_opp}=-\tfrac\pi4\lambda_1\lambda_2u^2,\qquad A_{\rm paw}=\tfrac{\pi}{48}\lambda_1^2(5-3u^2)+\tfrac{\pi}{12}\lambda_1\lambda_2 .$$

4.2 $dA_\Gamma$: homotopy relation (exact; sign vector solved over $\{\pm1\}^{\#\rm faces}$, unique solution).
Faces $A\subset V$ with $\Gamma_A$ Laman, $\{a,r\}\not\subset A$; $\delta(\Gamma/A)=\delta(\Gamma)-\delta(A)-1=0$; quotient amplitudes $A_{\rm edge}=P$, $A_{\rm tri}(\lambda)=-P\,A_{\rm path}(\lambda)$ (computed, $j\le3$).
$$dA_{\rm path}=e^{\lambda_1z}A_{\rm edge}-A_{\rm edge}=(e^{\lambda_1z}-1)P\qquad(\text{all orders, closed form})$$
$$dA_{\rm C4\_opp}=e^{\lambda_1z}A_{\rm tri}(\lambda_2)-A_{\rm tri}(\lambda_2)+e^{\lambda_2z}A_{\rm tri}(\lambda_1)-A_{\rm tri}(\lambda_1)\qquad(j\le3)$$
$$dA_{\rm paw}=+A_{\rm tri}(\lambda_1)=-P\,A_{\rm path}(\lambda_1)\qquad(j\le3;\ \text{face }\{2,r\})$$
paw: faces $\{a,1\},\{a,2\},\{1,2\}$ give a double edge ($P\wedge P=0$), face $\{a,1,2\}$ carries $K_{\rm triangle}=0$.
$\lambda_1\lambda_2$-part of $A_{\rm paw}$ closed: $\frac\pi{12}\lambda_1\lambda_2$ constant on $S^2$; $\lambda_1^2$-part not closed: $d\big[\tfrac{\pi}{48}(5-3u^2)\big]$ on the cone $=$ face term.
Control: $dA_{\rm paw}=0$ false.

4.3 Pairings.

(i) $S^2$ average ($A_{\Gamma+e_{ar}}=\pm P\,A_\Gamma$, $dz\wedge P|_{S^2}=-\frac{i\sqrt\pi}2dA$, §3):
$$\Big\langle e^{\lambda_az}A_\Gamma\Big\rangle_{S^2}:=\frac1{4\pi}\int_{S^2}e^{\lambda_az}A_\Gamma\,dA=K^{\rm pos}_{\Gamma+e_{ar}}=2^{-(n+1)}K^{\rm htk}_{\Gamma+e_{ar}}\quad(e_{ar}\text{ appended last})$$

| $\Gamma$ | $\Gamma+e_{ar}$ | $\langle e^{\lambda_az}A_\Gamma\rangle$ | $K^{\rm pos}_{\Gamma+e}$ |
|---|---|---|---|
| path | triangle | 0 | 0 |
| C4_opp | diamond_33 | $-\frac\pi{12}\lambda_1\lambda_2$ | $-\frac\pi{12}\lambda_1\lambda_2$ |
| paw_t1p | diamond_32 | $\frac\pi{12}\lambda_1(\lambda_1+\lambda_2+\lambda_a)$ | $\frac\pi{12}\lambda_1(\lambda_1+\lambda_2+\lambda_a)$ |

(ii) Poles $N,S=(0,0,\pm1)$ (on the $u$-line, faces $\propto P|_{z=0}=0$: $A_\Gamma|_{z=0}$ locally constant on $\mathbb R\setminus0$):

| $\Gamma$ | $A(N)$ | $A(S)$ | $A(N)-A(S)$ | $K_u:=\int_{\mathbb{RP}^{N-1}}\Omega^{\rm uline}_\Gamma|_{z=0}$ |
|---|---|---|---|---|
| path | $-\frac{\sqrt\pi}2\lambda_1$ | $\frac{\sqrt\pi}2\lambda_1$ | $-\sqrt\pi\lambda_1$ | $-\lambda_1$ |
| C4_opp | $-\frac\pi4\lambda_1\lambda_2$ | $-\frac\pi4\lambda_1\lambda_2$ | 0 | 0 |
| paw_t1p | $\frac\pi{24}\lambda_1(\lambda_1+2\lambda_2)$ | same | 0 | 0 |

$$A(N)-A(S)=\sqrt\pi\,K_u .$$
Proof. On $\{z=\bar z=0\}$: $E'=\sum_e2t_e\partial_{t_e}+u\partial_u$ real and tangent, $\iota_{E'}\Omega^{\rm pos}=0$, $d\Omega^{\rm pos}=0\Rightarrow L_{E'}\Omega^{\rm pos}=0$ $\Rightarrow$ $\Omega^{\rm pos}$ basic on $(\mathbb R^N_{>0}\times\mathbb R_{\gtrless0})/\mathbb R_+$; sections $\{u=\pm1\}$ and $\{\sum t=1\}\times\mathbb R_{\gtrless0}$ $\Rightarrow$ $\pm A(N\!/\!S)=\int_{\Delta\times\mathbb R_{\gtrless0}}[\Omega^{\rm pos}]_{(N-1,du)}$; sum $=\int_{\Delta\times\mathbb R}=\sqrt\pi\,K_u$ ($du/\sqrt\pi$ normalization). $\square$
$\tfrac12(A(N)+A(S))=c\,\langle A\rangle$: $c=0/0$ (path), $3$ (C4), $\tfrac12$ ($\lambda_1^2$, paw), $1$ ($\lambda_1\lambda_2$, paw): no universal $c$ (the (0,1) pattern $I^\star_N=\frac12I_N+I_{N+1}$ does not transfer).

(iii) Latitude circles, weight 0 ($\lambda$-degree $n$): $E(u_0):=\oint_{u=u_0,\,|z|^2=1-u_0^2}dz\,e^{\lambda_az}A_\Gamma$:
$$E_{\rm path}=0,\qquad E_{\rm C4\_opp}=0,\qquad E_{\rm paw}(u_0)=\frac{i\pi^2}4\lambda_1(1-u_0^2)$$
$u_0$-dependent ($dA\ne0$): $E(u_0)-E(\pm1)=$ Stokes over the cap of $dz\,e^{\lambda_az}\wedge dA$ = face terms.
$z$-plane defect: $K_z:=\int_{\mathbb{RP}^{N-1}}\Omega^{\rm zplane}_\Gamma|_{u=0}$ ($a$ on $\{u=0\}$, $\int dz\,e^{\lambda_az}$): path 0, C4_opp 0, paw $-\frac\pi8\lambda_1$
$$E_{\rm paw}(0)=-2\pi i\,K_z\quad(\text{one nonzero instance; no proof}).$$

Log: `nl_delta1.log`; 470 s, peak RSS 120 MB.

## 5. Schwinger dictionary for $\delta=1$

5.1 Bulk $\Omega_\Gamma$ ($k=1$, $a$ integrated with $e^{\lambda_az}$, degree $N-2$ on $\mathbb{RP}^{N-1}_{>0}$, $\lambda$-degree $n$), exact, two implementations (`nl_ht_check.log` (a)):
$$\Omega_{\rm path}=-1,\qquad \Omega_{\rm C4\_opp}=\Omega_{\rm C4\_adj}=\Omega_{\rm paw\_t1p}=\Omega_{\rm paw\_cp}=\Omega_{\rm paw\_t1t2}\equiv0 .$$
Census (1,1), $\delta=1$, $|V|\le5$ (`nl_degrees.jsonl`, P2): $n=0$: 1/1 nonzero; $n=1$: 0/5; $n=2$: 4/5. $d\Omega_\Gamma=0$ (fiber integral of closed $\Omega^{\rm pos}$, `nl_ht_check.log` (b); here trivially).

5.2 Obstructions (codim-1 chain $C\subset\mathbb{RP}^{N-1}_{\ge0}$ of the bulk form vs codim-1 position data).

(O1) Vanishing. $\Omega_{\rm paw}\equiv0$, $\Omega_{\rm C4}\equiv0\Rightarrow\int_C\Omega_\Gamma=0$ for every $C$, while
$E_{\rm paw}(0)=\frac{i\pi^2}4\lambda_1$, $A^{(1)}_{\rm paw}\ne0$, $\langle A_{\rm paw}\rangle\ne0$, $A_{\rm C4}(N)=-\frac\pi4\lambda_1\lambda_2$.
Hence every candidate fails, for any choice of chain: faces $t_e=0$, $t_e=\infty$; slices $t_e=t_f$; level sets of $U_\Gamma$; fibers of the projection forgetting external-edge parameters; current-vanishing locus of $a$. Same pattern as (0,1) ($\Omega_\Gamma\equiv0$ for $N$ odd, $\hat A_\Gamma\ne0$).
(O2) $\lambda$-degree. Weight-0 point values: $\lambda$-degree $V_{\rm int}=n+1$; $\int_C\Omega_\Gamma$: $\lambda$-degree $n$ $\Rightarrow$ no chain gives a point value (path: $A(N)=-\frac{\sqrt\pi}2\lambda_1$ vs $\Omega_{\rm path}=-1$).
(O3) Topology. $d\Omega_\Gamma=0$, $H_{N-2}(\Delta^{N-1},\partial\Delta^{N-1})=0$ $\Rightarrow$ every relative cycle $C=\partial\mathcal R+C_\partial$, $\int_C\Omega_\Gamma=\int_{C_\partial}\Omega_\Gamma$: only boundary-face data ($t_e\to0,\infty$); no intrinsic codim-1 invariant of the bulk form.

5.3 What represents codim-1 position data (all top-degree Schwinger integrals of modified graphs):
$$\text{(D1)}\quad \Big\langle e^{\lambda_az}A_\Gamma\Big\rangle_{S^2}=\int_{\mathbb{RP}^{N}}\Omega_{\Gamma+e_{ar}}\qquad([S^2],\ \text{weight }dz\wedge P|_{S^2}\propto dA;\ \text{from §3 and }A_{\Gamma+e}=\pm PA_\Gamma\text{; checked 3/3})$$
$$\text{(D2)}\quad A(N)-A(S)=\sqrt\pi\int_{\mathbb{RP}^{N-1}}\Omega^{\rm uline}_\Gamma\qquad(a\text{ on the topological line through }r;\ \text{proof §4.3(ii); checked 3/3})$$
$$\text{(D3)}\quad E(0)=-2\pi i\int_{\mathbb{RP}^{N-1}}\Omega^{\rm zplane}_\Gamma\qquad(a\text{ on the holomorphic plane }u=0;\ \text{1 nonzero instance})$$
$$\text{(D4)}\quad A_\Gamma(x)=\int_{\mathbb{RP}^{N-1}}\Omega^{x}_\Gamma\qquad(\text{fixed-position form; tautological})$$
Negative result: no dictionary codim-1 position cycle $\leftrightarrow$ codim-1 chain of the bulk $\Omega_\Gamma$ (O1–O3); the $\delta=1$ data at $k=2$ are (D1)–(D3) + the homotopy relation §4.2.

## 6. Controls (task 4)

| control | where | result |
|---|---|---|
| $c_{\rm real}=1$ | $d\Omega^{\rm pos}$, $\iota_{E'}\Omega^{\rm pos}$ | $\ne0$ (`nl_ht_check.log`) |
| $c_{\rm real}=1$ | §3 densities | fail 3/3 per graph |
| $c_{\rm real}=1$ | §4.2 path, paw: $A^{(1)}=-\sqrt\pi\lambda_1u/R$, $\frac\pi2\lambda_1\bar z/R^2$ | face relation fails |
| $c=1$ normalization $\hat A\to2^N\hat A$ | §2 Moyal | fail 6/6 |
| $S^2$ orientation reversed | §3 | fail 3/3 per graph |
| face signs | §4.2 | unique sign vector; other $2^{F}-1$ fail; $dA_{\rm paw}=0$ fails |
| $\eta\to-\eta$ | §2 | fail 6/6 |
| average with opposite sign | §4.3(i) | fails (C4_opp, paw) |
| degree $e\to e+1$ | §4 | no $dt^N\wedge dX$ component (path, C4_opp, paw); §1: 0 nonzero cases off $e$ |

## 7. Open items

- (D3): proof, or more instances ($|V|=5$, $\delta=1$, $n=2$: bulk $\Omega_\Gamma\ne0$ for 4/5; amplitudes need 5-dim projective integrals, not computed).
- Sign rule for $\sigma_A$ in §4.2 (depends on edge/vertex order) not derived; signs determined per graph.
- Oh–Yagi / CDG overall constants not compared with $L_{\rm edge}=-2i\pi^{3/2}$.
- (2,0) $\delta=1$ amplitudes: only degree counts (§1).
- Whether $\int_C\Omega_\Gamma$ for $n=2$, $\delta=1$ graphs (nonzero bulk forms) matches any position pairing: not tested (O1, O2 exclude a universal dictionary already).

## 8. Replay

```
cd /Users/libotao/claude_work/holomorphic-topological-feynman-diagrams/subject/foundations/nonlaman
for s in nl_degrees nl_moyal nl_ht_check nl_dict0 nl_delta1; do
  PATH=/Users/libotao/MinerU/.venv/bin:$PATH \
  PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:/Users/libotao/claude_work/holomorphic-topological-feynman-diagrams/code \
  python3 /Users/libotao/claude_work/holomorphic-topological-feynman-diagrams/subject/atlas/guard.py --rss 1500 --wall 1200 -- python3 $s.py
done
# nl_degrees 84 s 41 MB | nl_moyal 65 s 165 MB | nl_ht_check 29 s 88 MB | nl_dict0 3 s 104 MB | nl_delta1 470 s 120 MB
# outputs: nl_degrees.log/.jsonl, nl_moyal.log, nl_ht_check.log, nl_dict0.log, nl_delta1.log
```
