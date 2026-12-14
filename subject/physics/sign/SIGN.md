# Overall sign of the twisted polygon anomaly from the twisted–physical dictionary

Script `sign_dictionary.py`, log `sign_dictionary.log` (55/55; sections A–F cited as [chk X]). Tags: [drv] derived here, [chk] checked by the script, [lit] literature.

Sources: LLC = arXiv 2611.24160, PDF build 20261206 (tex v20261120 labels in brackets). BGKWWY = arXiv 2306.01039. SW = Saberi–Williams arXiv 2106.15639. NORM = `../NORMALIZATION.md`.

## 0. Conventions

$$A^\dagger=-A,\quad F=dA+A^2,\quad \mathrm{ch}=\mathrm{tr}\,e^{iF/2\pi},\quad \delta_vA=D_Av,\quad I_{2H+2}=\sum\chi\,[\hat A\,\mathrm{ch}E]_{2H+2}$$

$$\text{orientation of }\textstyle\int:\ \text{complex orientation }dx^1dy^1\cdots dx^Hdy^H\text{ of the complex structure induced by }Q\ (\S1);\quad dz^1\cdots dz^Hd\bar z^1\cdots d\bar z^H=(-1)^{H(H-1)/2}(-2i)^Hd^{2H}x$$

$$Z_{\rm pair}=\mathrm{Ber}(\bar\partial+\rho(A))^{-1}=\det{}_{\rm Dolb}^{-\mathrm{Str}},\qquad O_1=\delta_c\log Z,\qquad \delta_c\log Z=\kappa^{\rm tw}_H\int\mathrm{Str}_V\,c(\partial A)^H\ \ (F^{0,2}=0,\ \mathrm{Str}_V\to\mathcal S_H)$$

## 1. Dictionary

### 1.1 Clifford module

$$S=\Lambda^{0,*}\otimes K^{1/2},\quad c(d\bar z^a)=\sqrt2\,d\bar z^a\wedge,\quad c(dz^a)=-2\sqrt2\,\iota_{\partial_{\bar z^a}}\ \Rightarrow\ \{c(dz^a),c(d\bar z^b)\}=-4\delta^{ab},\ c(e)^2=-|e|^2\qquad\text{[chk B1]}$$

$$\omega_{\mathbb C}=i^Hc(dx^1)c(dy^1)\cdots c(dx^H)c(dy^H)=(-1)^q\ \text{on}\ \Lambda^{0,q}\ \Rightarrow\ S^\pm=\Lambda^{0,\rm even/odd}\otimes K^{1/2}\qquad\text{[chk B1], [lit SW eq. (17), (18)]}$$

$$\textstyle D=\sum_\mu c(e_\mu)\partial_\mu=\sqrt2(\bar\partial+\bar\partial^\dagger),\quad \bar\partial^\dagger=-2\iota_a\partial_{z^a}\ \Rightarrow\ \mathrm{ind}(D^+\otimes E)=\chi(X,E)=\int\mathrm{Td}\,\mathrm{ch}E\qquad\text{[chk B1], [lit Riemann–Roch]}$$

### 1.2 Twisting spinor and matter fermion [drv]

$$\varepsilon:=\text{SUSY parameter of }Q;\quad c(dz^a)\varepsilon=0\ \forall a\ \text{defines }z^a\ (\varepsilon\in\wedge^0L^\vee\Rightarrow Q^2=0);\quad \varepsilon\in\Lambda^{0,0}\otimes K^{1/2}\subset S^+_c\qquad\text{[chk B1, B2], [lit SW §2.4.2, §3.1.1]}$$

$$\{Q,Q'\}\propto\Gamma^\mu\varepsilon\,\partial_\mu:\quad \Gamma^\mu\varepsilon\,\partial_\mu\phi=\sum_a c(dz^a)\varepsilon\,\partial_{z^a}\phi+c(d\bar z^a)\varepsilon\,\partial_{\bar z^a}\phi=\sqrt2\,\bar\partial\phi\in\Lambda^{0,1}\otimes K^{1/2}\subset S^-_c\qquad\text{[chk B1]}$$

$$\delta_\varepsilon\psi=\Gamma^\mu\varepsilon\,\partial_\mu\phi+\cdots\ \Rightarrow\ \psi\in\Gamma(S^{-}_c\otimes E_\phi),\qquad \gamma=\phi+\psi|_{\Lambda^{0,1}}+\cdots\in\Omega^{0,*}(E_\phi),\quad Q\gamma=\bar\partial\gamma$$

$$E_\phi:=\text{representation of the }Q\text{-closed scalar}.\qquad \text{Random }O(2H)\text{ frames, both orientation classes of }\varepsilon:\ \omega_c\varepsilon=\varepsilon,\ \omega_c\Gamma^\mu\varepsilon=-\Gamma^\mu\varepsilon,\ H=1..5\qquad\text{[chk B2]}$$

$$\boxed{\text{matter fermion}\in S^-_c\otimes E_\phi\quad(\chi=-1),\ \text{every }H}$$

### 1.3 Charge conjugation [drv]

$$Cc^\mu C^{-1}=-(c^\mu)^{\mathsf T},\quad \omega^{\mathsf T}C=(-1)^HC\omega\ \Rightarrow\ \bar\psi\in(S^{-\chi}\otimes E)^*=S^{(-1)^{H+1}\chi}\otimes\bar E,\qquad (\chi,E)\sim((-1)^{H+1}\chi,\bar E)$$

$$\mathrm{tr}_{\bar E}X^{H+1}=(-1)^{H+1}\mathrm{tr}_EX^{H+1}\ \Rightarrow\ \chi\,\mathrm{tr}_E X^{H+1}\ \text{invariant}\qquad\text{[chk B4]}$$

### 1.4 Per $H$

4d $\mathcal N=1$, $H=2$. Euclidean $\sigma^m=(-i\vec\sigma,1)$, $\bar\sigma^m=(i\vec\sigma,1)$, $\gamma^m=\begin{pmatrix}0&\sigma^m\\\bar\sigma^m&0\end{pmatrix}$ on $(\psi_\alpha,\bar\chi^{\dot\alpha})$:

$$\begin{array}{llll}
\text{twist} & \text{complex orientation} & \gamma^{0,1} & \text{dictionary}\\
\bar Q_{\dot\alpha}\ (\text{BGKWWY }Q\equiv Q_{\dot-}) & +x^1x^2x^3x^4 & \psi_\alpha\ (\text{partner of }\phi\in R) & (S^-_c,R)\\
Q_\alpha\ (\text{LLC }Q_-) & -x^1x^2x^3x^4 & \bar\psi^{\dot\alpha}\ (\text{partner of }\bar\phi\in\bar R) & (S^-_{c'},\bar R)\sim(S^-_c,R)\ \text{by 1.3}
\end{array}\qquad\text{[chk B3]}$$

[lit] BGKWWY: $\{Q_{\dot\alpha},\bar Q_\beta\}=P_{\dot\alpha\beta}$ (1); $Q\equiv Q_{\dot-}$ (after (2)); $\{Q,\bar Q_\alpha\}=\partial_{\bar z^\alpha}$ (3); $\bar\partial=\bar\theta^\alpha\partial_{\bar z^\alpha}$ (6); $O[\bar\theta]=e^{\bar\theta^\alpha\bar Q_\alpha}O^{(0)}$ (7); $\gamma\equiv\Phi$ (23), $\beta\equiv D_{\dot+}\bar\Phi$ (24) $\Rightarrow\gamma^{0,1}=\bar\theta^\alpha\bar Q_\alpha\phi\propto\psi_\alpha$, $R$.

[lit] LLC: "Selecting one nilpotent supercharge $Q_-$" (§1); $\gamma_i=\bar\phi_i-\sqrt2\bar\theta^{\dot a}\bar\psi_{i\dot a}+\bar\theta\bar\theta\bar F_i$, $dx^{-\dot a}=4\bar\theta^{\dot a}$ (3.11) [eq-B-7]; $\Omega\wedge dx^{-\dot+}\wedge dx^{-\dot-}=-8\,d^4x_E$ (3.12) [b-00919]; $S_{\rm tw}\ni(\bar\partial\gamma_i-igc^A(t_A)^j{}_i\gamma_j)\beta^i$ (3.13) [eq-B-8]; component dictionary (3.19). $\Rightarrow\gamma\in\Omega^{0,*}(\bar R)$, $\gamma^{0,1}\propto\bar\psi$. (3.12) $d^4x_c=-d^4x_E$ = row 2 of the table, given $\omega_E(\psi_\alpha)=-1$ as in [chk B3].

2d $(0,2)$, $H=1$: $Q=\bar Q_+$, $\bar D_+\Phi=0$, $\gamma=\phi\in R$, $\gamma^{0,1}\propto\psi_+\in S^-_c\otimes R$; Fermi $\psi_-\in S^+_c\otimes F$; gaugino $\in S^+_c\otimes\mathrm{adj}$. [drv from 1.2]

6d $(1,0)$, $H=3$: $\varepsilon\in S^+_x\otimes\mathbf 2_R\Rightarrow c=x$ [chk B2: $\chi_x(\varepsilon)=\det O=$ sign of $c$]; hyperino $\zeta\in S^-_x\otimes U$ ($R$-singlet) $\Rightarrow\zeta\in\Lambda^{0,\rm odd}\otimes K^{1/2}\otimes U$; gaugino $\in S^+_c\otimes\mathbf 2_R\otimes\mathrm{adj}$. [drv from 1.2]

$H=4,5$: vector multiplet only; gaugino $\in S^+_c$.

$$\boxed{I_{\rm phys}=\textstyle\sum\chi\,\mathrm{Tr}=-\mathcal S_H\ \text{for every row of one-loop/REPORT.md}}\quad(\text{matter }\chi=-1\leftrightarrow+\mathrm{Tr}_{E_\phi}\text{ in }\mathcal S_H;\ \text{gaugino }\chi=+1\leftrightarrow-\mathrm{Tr}_{\rm adj})$$

Costello arXiv 1111.4234: the ar5iv text ends at Def. 15.0.1; §14.2 gives only $\mathcal S_\pm$ as the $SU(2)$ factors. The chiral-multiplet twist was not reached.

## 2. Physical side

### 2.1 Fujikawa [drv]

$$Z[A]=\int D\psi D\bar\psi\,e^{-\int\bar\psi D_A\psi},\ \psi\in\Gamma(S^\chi\otimes E);\quad \psi=e^{-v}\psi',\ \bar\psi=\bar\psi'e^{v}:\quad e^{v}D_Ae^{-v}=D_{A-D_Av}$$

$$D\psi D\bar\psi=\exp\big(\mathrm{Tr}_{S^\chi}v-\mathrm{Tr}_{S^{-\chi}}v\big)_{\rm reg}D\psi'D\bar\psi'\ \Rightarrow\ \log Z[A+D_Av]-\log Z[A]=\chi\int[\mathrm{tr}_Ev\,\hat A\,\mathrm{ch}]_{2H}$$

$$\text{constant }v:\ \chi\,v\,\mathrm{ind}D^\chi\ \text{(anchors the sign, 1.1)};\qquad \text{covariant: }\ k_{\rm cov}=\chi\frac{(i/2\pi)^H}{H!}\ \text{per }\int\mathrm{tr}\,v(dA)^H$$

$H=1$ explicit: $\delta_c\log\det(\bar\partial+a)=\frac{i}{2\pi}\int c\,\partial A$ (NORM §1.5), $\bar\partial+a:\Lambda^{0,0}\to\Lambda^{0,1}$, $\chi=+1$: equal to $k_{\rm cov}$.

### 2.2 Consistent, holomorphic scheme

$$k_{\rm cov}=(H+1)\,k_{\rm sym}\qquad\text{[lit Bardeen–Zumino, leading abelian order]}$$

$$I^{(1)}=P_I(v,dA,\ldots)+\cdots,\quad P_I=\chi\frac{(i/2\pi)^{H+1}}{(H+1)!}X^{H+1}:\quad -2\pi i\,P_I\big|_{v(dA)^H}=\chi\frac{(i/2\pi)^H}{(H+1)!}=k_{\rm sym}\ \Rightarrow\ \delta_v\log Z=-2\pi i\int I^{(1)}\qquad\text{[chk D2]}$$

$$\int v(dA)^H+\delta_v\Gamma_{\rm ct}\big|_{F^{0,2}=0}=r\int v(\partial A^{0,1})^H,\ \ A^{1,0}\text{-independent}:\quad r=H+1,\ \Gamma_{\rm ct}\ \text{unique}\ (H=1,2,3)\qquad\text{[chk D1]}$$

Off $F^{0,2}=0$: solvable only at $H=1$ [chk D1]. For $H\ge2$, $\int v(\partial A^{0,1})^H$ is WZ-closed only modulo $F^{0,2}$; the $A^{0,2}$ component of the $\Omega^{0,*}$ cocycle repairs this.

$$\kappa^{\rm phys}_H:=(H+1)k_{\rm sym}=k_{\rm cov}=\chi\frac{(i/2\pi)^H}{H!}\ \xrightarrow{\ \chi=-1,\ E=E_\phi\ }\ -\frac{(i/2\pi)^H}{H!}\ \text{per unit }\mathcal S_H$$

## 3. Twisted side, direct [drv]

$$\log Z=-\mathrm{Str}\log(1+PA)=\sum_n\frac{(-1)^n}{n}\mathrm{Str}(PA)^n,\qquad \delta A=\bar\partial c:\ \ \delta_c\log Z\big|_{A^H}=(-1)^{H+1}\,\mathrm{Str}\big((PA)^HP\,\bar\partial c\big)$$

$$P(K)=\frac{-2i\,\kappa(K)\cdot\iota}{|K|^2}=-2i\,\kappa\cdot\iota\int_0^\infty e^{-t|K|^2}dt,\quad \kappa_a=K_{x_a}-iK_{y_a},\quad \partial_{z}\to\tfrac i2\kappa,\ \partial_{\bar z}\to\tfrac i2\bar\kappa;\quad A_j=\bar\kappa_j\!\cdot\!d\bar z\,e^{iK_jx}\ (F^{0,2}=0)$$

$$\langle\kappa\kappa\rangle_c=0,\quad m_j=\kappa(R_j)-\textstyle\sum_lx_l\kappa(R_l),\quad \mathcal F=\sum_{j<l}x_jx_l|R_j-R_l|^2$$

$$J=(-1)^{H+1}(-2i)^{H+1}\frac{\pi^H}{(2\pi)^{2H}}\sum_{\sigma\in S_H}\int_{\Delta^H}\frac{\mathrm{str}_\sigma(m)}{\mathcal F_\sigma},\qquad \frac{\mathrm{str}_\sigma}{\mathcal F_\sigma}\in\mathbb Q[i][x]\ \text{(local)}$$

$$\int c\,\partial A_1\cdots\partial A_H=|\det\kappa|^2\,(2\pi)^{2H}\delta,\qquad \kappa^{\rm tw}_H=\frac{J}{H!\,|\det\kappa|^2}$$

$$\boxed{\kappa^{\rm tw}_H=-\frac{(i/2\pi)^H}{H!}}\qquad\begin{array}{l}H=1,2,3:\ \text{exact, two momentum sets [chk C1]}\\ H=2:\ \text{gauge-fixing metric }w=(3,\tfrac12)\text{: same [chk C1]}\\ H=2..5:\ \text{double precision, two Grundmann–Möller degrees, two momentum sets, rel. dev.}\le1.2\cdot10^{-14}\ \text{[chk C2, C3]}\end{array}$$

## 4. Signed comparison

$$\begin{array}{c|c|c|c|c}
H & \kappa^{\rm tw}_H\ (\S3) & \kappa^{\rm phys}_H\ (\S2,\ (S^-_c,E_\phi)) & \kappa^{\rm tw}_{\rm NORM}=\frac{1}{H!(2\pi i)^H} & \kappa_{\rm NORM}/\kappa^{\rm tw}\\\hline
1 & -\frac{i}{2\pi} & -\frac{i}{2\pi} & -\frac{i}{2\pi} & +1\\
2 & \frac1{8\pi^2} & \frac1{8\pi^2} & -\frac1{8\pi^2} & -1\\
3 & \frac{i}{48\pi^3} & \frac{i}{48\pi^3} & \frac{i}{48\pi^3} & +1\\
4 & -\frac1{384\pi^4} & -\frac1{384\pi^4} & \frac1{384\pi^4} & -1\\
5 & -\frac{i}{3840\pi^5} & -\frac{i}{3840\pi^5} & -\frac{i}{3840\pi^5} & +1
\end{array}\qquad\text{[chk D3]}$$

$$\boxed{\kappa^{\rm tw}_H=\kappa^{\rm phys}_H=-\Big(\frac{i}{2\pi}\Big)^H\frac{\mathcal S_H}{H!}=\frac{(-1)^{H+1}\mathcal S_H}{H!\,(2\pi i)^H},\qquad P^{\rm tw}_{H+1}=-\Big(\frac{i}{2\pi}\Big)^H\frac{\mathcal S_H}{(H+1)!}=\frac{(-1)^{H+1}\mathcal S_H}{(H+1)!(2\pi i)^H}=-2\pi i\,P_I,\quad H=1..5}\qquad\text{[chk D3]}$$

$$O_1=(H+1)\int P^{\rm tw}(c,\partial A,\ldots)=\delta_c\log Z=\delta_v\log Z\big|_{\rm hol}=-2\pi i\int I^{(1)}\ \Rightarrow\ P^{\rm tw}=-2\pi i\,P_I\quad(\text{not }+2\pi i\,P_I)$$

Rows: 2d $(0,2)$, $(4,0)$, $(N_+,0)$; 4d $\mathcal N=1$; 6d $(1,0)$; 8d, 10d $\mathcal N=1$, all with $\delta_c\log Z=-\frac{(i/2\pi)^H}{H!}\int[\mathcal S_H]$ [chk E].

### 4.1 Location of $(-1)^{H+1}$ in NORM

$$\text{NORM l.67: }\omega_1=\frac{\Delta\,\mathcal S_H}{(2\pi i)^H}\ \text{(replayed, 37/37 [chk A])};\qquad \text{l.69, l.71, l.91: }\omega_1=(H+1)!\,P^{\rm tw}\Delta,\ (\partial A)^H\leftrightarrow\Delta\ \text{without reordering sign}$$

$$\eta_H:=\frac{\kappa^{\rm tw}_H}{\omega_1/(H!\,\Delta)}=(-1)^{H+1}\qquad\text{[chk D3]}$$

The polygon value $\omega_1$, $N_F$ and $\mathcal S_H$ are unchanged. The sign sits in the map from the pure-ghost cochain ($\theta_0\cdots\theta_H$, $\Delta$) to $\int\mathrm{Str}\,c(\partial A)^H$. $(-1)^{H+1}$ is the effect of $(c,A)\to(-c,-A)$ (equivalently $R\to\bar R$) on that map. This is not a physical disagreement. Its origin inside the transgression is not derived separately here. LLC (2.16), (6.10) are pure-ghost classes ($c\,\partial c\,\partial c$). Turning them into $\int c\,\partial A\,\partial A$ requires $\eta_2=-1$.

## 5. Konishi ($H=2$)

### 5.1 Ward-identity level [drv]

$$P^{\rm tw}_3(x_g+t\,x_K)\big|_{t}=-\Big(\frac{i}{2\pi}\Big)^2\frac{3\,x_Kx_g^2}{3!}=\frac{x_Kx_g^2}{8\pi^2}=-2\pi i\,P_I(x_g+t\,x_K)\big|_t\qquad\text{[chk F]}$$

Mixed $U(1)_K$–$G$–$G$ coefficient: signed and equal on both sides; $3p_{\rm mixed}=\kappa^{\rm tw}_2=+\frac1{8\pi^2}$ per unit trace.

### 5.2 Operator level (LLC (8.7) [eq-2-26])

$$\mathrm{Sym}_{DE}(\rho_D\rho_E)_{BA}=-g^2C_{ARD}C_{BRE},\quad \partial c^D\wedge\partial c^E=-\tfrac18\Omega(\partial_{+\dot a}c^D)(\partial_+{}^{\dot a}c^E)\quad(\text{NORM §2.4})$$

$$a_1=s\cdot\kappa^{\rm tw}_2\cdot(-g^2)\cdot(-\tfrac18)=s\,\frac{g^2}{64\pi^2},\qquad s=s_O\,\sigma_K\qquad\text{[chk F]}$$

$$s_O:\ Q_1(O)=s_O\,\partial O_1/\partial t_O\ \ (\text{coupling }\textstyle\int\Omega\,t_O\,O);\qquad \sigma_K:\ \text{sign of }\int A^{0,2}_K\,\mathrm{tr}(\rho(\partial c)\rho(\partial c))\ \text{relative to }(H+1)\int P(c,\partial A,\partial A)$$

$$\text{LLC (8.7) }a_1=+\frac{g^2}{64\pi^2}\iff s=+1\qquad(\text{with }\kappa_{\rm NORM}:\ s=-1)$$

$\sigma_K$ is fixed by the closure of the $\Omega^{0,*}$ cocycle once the sign of $QA^{0,2}=\pm\bar\partial A^{0,1}$ is fixed (§2.2: the $cAA$ component is not closed off $F^{0,2}=0$). It is not computed here. $s_O$ is LLC's BV definition of $Q_1$ on operators. It is not re-derived.

Physical comparison of the operator-level phase (LLC footnote 20: $Q_1(\bar\phi^1\psi_+)=\frac{i\sqrt2g^2}{16\pi^2}C_{ARD}C_{BRE}\bar\lambda^D_{\dot a}\bar\lambda^{E\dot a}$) additionally uses: $\gamma\leftrightarrow\bar\phi$, $\beta\leftrightarrow-\frac{i}{\sqrt2}\psi_+$, $\partial_{+\dot a}c\leftrightarrow2\bar\lambda_{\dot a}$ (footnote 20); $|Q_a\phi|=\sqrt2|\psi_a|$ (Table 3.1 [b-00904]); (3.12) [b-00919]; $\varepsilon^{0123}$ and the Wick rotation in $\bar D^2(\Phi^\dagger e^V\Phi)=4\Phi W'+\kappa_KW^\alpha W_\alpha$. LLC (8.7) agrees with Budzik–Kulp (3.66), (3.67) "up to field normalization" (LLC §8). Not fetched.

Status: magnitude and Ward-identity sign fixed. The operator-level sign and phase of $a_1$ depend on $s$ and the dictionary phases.

## 6. What remains convention

- $\chi=+1\leftrightarrow\Lambda^{0,\rm even}$ for the complex orientation: standard [lit LM; SW (17)]; fixed by Riemann–Roch (1.1).
- $\mathrm{ch}=\mathrm{tr}\,e^{iF/2\pi}$, $A^\dagger=-A$: standard.
- $O_1=\delta_c\log Z$ with $Z=\mathrm{Ber}^{-1}$: a definition. Under it $P^{\rm tw}=-2\pi i\,P_I$; under $O_1=-\delta_c\log Z$, $P^{\rm tw}=+2\pi i\,P_I$ for all $H$ (global, $H$-independent).
- $-2\pi i$ in $\delta_v\log Z=-2\pi i\int I^{(1)}$: derived (2.1–2.2), given Bardeen–Zumino $k_{\rm cov}=(H+1)k_{\rm sym}$.
- Chirality ($S^-_c$) and representation ($E_\phi$) of the matter fermion: derived (1.2); not a convention.
- Konishi operator level: $s=s_O\sigma_K$ and LLC dictionary phases (§5.2).
