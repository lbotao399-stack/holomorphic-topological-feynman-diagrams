# Absolute normalization: polygon anomaly at $(H,0)$, $H=1..5$; one-loop Konishi anomaly

REPO + `subject/physics/` · 2026-12-14 · environment as [BENCHMARKS.md](BENCHMARKS.md) · REPO root:

`python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/physics/norm_anomaly.py` → [norm_anomaly.log](norm_anomaly.log) (37 checks, wall 0.7 s, peak 100 MB)

`python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/physics/norm_konishi.py` → [norm_konishi.log](norm_konishi.log) (15 checks, wall 0.8 s, peak 69 MB)

Both scripts write only stdout; no REPO file, no bytecode.

## 1. Polygon anomaly

### 1.1 Convention U

$$z^a=x^a+iy^a,\qquad d^{2H}x=dx^1dy^1\cdots dx^Hdy^H,\qquad d^Hz\wedge d^H\bar z=\sigma_H\,d^{2H}x,\qquad \sigma_H=(-1)^{H(H-1)/2}(-2i)^H$$

$$S=\int d^Hz\wedge\langle\beta,(\bar\partial+\rho(A))\gamma\rangle,\qquad e^{S}$$

$$K_t=\sigma_H^{-1}(4\pi t)^{-H}e^{-|z|^2/4t}\,d^H\bar z,\qquad \int d^Hz\wedge K_t=1,\qquad Q^*=4\textstyle\sum_a\partial_a\iota_{\bar a},\qquad [\bar\partial,Q^*]=4\sum_a\partial_a\bar\partial_a$$

$$P_\varepsilon^L=-\int_\varepsilon^L dt\,Q^*K_t=\sigma_H^{-1}\int_\varepsilon^L\frac{dt}{t}(4\pi t)^{-H}e^{-|z|^2/4t}\sum_a\bar z^a\iota_{\bar a}d^H\bar z,\qquad \bar\partial P_\varepsilon^L=K_\varepsilon-K_L$$

$$P_{0,\infty}=\frac{(-1)^{H(H+1)/2}(H-1)!}{(2\pi i)^H}\,\frac{\sum_a(-1)^{a-1}\bar z^a\,d\bar z^{[a]}}{|z|^{2H}},\qquad H=1:\ P=-\frac1{2\pi i z}\qquad\text{[log A]}$$

Ordered heat wheel of `htk.graph.polygon(H+1)` (root $H$, edges $(k,k+1)$):

$$F_H=\lim_{\varepsilon\to0}\int\Big(\bigwedge_{v<H}d^Hz_v\Big)e^{\sum_v\lambda_v\cdot z_v}\;\bar\partial\bigwedge_eP_e,\qquad \bar\partial\bigwedge_eP_e=\sum_{j=0}^{H}(-1)^{(H-1)j}\,P_0\cdots K_{\varepsilon,j}\cdots P_H .$$

### 1.2 Twisted constant

$$\Lambda=B^{\mathsf T}\mathrm{diag}(4t)^{-1}B,\qquad \det\Lambda=4^{-H}U/\textstyle\prod_et_e,\qquad \langle\bar z_e\rangle=4t_ey_e,\qquad \langle\bar z\bar z\rangle_c=0\qquad\text{[log B]}$$

($y_e$: Kirchhoff currents of CONVENTIONS.md §1.)

$$(-1)^{(H-1)j}\Big[\bigwedge_{e}\text{edge forms}\Big]_{d\bar z_0^1\cdots d\bar z_{H-1}^H}=r_H\,\frac{t_j\,\Delta}{U}\quad(\text{every facet }j),\qquad \Delta=\det(\lambda_0,\ldots,\lambda_{H-1}),\qquad r_{1..5}=(-1,-1,-1,+1,-1)$$

$$\sigma_H^{-(H+1)}(4\pi)^{-H(H+1)}\cdot4^H\cdot\Big(\frac{\pi^H}{\det\Lambda}\Big)^H\cdot(-1)^{H^2(H-1)/2}\sigma_H^H\prod_et_e^{-H}=\frac{(-1)^{H^2(H-1)/2}}{\sigma_H\pi^H}\,U^{-H}\qquad\text{[log C]}$$

$$\int_{[\varepsilon,\infty)^H}\frac{\varepsilon\,dt}{(\varepsilon+\sum t)^{H+1}}=\frac1{(H+1)!}\qquad\text{[log D]}$$

$$F_H=\frac{(-1)^{H^2(H-1)/2}\,r_H}{\sigma_H\pi^H}\,\frac{\Delta}{H!},\qquad K_H=\texttt{htk.kernel\_exact}(\mathrm{polygon}(H+1))=c_H\Delta,\quad c_H=\frac{(-1)^H}{H!}$$

$$\boxed{N_F:=F_H/K_H=(-2\pi i)^{-H},\qquad N_Fc_HH!=(2\pi i)^{-H},\qquad H=1,\ldots,5}\qquad\text{[log E]}$$

| $H$ | $\sigma_H$ | $r_H$ | $F_H/\Delta$ | $N_F$ |
|---|---|---|---|---|
| 1 | $-2i$ | $-1$ | $-i/(2\pi)$ | $i/(2\pi)$ |
| 2 | $4$ | $-1$ | $-1/(8\pi^2)$ | $-1/(4\pi^2)$ |
| 3 | $-8i$ | $-1$ | $i/(48\pi^3)$ | $-i/(8\pi^3)$ |
| 4 | $16$ | $+1$ | $1/(384\pi^4)$ | $1/(16\pi^4)$ |
| 5 | $-32i$ | $-1$ | $-i/(3840\pi^5)$ | $i/(32\pi^5)$ |

### 1.3 Source constants from $N_F$

$\Omega=w_0\,d^Hz$, source orientation $=s\cdot$complex orientation, $w=w_0s$: vertex $\times w$, edge $\times w^{-1}$, $F^{\rm src}=w^{-n}F^{\rm U}$.

$$\text{S1 (LLC, }H=2):\ \Omega=2dx^{+\dot+}\wedge dx^{+\dot-},\ \ \Omega\wedge d^2x^-=8\,d^4x_{c}=-8\,d^4x_E\ \text{(b-00919)}\ \Rightarrow w=-2$$
$$F^{\rm S1}_\triangle=-\tfrac12\Big(-\tfrac1{4\pi^2}\Big)K=\frac{K}{8\pi^2}=(-8\pi^2)^{-1}I^{\rm S1}\ \ (\text{eq-1-7},\ I^{\rm S1}=-K)=-c_{2,0}K,\quad c_{2,0}=-\frac1{8\pi^2}$$

$$\text{S2 (}H=3):\ \Omega=i\,d^3x,\ \ \Omega\wedge d^3\bar x=8\,d^6x_E=i\sigma_3\,d^6x_c\ \Rightarrow d^6x_E=d^6x_c,\ w=i$$
$$F^{\rm S2}_\square=-i\Big(-\frac{i}{8\pi^3}\Big)K=-\frac{K}{8\pi^3}=+\frac{I^{\rm S2}}{8\pi^3}\ (\text{volumes in front, CONVENTIONS.md §3});\quad (-1)^n\text{ (interleaved)}:\ +\frac{K}{8\pi^3}=\Big(\frac{-1}{8\pi^3}\Big)I^{\rm S2}=-c_{3,0}K$$

$$\text{type-i (}H=5):\ N^{(5)}=-\frac1{(2\pi i)^5}=N_F\qquad\text{[log E']}$$

### 1.4 Twisted anomaly in convention U

$$\omega_1=(-1)^HN^{(H)}\Delta\,\mathcal S_H\ \ (\text{one-loop/REPORT.md §2})\ \Rightarrow\ \omega_1=\frac{\Delta\,\mathcal S_H}{(2\pi i)^H},\qquad H=1..5$$

$$\omega_1=\eta_H\,(H+1)!\,P^{\rm tw}_{H+1}\Delta,\ \ \eta_H=(-1)^{H+1}\ (\text{sign/SIGN.md, [chk D3]}):\qquad P^{\rm tw}_{H+1}(X)=\frac{(-1)^{H+1}\mathcal S_H(X)}{(H+1)!\,(2\pi i)^H}$$

$$\Big[\int P(\mathcal A,\partial\mathcal A,\ldots,\partial\mathcal A)\Big]_{\rm gh\,1}=(H+1)\int P(c,\partial A,\ldots,\partial A):\qquad \kappa^{\rm tw}_H:=[\textstyle\int\mathrm{Str}\,c(\partial A)^H]=\dfrac{(-1)^{H+1}\mathcal S_H}{H!\,(2\pi i)^H}$$

### 1.5 Physical constant

$$I_{2H+2}=\sum_{\rm fermions}\chi\,[\hat A\,\mathrm{ch}E]_{2H+2}\ (\tfrac12\text{ real}),\qquad \mathrm{ch}=\mathrm{tr}\,e^{iF/2\pi},\ F=dA+A^2,\ A^\dagger=-A$$
$$P_I(X):=I_{2H+2}|_{F\to X}=\frac{(i/2\pi)^{H+1}}{(H+1)!}\,I_{\rm phys}(X),\qquad I_{\rm phys}=-\mathcal S_H\ (\text{supertrace.log})$$

$$I_{2H+2}=dI^{(0)},\quad \delta_vI^{(0)}=dI^{(1)},\quad \delta_v\log Z=-2\pi i\int I^{(1)},\quad I^{(1)}=P_I(v,dA,\ldots,dA)+O(A^{H+1})$$

$$\delta_v\log Z\big|_{\rm cov}=\int v\,[\mathrm{ch}F]_{2H}=\frac{(i/2\pi)^H}{H!}\int\mathrm{tr}\,vF^H=-(H+1)\,2\pi i\,P_I(v,F,\ldots,F)$$

$$|\text{consistent}|=\frac1{(H+1)!(2\pi)^H}\ \Big(\frac1{4\pi},\frac1{24\pi^2}\Big),\qquad |\text{covariant}|=\frac1{H!(2\pi)^H}\ \Big(\frac1{2\pi},\frac1{8\pi^2}\Big)\qquad\text{[log F]}$$

$H=1$:
$$\log\det(\bar\partial+a)\supset-\tfrac12\mathrm{Tr}(\bar\partial^{-1}a)^2,\quad \bar\partial^{-1}(z)=\frac1{\pi z},\quad \delta a=\bar\partial c\ \Rightarrow\ \delta_c\log\det(\bar\partial+a)=\frac1\pi\int c\,\partial_za\,d^2x=\frac{i}{2\pi}\int c\,\partial A$$

### 1.6 Comparison

$$|P^{\rm tw}_{H+1}|=|2\pi i\,P_I|=\frac{|\mathcal S_H|}{(H+1)!(2\pi)^H},\qquad |\kappa^{\rm tw}_H|=|\text{covariant}|=\frac{|\mathcal S_H|}{H!(2\pi)^H},\qquad H=1..5\qquad\text{[log F]}$$

$$P^{\rm tw}_{H+1}=-2\pi i\,P_I,\qquad \frac{\kappa^{\rm tw}_H}{\kappa^{\rm phys}_H}=+1,\ H=1..5\quad(\text{matter fermion }S^-_c\otimes E_\phi\text{ derived from }\varepsilon\in S^+_c;\ \kappa^{\rm tw}_H=\delta_c\log Z\text{ direct; sign/SIGN.md, 55/55, replayed})$$

Correction 2026-12-14: the earlier $P^{\rm tw}_{H+1}=(-1)^H2\pi i\,P_I$, $\kappa^{\rm tw}/\kappa^{\rm phys}=(-1)^{H+1}$ used $(\partial A)^H\leftrightarrow\Delta$ without $\eta_H$; $\omega_1$, $N_F$, $\mathcal S_H$ unchanged.

$$H=1,\ V\text{ even}:\quad \kappa^{\rm tw}_1=\frac{\mathrm{Tr}_V}{2\pi i}=-\frac{i}{2\pi}\mathrm{Tr}_V=\delta_c\log\det(\bar\partial+a)^{-1}\big/\textstyle\int\mathrm{Tr}\,c\,\partial A$$

Status:
- magnitude: matches for every $H$; independent of all conventions below.
- phase $i^H\mathbb R$: matches; fixed by convention U (both sides the functional $\int\mathrm{Str}\,c(\partial A)^H$ in the complex orientation).
- overall sign: fixed for $H=1..5$ (sign/SIGN.md): $\kappa^{\rm tw}_H=\kappa^{\rm phys}_H=(-1)^{H+1}\mathcal S_H/(H!(2\pi i)^H)$; remaining convention: $O_1=+\delta_c\log Z$ (global, $H$-independent: flipping gives $P^{\rm tw}=+2\pi i\,P_I$); Konishi operator level: $a_1=s\,g^2/(64\pi^2)$, $s=s_O\sigma_K$ open.
- $2\pi i$ in $P^{\rm tw}\leftrightarrow2\pi i\,I_{2H+2}$: textbook descent normalization (input); $\kappa^{\rm tw}\leftrightarrow$ covariant uses none.
- $N_F$ inputs: convention U; vertex volumes in front; Leibniz facet sign. With these, $c_{2,0}$ (S1), $c_{3,0}$ (S2, with the $(-1)^n$ of CONVENTIONS.md §3), $N^{(5)}$ (type-i) follow from $N_F$ and each source's stated $\Omega$ and orientation.

## 2. Konishi anomaly, 4d $\mathcal N=4$

### 2.1 Physical (Wess–Bagger, $\eta=\mathrm{diag}(-1,1,1,1)$, $\varepsilon^{12}=1$, canonical $W^a$)

$$D_m=\partial_m-igA^a_mt_a,\quad \mathrm{tr}_R\,t_at_b=T(R)\delta_{ab}:\qquad |\partial_mj^m|=\frac{g^2T(R)}{32\pi^2}\,|\varepsilon^{mnkl}F^a_{mn}F^a_{kl}|\ \text{(one Weyl)},\qquad \int\partial\!\cdot\!j=2T(R)\nu$$

$$(\theta\sigma^m\bar\theta)(\theta\sigma^n\bar\theta)=-\tfrac12\eta^{mn}\theta\theta\bar\theta\bar\theta,\quad (\theta\psi)(\bar\theta\bar\psi)=-\tfrac12(\theta\sigma^m\bar\theta)(\psi\sigma_m\bar\psi),\quad \bar D^2\bar\theta\bar\theta=-4,\quad W^\alpha W_\alpha|_{\theta\theta}=-\tfrac12F_{mn}F^{mn}-\tfrac i4\varepsilon^{mnkl}F_{mn}F_{kl}\ \ (\sigma^m=(-1,\sigma^i),\ \varepsilon^{0123}=1)\quad\text{[log (a)]}$$

$$K=\Phi^\dagger e^V\Phi\supset\theta\sigma^m\bar\theta\,v_m,\quad v_m\supset\bar\psi\bar\sigma_m\psi=j_m,\quad \bar D^2K|_{\theta\theta}\supset-2i\,\partial^mv_m$$

$$\bar D^2(\Phi^\dagger e^V\Phi)=4\Phi\frac{\partial W}{\partial\Phi}+\kappa_K\,W^{a\alpha}W^a_\alpha,\qquad 2|\partial\!\cdot\!j|=\tfrac14|\kappa_K||\varepsilon FF|\ \Rightarrow\ \boxed{|\kappa_K|=\frac{g^2T(R)}{4\pi^2}}\quad\text{[log (b)]}$$

Adjoint $SU(N)$: $g^2N/(4\pi^2)$ per chiral multiplet; $K=\sum_{I=1}^3\mathrm{tr}\,\bar\Phi_I\Phi_I$: $3g^2N/(4\pi^2)$.

### 2.2 Twisted (LLC eq-2-8 → eq-2-26, $c_{2,0}$ of §1.3)

$$\tfrac12\cdot i^2\cdot c_{2,0}\cdot\tfrac14=\frac1{64\pi^2}=\frac{(-1)^ni^{n+1}}{2(32\pi^2)^n}\Big|_{n=1},\qquad \times\tfrac12\ (\text{fan}(1))\times(-1)\ (C_{ADR}=-C_{ARD})=-\frac1{128\pi^2}\ (\text{eq-Qnzero})$$

$$\times2\ (\text{assignments})\times(ig)^2\ (C|_{\theta=0}=igc):\qquad \boxed{Q_1\big(\delta^{AA'}\gamma^1_{A'}\beta_1{}^B\big)=\frac{g^2}{64\pi^2}C_{ARD}C_{BRE}(\partial_{+\dot a}c^D)(\partial_+{}^{\dot a}c^E)}\quad\text{[log (e)]}$$

### 2.3 Route A: components

$$D^2=2D_-D_+\ (\varepsilon^{+-}=1)\leftrightarrow2Q_-Q_+,\qquad |Q_a\phi|=\sqrt2|\psi_a|\ (\text{Table b-00904})=|D_\alpha\Phi|_{\theta=0}|,\qquad |\bar W\bar W|_{\theta=0}|=|\bar\lambda\bar\lambda|$$

$$|Q_-(\bar\phi\,\psi_+)|_{\rm anom}=\frac{|\kappa_K|}{2\sqrt2}\ \Rightarrow\ \frac{\sqrt2\,g^2}{16\pi^2}\,C_{ARD}C_{BRE}\bar\lambda^D\bar\lambda^E\quad\Big(\textstyle\sum_AC_{ARD}C_{ARE}=T(\mathrm{adj})\delta_{DE}\Big)$$

$$\text{LLC footnote: }\frac{g^2}{64\pi^2}\cdot\frac{2\cdot2}{-i/\sqrt2}=\frac{i\sqrt2\,g^2}{16\pi^2}\quad(\beta\leftrightarrow-\tfrac{i}{\sqrt2}\psi_+,\ \partial_{+\dot a}c\leftrightarrow2\bar\lambda_{\dot a})\qquad\text{[log (c)]}$$

### 2.4 Route B: twisted cocycle

$$[\textstyle\int\mathcal A_K\,\mathrm{tr}_V(\rho(\partial c)\rho(\partial c))]=3p_{\rm mixed},\qquad |3p_{\rm mixed}|=\big|\tfrac12(i/2\pi)^2\big|=\frac1{8\pi^2}\quad(=|\kappa^{\rm tw}_2|\text{ per unit trace, §1.6})$$

$$\rho(c)=-g\,c^DC_{D\cdot\cdot}:\quad \mathrm{Sym}_{DE}(\rho_D\rho_E)_{BA}=-g^2\,\mathrm{Sym}_{DE}C_{ARD}C_{BRE}\quad(\mathfrak{su}_2,\mathfrak{su}_3,\text{ all }A,B,D,E)$$

$$\partial c^D\wedge\partial c^E=-\tfrac18\,\Omega\,(\partial_{+\dot a}c^D)(\partial_+{}^{\dot a}c^E)\quad(\Omega=2dx^{+\dot+}dx^{+\dot-},\ \partial/\partial x^{+\dot a}=-\tfrac12\partial_{+\dot a})$$

$$|a_1|=\frac1{8\pi^2}\cdot g^2\cdot\frac18=\frac{g^2}{64\pi^2}=|a_1^{\rm LLC}|\qquad\text{[log (d)]}$$

### 2.5 Status

- twisted: $a_1=g^2/(64\pi^2)$ (LLC conventions; $c_{2,0}$ rederived in §1.3). physical: $|\kappa_K|=g^2T(R)/(4\pi^2)$ (WB, canonical $W^a$).
- magnitude: matches by both routes.
- independent: ABJ magnitude; WB identities; $c_{2,0}$ from convention U.
- inputs from LLC, not independently fixed: $\Omega=2dx^{+\dot+}dx^{+\dot-}$ and orientation b-00919; $\partial/\partial x^{+\dot a}=-\frac12\partial_{+\dot a}$; vertex $iC_{ABC}$, $C|_{\theta=0}=igc$; dictionary $\gamma\leftrightarrow\bar\phi$, $\beta\leftrightarrow-\frac i{\sqrt2}\psi_+$, $\partial c\leftrightarrow2\bar\lambda$; $|Q_a\phi|=\sqrt2|\psi_a|$; $g^{\rm LLC}=g$ of $D=\partial-igA$. Route B also: holomorphic-scheme mixed coefficient $=$ covariant magnitude (§1.6).
- sign and phase ($i$, $\pm$) of $a_1$ and of the footnote: convention ($\varepsilon^{0123}$, $\lambda$ vs $\bar\lambda$ chirality, $i$ in the dictionary); not compared.
- Konishi PLB 135 (1984) 439 and Konishi–Shizuya (1985) not consulted (no web); $|\kappa_K|$ derived here from ABJ (Peskin–Schroeder §19.2) and the WB identities.

## 3. Proposed rows (not inserted in BENCHMARKS.md)

| ROW | theory; twist; $(H,T)$ | quantity | REPO | independent value [source] | ind. | replay script(s) | s | result |
|---|---|---|---|---|---|---|---|---|
| anom_norm | all `anom_*` rows; polygon $C_{H+1}$; $(H,0)$, $H=1..5$ | absolute $P_{H+1}$, $\kappa_H$ | $N^{(H)}=(-2\pi i)^{-H}$ (U); $P^{\rm tw}_{H+1}=(-1)^{H+1}\mathcal S_H/((H+1)!(2\pi i)^H)$; $\kappa^{\rm tw}_H=(-1)^{H+1}\mathcal S_H/(H!(2\pi i)^H)$ (sign/SIGN.md) | $|2\pi i\,I_{2H+2}|_{F\to X}|=|I_{\rm phys}|/((H+1)!(2\pi)^H)$; covariant $(i/2\pi)^H/H!$ [index theorem; Bardeen PR 184 (1969) 1848; Zumino–Wu–Zee NPB 239 (1984) 477; Fujikawa PRL 42 (1979) 1195]; $H=1$: $\delta_c\log\det(\bar\partial+a)=\frac1\pi\int c\,\partial_za$ | I | physics/norm_anomaly.py | 0.7 | PASS (magnitude, $i^H$ phase); sign: convention |
| anom_norm_src | S1, S2, type-i | $c_{2,0}$, $c_{3,0}$, $N^{(5)}$ | from $N_F$ with $w=-2,\,i,\,1$ | LLC eq-1-7 $(-8\pi^2)^{-n}$; S2 eq-B-norm $(-1/8\pi^3)^n$ (interleaved, CONVENTIONS.md §3); type-i hexagon $-1/(2\pi i)^5$ | S | physics/norm_anomaly.py | 0.7 | PASS |
| konishi_abs | 4d $\mathcal N=4$ $SU(2)$, $SU(N)$; $(2,0)$ | $|a_1|$ in $Q_1(\gamma^1\beta_1)$ | $g^2/(64\pi^2)$ (LLC eq-2-26 from $c_{2,0}$) | $|\kappa_K|=g^2T(R)/(4\pi^2)$ [ABJ + WB superspace] → route A $\sqrt2g^2/(16\pi^2)$ (= LLC fn.), route B $g^2/(64\pi^2)$ | I (physical value); LLC dictionary input | physics/norm_konishi.py | 0.8 | PASS (magnitude); sign/phase: convention |

Caveat 5 of BENCHMARKS.md → konishi_abs; caveat 6 ("absolute $I_{d+2}$ normalization not compared") → anom_norm.
