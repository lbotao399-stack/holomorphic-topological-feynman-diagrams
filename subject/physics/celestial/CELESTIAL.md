# Celestial chiral algebra of SDYM (+ axion), two loops: $f^{(2)}$ from the defect fan

Replay: `celestial_twoloop.py` → `celestial_twoloop.log` (RESULT PASS, 21573 checks, 0 failures, 14 s, 190 MB, guard `--rss 1500 --wall 1200`). TeX block: `celestial_block.tex`.

## 0. Setting [lit]

$\mathbb{PT}\supset\mathbb C^3\ni(z,v^1,v^2)$, $(H,T)=(3,0)$; defect $C=\{v=0\}$; holomorphic BF $\int\mathcal B F(\mathcal A)$, vertex $\mathcal B\mathcal A\mathcal A$, propagator $\langle\mathcal A\mathcal B\rangle$; axion vertex $\sqrt\hbar\,\hat\lambda\,\eta\,\mathcal A\mathcal A$.

$$J_a[t]\leftrightarrow\tfrac1{t!}\partial_v^t\mathcal A^a|_C,\qquad \tilde J_a[t]\leftrightarrow\tfrac1{t!}\partial_v^t\mathcal B^a|_C\qquad(J[t]\ \text{dual to}\ v^t).$$

2412.17168 (50), labels of `explore/line-defects/higher_f/coefficients.py` ($r$ = $\tilde J$ mode):
$$\tilde J_a[r](z)\,J_b[t](0)\ \supset\ \frac{\hbar^m}{z}\,f^{(m)}_{(r,t)}(k_0,\dots,k_m)\,K^{d_0\cdots d_m}_{ab}\,{:}\tilde J_{d_0}[k_0]\cdots\tilde J_{d_m}[k_m]{:},\qquad \textstyle\sum_ik_i=r+t-(m,m),$$
$$K^{d_0\cdots d_m}_{ab}=-f^{d_0}{}_{ae_1}K^{e_1e_2}f^{d_1}{}_{e_2e_3}\cdots f^{d_m}{}_{e_{2m}b}\equiv-C_m .$$

## 1. Literature at $\hbar^2$ [lit]

| source | content at $\hbar^{\ge2}$ |
|---|---|
| 2412.17168 (Fernández–Paquette) | $f^{(m)}$, all $m$, from associativity: closed $m=1$ (74),(75), recursion (80); $c^{(1)},c^{(2)}$ in App. B; $d=e=0$; Koszul-duality diagrams at one loop only (App. C). HTML truncated after App. A: App. B/C not read |
| 2302.00770 (Costello) | two-loop all-plus QCD (special matter) from the bootstrap |
| 2407.13967 (Dixon–Morales) | amplitudes first appearing at two loops; one-loop OPEs suffice |
| Morales, PRD 113, 105017 (2026) | two-loop QCD from the chiral-algebra bootstrap |
| 2604.21015 (Charanya–Morales–Paquette) | $\mathcal N=4$ SDSYM: all-loop splitting functions, form factors to two loops |
| 2306.00940 (CPS, Burns space) | 2- and 3-point checks |
| hep-ph/0001001, 1310.1051, 1603.07514, 1905.03733 | two-loop all-plus amplitudes (4-pt; 5-pt planar; 5-pt; 5-pt full colour) |

## 2. Quantity [drv]

$$F_m\propto\det(P,Q)^m\ \Rightarrow\ f^{(m)}_{(r,t)}=0\ \ \text{unless}\ \min(|r|,|t|)\ge m .$$
$$|r|=1\ \text{or}\ |t|=1\ (\text{e.g. }\tilde J[1,0]J[0,1]):\ f^{(m\ge2)}=0\quad[\text{chk NC4}].$$
Leading two-loop quantity: $f^{(2)}_{(r,t)}(k_0,k_1,k_2)$; lowest entries $|r|=|t|=2$, $k=0$.

## 3. Graphs at $\hbar^m$ [drv, chk]

Legs ($n_B$ vertices $\mathcal B\mathcal A\mathcal A$, $n_\eta$ axion, $j$ matter $\tilde\psi\mathcal A\psi$; spokes on $\mathcal A$ legs):
$$2n_B+2n_\eta+j=(n_B-1)+(m+1)+1\ \Rightarrow\ n_B=m+1-2n_\eta-j\ge1 .$$
Canon eq:admissible, $D=3$: $2|I_S|\le3|V_S|-4$ $\Rightarrow$ bulk cycles of length $\ge4$; $j\in\{0\}\cup[4,\infty)$:
$$m=2,3:\ (n_\eta,j)=(0,0);\qquad m=4:\ (2,0),(0,4)\ \text{bulk-disconnected from}\ V_0;\qquad m=5:\ \text{connected}.$$
$f^{(2)},f^{(3)}$: pure SDYM, axion- and matter-independent.

Typed enumeration ($V_0\ni\mathcal B_{\rm ext}$, parent map on $\mathcal B$ legs):

| $m$ | graphs | bulk cycle (non-admissible) | double-spoke | fan |
|---|---|---|---|---|
| 1 | 4 | 2 | 1 | 1 |
| 2 | 13 | 9 | 3 | 1 |
| 3 | 40 | 31 | 8 | 1 |

Double spoke, spokes $e,e'$ from $V$ to $C$, relative cycle $r=e-e'$, transverse $X^a_e=X^a_{e'}=v^a_V$:
$$t_ey^a_e=t_{e'}y^a_{e'}=\phi^a_V\ \Rightarrow\ \psi^a_r=y^a_edt_e-y^a_{e'}dt_{e'}=\phi^a_V\,\omega,\quad \omega=d\log\frac{t_e}{t_{e'}}\ \Rightarrow\ \psi^1_r\wedge\psi^2_r=\phi^1_V\phi^2_V\,\omega\wedge\omega=0 .$$
[chk] `posspace.fiber_exact`, $(3,0)$ with defect, rational $t$: all components zero, 24/24 ($m\le3$).

## 4. Fan [drv, chk]

Graph $\Gamma_m$: spine $V_0-\dots-V_m$, spokes $s_i=(V_i,y_i)$, $y_i\in C$; $\mathcal B_{\rm ext}$ at $V_0$, $c$ at $V_m$; $N=2m+1$, $|V^z_b|=2m+1$, $|V^{v}_b|=m+1$.

Rules: $v^r=r![P^r]e^{P\cdot v}$, $v^t=t![Q^t]e^{Q\cdot v}$, $\tilde J[k_i]\to y_{s_i}^{k_i}/k_i!$, colour $C_m$.

Integral, canon thm:fixed, pointwise at rational $t$ [chk 6/6]:
$$D^{(3,0)}_{\Gamma_m}(t)=\det B_z\;D^{(2,0)}_{{\rm fan}_m}(t),\qquad U_z=1,\quad|\det B_z|=1,$$
$$D^{(2,0)}_{{\rm fan}_m}(\text{split }y_i)=D^{(2,0)}_{{\rm fan}_m}(\text{merged root})=\varsigma^{\rm ext}D_{\rm htk},\qquad\varsigma^{\rm ext}=(-1)^m .$$

Value, Axiom ax:origin form ($c^nI^{\rm S1}$, uniform per loop), $\kappa$ fixed at $m=1$:
$$F_m(r,t;k)=\kappa^m\,r!\,t!\,[P^rQ^t]\;I^{\rm S1}_{{\rm fan}_m}\Big(\lambda_0=P,\lambda_m=Q;\ \prod_{i=0}^m\frac{y_{s_i}^{k_i}}{k_i!}\Big),\qquad I^{\rm S1}=(-1)^{\frac{m(m+1)}2}\mathcal K_{\rm htk},\qquad \kappa=\frac1{16\pi^2},$$
$$\boxed{f^{(m)}_{(r,t)}(k)=-F_m(r,t;k)}\tag{V}$$

$m=1$ [chk]: $f^{(1)}_{(0,1),(1,0)}(0,0)=\tfrac12\kappa=\tfrac1{32\pi^2}$ (Fernández $\alpha$, 2412 seed).

## 5. Values [drv, chk]

$$I^{\rm S1}_{{\rm fan}_m}(P,Q;1)=\frac{\det(P,Q)^m}{(m!)^3(m+1)},\qquad \det(P,Q)^m=\sum_j\binom mj(-1)^j(P_1Q_2)^{m-j}(P_2Q_1)^j,$$
$$f^{(m)}_{(m-j,j),(j,m-j)}(0,\dots,0)=\frac{(-1)^{j+1}\,j!\,(m-j)!}{(m!)^2(m+1)\,(16\pi^2)^m}\quad[\text{chk: 2412 (80)},\ m\le6;\ \text{diagram},\ m\le3].$$
$$\boxed{f^{(2)}_{(2,0),(0,2)}=f^{(2)}_{(0,2),(2,0)}=-\frac1{6(16\pi^2)^2}=-\frac1{1536\pi^4},\qquad f^{(2)}_{(1,1),(1,1)}=\frac1{12(16\pi^2)^2}=\frac1{3072\pi^4}}$$

First output level, $(16\pi^2)^{-2}$, $f^{(2)}_{(r,t)}$, one output $(1,0)$ at spoke $i$:

| $(r,t)$ | $i=0$ | $i=1$ | $i=2$ |
|---|---|---|---|
| $(0,2),(3,0)$ | $-1/12$ | $-1/6$ | $-1/4$ |
| $(1,1),(2,1)$ | $1/36$ | $1/18$ | $1/12$ |
| $(1,2),(2,0)$ | $-1/12$ | $-1/18$ | $-1/36$ |
| $(2,0),(1,2)$ | $-1/36$ | $-1/18$ | $-1/12$ |
| $(2,1),(1,1)$ | $1/12$ | $1/18$ | $1/36$ |
| $(3,0),(0,2)$ | $-1/4$ | $-1/6$ | $-1/12$ |

All levels: (V); $|k|\le5$ in the log.

Graph list at $\hbar^2$ with values:

| graph | value |
|---|---|
| fan $\Gamma_2$ | (V) |
| $V_0\{\mathcal B_{\rm ext},\to V_1,\to V_2\}$, $V_1$ two spokes | 0 (double spoke) |
| $V_0\{\mathcal B_{\rm ext},c\}\to V_2\to V_1$, $V_1$ two spokes | 0 (double spoke) |
| $V_0\to V_2\{c\}\to V_1$, $V_1$ two spokes | 0 (double spoke) |
| 7 self-loop, 2 bubble | 0 (eq:admissible) |
| axion, matter | absent (leg count) |

## 6. Comparison

| against | result |
|---|---|
| 2412 (80) associativity recursion, both unit-step orders, $m=2$, $|k|\le5$ | agree, 11583/11583 (8735 nonzero) [chk] |
| same, $m=3$, $|k|\le3$ (no new constant) | agree, 4576/4576 [chk] |
| $\hbar^2$ recursion residual on diagram values, $|k|\le4$ | 0 in 8490/8490 [chk] |
| two-loop all-plus amplitudes | no prediction: two-loop form factors use one-loop OPE data [lit 2302.00770, 2407.13967]; $f^{(2)}$ enters at three loops |
| $c^{(2)}$ (2412 App. B) | not compared: App. B not readable; $c^{(2)}$ not computed |

## 7. Checks and controls

| tag | check | result |
|---|---|---|
| [chk] | $\mathcal K_{\rm htk}({\rm fan}_m)=(-1)^{\frac{m(m+1)}2}\det^m/((m!)^3(m+1))$, $m\le3$ | 3/3 |
| [chk] | `kernel_exact` (SP reduction, brute self-check) = `fan_current_moment` (ordered simplex) | 398/398 |
| [chk] | `kernel_numeric` lattice oracle, $m=2$ | 2/2 within error |
| [chk] | $m=1$ vs 2412 (78) | 3696/3696 |
| [chk] | $m=1$ vs 2412 (74)+(65) | 420/420 |
| [chk] | $m=1$ vs Fernández (C.10) fixed-endpoint residue (`chain.gauge_box`, absolute prefactor) | 840/840 |
| [chk] | 2412 reversal symmetry $f_{(r,t)}(k^{\rm rev})=(-1)^mf_{(t,r)}(k)$ on diagram values | pass |
| [chk] | defect fan $(3,0)$ = $\det B_z\times$ transverse $(2,0)$, $U_z=1$ | 6/6 |
| [chk] | split defect points = merged root | 6/6 |
| [chk] | $D_{\rm pos}=\varsigma^{\rm ext}D_{\rm htk}$ for ${\rm fan}_m$ | 6/6 |
| [chk] | double-spoke fiber form $=0$ | 24/24 |
| NC1 | sign $(-1)^{\frac{m(m+1)}2}$ of $\mathcal K_{\rm htk}$ (= direction-major fiber orientation, $\det B_z\varsigma^{\rm ext}D_{\rm htk}$) at $m=2$ | 6300/8490 recursion residuals $\ne0$: fails |
| NC2 | spokes read in reverse order without $(r,t)$ swap | 740/1485 differ; with swap all agree |
| NC3 | external modes dual to $v^r/r!$ (no $r!t!$) | 236/405 wrong |
| NC4 | $|r|=|t|=1$ at $\hbar^2$ | all 0 |

## 8. New vs literature; log lines

- New: direct two-loop Koszul-duality diagram evaluation of $f^{(2)}$ (2412 uses diagrams only at one loop); complete $\hbar^2$ graph list with pointwise zero of the non-fan graphs; formula (V) for all $f^{(m)}$ as $I^{\rm S1}$ fan moments with no constant beyond $\kappa$; $k=0$ closed form for all $m$ (not in the readable part of 2412).
- Not new: the numbers $f^{(2)}$ (determined by 2412 (80)); agreement.
- Repo precursor: `explore/line-defects/higher_f` (fan in current coordinates; sign and loop factor matched to the recursion). Here the two-loop sign and factor are not fitted.
- `subject/literature/repro2_cp_traces.log` disagreements (2201 (1.6.4) needs $\lambda^{-2}$; 2204 (S47) last line $+\tfrac12$, (S48) $+\tfrac14$): trace identities of the axion anomaly cancellation; $f^{(2)}$ is axion-independent (§3); not affected. No new disagreement.

## 9. Remains

- Grassmann-orientation derivation of the per-loop sign of the defect fan from the BV action: here fixed by the Axiom ax:origin form and by associativity (NC1).
- $c^{(2)}$ (bulk-box polygon), $b$, $\hat\lambda$-, $E$-, $F$-dependent $\hbar^2$ terms, $JJ$-type $\hbar^2$ terms: not computed.
- [All orders in the ordered gluon pole](polarized.md) excludes the extra axion and matter graphs allowed by the leg count in §3. Other channels remain open.
- Three-loop form factors for an amplitude test of $f^{(2)}$.
