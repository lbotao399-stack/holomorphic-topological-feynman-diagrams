# Local schemes and the $n=2$ one-handle coefficient

Tags: [chk] script + log in this folder; [drv] derived; [src] source; [open]. Supersedes the scheme-dependence statement of [six-over-N2](../six-over-N2/REPORT.md) §3, whose $S$ is not a differential operator.

## 1. Admissible class $\mathcal G$

[src LLC Thm b-00088] $Q_n:(\lambda)_Y\to(\lambda-nd)_{Y+1-n}$, $d=(1,1,1;-1,-1)$, ghost$(X_{m,n,S})=1-|S|$ ⇒ degree-$D$ operator at $\hbar^L$: $m-k=D-L$ ($k$ spokes, $m$ outputs).
$$3V=2E+k+m,\quad L=E+k-V\ \Rightarrow\ V=L+D,\quad E=L+2D-m$$
$$\Gamma\setminus O\ \text{connected}:\ E\ge V-1\ \Rightarrow\ m\le D+1\quad\text{[chk selection\_rule (a), }L\le5]$$
$D=1$: fan $(V,E,k,m)=(L+1,L,L+1,2)$. $D=0$: $V=L$, $m\le1$, $m=0$ impossible ⇒ $S_L$ = tree, $L$ vertices, $L+1$ spokes, one output.

$\mathcal G$: $Q\to e^SQe^{-S}$, $S=\sum_{L\ge1}\hbar^LS_L$, $S_L=\sum_{\text{connected }\Gamma\setminus O}(\text{colour}\prod C_{XYZ})\cdot(\text{polynomial kernel})$, invariant under $SL(2)_{\dot a}$, the $GL(3)$ torus, translations. $O$-reducible graphs enter as products of connected ones (Fubini) [drv].

## 2. Selection rule and invariance

$$\text{kernel}\in\mathrm{Inv}_{SL(2)}\mathrm{Sym}^{2L}\mathbb C^2=0\quad\text{[chk (b), }L=1,2,3]\ \Rightarrow\ S_LW=0\ \text{for derivative-free }W\ [drv]$$
$Q_0O$ is derivative-free. The one-loop output $Q_1O$ also includes
$\{\beta_k,\gamma^I,\partial c,\partial\gamma^k\}$ from the three
partner pairs, besides the two-ghost terms
$\{\beta_i,\beta_j,\partial c,\partial c\}$. The
[complete color calculation](../annular-handle/unmarked/contact-symbols.md#restoring-the-one-loop-scalar-derivatives)
corrects the previous count of 51 to 63 charge-allowed selections,
nine of which have a first derivative [chk (c)].
For a connected replacement leaving spectators untouched, input
jets of total order $M$ have maximum $SL_2$ weight $M$, below the
one-output highest weight $M+2L$. Thus the replacement is zero
at every jet order, in particular $S_1Q_1O=0$.
$$e^SQe^{-S}|_{\hbar^2}=Q_2+[S_2,Q_0]+[S_1,Q_1]+\tfrac12[S_1,[S_1,Q_0]]\quad\text{[chk (d)]}$$
$$S_2O=S_2Q_0O=S_1O=S_1Q_0O=S_1Q_1O=0\ \Rightarrow\ Q_2'O=Q_2O\quad\forall S\in\mathcal G$$
$\kappa_2(N^2+6)[pq]^2\,\mathrm{tr}([D,E]F)$ is $\mathcal G$-invariant: $(h,f)=(0,2)$: 1, $(1,0)$: 6. Control: $D=1$, $(k,m)=(3,2)$ on $O$ gives $\mathrm{Inv}_{SL(2)}$ bideg $(2,2)=\mathrm{span}\{[pq]^2\}$ = shape of $Q_2$.

## 3. Outside $\mathcal G$ [chk contact_colour]

$C_{XYZ}=\mathrm{tr}([t_X,t_Y]t_Z)$; engine check $\sum_\sigma\mathrm{tr}(ABCF)CCC\to2(N^2+6)$.

(R1) $O$-reducible two-block contact, kernel $[pq]^2$: $S_BO=0$, $[S_B,Q_0]O=-2(N^2+6)$ ⇒ shift $\propto N^2+6$, ratio unchanged. $S_A$ (kernel $[ps]^2$): $S_AO=\mp N^2\mathrm{tr}(t_Dt_G)$ ($I=1,3$), $0$ ($I=2$); shift space $\mathrm{span}\{N^2+6,[I\ne2]N^2\}$.
(R2) primitive $4\to2$ contact $N^{-1}\mathrm{tr}(t_{\pi X}t_{\pi Y}t_{\pi Z}t_{\pi W}t_Dt_G)$: 40/48 orderings $N^0$, 8/48 $N^2$ ⇒ 6 movable alone only by a genus-one six-index contact.
(R3) $SL(2)\to$ torus: $\tfrac12S_1S_1Q_0O$ colour $-2(N^2+6)$, singlet projection $-\tfrac16[pq]^2$.

## 4. $\mathrm{Str}$ [chk str_fan]

$Q_2\,\mathrm{Str}(\beta_1\beta_2\beta_3\gamma^I)$ and $Q_2\,\mathrm{tr}(\beta_1\beta_2\beta_3\gamma^I)$: colour $N^2+6$, $I=1,2,3$.

## 5. Genus $\ge1$, one input [drv; chk (f)]

$$q_{\rm out}=l-p+2n+2+b+\textstyle\sum s_v,\quad l+p=1\Rightarrow q_{\rm out}\ge3\notin\{0,2\}$$
Single regular source: $q_{\rm out}=1+n_{\rm bdy}+\sum s$, $n_{\rm bdy}=2h+f$ ⇒ $(0,2)$, $(1,0)$ have zero rooted-primary projection. Genus-one $1\to1$: bulk 0 by degree, boundary $Q_nG=0$ [src LLC (2-60)]: independent vanishings. First projecting genus-one rooted primary: $p=l+2+b+\sum s$ (Laurent), $p=l+4+b+\sum s$ (regular).

## 6. $n=1$ normalization [chk kappa_n1]

$$Q_1\mathrm{tr}(\gamma^1\beta_1)=\tfrac{g^2N}{64\pi^2}\mathrm{tr}(\partial_{\dot a}c\,\partial^{\dot a}c),\qquad \mathrm{tr}(\partial_{\dot a}c\,\partial^{\dot a}c)|_{\varepsilon_1\varepsilon_2}=2[pq]\,\mathrm{tr}(DE)$$
$$\{\{[NF,E_1],\phi_p\},\phi_q\}=\tfrac N4[pq]\,f\,\phi_{p+q}$$
$I_0$: $E_i\leftrightarrow\mathrm{tr}(\gamma^i\beta_i)$; $\phi|_{\mathbb C^2}\leftrightarrow gc$; $fe^{kz}\leftrightarrow[\mathrm{tr}(dC)^2]_{dz_1dz_2}=\tfrac14\mathrm{tr}(\partial c\,\partial c)$; $\hbar=c\lambda$, $\Phi=\kappa\lambda N$.
$$\hbar\tfrac{g^2N}{32\pi^2}[pq]g^{-2}=\tfrac{\kappa\lambda N}4[pq]\ \Rightarrow\ \kappa=\frac c{8\pi^2},\qquad A_{1,0}/A_{0,2}=6\kappa^2=\frac{3c^2}{32\pi^4}$$
[open] $c$; [open] $I_0$ step bulk double bracket ↔ boundary two-ghost evaluation; [open] invariant target (genus-one secondary product of two single gravitons).

## Replay

```
./guard.sh selection_rule.log 1200 3000 python3 selection_rule.py
./guard.sh contact_colour.log 1200 3000 python3 contact_colour.py contact_colour.json
./guard.sh str_fan.log        1200 3000 python3 str_fan.py str_fan.json
./guard.sh kappa_n1.log       1200 3000 python3 kappa_n1.py kappa_n1.json
```
The four checks print ALL_OK. The updated selection-rule log includes the differentiated-scalar channels.
