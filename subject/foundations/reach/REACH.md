# Reach theorem for the reduction calculus (F2 / A2, A6)

Tags: [drv] derived here; [chk] `check_reach.py` → `check_reach.log`; [lit] imported, source given. Paths relative to the repo root unless they start with `reach/` (= `subject/foundations/reach/`).

Files: `reach/check_reach.py`, `reach/check_reach.log` (full run, 216 s, peak 692 MB, guard), `reach/reach_block.tex` (blocks for the foundations text).

## 0. Setting

$$\Gamma\in\mathcal G_{H,T}(n),\ n\ge1,\ D=H+T:\qquad |I|=Dn+1,\qquad |V|=(D-1)n+2 .$$

$$\mathfrak G=\{G\ \text{loopless multigraph, 2-connected},\ |E|\ge2\}/\cong,\qquad B_2=\text{bigon},\quad B_3=\text{triple bond},\quad C_3=\text{triangle}.$$

$\Gamma\in\mathcal G_{H,T}(n)\Rightarrow\Gamma\in\mathfrak G$; simple for $D\ge2$ ($D=1$: $|V|=2$, banana):
- 2-connected [lit: s08 Cor. 8.7 Step 1].
- $\{u,v\}$ induced with $k$ edges: $(D-1)k\le 2D-D-1=D-1\Rightarrow k\le1$ [drv, eq:admissible].

Moves ($N(v)$ = set of neighbours):

$$\begin{array}{lll}
\mathrm S_v: & |V|\ge3,\ \deg v=2,\ N(v)=\{u,w\} & G\mapsto G-v+uw,\quad \alpha_{uw}=\alpha_{uv}+\alpha_{vw}\\
\mathrm P_{ef}: & |E|\ge3,\ e\parallel f & G\mapsto G-f,\quad \alpha_e\mapsto\alpha_e+\alpha_f-q\\
\mathrm Y0_v: & \deg v=3,\ |N(v)|=3,\ \lambda_v=0 & G\mapsto G-v+\{uw,wx,xu\}
\end{array}$$

Sources: $\mathrm S_v$: $\lambda_u\mathrel{+}=(1-\sigma)\lambda_v$, $\lambda_w\mathrel{+}=\sigma\lambda_v$; P, Y0: none; Y1 ($\deg v=3$, $\lambda_v\ne0$): $\lambda_a\mathrel{+}=g_a\lambda_v$, $g_a=R_{bc}/(R_{uw}+R_{ux}+R_{wx})$ [lit: Paper I networks:sourced-schur; atlas REPORT §1.1].

## 1. Moves as kernel identities

**R1.1 Lemma (current-volume form).** All $(H,T)$, $\kappa=0$; $y=y_0+C^{\mathsf T}\ell$, $B^{\mathsf T}y_0=\lambda$ fixed:

$$\boxed{\ \Omega_\Gamma=(-1)^{nH}\,\rho_n^{\,T}\wedge\prod_{i=1}^{H}d\ell^i_1\wedge\cdots\wedge d\ell^i_n\ }$$

1. $t_ey_e=(B\varphi)_e$, $\varphi=\Lambda^{-1}\lambda$ (eq:network) $\Rightarrow$ $C\,t\,y=CB\varphi=0$ for all $t$. [drv]
2. $d$: $C\,(dt)\,y+C\,t\,dy=0\Rightarrow\psi^i=-C\,t\,dy^i$ (eq:forms). [drv]
3. $B^{\mathsf T}dy=d\lambda=0\Rightarrow dy=C^{\mathsf T}d\ell$. [drv]
4. $\psi^i=-M\,d\ell^i\Rightarrow\prod_r\psi^i_r=\det(-M)\,d^n\ell^i=(-1)^nU\,d^n\ell^i$. [drv]
5. eq:Omega: $\Omega_\Gamma=U^{-H}\rho_n^T\wedge\prod_i(-1)^nU\,d^n\ell^i$. [drv]

[chk] 46/46 points exact (44 nonzero), $(H,T,n)\in\{(2,0,2),(2,0,3),(3,0,2),(2,0,4),(4,0,2),(1,1,2),(1,1,4),(2,1,2),(3,1,2)\}$: `htk.brute.density` (ψ-route) vs basic coefficient of $(-1)^{nH}\rho^T\wedge\prod d\ell$ with $\partial_{t_j}y_c=b_c\Lambda^{-1}b_j^{\mathsf T}y_j/(t_ct_j)-\delta_{cj}y_c/t_c$.

**R1.2 Corollary (unsourced bivalent vertex).** $\deg v=2$, $\lambda_v=0$ $\Rightarrow$ $\Omega_\Gamma\equiv0$, all $(H,T)$.

1. $C_{\cdot e_1}=C_{\cdot e_2}$ on the consistently oriented pair $\Rightarrow M=M'(t_{e_1}+t_{e_2})$, $\rho_n=\pi^*\rho'_n$, $\pi:(t_{e_1},t_{e_2},t_{\rm rest})\mapsto(t_{e_1}+t_{e_2},t_{\rm rest})$. [drv]
2. $\lambda_v=0$: $g^{\rm red}_{uw}=(t_{e_1}+t_{e_2})^{-1}$, $\lambda^{\rm red}=\lambda$ $\Rightarrow\ell=\pi^*\ell'$. [drv]
3. $\Omega_\Gamma=\pi^*\omega$, $\omega$ basic, $\deg\omega=N-1=\dim\mathbb R^{N-1}$, $\iota_E\omega=0\Rightarrow\omega=0$. [drv]

[chk] 44/44 points, same cases.

**R1.3 Proposition (period level; all $(H,T)$, all $\lambda$, all $m$).**

$$[\lambda^\beta]\mathcal K_\Gamma(\lambda;m)=\sum_\alpha c_{\beta\alpha}\,I_{q'}(\Gamma;\alpha),\qquad q'=(H+\tfrac T2)(n+1)+|m|\quad\text{[lit: s08 Cor. 8.7 Steps 2–3]}$$

$$\begin{array}{lll}
\text{move}&\text{identity of }I_q&\text{hypothesis}\\\hline
\mathrm S&I_q(G;\alpha)=B(\alpha_e,\alpha_f)\,I_q(\mathrm S_vG;\alpha_e+\alpha_f)&\text{none (any }\lambda_v)\\
\mathrm P&I_q(G;\alpha)=B(q-\alpha_e,q-\alpha_f)\,I_q(\mathrm P_{ef}G;\alpha_e+\alpha_f-q)&0<\alpha_e,\alpha_f<q<\alpha_e+\alpha_f\ (\text{automatic, }\alpha\ \text{convergent})\\
\mathrm Y&I_q(G_Y;\alpha)=I_q(G_\Delta;(q-\alpha_{e_i})_i)&\sum_{e\ni v}\alpha_e=q\ \text{only}
\end{array}$$

[lit: s08 Thm. 8.6 Steps 1–3 (local in $G$: $U_G=U_0+(t_e+t_f)U_1$; $U_G=t_et_fV_0+(t_e+t_f)V_1$); Paper I periods:parallel-beta, periods:star-map; check `subject/foundations/checks/sp_periods.py`]. $T\ge2$, $n\ge1$: $\mathcal K_\Gamma=0$ [lit: s05 Cor. 5.3]. Hence S, P are identities of every kernel coefficient, uniformly in $(H,T)$, every source pattern, every current word; Y is not (exponent condition). [drv]

**R1.4 Proposition (kernel level, $T=0$).** $\Gamma\to\Gamma'$ a composite of S (any $\lambda_v$), P, Y0 (accumulated $\lambda_v=0$), $N-1=Hn$, $N'-1=Hn'$; $t=\Phi(\xi,t')$, $\xi\in\Delta$ (product of simplices), $f=\dim\Delta=N-N'$:

$$\lambda'=L(\xi)\lambda,\qquad y=A(\xi)\,y'+K(\xi)\,\lambda,\qquad L,A,K\ \text{polynomial in }\xi,\ \text{independent of }t',$$

$$\boxed{\ \mathcal K_\Gamma(\lambda;z)=o\int_\Delta d\xi\;e^{-\sum_v\lambda_v\cdot X_v(\xi;z)}\,J\big(\xi;\lambda,-\partial_{z'}\big)\,\mathcal K_{\Gamma'}\big(L(\xi)\lambda;z'(\xi)\big),\qquad J=\det\frac{\partial\ell_\Gamma}{\partial(\xi,\ell')}\ }$$

$z'_f=\sum_{\substack{e\\\mathrm{edges}}}A_{ef}z_e$, $X_v=\sum_{\substack{e\\\mathrm{edges}}}K_{ev}z_e$, $o=\operatorname{sgn}\det\frac{\partial t}{\partial(\xi,t')}$ on **full** times. Use oriented fundamental cycles and tree-supported particular flows. The chord coordinates and their dual displacements carry the corresponding signs.

1. Local maps [drv; lit atlas REPORT §1.1]:
   - S ($e_1:u\to v$, $e_2:v\to w$, $t_{e_1}=\sigma R$, $t_{e_2}=(1-\sigma)R$): $y_{e_1}=Y-(1-\sigma)\lambda_v$, $y_{e_2}=Y+\sigma\lambda_v$, $\lambda'_u=\lambda_u+(1-\sigma)\lambda_v$, $\lambda'_w=\lambda_w+\sigma\lambda_v$; checks $y_{e_2}-y_{e_1}=\lambda_v$, $t_{e_1}y_{e_1}+t_{e_2}y_{e_2}=RY$.
   - P ($t_e=T/w$, $t_f=T/(1-w)$): $y_e=wY$, $y_f=(1-w)Y$.
   - Y0: $r_a=x_bx_c/(x_1+x_2+x_3)$ bijective on $\mathbb R^3_{>0}$ [lit: Paper I periods:star-map]; star currents = $\pm$ sums of triangle-branch currents.
2. R1.1 for $\Gamma,\Gamma'$: $\ell_\Gamma\circ\Phi=F(\xi,\ell',\lambda)$, affine in $(\ell',\lambda)$, polynomial in $\xi$, $t'$-free. [drv]
3. $\Phi^*d^{Hn}\ell_\Gamma=\det[\partial F/\partial(\xi,\ell')]\,d^f\xi\wedge d^{Hn'}\ell'$; square Jacobian $\iff f+Hn'=Hn\iff N'-1=Hn'$. [drv]
4. The Euler contraction crosses $f$ split differentials and $f=H(n-n')$. Thus

   $$\operatorname{sgn}\frac{\Phi^*(\iota_E\bigwedge_e dt_e)}{d^f\xi\wedge\iota_{E'}\bigwedge_e dt'_e}=(-1)^fo,\qquad
   \Phi^*\Omega_\Gamma=(-1)^f J\,d^f\xi\wedge\Omega_{\Gamma'}.$$

   With $H=1$, merge the first two parallel edges of $B_3$ by $t=(T_*/w,T_* /(1-w),s)$. Both incidence columns are all ones, with the first edge on each tree. At $T_*=1$,

   $$o=-1,\qquad\ell'=\frac{\lambda}{1+s},\qquad \ell=\big((1-w)(\lambda-\ell'),\ell'\big),\qquad
   J=-(\lambda-\ell'),\qquad
   \Phi^*\Omega_{B_3}=\frac{\lambda^2s}{(1+s)^3}dw\wedge ds,\qquad
   \mathcal K_{B_3}(\lambda;0)=\frac{\lambda^2}{2}.$$

   The projective sign alone would negate this answer. [Exact signed permutations and the final bigon](../text/verify.py).
5. $\sum_{\substack{e\\\mathrm{edges}}}y_e\cdot z_e=\sum_{\substack{f\\\mathrm{edges}}}y'_f\cdot z'_f+\sum_{\substack{v\\\mathrm{vertices}}}\lambda_v\cdot X_v$; $\ell'_s\,e^{-y'\cdot z'}=-\partial_{z'_{c_s}}e^{-y'\cdot z'}$. [drv]

[chk, lit] atlas `explore/circuit-general/atlas/check_factorization.log`: 132/132 points, 44 reductions; `test_polyreduce.log` (Y0 included).

Exact failures:

$$\begin{array}{ll}
\text{Y1 }(\lambda_v^{\rm acc}\ne0,\ \deg v=3)&g_a\ \text{depends on }t'\Rightarrow L\ \text{not }t'\text{-free: rational transfer}\\
\text{forest elimination (Paper I networks:kron-theorem)}&\deg^{\rm ret}_v=2:\ \mathrm S;\ =3:\ \mathrm{Y0}\ (\lambda_v^{\rm acc}=0)\ \text{or Y1};\ \ge4:\ g_{vu}/g_v\ t'\text{-dependent}\\
\text{single S or P},\ H\ge2&N'-1\ne Hn'\ \Rightarrow\ \text{step 3 gives }(Hn-f)\text{-minors of }d^{Hn'}\ell',\ \text{not }\Omega_{\Gamma'}\\
T=1,\ n\ \text{even, odd number of P, no Y0}&n'=n-\#\mathrm P\ \text{odd}\Rightarrow\rho_{n'}=0\ (\text{s05 Thm. 5.2})\Rightarrow\mathcal K_{\Gamma'}=0\\
T=1,\ \mathrm S&M\circ\Phi=M'\Rightarrow\rho_n=\Phi^*\rho'_n\ (\text{pullback, no fibre factor})
\end{array}$$

$T=1$ composite moves: insertion $D^{[-\eta_*]}$, factor $(w_1w_2)^{-1/2}$ [lit: atlas REPORT §1.5]; general rule [open].
Sourced ear (s07 Prop. 7.2) = $\mathrm P\circ\mathrm S$ at $(2,0)$, $a_1+a_2=3=D(k-1)+1$ (s07 Prop. 7.1), $J=(1-z)\langle\lambda_v,J\rangle$: instance of R1.4.

**R1.5 Corollary.** $\Omega_\Gamma\ne0\Rightarrow$ every bivalent vertex sourced (R1.2); $\mathrm S_v$, $v$ sourced, sources $u,w$; fully sourced $\Rightarrow$ Y0 never applies $\Rightarrow$ S,P,Y0-reduction = S,P-reduction [lit: s07 Prop. 7.5].

## 2. S/P normal form

**R2.1 Lemma (domain).** $G\in\mathfrak G$, $G\to G'$ $\Rightarrow$ $G'\in\mathfrak G$, $|E'|=|E|-1$.
1. P: $G-x$ connected $\iff$ $G'-x$ connected (adjacency unchanged); $|E'|\ge2$. [drv]
2. S: $G$ = subdivision of $G'$ at $uw$, $u\ne w$; $x\notin\{u,w\}$: subdivision; $x=u$: $v$ pendant in $G-u$. [drv]

**R2.2 Lemma (irreducible graphs).**
$$\mathrm{Irr}=\{B_2\}\cup\{G\in\mathfrak G:\ G\ \text{simple},\ \delta(G)\ge3\}.$$
$|V|=2$: all edges parallel, $|E|\ge3\Rightarrow$ P; $|V|\ge3$: no P $\Rightarrow$ simple, $\deg v=2\Rightarrow|N(v)|=2\Rightarrow$ S. [drv]

**R2.3 Lemma (critical pairs).** $G\to_{\mu_1}G_1$, $G\to_{\mu_2}G_2$ $\Rightarrow$ $\exists G_3$: $G_1\to^{\le1}G_3$, $G_2\to^{\le1}G_3$.

$$\begin{array}{lll}
\text{pair}&\text{configuration}&\text{join}\\\hline
\mathrm S_{v_1},\mathrm S_{v_2}&v_1\not\sim v_2&\mathrm S_{v_2}G_1=\mathrm S_{v_1}G_2\quad(|V|\ge4)\\
\mathrm S_{v_1},\mathrm S_{v_2}&u\,v_1\,v_2\,w,\ u\ne w&G_1\cong G_2\ (v_2\leftrightarrow v_1)\\
\mathrm S_{v_1},\mathrm S_{v_2}&u=w\ \Rightarrow G=C_3&G_1\cong G_2\cong B_2\\
\mathrm S_v,\mathrm P_{ef}&v\notin\partial e\ (\deg v=2,\ v\in\partial e\Rightarrow|N(v)|=1)&\mathrm P_{ef}G_1=\mathrm S_vG_2\quad(|E|\ge4)\\
\mathrm P_{ef},\mathrm P_{e'f'}&\{e,f\}\cap\{e',f'\}=\varnothing&\text{commute}\quad(|E|\ge4)\\
\mathrm P_{ef},\mathrm P_{eg}&e\parallel f\parallel g&G_1\cong G_2
\end{array}$$
[drv]

**R2.4 Theorem (unique normal form).** Termination (R2.1: $|E|$ decreases) + local confluence (R2.3) + Newman's lemma [lit: Newman 1942]:

$$\boxed{\ \forall G\in\mathfrak G\ \exists!\ \mathrm{nf}(G)\in\mathrm{Irr}\ (\text{up to}\cong):\ G\to^*\mathrm{nf}(G);\qquad \#\text{steps}=|E|-|E_C|,\ \#\mathrm S=|V|-|V_C|,\ \#\mathrm P=h-h_C\ }$$

($C=\mathrm{nf}(G)$, every maximal sequence.)

[chk] 17,236 atlas graphs × 6 random orders (103,416 reductions): nf pairwise isomorphic 17,236/17,236; nf ∈ Irr 17,236/17,236; step counts 103,416/103,416.

**R2.5 Proposition (labelled, weighted normal form).** $\mathrm{nf}(G)=C\ne B_2$ $\Rightarrow$ unique $V_C\subset V$ and partition $E=\bigsqcup_{c\in E_C}E(N_c)$:

$$\boxed{\ G=C[c\mapsto N_c],\qquad N_c\ \text{two-terminal SP},\ \partial N_c=\partial c,\qquad \alpha_C(c)=\sum_{e\in N_c}\alpha_e-q\,h(N_c)\ }$$

1. Labelled critical pairs: R2.3 joins in ≤1 step each, except $G=C_3$ (S,S) and $G=B_3$ (P,P) ending in distinct weighted bigons $(\alpha_1+\alpha_2,\alpha_3)$ vs $(\alpha_1,\alpha_2+\alpha_3)$, $(\alpha_1+\alpha_2-q,\alpha_3)$ vs $(\alpha_1,\alpha_2+\alpha_3-q)$. [drv]
2. $\mathrm{nf}(G)\ne B_2$ $\Rightarrow$ no reduct is $C_3$ or $B_3$ (R2.4) $\Rightarrow$ Newman on the reducts. [drv]
3. $a_N=\sum_{e\in N}\alpha_e-qh(N)$: S: $h$ additive; P: $h(N_1\Vert N_2)=h_1+h_2+1$, $\alpha_e+\alpha_f-q$. [drv]

$\mathrm{nf}=B_2$: bigon terminals depend on the order ($C_3$); value $\beta\cdot\Gamma(a_1)\Gamma(a_2)/\Gamma(q)$ order-independent.

[chk] labelled nf identical over 6 orders 15,818/15,818 (all nf ≠ B2); branch partition, $\partial N_c$, SP, $h$, $\alpha_C$ 15,818/15,818; formal Gamma monomial $\prod\Gamma(\cdot)^{\pm1}$ (bigon factor included, $\sum\alpha=qn$) identical over orders 17,236/17,236.

**R2.6 Proposition (SPQR description).** $\mathcal T(G)$ = SPQR tree (Q-nodes omitted) [lit: Di Battista–Tamassia 1996; Hopcroft–Tarjan 1973]:
1. R-skeletons of $\mathrm{nf}(G)$ = R-skeletons of $G$ (as graphs, virtual edges included).
2. $\mathcal T(\mathrm{nf}(G))$: every leaf an R-node; no S-node with two consecutive real edges; every P-node with ≤1 real edge.
3. $\mathrm{nf}(G)$ from $\mathcal T(G)$: $\mathcal T_R$ = smallest subtree containing all R-nodes; pertinent graph of every tree edge leaving $\mathcal T_R$ ↦ one real edge; then runs of real edges in S-nodes ↦ one edge, real edges of a P-node ↦ one edge.
4. $\mathrm{nf}(G)=B_2\iff\mathcal T(G)$ has no R-node.

Proof chain [drv]:
1. $\mathrm S_v$: $v$ interior to a run of real edges of an S-node; length ≥4 stays S; $\{e_1,e_2,x\}$ → bond $\{e,x\}$, merged: virtual $x$ of the P/R neighbour ↦ real $e$. $\mathrm P_{ef}$: P-node with ≥4 edges stays; $\{e,f,x\}$ → bond $\{e,x\}$, merged into the S/R neighbour. R-skeletons unchanged as graphs.
2. S-leaf ⇒ two consecutive real edges ⇒ degree-2 vertex; P-leaf or P with ≥2 real edges ⇒ parallel pair; contradiction with R2.2.
3. Pertinent graph without R-node ⇒ two-terminal SP ⇒ reduces internally to one edge; remaining reducible configurations = those of item 2.

Checkable form, **R2.7 Lemma.** $C\in\mathrm{Irr}$, $\{x,y\}$ separation pair, bridge $\beta$ (component of $C-\{x,y\}$ with its attachment edges), $|E(\beta)|\ge2$ $\Rightarrow$ $\beta+xy$ has a $K_4$ minor.
Two-terminal SP network with ≥2 edges contains a parallel pair or an internal vertex of degree 2 (induction on the series/parallel decomposition) ⇒ $C$ reducible. [drv]
[chk] 503/503 non-bigon nf classes of the atlas, 197 separation pairs, every bridge with ≥2 edges non-SP.

## 3. Reach theorem

**R3.1 Theorem.** $\mathcal C\subset\mathfrak G$ closed under S, P ($C\in\mathcal C$, $C\to C'\Rightarrow C'\in\mathcal C$):
$$\boxed{\ G\to^*\mathcal C\iff\mathrm{nf}(G)\in\mathcal C\ }$$
1. ⇐: $G\to^*\mathrm{nf}(G)$.
2. ⇒: $G\to^*C\in\mathcal C$; $C\to^*\mathrm{nf}(C)\in\mathcal C$ (closure); $\mathrm{nf}(C)=\mathrm{nf}(G)$ (R2.4). [drv]

Closure is needed: $\mathcal C=\{K_4\ \text{with one edge subdivided once}\}$, $G$ = $K_4$ with one edge subdivided twice: $G\to\mathcal C$, $\mathrm{nf}(G)=K_4\notin\mathcal C$. [drv]

**R3.2 Corollary (Duffin).** $\mathcal C=\{B_2\}$ (closed, $B_2\in\mathrm{Irr}$):
$$\boxed{\ G\to^*B_2\iff\mathrm{nf}(G)=B_2\iff K_4\not\preceq G\iff G=N_1\Vert N_2,\ N_i\ \text{two-terminal SP}\ }$$
1. $\mathrm S_vG=G/e_1$, $\mathrm P_{ef}G=G-f$: minors of $G$. [drv]
2. $K_4\preceq G\iff$ $G\supseteq$ subdivision of $K_4$ ($\Delta(K_4)=3$) [lit]; a degree-2 vertex is no branch vertex ⇒ $K_4\preceq G\iff K_4\preceq G'$. [drv]
3. $\mathrm{nf}=B_2$: no $K_4$ minor; $\mathrm{nf}\ne B_2$: simple, $\delta\ge3\Rightarrow K_4\preceq\mathrm{nf}$ [lit: Dirac 1952]. [drv]
4. Last equivalence: reverse the reduction; conversely reduce $N_1,N_2$ to edges [lit: Duffin 1965].

[chk] nf $=B_2$ ⟺ atlas `sp` ⟺ `htk.catalog.is_sp` ⟺ treewidth ≤2: 17,236/17,236; tree decompositions of width ≤2 (networkx min-degree, validity verified) for 1,418/1,418 nf $=B_2$; explicit $K_4$ minors (4 disjoint connected, pairwise adjacent branch sets) for 15,818/15,818 nf $\ne B_2$.

**R3.3 Corollary (kernels; uniform in $(H,T)$, $n$).** $\Gamma\in\mathcal G_{H,T}(n)$, $T\le1$, $C=\mathrm{nf}(\Gamma)\ne B_2$, $\alpha$ convergent:
$$\boxed{\ I_{q'}(\Gamma;\alpha)=\beta_\Gamma(\alpha)\,I_{q'}\big(C;\alpha_C(\alpha)\big),\quad \beta_\Gamma=\prod_{j=1}^{|I|-|E_C|}B(x_j,y_j),\qquad [\lambda^\beta]\mathcal K_\Gamma(\lambda;m)=\sum_{\alpha_C}\Big(\sum_{\alpha\mapsto\alpha_C}c_{\beta\alpha}\beta_\Gamma(\alpha)\Big)I_{q'}(C;\alpha_C)\ }$$
1. R1.3 along any S/P path; R2.5: $C$, $\alpha_C$ path-independent ⇒ $\beta_\Gamma=I_{q'}(\Gamma;\alpha)/I_{q'}(C;\alpha_C)$ path-independent ($I>0$). [drv]
2. $C=B_2$: s08 Prop. 8.10. Core $c(\Gamma)$ of s08 Cor. 8.11 = $\mathrm{nf}(\Gamma)$, order-independent. [drv]
3. Fully sourced: S,P,Y0-reducible ⟺ $\mathrm{nf}(\Gamma)=B_2$ (R1.5, R3.2). [drv]
4. $C\ne B_2$: $h_C\le n$, $2|E_C|\ge3|V_C|$, $|E_C|=|V_C|+h_C-1\Rightarrow|V_C|\le2h_C-2$, $|E_C|\le3h_C-3$. [drv]

**R3.4 Calculation (normal-form classes on the atlas).** [chk] (named classes; unnamed binned by $(|V_C|,|E_C|)$: number of classes/graphs; full list in the log)

| $(D,n)$ | graphs | classes | nf = graph | classes with counts |
|---|---|---|---|---|
| (2,1),(2,2) | 1, 1 | 1 | 0 | B2 |
| (2,3) | 3 | 2 | 0 | B2 2, K4 1 |
| (2,4) | 13 | 5 | 2 | B2 5, K4 4, W4 2, K33 1, prism 1 |
| (2,5) | 70 | 14 | 4 | K4 20, W4 13, B2 12, K5−e 5, K33+e 3, K4−₂K4 2, W5 2, prism 2, K33 1; (6,10) 1/6, (7,11) 4/4 |
| (2,6) | 608 | 69 | 32 | K4 95, W4 86, K5−e 41, B2 39, K33+e 20, K4−₂K4 15, W5 15, prism 10, K4+₂K4 6, K33 4, K5 3, W6 2, K34 1; (6,10) 1/62, (6,11) 4/57, (7,11) 4/20, (7,12) 15/100, (8,13) 32/32 |
| (2,7) | 7222 | 499 | 264 | W4 513, K4 478, K5−e 330, B2 136, K33+e 136, W5 114, K4−₂K4 106, K4+₂K4 52, prism 45, K5 21, W6 17, K33 15, K34 6; (6,10) 1/508, (6,11) 4/704, (6,12) 4/112, (7,11) 4/138, (7,12) 15/1202, (7,13) 30/918, (8,13) 32/235, (8,14) 132/1172, (9,15) 264/264 |
| (3,1),(3,2) | 1, 2 | 1 | 0 | B2 |
| (3,3) | 16 | 2 | 0 | B2 10, K4 6 |
| (3,4) | 230 | 5 | 0 | K4 83, B2 66, W4 42, prism 28, K33 11 |
| (3,5) | 6856 | 19 | 0 | K4 1391, W4 1190, prism 652, B2 618, K33 198, K33+e 157, W5 120, K5−e 111, K4−₂K4 104, Wagner 93, cube 38; (6,10) 1/681, (7,11) 4/1282, (8,12) 3/221 |
| (4,1),(4,2) | 1, 3 | 1 | 0 | B2 |
| (4,3) | 42 | 2 | 0 | B2 22, K4 20 |
| (4,4) | 1798 | 5 | 0 | K4 622, prism 388, W4 358, B2 317, K33 113 |
| (5,1),(5,2) | 1, 4 | 1 | 0 | B2 |
| (5,3) | 116 | 2 | 0 | B2 60, K4 56 |
| (6,1),(6,2) | 1, 5 | 1 | 0 | B2 |
| (6,3) | 242 | 2 | 0 | K4 131, B2 111 |

K4+₂K4: two $K_4$ glued along an edge (edge kept); K4−₂K4: same, glued edge removed. $n=4$: $\{B_2,K_4,W_4,\text{prism},K_{3,3}\}$ at $D=2,3,4$ = s08 Cor. 8.11. B2 counts = SP counts of `graphs.json` in every row. 504 distinct classes.

## 4. Y0

State $(G,S)$, $S$ = sourced set; $\mathrm S_v$, $v\in S$ ⇒ $u,w\in S$; Y0 needs $v\notin S$. Reachable states = eliminated sets $X$ (Kron reduction independent of order) [lit: atlas REPORT §1.1]; P eager (P commutes with S, Y0 and disables neither). Patterns: gen $S_0=\{\deg v=2\}$ (forced by R1.2); none $S_0=\varnothing$; all $S_0=V$.

**R4.1 Proposition (Y0 breaks confluence).**

(a) gen, $\Theta_{3,2,2}$ = `D3n2-2` $\in\mathcal G_{H,T}(2)$, $D=3$; edges $01,04,15,24,25,34,35$; $S_0=\{0,1,2,3\}$:
$$G\xrightarrow{\mathrm S_3}G_1\ (4,5\in S)\xrightarrow{\mathrm S_2\,\mathrm S_5\,\mathrm S_4}B_2,\qquad G\xrightarrow{\mathrm{Y0}_5}G_2\xrightarrow{\mathrm{Y0}_4}K_4\ (S=V).$$
1. $G_1$: $S=V(G_1)$ ⇒ Y0 never applies ⇒ S/P only ⇒ $\{B_2\}$ (R2.4; $G_1$ SP). [drv]
2. $G_2$: edges $01,04,24,34,12,23,13$; moves $\mathrm S_0$ ($\to K_4$ on $\{1,2,3,4\}$, $4\in S$) and $\mathrm{Y0}_4$ ($\to K_4$ on $\{0,1,2,3\}$); $K_4$ with $S=V$: $\delta=3$, all sourced, irreducible ⇒ $\{K_4\}$. [drv]
3. Critical pair $(\mathrm S_3,\mathrm{Y0}_5)$, $3\sim5$: not joinable. The graph is SP: Y0 leaves the reach of S/P.

(b) none, `D2n5-11` ($D=2$, $n=5$); edges $01,05,12,16,23,24,35,36,45,46,56$:
$$G\xrightarrow{\mathrm{Y0}_4\,\mathrm{Y0}_3\,\mathrm{Y0}_6\,\mathrm{Y0}_5\,\mathrm S_2}B_2,\qquad G\xrightarrow{\mathrm{Y0}_2\,\mathrm S_0}K_5\ (\delta=4,\ \text{irreducible}).$$
$\mathrm{Y0}_2$: $N(2)=\{1,3,4\}$ pairwise non-adjacent ⇒ $\deg 1,3,4$: $3\to4$; $\mathrm S_0$ adds $15$ ⇒ $K_5$. [drv, replayed by hand]

(c) Non-joinable critical-pair types: $(\mathrm S_w,\mathrm{Y0}_v)$, $w\sim v$, $w\in S$ ($\mathrm S_w$ puts $v$ into $S$; $\mathrm{Y0}_v$ makes $\deg w=3$, $w\in S$); $(\mathrm{Y0}_v,\mathrm{Y0}_{v'})$, $v\sim v'$ ($\deg v'$: $3\to4$ unless $N(v)\setminus v'\subset N(v')$). Y0 vs P: no common vertex ⇒ commute. [drv]

(d) all: Y0 never applies ⇒ S,P,Y0 = S,P, confluent. [lit s07 Prop. 7.5; chk: L1 = 0 in every row, B = SP]

**R4.2 Calculation (exhaustive search over $X$).** [chk] B = some order reaches $B_2$; L2 = ≥2 non-isomorphic nf graphs; L3 = $B_2$ and a non-$B_2$ nf both reachable; L1 (log) also distinguishes sourced sets.

| $(D,n)$ | graphs | SP | B (gen) | s07 Calc. 7.4 | L2 (gen) | L3 (gen) | max nf graphs | B (none) | L2 (none) |
|---|---|---|---|---|---|---|---|---|---|
| (2,3) | 3 | 2 | 3 | 3 | 0 | 0 | 1 | 3 | 0 |
| (2,4) | 13 | 5 | 13 | 13 | 1 | 1 | 2 | 13 | 0 |
| (2,5) | 70 | 12 | 62 | 62 | 11 | 10 | 2 | 70 | 4 |
| (2,6) | 608 | 39 | 426 | 426 | 137 | 87 | 3 | 576 | 55 |
| (2,7) | 7222 | 136 | 3524 | — | 2197 | 821 | 5 | 6097 | 918 |
| (3,2) | 2 | 2 | 2 | — | 1 | 1 | 2 | 2 | 0 |
| (3,3) | 16 | 10 | 11 | 11 | 11 | 7 | 3 | 16 | 0 |
| (3,4) | 230 | 66 | 77 | 77 | 199 | 59 | 10 | 230 | 12 |
| (3,5) | 6856 | 618 | 780 | — | 6482 | 651 | 24 | 6763 | 1123 |
| (4,2) | 3 | 3 | 3 | — | 2 | 2 | 3 | 3 | 0 |
| (4,3) | 42 | 22 | 23 | 23 | 37 | 18 | 7 | 42 | 1 |
| (4,4) | 1798 | 317 | 338 | — | 1756 | 300 | 30 | 1798 | 238 |
| (5,2) | 4 | 4 | 4 | — | 3 | 3 | 3 | 4 | 0 |
| (5,3) | 116 | 60 | 61 | 61 | 108 | 53 | 9 | 116 | 10 |
| (6,2) | 5 | 5 | 5 | — | 4 | 4 | 3 | 5 | 0 |
| (6,3) | 242 | 111 | 112 | 112 | 233 | 103 | 11 | 242 | 35 |

$(D,n)=(2,1),(2,2),(3,1),(4,1),(5,1),(6,1)$: all counts trivial (B = graphs, L = 0).
B (gen) = s07 Calc. 7.4 at all 9 common $(D,n)$; new: $(2,7)$ 3524, $(3,5)$ 780, $(4,4)$ 338.
Random orders (6 per graph, independent multigraph engine with explicit P): every random nf lies in the exhaustive set (all rows); random orders detect L2 in fewer graphs than the exhaustive search (e.g. gen $(3,2)$: 0 vs 1).

## 5. Cost

**R5.1 Proposition.** $G\in\mathfrak G$, $C=\mathrm{nf}(G)$; $\Gamma\in\mathcal G_{H,T}(n)$, $N=|I|$:

$$\boxed{\ \#\text{moves}=|E|-|E_C|=(|V|-|V_C|)+(h-h_C)\le|E|-2;\qquad \Gamma,\ D\ge2:\ \#\text{moves}\le Dn-1\le2|V|-5\ }$$

1. R2.4; $|E|=D(|V|-2)/(D-1)+1\le2(|V|-2)+1$ ($D\ge2$). [drv]
2. nf in $O(|V|+|E|)$: worklists $Q_2=\{\deg v=2\}$, $Q_\parallel=\{\text{parallel pairs}\}$; each move changes $O(1)$ entries; any order (R2.4). [drv]
3. Per convergent $\alpha$: $\beta_\Gamma(\alpha)$ = $\le2|V|-5$ Beta factors, arguments in $\tfrac12\mathbb Z_{>0}$, $\le q'n$; each in $\mathbb Q_{>0}$ or $\mathbb Q_{>0}\pi$ (s08 Thm. 8.6 Step 4); $O(q'n)$ multiplications of $O(q'n\log(q'n))$-bit integers ⇒ $\mathrm{poly}(|V|,q')$. [drv]
4. Core periods: $\#\{\alpha_C\}\le\binom{q'h_C-1}{|E_C|-1}=O(q'^{\,|E_C|-1})$, independent of the SP dressing; fixed $C$ and $(H,T,|m|)$: $q'=O(n)=O(|V|)$ ⇒ $O(|V|^{|E_C|-1})$. [drv]
5. Monomials: $\#\{\alpha:c_{\beta\alpha}\ne0\}\le\binom{nq'-1}{N-1}$ [lit: s08 Prop. 8.10].

$$\mathrm{cost}\big([\lambda^\beta]\mathcal K_\Gamma\big)\le\binom{nq'-1}{N-1}\mathrm{poly}(|V|,q')+\binom{q'h_C-1}{|E_C|-1}\,\mathrm{cost}(C,q').$$

Y0 system: $\#\mathrm S+\#\mathrm{Y0}\le|V|-2$, $\#\mathrm S+\#\mathrm P\le|E|-1$ (Y0 keeps $|E|$); deciding B by exhaustive search: $\le2^{|V|}$ states (observed max 33,032 gen, 102,598 none, at $(6,3)$).

[chk] moves ≤ $2|V|-5$: 17,236/17,236 (equality at $D=2$ exactly for $\mathrm{nf}=B_2$: $|E|-2=2n-1=2|V|-5$); max time per nf 354 µs; bound table in the log ($K_4$ core, $D=2$, $n=6$, $q'=14$: $\le749{,}398$ core periods vs $\le9.7\cdot10^{13}$ monomials).

## 6. Status

| item | status |
|---|---|
| R1.1–R1.2 | proved [drv], checked 46/46, 44/44 |
| R1.3 (S, P period identities, all $(H,T)$) | proved (from s08, Paper I) |
| R1.4 (T=0 tight composite moves) | proved [drv]; Y1, forest elimination at degree ≥3 with sources, single S/P at $H\ge2$, odd #P at $T=1$: not plain kernel identities |
| R2.4, R2.5, R3.1–R3.3 | proved [drv]; checked on 17,236 graphs |
| R2.6 SPQR | derived [drv]; checked only through R2.7 (503/503); no SPQR implementation run |
| R4.1 Y0 | confluence fails (explicit pairs of paths); B (existential) reproduces s07 |
| R5.1 | proved for moves, per-period cost, core-period count |

Open:
- polynomial bound in $|V|$ for the number of monomials $\alpha$ (A6); R5.1 gives only $\binom{nq'-1}{N-1}$.
- characterization of B (S,P,Y0-reducibility, gen pattern) beyond the counts; decision procedure below $2^{|V|}$.
- kernel-level move identities at $T=1$ with P steps (insertions).
