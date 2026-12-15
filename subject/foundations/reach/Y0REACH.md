# Reach of S, P, Y0 at a source set W (A2, last open item)

Tags: [drv] derived here; [chk] script → log in this folder; [lit] imported, source given. Text (inserted in `text/sections/s07_moves.tex` after Prop. prop:reach-y0, before prop:reach-cost): s07 Definition def:reach-w, Lemma lem:reach-states, Theorem thm:reach-w, Corollaries cor:reach-w-core, cor:reach-w, cor:reach-w-kernel, Proposition prop:reach-w-obs, Calculation calc:reach-w (block: `y0_block.tex`).

Files: `y0_lib.py` (moves, brute force, decision procedure, certificates), `y0_brute.c` (same brute force, compiled by `y0_lib.BruteC` into the temp directory), `y0_census.py` + `y0_census_run.sh` → `y0_census_*.log/json`, `y0_census_summary.log`; `y0_kernel.py` → `y0_kernel.log` (pos1), `y0_kernel_pos2.log`, `y0_kernel_zero.log`, `y0_kernel_ctrl.log`; `y0_obstructions.py` → `y0_obstructions.log`.

## 0. Setting and conventions

$G\in\mathfrak G$ (2-connected loopless multigraph, $|E|\ge2$), $W\subseteq V$. States $(G,S)$, $S_0=W$ (s07 Prop. prop:reach-y0):

$$\begin{array}{lll}
\mathrm S_v:&\deg v=2,\ |N(v)|=2,\ |V|\ge3&G\mapsto G-v+uw,\quad S\mapsto S\setminus v\ \cup\ (\{u,w\}\ \text{if}\ v\in S)\\
\mathrm P_{ef}:&e\parallel f,\ |E|\ge3&G\mapsto G-f\\
\mathrm{Y0}_v:&\deg v=3,\ |N(v)|=3,\ v\notin S&G\mapsto G-v+\{uw,wx,xu\}
\end{array}\qquad \mathcal R(W)=\{G:(G,W)\to^*B_2\}.$$

Convention (graph level): $W$ any subset; "sourced" = $\lambda^{\rm acc}_v\not\equiv0$ for generic $\lambda$ on $W$. Kernel level: $\sum_v\lambda_v=0$ (s01 Axiom ax:graph), root $v_*=nv-1$ carries $-\sum_{v\ne v_*}\lambda_v$; $\lambda_v\ne0$ exactly on $W$ forces $|W|\ne1$; $\mathcal K_\Gamma\ne0$ needs $\dim\operatorname{span}\{\lambda_v\}=H$, i.e. $|W|\ge H+1$.

Notation ($X\subseteq V$, $v\notin X$, $C$ connected; $\operatorname{Comp}(H)$ = vertex sets of components; $\mathrm{nf}(K_2):=B_2$):

$$C_X(v)\ni v,\ C_X(v)\in\operatorname{Comp}(G[X\cup v]),\qquad Q_X(v)=N(C_X(v)),\qquad G\langle X\rangle=(V\setminus X,\ \{uw:u\in Q_X(w)\}),$$

$$\mathrm{El}_W(C)\iff\big(|N(C)|\le2\ \text{or}\ (|N(C)|=3,\ C\cap W=\varnothing)\big)\ \text{and}\ \exists v\in C\ \forall C'\in\operatorname{Comp}(G[C\setminus v]):\ \mathrm{El}_W(C').$$

Tree decomposition $(\mathcal D,\mathcal B)$, bags $\mathcal B_t$; $\mathcal D_0\subseteq\mathcal D$ subtree; $\mathcal B(\mathcal D_0)=\bigcup_{t\in\mathcal D_0}\mathcal B_t$; $\operatorname{tw}=\min\max|\mathcal B_t|-1$.

## 1. Graph level

**1.1 Lemma (states).** $(G,W)\to(G',S)$ eliminating $X$; $\overline{G'}$ = simple graph of $G'$:

$$\overline{G'}=G\langle X\rangle,\qquad S=S(X)=(W\setminus X)\cup\bigcup\{N(K):K\in\operatorname{Comp}(G[X]),\ K\cap W\ne\varnothing\},$$
$$v\ \text{movable (after P)}\iff|Q_X(v)|=2\ \text{or}\ (|Q_X(v)|=3,\ C_X(v)\cap W=\varnothing),\qquad |V\setminus X|\ge2:\ X\ \text{reachable}\iff\mathrm{El}_W(K)\ \forall K\in\operatorname{Comp}(G[X]).$$

1. P keeps every $N(v)$, lowers degrees; $\mathrm S_v,\mathrm{Y0}_v$ need $\deg v=|N(v)|$; P first loses nothing; then $\deg v=|N_{G\langle X\rangle}(v)|=|Q_X(v)|$. [drv]
2. $G\langle X\cup v\rangle=G\langle X\rangle-v+\binom{Q_X(v)}2$; $C_X(v)=v\cup\bigcup\{K\in\operatorname{Comp}(G[X]):K\sim v\}$; $v\in S(X)\iff C_X(v)\cap W\ne\varnothing$; $S(X\cup v)=S(X)\setminus v\cup(Q_X(v)$ if $v\in S(X))$ = rules of $\mathrm S_v$, $\mathrm{Y0}_v$. [drv]
3. $X'\subseteq X$, $u\in K\in\operatorname{Comp}(G[X])\Rightarrow C_{X'}(u)\subseteq K$: legal orders restrict to components; last vertex $v$ of $K$: $C(v)=K$; induction on $|K|$. [drv]

[chk] `y0_census_peager.log`: explicit-P multigraph search = P-eager search, every $W$, all 721 atlas graphs with $|V|\le8$: 170792/170792 instances agree. `y0_census_states.log`: reachable simple quotients (explicit S, P, Y0) $=\{G\langle X\rangle:\mathrm{El}_W(K)\ \forall K\}$, $|V|\le8$, $W\in\{\varnothing,\text{biv},V,\text{all pairs}\}$: 21178/21178 instances equal (1012039 quotients).

**1.2 Theorem (reach at a source set).** $G\in\mathfrak G$, $W\subseteq V$:

$$\boxed{\begin{aligned}
G\in\mathcal R(W)&\iff\exists a\ne b\ \forall C\in\operatorname{Comp}(G-a-b):\ \mathrm{El}_W(C)&&\text{(recursion)}\\
&\iff\exists(\mathcal D,\mathcal B),\ \mathcal D_0:\ |\mathcal B_t|\le4,\ |\mathcal B_t|\le3\ (t\in\mathcal D_0),\ W\subseteq\mathcal B(\mathcal D_0)&&\text{(decomposition)}\\
&\iff\exists Z\subseteq V\setminus W:\ \mathrm{El}_W(K)\ \forall K\in\operatorname{Comp}(G[Z]),\ \mathrm{nf}(G\langle Z\rangle)=B_2&&\text{(torso)}
\end{aligned}}$$

Proof [drv]:
1. Recursion: 1.1 with $X=V\setminus\{a,b\}$.
2. ⇒ decomposition: legal order; node $v$: $\mathcal B_v=v\cup Q(v)$; parent $p(v)$ = first eliminated vertex of $Q(v)$, else root $r$, $\mathcal B_r=\{a,b\}$. $C(p(v))\supseteq C(v)\cup p(v)$ ⇒ $y\in Q(v)\setminus p(v)\Rightarrow y\in Q(p(v))$: nodes containing $y$ connected. Edge $xy$, $x$ first: $y\in Q(x)$. $\mathcal D_0=r\cup A$, $A=\{v:C(v)\cap W\ne\varnothing\}$: $|Q(v)|=2$ on $A$ (1.1: $v$ sourced, Y0 forbidden), $p(A)\subseteq A\cup r$, $w\in C(w)$.
3. ⇐ decomposition: root $r\in\mathcal D_0$; $\mathrm{top}(x)$ = node of $x$ nearest $r$; eliminate in post-order of top. $V_t=\{x:\mathrm{top}(x)\in\mathcal D_t\}$. An edge leaving $V_t$ is covered inside $\mathcal D_t$, so its outer end lies in $\mathcal B_t\cap\mathcal B_{\mathrm{par}(t)}$ and is eliminated later ⇒ $C(x)\subseteq V_t$, $Q(x)\subseteq\mathcal B_t\setminus x$. $t\notin\mathcal D_0$ ⇒ $\mathcal D_t\cap\mathcal D_0=\varnothing$ ⇒ $V_t\cap W=\varnothing$. Y0 keeps $\mathfrak G$; $\delta\ge2$ at $|V|\ge3$ ⇒ each step legal until $|V|=2$.
4. ⇒ torso: $Z=V\setminus(A\cup\{a,b\})$, $Z\cap W=\varnothing$ ($w\in C(w)$). $u\in C(v)$, $u\in A\Rightarrow v\in A$ ⇒ $C(v)\subseteq Z$ for $v\in Z$. $v\in A\Rightarrow Q(v)\subseteq A\cup\{a,b\}$. Reorder: $Z$ first (original relative order), then $A$: every $C(v)$ unchanged ⇒ legal; after $Z$ only S ⇒ $\mathrm{nf}(G\langle Z\rangle)=B_2$ (s07 Thm. thm:reach-nf). ⇐: eliminate $Z$ (W-free, legal), then S, P (legal for every $S$).

**1.3 Decision procedure and cost.** Evaluate the recursion with memo on $C$ (bitmask).
$\mathrm{El}_W$ is called on sets $C$ with $|N(C)|\le3$, $C\in\operatorname{Comp}(G-N(C))$: at most $|V|\sum_{k\le3}\binom{|V|}k=O(|V|^4)$ sets; per set $\le|V|$ choices of $v$, components $O(|V|+|E|)$:

$$\boxed{\ \text{time}\ O\big(|V|^5(|V|+|E|)\big);\qquad |E(\overline G)|>3|V|-6\Rightarrow G\notin\mathcal R(W),\ \text{else}\ O(|V|^6)\ }$$

(edges counted at the first-eliminated end, $\le3$ each, last three vertices $\le3$). Exhaustive search over move sequences: $\le2^{|V|}$ states (1.1). Implementation: `y0_lib.Reach` (direct recursion), `y0_lib.ReachDAG` (W-independent part precomputed per graph; same recursion). Certificates (`y0_lib.certificate`, every positive census instance): replay of the order with explicit sources; elimination-tree decomposition checked (cover, edges, running intersection), width ≤ 3, $\mathcal D_0$ connected with bags ≤ 3 covering $W$; torso form: $Z$ eliminated first, then S only reaches $B_2$.

**1.4 Corollary (core sets).** $\mathcal C$ closed under S, P, $\mathrm{nf}(K_2):=B_2$: $(G,W)\to^*\mathcal C\iff\exists X,|V\setminus X|\ge2:\ \mathrm{El}_W(K)\ \forall K\in\operatorname{Comp}(G[X]),\ \mathrm{nf}(G\langle X\rangle)\in\mathcal C$. [drv: 1.1 + s07 Thm. thm:reach; decision by enumeration of $X$, $\le2^{|V|}$]

**1.5 Corollary (patterns, cores, rooted minors).** $(H,W_H)\preceq_W(G,W)$: minor with branch sets $B_h$, $B_h\cap W\ne\varnothing$ for $h\in W_H$; $\mathrm{dp}_G(u,w)$ = max number of internally disjoint $u$–$w$ paths.

$$\begin{gathered}
\mathcal R(\varnothing)=\{\operatorname{tw}\le3\},\quad\mathcal R(V)=\{\operatorname{tw}\le2\}=\{\mathrm{nf}=B_2\},\quad W\subseteq W'\Rightarrow\mathcal R(W')\subseteq\mathcal R(W),\\
\mathrm{nf}(G)=B_2\Rightarrow G\in\mathcal R(W)\ \forall W,\quad G\in\mathcal R(W)\Rightarrow\operatorname{tw}(\mathrm{nf}(G))\le3,\quad G\in\mathcal R(\varnothing)\iff\mathrm{nf}(G)\in\mathcal R(\varnothing),\\
G\in\mathcal R(W),\ (H,W_H)\preceq_W(G,W),\ H\in\mathfrak G\Rightarrow H\in\mathcal R(W_H),\\
G\in\mathcal R(W)\Rightarrow(K_4,V(K_4))\not\preceq_W(G,W),\quad\operatorname{tw}\big(G+\{uw:u,w\in W,\ \mathrm{dp}_G(u,w)\ge3\}\big)\le3.
\end{gathered}$$

1. $W=\varnothing$: $\mathcal D_0=\varnothing$. $W=V$: an edge covered at $t\notin\mathcal D_0$ is covered at the $\mathcal D_0$-node nearest $t$ ⇒ $\mathcal D_0$ is a width-2 decomposition; s07 Prop. prop:sourced-sp. [drv]
2. S/P legal for every $S$ (s07 Thm. thm:reach); S = contraction, P = deletion ⇒ $\mathrm{nf}(G)\preceq G$; tw minor-monotone. [drv]
3. Rooted minors: $\mathcal B'_t=\{h:B_h\cap\mathcal B_t\ne\varnothing\}$ keeps width, bag sizes, $W_H\subseteq\mathcal B'(\mathcal D_0)$; $K_4\notin\mathcal R(V(K_4))$. [drv]
4. $u,w\in W$ in no common $\mathcal D_0$-bag: nearest $t_u\ne t_w$ in $\mathcal D_0$, $t'$ next to $t_u$ on the path: $\mathcal B_{t_u}\cap\mathcal B_{t'}\not\ni u,w$ separates $u$ from $w$, size $\le2$. [drv]

[lit] $\operatorname{tw}\le3\iff$ no minor $K_5$, $K_{2,2,2}$, $V_8$, $C_5\times K_2$ (Arnborg, Proskurowski, Corneil, Discrete Math. 80 (1990) 1–19, main theorem; Satyanarayana–Tung, Networks 20 (1990)). Checked here: the four graphs are outside $\mathcal R(\varnothing)$ and minimal (`y0_obstructions.log`). $\mathcal R(\varnothing)$ = reach of S, P, Y0, Y1 at every $W$ (graph level: Y without source condition) ⇒ s07 Calc. calc:reach last row.

**1.6 Proposition (obstructions).** [drv, chk `y0_obstructions.log`]

| $(G,W)$ | $\operatorname{tw}$ | $W$-rooted $K_4$ | dp-completion tw ≤ 3 | $\in\mathcal R(W)$ | reason |
|---|---|---|---|---|---|
| $K_4$, $W=V$ | 3 | yes | yes | no | fully sourced, not SP |
| $K_5^-=K_5-34$, $W=\{3,4\}$ | 3 | no | no ($\mathrm{dp}(3,4)=3$, $K_5^-+34=K_5$) | no | $3,4$ sourced degree 3; $0,1,2$ degree 4: no move |
| $K_5^+=K_5^-+\{05,45\}$, $W=\{3,5\}$ | 3 | no | yes ($\mathrm{dp}(3,5)=2$) | no | only $\mathrm S_5$ → $(K_5^-,\{0,3,4\})$, no move |
| $K_{2,2,2}$, $W=\varnothing$ | 4 | – | – | no | 4-regular, planar; S, P, Δ→Y, Y→Δ reduce it in 6 moves |
| $C_5\times K_2$, $W=\varnothing$ | 4 | – | – | no | planar; S, P, Δ→Y, Y→Δ reduce it in 10 moves |
| D3n3-2,4,5,14,15, $W$ = 4 marks | 3 | yes | yes | no | same core $K_4$, same $|W|$ as D3n3-3 ($\in\mathcal R$) |

Minimal rooted obstructions (every one-step rooted minor in $\hat{\mathcal R}$; $\hat{\mathcal R}(W)$ = recursion on all graphs, $=\mathcal R(W)$ on $\mathfrak G$), all connected graphs $|V|\le7$, every $W$: 11, all 2-connected:

| # | $|V|,|E|$ | $G$ (edges) | $W$ | tw |
|---|---|---|---|---|
| 1 | 4, 6 | $K_4$ | $V$ | 3 |
| 2 | 5, 8 | $K_4[0134]$ + path $3\,2\,4$ | $\{0,1,2\}$ | 3 |
| 3 | 5, 8 | $W_4$, hub 4, rim $0123$ | rim | 3 |
| 4 | 5, 9 | $K_5-02$ | $\{0,2\}$ | 3 |
| 5 | 5, 10 | $K_5$ | $\varnothing$ | 4 |
| 6 | 6, 10 | $K_4[0234]$ + paths $2\,1\,3$, $0\,5\,4$ | $\{1,5\}$ | 3 |
| 7 | 6, 10 | $W_4$, hub 5, rim $0123$ + path $0\,4\,3$ | $\{1,2,4\}$ | 3 |
| 8 | 6, 11 | $K_{2,2,2}-13$ (non-edges $03,12,45$) | $\{1,3\}$ | 3 |
| 9 | 6, 12 | $K_{2,2,2}$ | $\varnothing$ | 4 |
| 10 | 7, 9 | $K_4[0134]$, edges $13,34,40$ subdivided by $2,5,6$ | $\{2,5,6\}$ | 3 |
| 11 | 7, 12 | $W_4$, hub 4, rim $0123$ + paths $1\,5\,2$, $0\,6\,3$ | $\{5,6\}$ | 3 |

All 2-connected; all planar except #5; edge lists and graph6 in `y0_obstructions.log`.

Beyond $|V|\le7$ (minimality checked directly): $(V_8-e,\partial e)$, $(C_5\times K_2-e,\partial e)$, both edge orbits each, $\mathrm{dp}(\partial e)=2$. Minimal pairs: $G-e\in\hat{\mathcal R}(W)\Rightarrow\operatorname{tw}(G)\le4$.

Consequences: neither $\operatorname{tw}\le3$, nor $W$-rooted $K_4$-freeness, nor the dp-completion, nor ($\mathrm{nf}(G)$, $|W|$) decides $\mathcal R(W)$; the Epifanov / Truemper / Feo–Provan Δ–Y theory (Δ→Y allowed; Feo–Provan, Oper. Res. 41 (1993) 572–582, abstract: two-terminal planar graphs reduce to an edge by series, parallel, Δ–Y) gives a strictly larger class ($K_{2,2,2}$, $C_5\times K_2$); $\hat{\mathcal R}$ is $\preceq_W$-closed; complete list of minimal excluded pairs: open.

## 2. Kernel level

**2.1 Corollary.** $T=0$, $\Gamma\in\mathcal G_{H,0}(n)$, $\operatorname{supp}\lambda\subseteq W$, $\Gamma\in\mathcal R(W)$, legal sequence of 1.2 then P on $B_2$ ($\Gamma'$ = one edge):

$$\boxed{\ \mathcal K_\Gamma(\lambda;0)=o\int_\Delta J(\xi;\lambda)\,d\xi\in\mathbb Q[\lambda]_{Hn},\qquad J=\det\frac{\partial\ell_\Gamma}{\partial\xi}\ }$$

1. $\lambda^{\rm acc}_v\in\operatorname{span}\{\lambda_x:x\in C_X(v)\cap W\}$ (transfers only through S at sourced vertices) ⇒ $v\notin S(X)\Rightarrow\lambda^{\rm acc}_v\equiv0$ at every $\mathrm{Y0}_v$. [drv]
2. s07 Prop. prop:reach-identities (eq:reach-kernel), $N-1=Hn$, $N'-1=0=H\cdot0$; $n'=0$: $F(\xi,\lambda)$ linear in $\lambda$, polynomial in $\xi$; Dirichlet integrals rational. [drv]
3. Period level: $\mathrm{Y0}_v$ is an identity of $I_q$ only on $\sum_{e\ni v}\alpha_e=q$ (eq:reach-period); the graph-level moves carry no exponent condition; the kernel identity uses the fibre route (no exponent condition, $T=0$). [lit s07]

Contrapositive: $\mathcal K_\Gamma(\lambda;0)\notin\mathbb Q[\lambda]$ (e.g. a $\zeta_3$ term at rational $\lambda$) ⇒ $\Gamma\notin\mathcal R(\operatorname{supp}\lambda)$.

[chk] Nonzero values, `y0_kernel.log` (part pos1) + `y0_kernel_pos2.log` (pos2): 12/12 exact EQUAL, 12 non-SP graphs, every plan uses Y0; evaluator route scalar-periods (exact):

| graph | $W$ | #Y0 | $\mathcal K$ |
|---|---|---|---|
| D2n3-1 | $\{0,1,4\}$ | 1 | $-125/9$ |
| D2n4-1 | $\{2,4,5\}$ | 3 | $-125/6912$ |
| D2n4-3 | $\{0,3,5\}$ | 3 | $-1/135$ |
| D2n4-4 | $\{0,1,3\}$ | 3 | $243/640$ |
| D2n4-5 | $\{0,4,5\}$ | 1 | $-3/1280$ |
| D2n4-8 | $\{0,1,2\}$ | 3 | $28561/13824$ |
| D2n4-12 | $\{0,1,2,5\}$ | 1 | $-71/540$ |
| D2n5-2 | $\{2,4,6\}$ | 2 | $8/405$ |
| D2n5-10 | $\{0,4,5\}$ | 2 | $-4096/6075$ |
| D2n5-15 | $\{0,3,6\}$ | 1 | $6/25$ |
| D2n5-21 | $\{0,1,5\}$ | 4 | $-1/10800$ |
| D2n5-64 | $\{0,2,5\}$ | 4 | $-3/800$ |

Same runs, candidates whose exact value is 0: 151 + 190 (graph, $W$) pairs from (2,4), (2,5), $K_{\rm moves}=0$ on all. Skipped (not compared): no exact evaluator value within 30 s (23 + 2), polynomial density over 10 s (18 + 65).
Value 0, `y0_kernel_zero.log` (part zero): 20/20 EQUAL on 20 further non-SP graphs, every plan uses Y0, evaluator route zero-polynomial (exact 0), $W\in\mathcal R(W)$, $|W|\ge H+1$: D3n3-2, D3n3-3, D3n3-4, D3n3-5, D3n3-14, D3n3-15, D3n4-3, D3n4-4, D3n4-7, D3n4-8, D3n4-10, D3n4-11, D4n3-2, D4n3-4, D4n3-7, D4n3-12, D4n3-22, D4n3-24, D5n3-7, D5n3-40; 38 graphs skipped (density over 15 s, listed in the log).
Total: 32 distinct non-SP graphs compared exactly, 0 disagreements. Selection depends on the time caps (TIME_CAP 10 s, evaluator wall 30 s), so a replay can pick other $(W,\lambda)$; the check is the agreement. Peak RSS / wall: pos1 946 MB / 341 s, pos2 1217 MB / 925 s, zero 1341 MB / 616 s, ctrl 423 MB / 35 s.
Moves route: `explore/circuit-general/atlas/polyreduce.py` FullReduction (read-only import), plan = decision-procedure order, pointwise density = `htk.brute.density` at 2 rational points per case; reference: `subject/evaluator/evaluate.py` (read-only), exact.
Control `y0_kernel_ctrl.log`: (Γ, W) ∉ R(W), plan from the brute force with the source condition dropped (Y at sourced degree-3 vertices), density computed with the source of the eliminated vertex dropped: 13/14 WRONG, pointwise Kirchhoff fails (0/2) in all 14. The evaluator values carry $\zeta_3$ ($\zeta_5$) terms, e.g. D2n4-1, $W=V$: $-\tfrac{298722859}{172800}-\tfrac{2106467}{450}\zeta_3+\tfrac{21230}{3}\zeta_5$ vs 0; D3n3-2, $W$ = biv: $\tfrac{2080}{7}-\tfrac{5120}{21}\zeta_3$ vs 0; D2n3-1, $W=V$: $\tfrac{2267}{288}$ vs $-\tfrac{39}{4}$. The one EQUAL case is D3n3-14 (both 0). Consistent with 2.1 (contrapositive): irrational values only outside $\mathcal R(\operatorname{supp}\lambda)$.

## 3. Census (Calculation calc:reach-w)

`y0_census_summary.log` (aggregates `y0_census_D*.json`); $\#$: pairs $(\Gamma,W)$, $|W|\le3$, weighted by $\mathrm{Aut}$-orbit size; brute = exhaustive search (`y0_brute.c`), dp = `ReachDAG`; cert = every positive instance certified:

| (D,n) | $|\mathcal G|$ | $|\mathrm{SP}|$ | $|\mathcal R(\varnothing)|$ | $|\mathcal R(\mathrm{biv})|$ | $|\mathcal R(\mathrm{biv})\setminus\mathrm{SP}|$ | $\#$ | $\#\mathcal R(W)$ | $\#\mathcal R(\varnothing)\setminus\mathcal R(W)$ | brute ≠ dp | cert |
|---|---|---|---|---|---|---|---|---|---|---|
| (2,3) | 3 | 2 | 3 | 3 | 1 | 78 | 78 | 0 | 0 | True |
| (2,4) | 13 | 5 | 13 | 13 | 8 | 546 | 536 | 10 | 0 | True |
| (2,5) | 70 | 12 | 70 | 62 | 50 | 4480 | 4003 | 477 | 0 | True |
| (2,6) | 608 | 39 | 576 | 426 | 387 | 56544 | 42244 | 11324 | 0 | True |
| (2,7) | 7222 | 136 | 6097 | 3524 | 3388 | 938860 | 536679 | 255931 | 0 | True |
| (3,3) | 16 | 10 | 16 | 11 | 1 | 1488 | 1478 | 10 | 0 | True |
| (3,4) | 230 | 66 | 230 | 77 | 11 | 40480 | 36591 | 3889 | 0 | True |
| (3,5) | 6856 | 618 | 6763 | 780 | 162 | 2049944 | 1475772 | 546365 | 0 | True |
| (4,3) | 42 | 22 | 42 | 23 | 1 | 9744 | 9492 | 252 | 0 | True |
| (4,4) | 1798 | 317 | 1798 | 338 | 21 | 845060 | 691279 | 153781 | 0 | True |
| (5,3) | 116 | 60 | 116 | 61 | 1 | 54520 | 52234 | 2286 | 0 | True |
| (6,3) | 242 | 111 | 242 | 112 | 1 | 201828 | 189584 | 12244 | 0 | True |

$n\le2$ (all $D\le6$): $\mathcal R(W)$ for every $W$, $|W|\le3$, 0 disagreements.
Totals (all 22 columns; $|W|\le3$, biv, $V$): 4240776 instances, 3049570 positive, 0 disagreements, 3049570 certificates; 1174694414 brute-force states. Python brute force (`brute_simple`) = C brute force (result and state count) on 908987/908987 orbits ($|V|\le10$); reference recursion `Reach` = `ReachDAG` on 1011256/1011256 orbits; $\mathcal R(V)=\mathrm{SP}$ on 17236/17236 graphs.
$|\mathcal G|-|\mathcal R(\varnothing)|$ ($\operatorname{tw}\ge4$): 32 at (2,6) (nf cores $(7,12)$ 13, $(6,11)$ 10, $(8,13)$ 6, $K_5$ 3), 1125 at (2,7) (nf cores $(8,14)$ 366, $(7,13)$ 298, $(7,12)$ 146, $(6,11)$ 107, $(9,15)$ 88, $(6,12)$ 51, $(8,13)$ 40, $K_5$ 21, $K_{2,2,2}$ 8), 93 at (3,5) (nf $=V_8$, all), 0 elsewhere.
$\mathcal R(\mathrm{biv})\setminus\mathrm{SP}$ cores at $n=3$ and (3,4), (4,4): $K_4$ only.

A2 rows reproduced (W = bivalent): $|\mathrm B\setminus\mathrm{SP}|=1,11,1,1,1$ at $(3,3),(3,4),(4,3),(5,3),(6,3)$; $|\mathrm B|$ = s07 Calc. calc:reach at all 9 columns; $(2,6)$: 32 graphs outside $\mathcal R(\varnothing)$ = $\operatorname{tw}\ge4$ = "irreducible by S, P, Y0, Y1".

## 4. Replay

```
cd REPO
export PATH=/Users/libotao/MinerU/.venv/bin:$PATH PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:code
zsh subject/foundations/reach/y0_census_run.sh                                   # all shards, peager, states, summary
for p in pos1 pos2 zero ctrl; do python3 subject/atlas/guard.py --rss 1500 --wall 1200 -- python3 subject/foundations/reach/y0_kernel.py $p; done
python3 subject/atlas/guard.py --rss 1000 --wall 1200 -- python3 subject/foundations/reach/y0_obstructions.py
```

Peak RSS / wall (guard): census shards ≤ 154 MB, longest shard (4,4) 0:900 1183 s at load average ~20 (split 900:1350, 1350:1798 in the replay script, 59 s / 55 s); (6,3) 224 s; (2,7) 190 + 161 s; (3,5) 127 + 102 + 108 s; peager 40 s, states 58 s; obstructions 16 s, 131 MB. Kernel parts: §2.

## 5. Status

| item | status |
|---|---|
| 1.1, 1.2, 1.3, 1.4, 1.5 | proved [drv]; census 0 disagreements |
| 1.6 | proved by hand (first three rows, $K_{2,2,2}$); remaining rows computed |
| 2.1 | proved from s07 Prop. prop:reach-identities; checked exactly |
| open | finiteness / explicit list of minimal rooted obstructions beyond $|V|\le7$; linear-time decision (MSO/Courcelle route not carried out); $T=1$ kernel route |
