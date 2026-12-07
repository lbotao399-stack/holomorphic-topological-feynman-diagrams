# Brane representatives for the threshold supermultiplet

At tree level and physical colour rank two, each of the eight odd translates of the level-24 threshold state has a relative brane representative at every holomorphic derivative bidegree and every auxiliary flavour number $k\geq1$. Their boundary classes are nonzero and indecomposable under products. The boundary multiplet is the one identified by Choi et al. The construction below lifts its two even and three odd translations through the Berezin map. [Boundary operators, §§3.1–3.2](https://arxiv.org/html/2304.10155v3#S3) · [Brane complex, §4.5](https://arxiv.org/html/2611.18539v1#S4.SS5) · [Level-24 brane representative](../threshold/README.md)

## Translation on a relative chain

Write $X_{m,n,S}$ for the coefficient of $z_1^m z_2^n\theta^S$ in the ordered superfield $C$ of the [letter algebra](../../../../code/holography/bg_words.py). The elements of $S\subseteq\{1,2,3\}$ occur in increasing order. Acting on coefficients, an odd translation $L_i$ gives zero if $i\in S$ and otherwise gives

$$
L_i X_{m,n,S}=(-1)^{\#\{j\in S:j>i\}}X_{m,n,S\cup\{i\}} .
$$

The even translations are $L_{z_1}X_{m,n,S}=(m+1)X_{m+1,n,S}$ and $L_{z_2}X_{m,n,S}=(n+1)X_{m,n+1,S}$. Extend each $L$ by the graded product rule, fixing the auxiliary endpoints. Put $h=|L|$ for its parity and restore the constant ghost $c=X_{0,0,\varnothing}$ temporarily. The single letter $A=Lc$ satisfies $Q_{\rm rel}A=0$. For a homogeneous physical word $W$, the full differential $QC=C^2$ has $QW=Q_{\rm rel}W+[c,W]$, where $[U,V]=UV-(-1)^{|U||V|}VU$. Since $[Q,L]=0$ before setting $c=0$,

$$
[Q_{\rm rel},L]W=(-1)^h[A,W].
$$

For flavour $r$, the diagonal mesons with one antifield are $MM_A^{rr}=\bar u_r A\psi_r$ and $P_A^{rr}=\bar\psi_r A u_r$, with the flavour labels of the repository. On a relative chain $v$ use

$$
J_L=\sum_{\substack{1\leq r\leq k\\\text{auxiliary flavours}}}
       \bigl(MM_A^{rr}+(-1)^h P_A^{rr}\bigr),
\qquad
\widehat L v=Lv+J_L v .
$$

Let $\Delta$ be the auxiliary BV Laplacian. On each flavour, $\Delta MM_A^{rr}=(-1)^{h+1}\operatorname{tr}A$ and $\Delta P_A^{rr}=\operatorname{tr}A$, so $\Delta J_L=0$. On a meson $e_L W e_R$ with left endpoint parity $\ell$, contracting one endpoint of $J_L$ with the meson gives

$$
[\Delta,J_L\,\cdot\,](e_LWe_R)
 =-(-1)^{h+(1+h)\ell}e_L[A,W]e_R
 =-[Q_{\rm rel},L](e_LWe_R).
$$

The two terms insert $A$ at the left and right ends of $W$. The corresponding commutator in a closed trace vanishes by graded cyclicity. Since $\Delta$ is second order, its cross-contraction with the multiplier is a derivation. Also $[\Delta,L]=0$ and $Q_{\rm rel}J_L=0$. This proves $[Q_{\rm rel}+\Delta,\widehat L]=0$ on products of any length.

The empty $P,MM$ actions give flavour commutators whose diagonal traces vanish in $J_L$. Under the empty $R$ action the two insertions give opposite copies of $R_A$. The bare word derivation commutes in the graded sense with each empty action, including the scalar Berezinian character. All terms of $J_L$ have zero flavour charge. Thus $\widehat L$ descends to the relative quotient. For two translations $L,L'$ the multiplier part of $[\widehat L,\widehat L']$ is $LJ_{L'}-(-1)^{hh'}L'J_L$. Passing through the left $\bar\psi$ supplies the sign $(-1)^h$ in $LP_{L'c}$, so the two terms cancel by $[L,L']c=0$. The five lifts satisfy all graded translation relations.

Integration sets the antifields to zero, giving $\int\widehat L v=L\int v$. Starting with the [threshold cycle](../threshold/README.md#closure-berezin-image-and-flavour-number) therefore lifts each translate with its original factor $-(2!)^k/16$ multiplying the corresponding translate of $\mathcal O_0$.

| Full one-flavour chain | Terms at antifield degrees 0 through 4 | Relative preimage terms | Differential terms before the quotient | Residual |
|---|---|---:|---:|---:|
| $\widehat L_1$ | 53, 4,043, 18,872, 22,536, 5,224 | 24,542 | 55,409 | 0 |
| $\widehat L_{z_1}$ | 165, 10,887, 41,532, 36,630, 5,664 | 40,872 | 94,071 | 0 |

## Boundary classes and products

Apply the distinct odd translations in increasing order for each subset $I\subseteq\{1,2,3\}$. The following counts are per subset. The charge of flavour $i$ is $4+\mathbf1_{i\in I}$. In the trace polynomial $-\mathcal O_0/16$, independent differentiation of traceless matrix entries and of cyclic words gives

| Number of odd translations | Subsets | Nonzero matrix-entry monomials | Monomials without scalar letters |
|---:|---:|---:|---:|
| 0 | 1 | 81 | 0 |
| 1 | 3 | 159 | 0 |
| 2 | 3 | 272 | 3 |
| 3 | 1 | 406 | 19 |

One scalar-free coefficient of the triple translate is $32$ in the stored, sorted matrix entries. The [certificate](checks.json) gives its seven variables. On the derivative-free letters $Q_{\rm rel}$ sends each two-index coefficient to a commutator of scalars and the three-index coefficient to a sum of scalar–fermion commutators. Setting the three scalars to zero therefore kills every boundary. The triple translate survives. If any translate were exact, applying the missing odd translations would make the triple exact.

The differential increases letter length by one. Traceless colour has no length-one invariant. At lengths three and five, products of the quadratic traces and at most one cubic trace span all cochains by the invariant tensors of the three-dimensional adjoint. Eliminating the traceless matrix-entry polynomials over the rationals gives

| Letter length | Cochains | Incoming rank | Outgoing rank | Cohomology |
|---:|---:|---:|---:|---:|
| 3 | 56 | 8 | 48 | 0 |
| 5 | 840 | 168 | 672 | 0 |

Every split of seven into positive lengths has an odd part below seven. The cohomology calculation thus rules out every product decomposition. The traceless projection sends positive lengths to the same lengths or to zero, so it rules out decompositions of the centred classes at $U(2)$ as well. In the rank-two traceless theory the graviton multiplet is generated at length two, which also excludes these odd-length classes from its products. [Rank computation](boundary_checks.py) · [Graviton generators, §2](https://arxiv.org/html/2304.10155v3#S2)

## Every holomorphic bidegree

For each nonempty $S$ specialize the coefficient series to $e^{|S|(z_1+z_2)}X_{0,0,S}$ and send all jets of the empty ghost to zero. On individual Taylor coefficients this specialization $E$ gives

$$
E(X_{m,n,S})=\frac{|S|^{m+n}}{m!\,n!}X_{0,0,S}.
$$

This is evaluation of the derivative-free superfield at $\theta^i\mapsto e^{z_1+z_2}\theta^i$. A split $S=S_1\sqcup S_2$ in $QC=C^2$ has $|S|=|S_1|+|S_2|$. Coefficient convolution multiplies the two exponentials, with the original ordered-subset sign. Thus $E Q_{\rm rel}=Q_{\rm rel} E$. The map preserves products, augmentation and letter length on nonzero images. Moreover $(m+1)E(X_{m+1,n,S})=|S|E(X_{m,n,S})$, and likewise for $n+1$.

Write $L_I\mathcal O_0$ for the ordered odd translate. Every term has total subset size $12+|I|$, including terms obtained by even differentiation. For $p,q\geq0$ this gives the exact specialization

$$
E\bigl(L_{z_1}^pL_{z_2}^q L_I\mathcal O_0\bigr)
  =(12+|I|)^{p+q}L_I\mathcal O_0 .
$$

Exactness or a positive-length product decomposition on the left would give the same on the right. The multiplier is a nonzero integer. Distinct triples $(I,p,q)$ have distinct five-component charges. This proves independence and product-indecomposability throughout the tower. The calculation concerns the level-24 primary and its descendants. The separate level-36 primary $\mathcal O_1$ has length nine.

Run `python3 verify.py` in this directory. The [replay](verify.py) checks the two full relative chains above and the projection of every pure odd translate. The [jet checks](jet_checks.py) include 300 letter differential identities, 420 factorial Taylor identities and 80 expanded trace polynomials under two independently chosen pairs of exponential rates.
