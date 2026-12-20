# Semi-chiral operators at large rank

Independent AI review of [Budzik et al., arXiv:2306.01039v2](https://arxiv.org/pdf/2306.01039v2), 3 September 2024. The MAP uses earlier equation numbers. Here the references are to the printed v2 pages.

| MAP | Source | Result |
|---|---|---|
| 22 | pp. 25–27, 60–61 | [Qualified](bootstrap.md). Two independent one-loop coefficients and unique continuation through three loops in the translation-covariant open-adjoint formulation. The quantifier in (3.41) on relative invariants alone is weaker. |
| 28 | p. 42, (5.20)–(5.21) | Adjacent-pair structure reproduced. Coefficient disagreement with (5.21) in the normalization of (C.3–4) followed by the specified planar scaling. |
| 29 | pp. 42–43 | The stated planar single-trace $SU(N)$ survivors follow. The intermediate target of $B_n$ is a derivative of $C_{n-1}$. |
| 34 | pp. 49–50, (7.9)–(7.12) | Disagreement. The $U(1)$ sector contributes the entire $A_1$ tower. Its index cancels mixed derivatives of $\mathrm{Tr}\,c$. |

Run these two commands from this directory with SymPy 1.14. The concatenated output is [checks.log](checks.log).

~~~sh
python3 -B planar.py
python3 -B bootstrap.py
~~~

## Stable tree input

Use (3.5), (3.9) and the ordinary traces of (5.19). Here $b$ is even and $c$ odd. At each fixed weight take stable rank and the single-trace part. In §5.1 the Loday–Quillen–Tsygan and Hochschild–Kostant–Rosenberg identifications and the Connes differential are external inputs. The scalar constants split by evaluation at zero. The radial contraction of a positive-weight closed form divided by its weight is a primitive, so only constants occur at negative powers of $u$. They are removed in relative cohomology.

One detail of the $u^0$ quotient matters. In positive $\varepsilon$-weight $n$, the two terms of a form are $f(d\varepsilon)^n$ and $\varepsilon g(d\varepsilon)^{n-1}$, with $f,g$ forms in the two $z$ directions. Modulo the image of $d$,

$$
d\!\left(\varepsilon f(d\varepsilon)^{n-1}\right)
=f(d\varepsilon)^n-\varepsilon(d_z f)(d\varepsilon)^{n-1}.
$$

This eliminates the first term. An exact form with only the second term vanishes by applying $d$ again. Thus $g$ has degrees zero, one **and two**. Equation (5.17) as printed omits the positive-weight $\varepsilon dz^1dz^2(d\varepsilon)^{n-1}$ family used in (5.19). At weight zero, functions modulo constants and one-forms modulo exact one-forms remain. The latter identify with two-forms by $d_z$. The stable relative generators are therefore

$$
A_n=\mathrm{Tr}\,b^n\ (n\ge1),\qquad
B_{n,\alpha}=\mathrm{Tr}\,b^n\partial_\alpha c\ (n\ge1),\qquad
C_n=\mathrm{Tr}\,b^n\partial_\alpha c\,\partial^\alpha c\ (n\ge0),
$$

with all their jets and the strictly positive jets of $\mathrm{Tr}\,c$. Removing the central summand removes $A_1$ and its jets and all jets of $\mathrm{Tr}\,c$.

## Row 28. Adjacent colour contraction

The trace metric of (3.20) is $\mathrm{Tr}(t_A t_B)=-\delta_{AB}/2$. With the supplied adjoint metric, contraction over the internal colour label $E$ in two cubic vertices gives

$$
\begin{aligned}
Q_1(b_A b_B)
&=-\left(f_{ADE} f_{BC}{}^E+f_{BDE} f_{AC}{}^E\right)
(\partial_\alpha b^D)(\partial^\alpha c^C),\\
Q_1(b_A c_B)
&=f_{ADE}f_{BC}{}^E(\partial_\alpha c^C)(\partial^\alpha c^D).
\end{aligned}
$$

These are the two ordered colour chains of the triangle, with the scalar kernel fixed by (C.3–4). For $SU(2)$, $f_{ADE}f_{BC}{}^E=\delta_{AB}\delta_{DC}-\delta_{AC}\delta_{DB}$ checks both signs. The [canon](../../foundations/text/sections/s10_worked.tex), equation labelled bps-Qn, supplies the same two-vertex chain and determinant. The pure theory has the single odd coordinate of (3.12).

For any matrix $X$, completeness gives $t_E X t^E=-\mathrm{Tr}(X)1/2+X/(2N)$. Hence

$$
[t_D,t_E][t_C,t^E]
=\frac N2 t_Dt_C+\frac12\mathrm{Tr}(t_Dt_C)1.
$$

In the trace with two intervening words, the same expansion has one factor $N$ only when one of these words is empty. Keep the planar one-trace contribution. The interaction weight $N$ and propagator weight $N^{-1}$ on p. 42 give $N^2N^{-3}=N^{-1}$. An overall single-trace weight cancels between input and output. For length two the single unordered pair has two equal terms by the displayed identity. For length $n>2$ there are $n$ cyclic neighbours.

For $m=n-2$ and positions $0\le i\le m$, write the ordered traces as

$$
T_i=\mathrm{Tr}\left(b^i\partial_\alpha b\,b^{m-i}\partial^\alpha c\right).
$$

Then the planar image before passing to tree cohomology is $-n(T_0+T_m)/2$. The relative rule $Q_0\partial_\alpha b=[\partial_\alpha c,b]$ gives, for $0\le i<m$,

$$
\begin{aligned}
Q_0\mathrm{Tr}\left(b^i\partial_\alpha b\,b^{m-1-i}\partial^\alpha b\right)
&=T_{i+1}+T_{m-1-i}-T_i-T_{m-i},\\
\partial_\alpha B_{n-1}^\alpha
&=\sum_{\substack{0\le i\le m\\\mathrm{positions}}}T_i.
\end{aligned}
$$

Thus the symmetric pairs $T_i+T_{m-i}$ coincide in tree cohomology, including the tautological $m=0$ case. Writing $d_1$ for the induced planar differential,

$$
d_1 A_n=-\frac{n}{n-1}\partial_\alpha B_{n-1}^\alpha,\qquad n\ge2 .
$$

In particular (C.3) gives $-4$ for the raw $SU(2)$ ratio on $A_2$, and the all-rank colour contraction gives $-2N$ before the loop factor. The planar coefficient at $n=2$ is $-2$. Equation (5.21) gives $+4$. A common factor $-2$ beyond the specified scaling would be required. No such factor has been applied.

## Row 29. Nonvanishing of the second arrow

The odd vector field $\tilde\xi_\gamma$ of (3.14) sends $b$ to $\partial_\gamma c$ and $c$ to zero. It supercommutes with the graph differential. Varying a paired $bb$ gives the sum of the two endpoint derivatives of a difference kernel, hence zero. Varying the integrated cubic interaction gives the integral of a total derivative since

$$
\mathrm{Tr}\,(\partial_\gamma c)[c,c]
=\frac13\partial_\gamma\mathrm{Tr}\,c[c,c].
$$

This argument uses translation invariance and vanishing boundary terms. The [triangle currents](../../../sources/LLC_main.tex) at lines 2323–2343 give an independent check. The spoke at the differentiated ghost carries $r_1p+(1-r_2)q$ for endpoint momenta $p,q$. The means of $r_1,1-r_2$ on the simplex are $1/3,2/3$. The two orientations exchange them. The code computes both ends and every internal pair directly.

For the traces of (5.19), differentiating every occurrence of $b$ gives $\tilde\xi_\gamma A_{n+1}=(n+1)B_{n,\gamma}$. Moving a first derivative of $c$ through $b$ changes each trace by a tree boundary by (5.18). Graded cyclicity of the two odd factors then gives

$$
\begin{aligned}
[\tilde\xi_\gamma B_n^\alpha]&=\frac n2\delta_\gamma{}^\alpha[C_{n-1}],\\
d_1 B_{n,\gamma}
&=-\frac1{n+1}\tilde\xi_\gamma d_1 A_{n+1}
=\frac12\partial_\gamma C_{n-1},\\
d_1 C_n&=0.
\end{aligned}
$$

The last equality holds on the tree page because the single-trace group with three ghosts vanishes. The $b$-count in (3.44–45) rules out the target $C_n$ stated below (5.21).

For $n\ge1$, the derivative module on $A_{n+1},(B_{n,1},B_{n,2}),C_{n-1}$ uses the polynomial ring $\mathbb C[\partial_1,\partial_2]$. The first arrow is a nonzero multiple of $(-\partial_2,\partial_1)^{\rm T}$ and the second a nonzero multiple of $(\partial_1,\partial_2)$. Coprimality gives injectivity, exactness in the middle and cokernel $\mathbb C[\partial_1,\partial_2]/(\partial_1,\partial_2)=\mathbb C$. Thus the $SU(N)$ planar single-trace survivors are exactly $C_n$ for $n\ge0$. This calculation concerns the single-trace differential. It does not assume that the order-one two-trace merger on p. 42 vanishes.

## Row 34. The central summand

For $U(N)$, the single letters $\mathrm{Tr}\,b$ and the positive derivatives of $\mathrm{Tr}\,c$ are central. All their jets are closed. A tree boundary cannot have length one, and $Q_1$ preserves length and vanishes on length one. At $x=pq$, the separate signed characters are

$$
\begin{aligned}
C_n\ (n\ge0)&:\quad \frac{pq}{1-pq},\\
A_1\text{ and its jets}&:\quad \frac{pq}{(1-p)(1-q)},\\
\text{positive jets of }\mathrm{Tr}\,c&:\quad 1-\frac1{(1-p)(1-q)}.
\end{aligned}
$$

Their sum is $\frac{pq}{1-pq}-\frac p{1-p}-\frac q{1-q}$ as in (7.9). At weight $pq$ the classes $C_0,A_1,\partial_1\partial_2\mathrm{Tr}\,c$ have signed dimension $2-1=1$. At $p^2q$ the two classes $\partial_1 A_1,\partial_1^2\partial_2\mathrm{Tr}\,c$ have signed dimension $1-1=0$.

Signed by canon_review, AI reviewer.
