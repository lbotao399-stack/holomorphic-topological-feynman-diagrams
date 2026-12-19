# Twisted D8 stacks and the type IIA Ramond–Ramond phase

**Local result [P+C].** For $N$ coincident D8-branes retain the full
$\mathfrak{gl}_N$ gauge algebra with $\kappa_{\mathfrak g}=\operatorname{tr}$
in the defining representation. In the [nine-dimensional theory](../../../../papers/unified/sections/s17n_nine.tex)
on $\mathbb C^4\times\mathbb R$, the local quantum master equation
through $\hbar^2$ has a solution at **every rank**. The order-$\hbar$
coupling is the transgression of the following quintic in a matrix $X$.

$$
\boxed{\displaystyle
a_{\mathscr P}\mathscr P(X)
=\frac{\pm1}{3840\pi^4}
\left(N\operatorname{tr} X^5
-5\operatorname{tr}X\,\operatorname{tr}X^4
+10\operatorname{tr}X^2\,\operatorname{tr}X^3\right).}
$$

Here $\mathscr P$ is the symmetric polarization of the parenthesis.
For $N\ge3$ these two signs exhaust the solutions **within the single-
and double-trace quintics**. The single trace alone works through this
order exactly for $N=1,2$, with arbitrary coefficient, including every
central leg. Restricting the field to $\mathfrak{sl}_N$ changes the
internal propagator and the conclusion.

- [Theta sum for every positive even holomorphic dimension](cartan.md)
- [Uniqueness and several stacks](stacks.md)
- [All invariant quintics at every rank](quintics.md)
- [Independent calculation from the type IIA phase](phase.md)
- [All-loop heat sign](../../../foundations/bv/heat/README.md) and [dimension restriction](../../../foundations/bv/heat/unitary.md)
- [Semisimple obstruction for arbitrary translation-invariant local counterterms](../../../foundations/bv/heat/semisimple.md)
- [Local primitive](primitive.json) and [replay](replay.log)

## The equation with the original signs

Use the odd gauge superfield $\mathbf A$ of the [original action](../../ninedim/NINEDIM.md).
In the coordinate frame $z^1,\ldots,z^4$, the indices $i,j,k,l$ run
from 1 to 4 and $\varepsilon^{1234}=1$. The interaction in the weight
$e^{S/\hbar}$ is $S=S_{\rm cl}+\hbar J_1+\hbar^2 I_2$ through this order,

$$
J_1=a_{\mathscr P}\int d^4z\wedge
\varepsilon^{ijkl}\mathscr P(\mathbf A,\partial_i\mathbf A,
\partial_j\mathbf A,\partial_k\mathbf A,\partial_l\mathbf A).
$$

On a wave $x_v=X_v e^{p_v\cdot z}$, $v$ labels an external leg,
$p_v$ its momentum covector and $[1234]=\det(p_1,p_2,p_3,p_4)$.
Use the paper's unnormalized alternation, the Chevalley–Eilenberg
differential $\delta_{\rm CE}$ and the polarized bracket. Momentum is
conserved. Invariance of $\mathscr P$ and integration by parts give

$$
j_{\mathscr P}=120[1234]\mathscr P(X_0,\ldots,X_4),
\qquad \delta_{\rm CE}j_{\mathscr P}=0,
\qquad \mathscr Q^{\rm g}_{\mathscr P}
=\tfrac{1}{2}\{j_{\mathscr P},j_{\mathscr P}\}_{\mathfrak{gl}_N}.
$$

Indeed the derivative of a commutator distributes over its two inputs.
For any four specified differentiated slots the residual sum acts on
the polarization by simultaneous adjoint action, with total derivatives
removed. Its coefficient vanishes by invariance. Equivalently this is
the descent of $\mathscr P(F)$ for the curvature $F$.

The four-theta sum $o'$ and the two signs are those of
[the original assembly](../D8.md) and [the heat calculation](../../ninedim/NINEDIM.md).
The product $\varsigma_{\rm b}\varsigma_{\rm h}=1$ of the bracket and
heat signs fixes the equation for the seven-linear counterterm $i_2$,

$$
\delta_{\rm CE}i_2
=a_{\mathscr P}^2\mathscr Q^{\rm g}_{\mathscr P}
+\frac{o'}{1024\pi^8}
=\frac{1}{1024\pi^8}\left(o'+
\frac{\mathscr Q^{\rm g}_{\mathscr P}}{14400}\right).
$$

No coefficient has been fitted to a value on $\mathfrak{sl}_3$.
The mixed tree supplies the three-trace terms missing from the
[Romans-only calculation](../D8.md) in §4.

## An explicit primitive at arbitrary rank

For the matrix of odd ghost jets $c$ the convention is
$\delta_{\rm CE}c=-c^2$. The first and second derivatives satisfy

$$
\begin{aligned}
\delta_{\rm CE}(\partial_i c)&=-[c,\partial_i c],\\
\delta_{\rm CE}(\partial_i\partial_j c)
&=-[c,\partial_i\partial_j c]
-\partial_i c\,\partial_j c-\partial_j c\,\partial_i c .
\end{aligned}
$$

The brackets here are graded. Invariant trace products kill the total
adjoint action. The surviving differential replaces a second jet by the
negative anticommutator, with the sign from the preceding odd factors.

For the tree, the derivative in the trace pairing is

$$
\frac{1}{5}\nabla\mathscr P(X)
=N X^4-4\operatorname{tr}(X)X^3+6\operatorname{tr}(X^2)X^2
+4\operatorname{tr}(X^3)X-\operatorname{tr}(X^4)\mathbf1 .
$$

Contract two polarizations of this quartic by ordinary matrix trace.
The bracket multiplies their alternation with $[1234][5678]$ by
$120^2/(2(4!)^2)=25/2$. Thus the factor in the primitive calculation is
$(25/2)/14400=1/1152$. The central contraction is included.

In [primitive.json](primitive.json), read `mixed.primitive` as a sum of
products of traces weighted by the stated rational numbers. A bar
separates trace factors and an empty factor is $\operatorname{tr}\mathbf1=N$.
Read each key from left to right with two independent copies of the
four-index volume tensor. A `0` or `1` is a first jet consuming the next
index of the first or second copy respectively. A `2` is a second jet
consuming one index from each. For example, the indices $m,n,r,s$ below
are further coordinate labels in the same frame,

$$
\texttt{00|012|11}\ \longmapsto\
\varepsilon^{ijkl}\varepsilon^{mnrs}
\operatorname{tr}(\partial_i c\,\partial_j c)
\operatorname{tr}(\partial_k c\,\partial_m c\,\partial_l\partial_n c)
\operatorname{tr}(\partial_r c\,\partial_s c).
$$

Polarize this density in its seven odd inputs to recover the alternating
cochain. For $i_2$ multiply by $1/(1024\pi^8)$, so that $I_2=\mathbf F[i_2]$
with the paper's $1/7!$. The two entries under `single.primitive` give
the primitive of $\mathscr Q^{\rm g}_{55}/(25/2)$ without the factor $N^2$.

[Construction](primitive.py) expands the adjoint actions on the four
networks by left and right matrix multiplication, then sorts adjacent
jets with the differential above. The remaining relations exchange
one column of a determinant with each of the four columns of the other
determinant by Laplace expansion. All 22 exchanges used are recorded.

[Independent check](verify_words.py) instead joins the two orientations
at each cubic junction by following the matrix indices. It expands
both volume tensors on all $24^2$ coordinate assignments. It takes the
differential of the actual seven-letter expression, using just graded
cyclicity and permutation of trace factors to compare coefficients.

| Density | Nonzero concrete trace words | Residual words | Residual after one sign flip |
|---|---:|---:|---:|
| $\mathscr Q^{\rm g}_{55}/(25/2)$ | 174 | 0 | 246 |
| $o'+\mathscr Q^{\rm g}_{\mathscr P}/14400$ | 1194 | 0 | 246 |

The two inputs to the second row contain 1266 and 951 nonzero words.
Empty traces remain formal. The coefficient check uses no finite-rank
trace identity and no integration by parts after representing the
bracket by first jets.

## Replay

From the repository root, with Python, NumPy, SciPy and SymPy installed,

```sh
python subject/physics/d8/roots/replay.py
```

The replay reads the archived primitive and checks its reconstruction.
Only `primitive.py --write` regenerates the certificate. The [source
comparison](phase.md) specifies which physical inputs are conditional.
The [third-order extension](../higher/README.md) uses this primitive.
The coupled type IIA path integral remains open.
