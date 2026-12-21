# Independent sign and mixed-contact audit

Denote the parameter $\phi$ of [the lifting argument](README.md#adding-a-constant-adjoint-parameter) by $\xi$ here. Use a single shared even auxiliary adjoint variable $\xi$ of weight zero and length two per simple factor. There are no propagators on it. Work in the simultaneous invariant algebra, with $A$ the odd gauge field. The degree-one contraction $\iota_\xi A=\xi$ kills $\xi$, positive gauge derivatives and closed fields. Both spacetime translation and Wick contractions graded commute with $\iota_\xi$. Write $q_\xi=q+\iota_\xi$ for the leading differential. Its square rotates $A$ and all its derivatives by $\operatorname{ad}\xi$. On $\xi$ the same rotation is zero. Thus $q_\xi^2=0$ on the simultaneous invariants, including products involving different passive modes.

## The Ward term

Write $\mathcal O(I)$ and $\mathbf Q_I$ for the integrated curvature and its linearization. The raw graph bracket in complex dimension five is even and antisymmetric, and $I$ is odd. The arity is $k+1$ with $k=4l+1$ for $l$ loops. Applying the odd derivation to slot $j$ gives sign $(-1)^{j-1}$, then moving its even result to the last slot gives $(-1)^{k+1-j}$. Hence
$$
 \iota_\xi\mathcal O(I)=-\mathbf Q_I(\iota_\xi I).
$$
Let $I_0$ be the ordinary gauge cubic and put $\mu_\xi=\iota_\xi I_0$. This is the integral of a constant multiple of $B(\xi,A^2)$ in each factor. The tree action on $I$ is an infinitesimal constant gauge transformation and vanishes by simultaneous invariance. In a loop the insertion has a bridge or has exactly two internal edges with equal consecutive currents and cycle columns, by zero source at the insertion. The projective cofactor then vanishes even with other current words. Thus $\mathbf Q_I\mu_\xi=0$. Also $\iota_\xi\mu_\xi=0$. The original first gauge disks contract to total derivatives by closedness of the primary forms. All higher ordinary vertices are positive. The modified curvature therefore has both the required restriction and the required identity,
$$
 \mathcal O_\xi(I)=\mathcal O(I)+\iota_\xi I-\mu_\xi,\qquad
 (\mathbf Q_I+\iota_\xi)\mathcal O_\xi(I)=0 .
$$
Here the original identity is applied before imposing any equation. In particular no separate assumption of vanishing of mixed products is required.

## Signed free words

Use the totalized differential $D=q_\xi+(-1)^{|\cdot|}d$ with coefficient parity in the exponent, and $F=dA$. On associative words $A$ is odd and $F,\xi$ even. Then
$$
 DA=A^2+\xi-F,\qquad DF=[A,F],\qquad D\xi=0.
$$
The curvature corrected by $\xi$ at $-tA$ is $G_t=(1-t)\xi+tF-t(1-t)A^2$. Direct substitution gives $DG_t=t[A,G_t]$. In the graded cyclic quotient
$$
 \operatorname{Tr}\big(A[A,G_t^{m-1}]\big)=2\operatorname{Tr}(A^2G_t^{m-1}).
$$
Consequently
$$
 \begin{aligned}
 D\left[-m\int_0^1\operatorname{Tr}(A G_t^{m-1})\,dt\right]
 &=m\int_0^1\operatorname{Tr}\big((F-\xi+(2t-1)A^2)G_t^{m-1}\big)\,dt\\
 &=\operatorname{Tr}(F^m)-\operatorname{Tr}(\xi^m).
 \end{aligned}
$$
The degree-five component of the right side is zero for $m\ge6$. At $\xi=0$ the factor on each ordered disk word after multiplying by $-1/m!$ is
$$
 \frac{m}{m!}\int_0^1 t^{m-1}(1-t)^{m-6}\,dt=\frac{(m-6)!}{(2m-6)!}
$$
for the even degrees under consideration. The five-form crossings have even sign.

## Integrated filtration

Strip off the passive constants. With $a$ undifferentiated gauge letters and $b$ auxiliary letters let $p=t-a-2b$ at total length $t$. On the translation resolution the leading translation differentiates the positive part only. Positive exterior homology has weight at most five, so for $w>5$ this computes the associated graded of the integrated quotient. At fixed $p$, filter again by decreasing subspaces of $a+b$. The ordinary constant cochain terms raise $a+b$ by one while the contraction preserves it. The Koszul contraction on $a+b>0$ is
$$
 \frac{A\cdot\partial_\xi}{a+b},\qquad
 [\xi\cdot\partial_A,A\cdot\partial_\xi]_+=a+b.
$$
It is equivariant and commutes with the **leading** translations, which is sufficient. Both filtrations are finite at fixed weight and length. Only $a=b=0$ remains, hence $t=p\le w$. In particular a closed modified contact of length $2n+4+S$ at weight $5n$ has a primitive for $2\le n\le5$ as soon as $S\ge13$. Specialization $\xi=0$ commutes with every contraction and kills the two modifications in the curvature. This argument gives no vanishing criterion for $S=13$ at $n=6$.

[Free-word check](equivariant.py) · [Output](equivariant.log).
