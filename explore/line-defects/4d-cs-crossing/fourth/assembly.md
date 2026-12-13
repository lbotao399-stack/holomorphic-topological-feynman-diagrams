# The complete fourth-order matrix by ordered graph integrals

Take the two oriented straight defining lines of the [crossing calculation](../README.md), with the identical [quantum-line prescription](../quantum-line/README.md). Write $x=\theta/\pi$, $0<x<1$, and extract $\hbar^4/z^4$. The exchange operator is $P$ and the identity on $V\otimes V$ is $I$. The graph result below is an exact convergent series, with all angular and projective integrals evaluated. It includes all 57 ordinary chambers and the linear quantum insertions. Comparison with determinant fusion gives three scalar series at a general angle. At a right angle [both tensor coefficients](k4/identity.md) agree by direct integration. The [angular variation](variation/README.md) then proves the total comparison for every transverse angle and determines [the two rank drops](variation/rank.md).

[Executable assembly](assembly.py) · [Matrix and coefficient data](assembly.json) · [All 57 graph colors](four_census.json) · [Convergence and cutoff bounds](series.md)

## The matrix

Write $\mathcal E,\mathcal M,\mathcal T,\mathcal C$ for the four ordinary sectors below. In the normalization with zero first derivative coupling, the result is
$$
\boxed{\begin{aligned}
 z^4[\hbar^4]R_{\rm bare}&=\mathcal E+\mathcal M+\mathcal T+\mathcal C,\\
 z^4[\hbar^4]R&=\mathcal E+\mathcal M+\mathcal T+\mathcal C
 +8\gamma\left[\left(\frac{Nx}{2}-\frac1N\right)P
                 +\frac{1+N^{-2}-x}{2}I\right],\\
 \gamma&=\frac{N^2}{144}+\frac{N^2}{48\pi^2}+\frac1{24}.
\end{aligned}}
$$
The last term follows from [differentiating the individual exchanges](exchanges.md#quantum-line-at-fourth-order). The identical third derivatives on the two lines cancel. This uses the local, homogeneous ordered connection and the ordinary heat prescription fixed in the earlier calculations.

**Four exchanges.** For order $0123$ on the first line, let $E_\sigma$ be the chamber of the [four-exchange series](exchanges.md) with order $\sigma$ on the second. Then
$$
\mathcal E=\sum_{\sigma\in S_4} E_\sigma\,(P_\sigma P+I_\sigma I).
$$
The 24 Laurent polynomials $P_\sigma,I_\sigma$ are the entries of [the census](four_census.json) with shape “exchange”. Their full expanded sum with symbolic $E_\sigma$ is in [the coefficient data](assembly.json).

**One interleaved exchange.** Use the [paired calculation](paired.md) with the two leaves appearing in the same relative order on both lines. Index the position of the direct exchange on each line by $0,1,2$ from the beginning. Define the following matrix by taking **minus** the nine corresponding ordered scalars,
$$
 M(x)=\begin{pmatrix}A&B&C\\B&D&B\\C&B&A\end{pmatrix}.
$$
These symmetries follow by exchanging lines and by simultaneous reversal with leaf relabeling. Use $a,b,c,d$ for the four entries at $1-x$. Reversing the second order negates the scalar at the reflected angle, as is also immediate by sending $T\mapsto-T$ in the paired Gaussian. Thus at opposite relative leaf order and slots $i,j$ the scalar is $M(1-x)_{i,2-j}$. The 18 full colors give
$$
\begin{aligned}
\mathcal M={}&P\bigg[-2N^3a+N(4A-4B-2D+4a+4b+2d)
 +\frac{4A+8B+4C+2D-4a-8b-4c-2d}{N}\bigg]\\
 &+I\big[N^2(4B-2c-d)-8A-8B-4C+2a+4b+6c+d\big].
\end{aligned}
$$

**Three-vertex paths.** Use the [path series](path.md) for the order $34$ on the shorter line. Let $H$ be its value for long order $012$ in census labels and $G$ its value for $021$ or $102$. These are equal for the two outer placements of the center by reversing both lines and swapping leaves. Reversal contributes a minus from five endpoints, canceled by interchanging the two internal legs at the center. For order $43$ on the shorter line the values are $h=H(1-x)$ and $g=G(1-x)$. The path with three attachments on the other line has the same value by exchanging lines. The 12 colors give
$$
\mathcal T=P[-2N^3h+N(4G+6H-4g+2h)]
   + I[N^2(4G-2H+4g)-8G-4H].
$$

**Four-vertex cycles.** With $U,V,W$ the three rows in the [cycle series](ring.md), the contribution is
$$
\mathcal C=P[N^3 U-2N(U+V)]
 + I[N^2(3U+4V+2W)-2(U+V+W)].
$$

These formulas preserve each graph symmetry factor. The script takes the canonical orders in [the census](census.md), relabels them in each Gaussian convention and contracts the preceding expressions independently from the graph list. It checks the first angular term with all projective orders at depth zero on every graph at $\cos\theta=3/5$.

## Executable summation

In [assembly.py](assembly.py), **angular_piece** returns a column in order $(P,I)$. For labels “exchange” and “ring” sum angular indices from zero, using depth zero. The exchange summand is a difference of consecutive rectangular truncations. The cycle summand is one cosine power including the leading sine. For labels “paired” and “path”, at fixed angular index first sum depth from zero to infinity. Then sum the angular index from zero to infinity. It is the total Taylor degree in the [paired](paired.md) or [path](path.md) formula. In each tree the inner series is grouped by total binomial degree, integrating all projective sectors exactly by the subset recursion of [series.py](series.py). The prescribed nested order avoids any joint-limit assumption. **ward** takes $\theta/\pi$ and supplies the separate derivative term. For example, the first tree terms and the full derivative coefficient at a right angle are obtained by

~~~python
import sympy as s
from assembly import angular_piece, ward

for label in ("path", "paired"):
    print(angular_piece(label, s.pi/2, angular=0, depth=0))
print(ward(s.Rational(1, 2)))
~~~

## Comparison and rank dependence

For a comparison only, the [determinant equation](../fusion.md) through the next order gives the log scalar
$$
-\frac{t}N+\frac{t^2}{2}-\frac{N^2+1}{6N}t^3+\frac{t^4}{4},
\qquad t=\frac{\hbar}{z-Nx\hbar/2},
$$
through degree four. The coefficient $1/4$ follows by matching degree five in the logarithmic difference at $t/(1+Nt)$ and $t$. Exponentiating, multiplying by $I+tP$ and extracting the fourth coefficient gives
$$
\begin{aligned}
 F_4={}&P\left[
 \frac{N^3x^3}{8}+N\left(-\frac{3x^2}4+\frac{3x}4-\frac16\right)
 +\frac{3x/4-2/3}{N}-\frac1{6N^3}\right]\\
 &+I\left[
 N^2\left(-\frac{x^3}{8}+\frac{3x^2}{8}-\frac{x}4\right)
 +\frac{3x^2}8-x+\frac{13}{24}
 +\frac{5/12-x/4}{N^2}+\frac1{24N^4}\right].
\end{aligned}
$$
There is an all-rank reduction for the difference between the integrated coefficient and this comparison,
$$
\boxed{z^4[\hbar^4]R-F_4
 =[(N^2-4)u(x)+q(x)] (NP-I)+(N^2-1)r(x)I,}
\qquad
q(1-x)=-q(x),\quad r(1-x)=r(x).
$$
All three functions are defined directly by the preceding explicit sums. In the difference, $u$ is the $N^3$ coefficient multiplying $P$, $q$ is the $N$ coefficient multiplying $P$ plus $4u$, and $r$ is the $N^2$ coefficient multiplying $I$ plus $u$. In particular the full trace difference is $N^2(N^2-1)r$.

To prove this statement, let $p_{\rm odd}$ be the odd-permutation probability for three exchanges and $H_2$ the unrestricted two-vertex scalar of [the cubic trace](../cubic-trace.md). The direct integrals there give $p_{\rm odd}=6H_2-1+3x$. On each four-exchange graph the $N^{-3}$ and $N^{-4}$ coefficients multiplying $P,I$ are $-4,1$. Its $N^{-2}$ coefficient multiplying $I$ is six minus the inversion count. Its $N^{-1}$ coefficient multiplying $P$ is the inversion count minus the number of even triples. These are color identities verified on all 24 permutations. The chamber mass is $1/24$ after summing over all second orders, the mean inversion count is $6x$ and the mean even-triple count is $4(1-p_{\rm odd})$. Indeed both statistics sum over all subsets, so sorting the first line does not change those means.

Each of the 18 mixed colors contributes $-2/N$ to its swap coefficient. Summing the scalar interleavings at fixed relative leaf order leaves an unrestricted exchange times that two-vertex chamber. Summing those two chambers gives $H_2/2$ because the first order of leaves was fixed. Hence the $N^{-1}$ coefficient in the ordinary swap channel is
$$
\frac x4-\frac{1-p_{\rm odd}}6-H_2=\frac{3x}4-\frac13.
$$
The derivative term changes this by $-1/3$ and the $N^{-2}$ identity coefficient by $1/6$. All negative powers now equal those in $F_4$. The only powers left in the difference are $N^3,N$ on $P$ and $N^2,1$ on $I$. At the formal rank $N=1$ the sum of both channels is zero for every graph by the traceless contraction, and the same holds for $F_4$. This eliminates one coefficient and yields the boxed rank dependence.

At $N=2$ the invariant alternating form identifies the dual fundamental representation with the fundamental. Transposing in line two and conjugating by this alternating form sends each traceless generator to its negative and reverses the order. On the two tensors the map is $P\mapsto I-P$, $I\mapsto I$. Reversing the line at the reflected angle gives the same endpoint sign $(-1)^{m_B}$ for $m_B$ attachments on that line. The accompanying planar reflection changes the sign of every propagator numerator and every oriented bulk integration, an even number in total since the edge count is four plus the vertex count. Thus the graph result at rank two and reflected angle is related by the displayed tensor map. The code checks all 57 reversed colors and the same transformation of the derivative term and $F_4$. At this rank the difference is $q(2P-I)+3rI$, so $q$ is odd and $r$ even about the perpendicular angle.

## Perpendicular coefficient

At $x=1/2$, [the paired signs](paired.md) give $A,B,C,D>0$ and
$$
2A+4B+2C+D=\frac1{4\pi^2}-\frac1{48}.
$$
The [path bounds](path_right.md) give $H=-3J/(32\pi^2)$ and $G=3(J-L)/(64\pi^2)$ with $0<J<L$. The [direct](exchanges.md) and [ring](ring.md) sectors are elementary combinations of powers of $\pi$ and $\zeta(3)$. Their contraction gives
$$
\boxed{
 z^4[\hbar^4]R\big|_{\theta=\pi/2}
 =F_4\big|_{x=1/2}+N(N^2-4)u P+[3u+(N^2-1)v]I ,
}
$$
where $v=r-u$ at this angle and
$$
\begin{aligned}
u={}&-2A+\frac{3J}{16\pi^2}-\frac{5\pi^2}{256}
 -\frac{7\zeta(3)}{64\pi^2}+\frac{23}{384}+\frac{45}{32\pi^2},\\
v={}&4B-2C-D+\frac{9J}{16\pi^2}-\frac{3L}{8\pi^2}
 -\frac{15\pi^2}{128}+\frac{7\zeta(3)}{16\pi^2}+\frac13+\frac{61}{8\pi^2}.
\end{aligned}
$$
For $N=2$ the entire fourth-order swap coefficient vanishes, in both the ordinary and quantum prescriptions. For $N\ge3$ the [independent strict bound](../../../../notes/reviews/2026-12-13-crossing-assembly.md#strict-ordinary-swap-sign) gives an ordinary swap coefficient below $-N(N^2-4)/30000$. For any fixed $N\ge3$ the comparison agrees at this angle exactly when $u=v=0$. The [six-edge divergence calculation](k4/swap.md) now proves $u=0$. Its [independent check](../../../../notes/reviews/2026-12-13-swap-fusion.md) evaluates the three boundary terms separately. For the identity coefficient the [opposite-gap calculation](k4/identity.md) now gives $v=0$ as well. The [full divergence review](../../../../notes/reviews/2026-12-13-identity-fusion.md) and [independent endpoint calculation](../../../../notes/reviews/2026-12-13-crossing-k4.md) check the equality and the sharp rank bounds.

### Sharp swap bounds

At $N\ge3$, divide each swap coefficient of $z^4[\hbar^4]R$ by $N(N^2-4)$. The resulting quantum and ordinary coefficients are respectively
$$
 \frac1{64}+\frac{1}{12N^2}+\frac{1}{24N^4},\qquad
 \frac1{576}-\frac{1}{24\pi^2}+\frac{1}{24N^4}.
$$
Indeed the quantum numerator over $192N^3$ is $(N^2-4)(3N^4+16N^2+8)$. The normalized derivative correction is $2\gamma/N^2$, giving the second expression on subtraction. Both functions decrease strictly in integer rank. Their maxima are attained at three and their infima are the constant terms of these formulas. In particular the quantum expression is strictly above $1/64$ and the ordinary one is bounded above by $1/576-1/(24\pi^2)+1/1944<0$ using $\pi^2<10$.

## Replay

Run from this directory with SymPy and NumPy. The optional python-flint dependency accelerates rational arithmetic.

~~~sh
python3 -B four_census.py
python3 -B path_right.py
python3 -B ring.py
python3 -B assembly.py
~~~
