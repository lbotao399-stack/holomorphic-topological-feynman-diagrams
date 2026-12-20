# C1 independent AI review of mixed kernels

Reviewed [mixed_heat.py](../../mixed_heat.py), [the public dispatcher](../../evaluate.py), [the derivation](../../mixed.md) and the separate [chain integral](../../../../code/htk/fibres.py) from `15b8ec4d6eb324acbf64342cbb59eae8d5b0c54f`. I supplied tests and counterexamples. The lead applied the corrections. [Original observations](before.log) and [revised replay](replay.log) are separate.

## Findings

| Original behavior | Revised check |
|---|---|
| The chain helper dropped the orientation of a reversed one-edge tree in odd holomorphic dimension $H$. | With source $2$ in each direction and power $p$ on the first current, the helper and mixed local both give $(-1)^H(-2)^p$ for $H=1,2,3$ and $p=0,1,2$. |
| Both dispatchers truncated fractional labels and dimensions. `Result.enclose` converted Boolean and floating widths before validation. | [Regression tests](regressions.py) reject these inputs, including $T=-1/2$. |
| The chain helper discarded unknown source vertices and extra root components, accepted floating sources and resistances, and treated Boolean data as integers. | The same replay rejects all nine chain input cases. |
| The stated level-zero shortcut overlooked a nonsquare constant denominator. | At a lower cutoff of $2$ a real edge fixed at zero at both ends contributes $1/\sqrt2$ on its tail differential. The interval has positive radius. Using the denominator bound $B$, minimum $Q_{\min}$ and phase numerator $P$ of [the expansion](../../mixed.md#certified-integrals), the corrected sufficient condition is $q=1-Q_{\min}/B=0$ and $R=P/B=0$ in every factor. |
| The original cost fields omitted the determinants used to form the local admission lists. | [Counting calls](contracts.py) checks `admission_minors_per_direction_image` on 97 requests, including rejections. |

## Independent calculations

[forms.py](forms.py) wedges the original rows in edge order, retaining the coefficient of the integrated differentials in direction and vertex order. It then integrates each scalar coordinate by translating the Gaussian and integrating ordinary powers. This bypasses the production incidence minors, covariance recursion and orientation helpers. Fourteen examples agree on all 286 nonzero entries, including two simultaneous walls, complex sources and repeated currents.

[halfline.py](halfline.py) integrates directly on $x\ge0$ for $0\to1$ and $2\to0$, with $x$ at vertex $0$ and fixed heights $1/4,2/3$. For the outgoing power $p$ and image weights $\eta_0,\eta_1$, reflection gives $\chi=(-1)^{1+p}\eta_0\eta_1$. For each image write the quadratic and linear terms as $-A x^2+2b x$. The normalized moments $M_j$ satisfy

$$
M_j=\int_0^\infty x^j e^{-A x^2+2b x}\frac{dx}{\sqrt\pi},
\qquad
M_0=\frac{e^{b^2/A}}{2\sqrt A}\left(1+\operatorname{erf}\frac b{\sqrt A}\right),
\qquad
2A M_1=2bM_0+\frac1{\sqrt\pi},
$$

$$
2A M_j=2b M_{j-1}+(j-1)M_{j-2}\qquad(j\ge2).
$$

All 2,944 nonzero error-function and endpoint contributions cancel after collection. The projected Fourier sources at momenta $0,2/3$ give 480 nonzero entries in 48 cases.

[integrals.py](integrals.py) checks eleven independent enclosures. For the path $0\to1\to2\to3$ fix $(0,2)$ in one holomorphic direction, $(1,3)$ in a second and $3$ in a real direction, all at zero. Give the middle vertices holomorphic sources $1,i$, respectively. Insert the first current of each two-edge segment. With $t_1=1$, $x=t_0$, $y=t_2$, the orientation and currents give

$$
\int_0^\infty\!\!\int_0^\infty
\frac{-i}{(1+x)^2(1+y)^2}\frac{i y}{(1+x)(1+y)}\,dx\,dy
=\frac12\cdot\frac12=\frac14 .
$$

On the real star $(1,0),(0,2),(0,3)$ fix the leaves at zero with weights $(-1,1,1)$. At zero momentum the image product contributes $(-2)2^2$ and the even half-line moment contributes $1/2$. With $t_2=1$, $x=t_0$, $y=t_1$ this gives

$$
-4\int_0^\infty\!\!\int_0^\infty\frac{dx\,dy}{2(xy+x+y)^{3/2}}
=-4\int_0^\infty\frac{dy}{\sqrt y(1+y)}=-4\pi .
$$

On $0\to1\to2$ fix both holomorphic endpoints at zero, put source $2+i$ at vertex 1 and fix the real root 2 at zero. Square both real currents. For each additional source-free holomorphic direction fix both endpoints. Freeze one time at $a=2$ or $3$. Selecting the fixed differential at 0 on the first extra direction gives the imaginary component on the left. Also selecting the differential at 2 on a second extra direction gives the real component on the right.

$$
-\frac12\int_2^3\frac{dt}{t(a+t)^3},
\qquad
\int_2^3\frac{dt}{t(a+t)^4}.
$$

Partial fractions and a rational bound for the logarithm check all four results. The finite box uses $x=1/\sqrt{t}$ on $[1/2,1]$. The two signed separations are $d=1/4,3/4$ with weights $1,\eta$. Before combining images each integral is

$$
2d^3 e^{i/4}\int_{1/2}^1 x^6\left(\frac{x^2}{2}-\frac1{16}\right)
e^{-d^2x^2-1/(16x^2)}\,dx .
$$

The real exponent has magnitude at most $13/16$. Integrating the first 21 Taylor terms as Laurent monomials and bounding the sine or cosine separately gives error at most $4/21!$ for each tested projection. The tests also cover two parallel-edge graphs by simplex moments. [chains.py](chains.py) checks 48 oriented polygons and 12 two-loop integrals with two independently subdivided paths, in all three gauges.

## Convergence and work

Direct signed row ranks give 31 admissible cases, 54 rejections and 12 singular zeros. Three rejections depend on the image signs. The worst losses can be added axis by axis because the admissible joint image set is a product. The local test counted 4,801 additional determinants. For $b=0,1,2$ integrated vertices of the three-edge wall triangle, the observed scalar and exterior counts are $(8,160),(32,80),(72,32)$, attaining both bounds.

For a denominator $Q$ the Taylor majorant holds pointwise since $Q$ has nonnegative coefficients and $0\le\delta=1-Q/B\le q$. For the maximum $q>0$ the chosen radius gives $1-\rho q=(1-q)(2-q)/2>0$. Integrating the absolute majorant against the positive monomial measure and multiplying by $\rho^{-J-1}$ bounds the omitted tail after level $J$. The shifted Laurent width per original time is at most three per current and four per pair. A coefficient step adds at most four to the degree. Sector substitution adds at most $N$ original exponents for $N$ edges. The reported support bound follows. The replay checks widths, the preceding level and the chart-cell cutoff.

I found no remaining discrepancy in these domains. The local conclusion assumes (MA), zero fixed positions, empty fixed exterior and holomorphic words. Real words are covered at fixed times and finite positive cutoffs with the stated wall projection. For a real edge with one endpoint fixed at zero and zero momentum, the squared current contributes $1/(2\varepsilon)$ at lower cutoff $\varepsilon$ when its tail is free. The checks give no general renormalized value. Cell counts exclude symbolic setup and integer bit costs.

## Replay

Run from the repository root with Python, SymPy and python-flint installed. Set $\texttt{BASELINE}$ to the root of a separate checkout of the original commit for the first comparison.

```sh
set -e -o pipefail
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PWD/code"
review=subject/evaluator/review3/mixed
python "$review/regressions.py" --before "$BASELINE" | diff - "$review/before.log"
for script in regressions forms halfline contracts chains integrals
do
    python "$review/$script.py" || exit 1
done | diff - "$review/replay.log"
```
