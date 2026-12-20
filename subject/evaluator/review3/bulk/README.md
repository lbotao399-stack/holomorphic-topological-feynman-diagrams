# Independent bulk review

**C1, bulk part.** I found no unresolved discrepancy in the revised local bulk evaluator or its finite and infinite upper cutoff enclosures on the [documented domains](../../README.md). The [all-orders proof](periods.md) supplies the convergence, vanishing, pole and reduction arguments. The replay below checks implementations against independent rational calculations. The mixed domain is reviewed [separately](../mixed/). This is an independent AI review.

## Findings and replay

Baseline 15b8ec4d6eb324acbf64342cbb59eae8d5b0c54f. The [baseline log](before.log) reproduces fractional vertex and dimension truncation, inconsistent width and error-level checks, failure to convert a rational width string and a polynomial budget exception on the automatic Fourier route. The last example uses 50 copies of one inserted current and a budget of eight polynomial terms. Both upper cutoffs 2 and infinity fail after successful bare preparation. The [revised log](after.log) shows rejection of all invalid inputs, successful string conversion and equality with the explicit circuit on both meshes. The series formula in [§5](../../../foundations/periods/ALL_ORDERS.md) also required the exponent $2q+2i$ in the contribution of coefficient $i$. Direct composition detects the missing factor already at $i=1$ on the three-edge banana with $c_1=4/3$. The implementation had the correct factor.

Run from the repository root with the project dependencies and Python assertions enabled. To reproduce the original failures add the argument shown on the last line, using a checkout of the baseline.

```sh
d=subject/evaluator/review3/bulk
python3 -B "$d/regressions.py"
python3 -B "$d/capacity.py"
python3 -B "$d/replay.py"
python3 -B "$d/semigroup.py"
python3 -B "$d/regressions.py" --before /path/to/15b8ec4
```

[Regression cases](regressions.py) · [Capacity and closed forms](capacity.py) · [Capacity log](capacity.log) · [Independent controls](controls.py) · [API comparison](replay.py) · [Comparison log](replay.log) · [Semigroup and recurrence](semigroup.py) · [Recurrence log](semigroup.log)

The four revised outputs reproduced their logs byte for byte. The sampled controls include 849 proper-subset tests across all pivots, 32 raw coefficients and their 32 transformed coefficients, 23 comparisons using a grounded Green function and signed exterior products, nonzero reduced numerators on the pole for the four- and six-spoke wheels, 12 exact polygon moments and 16 signed theta moments. The comparison tests the first sufficient order, acceptance at the computed cell count and rejection one cell below it on nonempty theta series. A series cell counts a polynomial sample or one sector coefficient before grouping identical sectors. This cap does not bound memory or runtime.

## Graph admission and one-dimensional kernels

Let $D=H+T>1$. Assign each of $D-1$ copies of an old edge to one endpoint of capacity $D$. Direct the copy toward its other endpoint. To insert $uv$, empty both endpoints along directed paths. A successful transfer removes at least one unit there, hence at most $2D$ searches. Every affected set $S$ contains both endpoints. After insertion its internal charge is at most
$$
D(|S|-2)+D-1=D|S|-D-1.
$$
On failure all old charges in the reachable set are internal, all vertices except the endpoints are full and at least one old charge remains there. Adding the edge gives at least $D|S|-D$, a violation. The independent subset test matched 6,584 exhaustive and duplicate cases through five vertices and 400 larger seeded cases. A 24-chain subdivided wheel and a 21-edge banana both pass construction.

For $D=1$ tightness gives two vertices and $n+1$ edges at loop number $n$. Let $\sigma_e$ be $1$ on $01$ and $-1$ on $10$, $\chi=\prod_e\sigma_e$. Put $x_e=t_e^{-1}/\sum_{\substack{f\\\mathrm{edges}}}t_f^{-1}$. For $H=1$ the current is $\sigma_e\lambda x_e$. The bare holomorphic wedge gives $\chi\lambda^n$ times simplex measure. For a word of length $w$ and multiplicities $m_e$ the Dirichlet moment gives
$$
\chi\prod_e\sigma_e^{m_e}\,\lambda^{n+w}\frac{\prod_e m_e!}{(n+w)!}.
$$
For $T=1$ the grounded covariance has rank one. Odd $n$ vanishes. The even Wick moment in the same simplex gives
$$
\chi\,\frac{(n-1)!!}{2^{n/2}}\frac{\Gamma(1/2)^{n+1}}{\Gamma((n+1)/2)}=\chi\pi^{n/2}.
$$
The replay checks 160 calls through $n=101$ and direct enclosures of $\pi,\pi^2,\pi^3$ of width at most $2^{-10}$. On a single edge the cutoff value is
$$
\chi^{H+T}\prod_{\rm slots} y\,\exp\left(-\varepsilon\sum_{\substack{i\\\mathrm{real\ directions}}}\kappa_i^2\right).
$$
The checks cover 12 local sign cases and 168 cutoff enclosures of width at most $2^{-40}$.

## Two signed controls

Take the ordered theta edges $01,13,02,23,03$ and injections $c,A,B$ at $0,1,2$, grounded at $3$. Set $t_4=1$. For path times $R_A=t_0+t_1$, $R_B=t_2+t_3$ use $R_A=w_2/w_0$, $R_B=w_2/w_1$, $w_2=1-w_0-w_1$. With $x=t_1/R_A$, $y=t_3/R_B$ and $\Sigma=c+Ax+By$, the five currents are
$$
w_0\Sigma-Ax,\quad w_0\Sigma+A(1-x),\quad
w_1\Sigma-By,\quad w_1\Sigma+B(1-y),\quad w_2\Sigma.
$$
Here $U=w_2/(w_0w_1)$ and the Jacobian of $(R_A,R_B)$ in $(w_0,w_1)$ is $w_2/(w_0w_1)^2$. The time wedge has negative orientation in $w_0,w_1,x,y$. Using $dR_A\wedge dR_B/(2U)$ for the real pair and $\psi=-M\,d\ell$ for a holomorphic block, the signed bare densities in this order are
$$
(H,T)=(1,1):\quad -\frac{AB}{2}\sqrt{\frac{w_2}{w_0w_1}},
\qquad
(H,T)=(2,0):\quad -w_2\det(\Sigma,A)\det(\Sigma,B).
$$
Integrate each insertion by uniform moments in $x,y$ and Dirichlet moments in $w$. Reversing one edge and permuting edges and vertices checks the orientation character including each marked occurrence.

For $01,10$ at $(H,T)=(0,1)$, summing the two marked facets and substituting $u=\varepsilon/\sqrt{\varepsilon+t}$ gives, after extracting the phase $i$,
$$
-4k\int_{\varepsilon/\sqrt{\varepsilon+L}}^{\sqrt{\varepsilon/2}}
e^{-k^2(\varepsilon-u^2)}\,du .
$$
At $\varepsilon=2$, $k=\pm1/2$, $L=14,\infty$, the adjacent Taylor polynomials of orders 15 and 16 enclose this integral by rationals. All four returned intervals contain these bounds. The independent bounds for $\pi$ throughout use $6\arcsin(1/2)$ with the remaining series bounded by a geometric tail.
