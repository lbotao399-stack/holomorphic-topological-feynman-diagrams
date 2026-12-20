# Signed ultraviolet controls

I recalculated both integrals of [the representation section](../../foundations/text/sections/s04_representation.tex). The [exact script](current.py) uses python-flint for integer polynomials. It reads no scalar tables. [Output](current.log).

## Bigon

At $(\varepsilon,L)=(2,14)$ and unit momentum the phase-stripped value is $-4\int_{1/2}^1 e^{u^2-2}\,du$ by the [two-facet calculation](../../evaluator/review3/bulk/README.md). For $M_j=\int_{1/2}^1(2-u^2)^jdu$, integrate the derivative of $u(2-u^2)^j$ to obtain
$$
M_0=\frac12,\qquad
(2j+1)M_j=1-\frac12(7/4)^j+4jM_{j-1}.
$$
The partial sums of $-4\sum_{\substack{j\ge0\\\mathrm{Taylor\ orders}}}(-1)^j M_j/j!$ at 24 and 23 bound the result below and above. Multiplying by $10^{12}$ puts both strictly between $-496769616816$ and $-496769616815$.

## The current on $K_{3,3}$

Use edges from $0,1,2$ to $3,4,5$ in lexicographic order, $H=T=1$, balanced sources $\lambda=(1,-1,0,1,0,-1)$ and $\kappa=(2,-1,3,1,-2,-3)$. Write $t_0$ for the time on edge $03$. For a tree $\mathcal T$ let $w_{\mathcal T}$ be the product of excluded times. For $e\in\mathcal T$ let $S_e$ be the component on the tail side after removing $e$. Put
$$
Y_e=\sum_{\substack{\mathcal T\ni e\\\mathrm{trees}}}w_{\mathcal T}\lambda(S_e),\quad
W_{ef}=\sum_{\substack{\mathcal T\ni e,\ f\notin\mathcal T\\\mathrm{trees}}}
\frac{w_{\mathcal T}}{t_f}
\left([{\rm tail}(f)\in S_e]-[{\rm head}(f)\in S_e]\right),\quad e\ne f .
$$
Here $\lambda(S_e)$ sums the injections on that side. The unit current on a tree branch equals this cut sum. The matrix-tree theorem gives $y_e=Y_e/U$. Applying the same formula to the endpoint dipole of $f$ and dividing by $2t_f$ gives the off-diagonal covariance $W_{ef}/(2U)$. Trees containing both edges contribute zero to that dipole.

Take the four fundamental cycles $e_{ij}-e_{i5}-e_{2j}+e_{25}$, $i=0,1$, $j=3,4$, where $e_{ij}$ is the oriented edge generator. Write $C$ for their row matrix. Split all edges except $03$ into four real slots $R$ and four holomorphic slots $J$ in increasing order. The sign is the shuffle sign of $(R,J)$. For $R=(e,f,g,h)$, Wick contraction and the two volume minors give the integer polynomial
$$
\sum_{\substack{R,J\\\mathrm{slot\ partitions}}}
\operatorname{sgn}(R,J)\det C_R\det C_J
\left(W_{ef}W_{gh}+W_{eg}W_{fh}+W_{eh}W_{fg}\right)
\prod_{i\in J}Y_i .
$$
Of 70 partitions 28 have nonzero paired minors. Exact division by $t_0 U^3$ gives the bare numerator with 896 monomials. Calling it $P$, the two projective densities including the factors of two are
$$
\frac{P}{4U^{9/2}},\qquad
\frac{P Y_0}{4U^{11/2}} .
$$
The second numerator has 7,769 terms. The current has its original sign. A source derivative in the negative-exponential convention reverses that sign.

At times $rt$, the phase-stripped marked cofactor before the outside $U^{-3/2}$ has the form $r^{-3}(c_0+rc_1+r^2c_2)$. Each unpaired pair of real means replaces one covariance and contributes a minus sign. I evaluated both nonconstant coefficients with the tree formula using $\kappa$ and compared the polynomial at three scales on each of two rational time vectors with an independent [grounded Green function and exterior products](../../evaluator/review3/bulk/controls.py). The electrical energy scales by $r$. The [logarithmic domination proof](../../evaluator/review3/bulk/periods.md) leaves only the constant coefficient in the local limit.

For scalar integration the 72 graph automorphisms act only on the powers after collecting the signed numerators. The 45 bare orbits all cancel. Of 356 marked orbits, 343 have nonzero combined coefficient. I checked convergence and evaluated every orbit with the [three positive star integrations and two-side cutoff formula](canon.md). The results are
$$
\mathcal K_{K_{3,3}}(\lambda)=0,\qquad
\mathcal K_{K_{3,3}}(\lambda;y_{03})
=\frac{2243}{4725}\pi^2-\frac{121}{2520}\pi^4 .
$$

```sh
d=subject/verification/v12periods
python3 -B "$d/current.py" | cmp - "$d/current.log"
```
