# Two-link scalar factorization

For a connected side with two designated terminals, write $U$ for the spanning-tree complement polynomial and $V$ for the spanning two-forest complement polynomial separating the terminals. Their ratio is the effective resistance. This follows either from the grounded voltage equation and the matrix tree theorem, or by closing the side with one extra edge of length $z$. In the latter calculation the new polynomial is $zU+V$ by deletion and contraction. Its quotient by $U$ is $z$ plus the Schur complement for the unit crossing current, which adds the side resistance to $z$.

Let $A,B$ be two such sides joined by two links with Schwinger indices $a,b$. Denote the internal index totals by $S_A,S_B$, the internal cycle counts by $h_A,h_B$ and the denominator exponent by $q$. Assume positive indices and total $(h_A+h_B+1)q$. Define
$$
 n_i=S_i-h_iq,\qquad f_i=q-n_i.
$$
Use $I_i$ for the projective period of side $i$ completed by an edge of index $f_i$, with the original unnormalized Schwinger measure $\prod_e t_e^{\alpha_e-1}dt_e$. When $n_i,f_i$ are positive and the completed integrals converge, the full scalar period is
$$
 \boxed{\displaystyle
 \frac{\Gamma(a)\Gamma(b)\Gamma(q)}
      {\Gamma(f_A)\Gamma(f_B)} I_A I_B.}
$$

To prove it, the crossing Schur complement gives the full polynomial
$$
 U_A U_B \left(t_e+t_f+V_A/U_A+V_B/U_B\right).
$$
Take one internal projective shape per side and separate its scale, choosing the scale variable to be the actual resistance $V_i/U_i$. In the scale-free measure the shape factor is $U_i^{-q}(V_i/U_i)^{-n_i}$ times the original weighted projective form. The four positive scale variables, including the two links, have indices $a,b,n_A,n_B$ summing to $q$. Their projective simplex contributes $\Gamma(a)\Gamma(b)\Gamma(n_A)\Gamma(n_B)/\Gamma(q)$. Integrating the extra edge of each completed side separately contributes $\Gamma(f_i)\Gamma(n_i)/\Gamma(q)$ times the same shape integral. Cancelling these factors proves the formula. All these changes and factorizations hold for nonnegative integrands before finiteness is needed.

Here each side is a tetrahedron missing one edge, or diamond. Use its central edge first, then the four edges from the two central vertices to the two terminals in lexicographic order. The closing index comes last. [scalar.py](scalar.py) applies the [exact tetrahedral evaluator](../k4/period.md) to both completions, testing the strict edge and triangle inequalities. Exactly one edge on each completion is half-integral. The gamma ratio is rational, so each scalar belongs to the span of $\pi^2,\pi^4,\pi^6$.

## Graph 418

Use [the original square formula](direct.md). Set $q=11/2$. Each three-edge chain bearing the squared middle length has indices $(1,3,1)$, giving the total index 5 and factor $1/12$. On the left the direct edge has index 3. Let $t$ be its length and $b$ the parallel chain total. The reduced length and share are $R=tb/(t+b)$ and $u=t/(t+b)$. The old graph polynomial is $t+b$ times the reduced polynomial. Thus
$$
 t^2b^4(t+b)^{-11/2}\,dt\,db
 = R^{3/2}u^{-1/2}(1-u)^{3/2}\,dR\,du
$$
using positive Jacobians. Integration gives $3\pi/8$ and the new index $5/2$. Adding the two leads in series gives the central left index $9/2$ with multiplier $4/35$. The right central index stays 5.

Each squared outer determinant supplies the three index lists $(3,1,1,3),(1,3,3,1),(2,2,2,2)$ with coefficients $1,1,-2$. The two links have index one. The completed sides have closing indices $4,7/2$ and the gamma ratio is $21/8$. Summing the three terms on each side gives respectively
$$
 \frac{26\pi}{189}-\frac{\pi^3}{72},
 \qquad \frac{1496\pi}{14175}-\frac{2\pi^3}{189}.
$$
Consequently, writing $[p_i,p_j]$ for the determinant of the corresponding momenta, the geometric coefficient of graph 418 is
$$
 [p_0,p_1]^3[p_2,p_3]^3
 \frac{3\pi}{2048}
 \left(\frac{26\pi}{189}-\frac{\pi^3}{72}\right)
 \left(\frac{1496\pi}{14175}-\frac{2\pi^3}{189}\right).
$$
The [parallel-pair exchange](../bubbles/README.md) multiplies this by $-2/3$ on graph 422. [scalar.json](scalar.json) gives the exact values on all 48 original assignments. The physical sum uses the original automorphism divisors and matches the single retained placement in the [sparse stream](../color-spans/flags.md).

[Independent sign and period verification](../../../../notes/reviews/2026-12-13-diamonds.md)
