# Original first currents on the subdivided K3,4 edge

This calculation uses the graph, original edge order, balanced sources,
currents and normalization of the
[complete bare calculation](../README.md). The two original edges are
\(0\longrightarrow7\) and \(7\longrightarrow3\). Every balanced
source is retained. The other eleven original edge insertions are
outside this calculation.

## Exact reduction to the core

The original split-edge proof gives the current on the two segments as

\[
y_{07}=y_{03}-(1-x)\lambda_7,
\qquad
y_{73}=y_{03}+x\lambda_7,
\qquad 0<x<1,
\]

where the original core sources at vertices 0 and 3 receive
\((1-x)\lambda_7\) and \(x\lambda_7\). The source at vertex 3 is
therefore \(\lambda_3+x\lambda_7\) after grounding vertex 0.
The original projective measure and virtual-column density supply
the common factor \(\lambda_7\,dx\).

Multiplying the degree-five core virtual-column density by the complete
original current \(y_{03}\) restores exactly the holomorphic factor
on edge 03. Its original real block stays zero. Consequently all
108 complementary-tree pairs in the original proof remain, and
their holomorphic product now includes all six edges in the complement.
No other edge factor, cotree sign or Gaussian normalization changes.

In the conditional satellite calculation, all three legs of the first
star are now ordinary. The beta parameter on the formerly virtual leg
increases by one, and that leg contributes its ordinary holomorphic
Gaussian slot. The total source degree is six. The complete terminal
Gaussian expansion and the two independent triangle integrations are
then the same finite exact operations as in the bare calculation.

The restored-current polynomial is symmetric in \(\lambda_1,\lambda_2\)
and alternating in \(\lambda_4,\lambda_5,\lambda_6\). Its monomial
representatives therefore satisfy the already used exponent ordering
\(d_1\ge d_2\), \(d_4<d_5<d_6\), now with total degree six. There are
17 representatives. Every representative is integrated, including
zeros. The permutations reconstruct every original source coefficient.

For each occurrence of \(\lambda_3^{d_3}\), the split integral is
expanded and integrated by

\[
\int_0^1(\lambda_3+x\lambda_7)^{d_3}\,dx
=\sum_{k=0}^{d_3}\binom{d_3}{k}
\frac{\lambda_3^{d_3-k}\lambda_7^k}{k+1}.
\]

The additional subtraction in \(y_{07}\) is obtained from the existing
bare polynomial using

\[
\int_0^1(1-x)x^k\,dx=\frac1{(k+1)(k+2)}.
\]

A bare monomial with \(\lambda_7\)-power \(k+1\) consequently acquires
one additional \(\lambda_7\) and the factor \(1/(k+2)\). The second
segment is recovered by the exact original vertex equation
\(y_{73}-y_{07}=\lambda_7\). Consequently the difference of its
inserted kernel and the first segment's inserted kernel is exactly
\(\lambda_7 K_\Gamma(\lambda;0)\).

## Convergence and independent controls

The current is a bounded average of original spanning-tree currents,
so multiplying by it preserves the established absolute convergence
of the original projective integral. The restored star has one
holomorphic leg and at least one real leg. The original strict
three-point inequalities hold term by term for this star as for the
other three ordinary stars. The terminal moment reduction uses the
same common cutoff and exact finite-part cancellation as the original
bare proof.

At two independent rational resistance vectors, the full grounded
Laplacian independently gives the original virtual-column cofactor
times \(y_{03}\). All 17 coefficient representatives agree with the
conditional satellite calculation at each vector. The original
thirteen-edge Jacobian then verifies both split current values and
the complete inserted density with the original projective sign.
The original grounded source-response map of all thirteen edges is
also compared with the split-edge map for all seven independent
source columns: 182 exact entries in the two controls.

Each integrated coefficient is computed twice: first with the
original terminal Gaussian dimension, and then after multiplying
by the exact determinant divided by itself, adding two side
derivatives and raising the terminal dimension. These routes use
different lists of exact side moments. Their final rational
coefficients in \(\pi^3\) and \(\pi^5\) must agree.

```sh
python explore/circuit-general/subdivided-bipartite/first-current/calculate.py
```

The calculation retains both degree-seven source polynomials in
`values.json`, the 17 exact core coefficient rows and original-current
checks in `checks.json`. This is a pair of fully integrated original
six-loop insertions. It does not assert the complete thirteen-edge
first-current tensor or the remaining physical sixth-order cubic
coefficient in five-dimensional Chern–Simons theory.

## Complete results

Both original segment insertions have 246 degree-seven source monomials
in each of the two channels. The complete coefficient arrays are in
[values.json](values.json). The two terminal-dimension integrations
agree on all 17 independent core coefficients, using 49,084 ordinary
and 68,869 raised side moments. Four rows additionally agree with
the literal 108-tree-pair expansion and the original Fraction-based
integration, as retained in [fraction_controls.json](fraction_controls.json).

The restored-current core integral is
\((\lambda_5-\lambda_4)(\lambda_6-\lambda_4)(\lambda_6-\lambda_5)\)
times the sum of the following 17 rows, each monomial multiplied by
its displayed \(\pi^3\) and \(\pi^5\) coefficients. Apply the exact
source shift and split-fraction formulas above, including the original
bare subtraction for \(y_{07}\), to obtain the two segment kernels.

| Source monomial or symmetric sum | Coefficient of \(\pi^3\) | Coefficient of \(\pi^5\) |
|---|---:|---:|
| \(\lambda_1^3+\lambda_2^3\) | \(2063861/6949800\) | \(-1561411/51891840\) |
| \(\lambda_1^2\lambda_2+\lambda_1\lambda_2^2\) | \(12544417/24324300\) | \(-84739/1621620\) |
| \((\lambda_1^2+\lambda_2^2)\lambda_3\) | \(4143409/11226600\) | \(-1777/47520\) |
| \((\lambda_1^2+\lambda_2^2)(\lambda_4+\lambda_5+\lambda_6)\) | \(76068203/243243000\) | \(-293629/9266400\) |
| \(\lambda_1\lambda_2\lambda_3\) | \(1700317/3648645\) | \(-612551/12972960\) |
| \(\lambda_1\lambda_2(\lambda_4+\lambda_5+\lambda_6)\) | \(258311/750750\) | \(-452311/12972960\) |
| \((\lambda_1+\lambda_2)\lambda_3^2\) | \(32302943/194594400\) | \(-545383/32432400\) |
| \((\lambda_1+\lambda_2)\lambda_3(\lambda_4+\lambda_5+\lambda_6)\) | \(238821277/1459458000\) | \(-53773/3243240\) |
| \((\lambda_1+\lambda_2)(\lambda_4^2+\lambda_5^2+\lambda_6^2)\) | \(11863393/340540200\) | \(-65443/18532800\) |
| \((\lambda_1+\lambda_2)(\lambda_4\lambda_5+\lambda_4\lambda_6+\lambda_5\lambda_6)\) | \(2945863/30270240\) | \(-142171/14414400\) |
| \(\lambda_3^3\) | \(545501/13267800\) | \(-1620407/389188800\) |
| \(\lambda_3^2(\lambda_4+\lambda_5+\lambda_6)\) | \(2965/66339\) | \(-1761469/389188800\) |
| \(\lambda_3(\lambda_4^2+\lambda_5^2+\lambda_6^2)\) | \(11309/15717240\) | \(-3547/48648600\) |
| \(\lambda_3(\lambda_4\lambda_5+\lambda_4\lambda_6+\lambda_5\lambda_6)\) | \(-1876073/510810300\) | \(20687/55598400\) |
| \(\lambda_4^3+\lambda_5^3+\lambda_6^3\) | \(-321712/18243225\) | \(2433317/1362160800\) |
| \(\lambda_4^2\lambda_5+\lambda_4^2\lambda_6+\lambda_5^2\lambda_4+\lambda_5^2\lambda_6+\lambda_6^2\lambda_4+\lambda_6^2\lambda_5\) | \(-1388503/26535600\) | \(14440847/2724321600\) |
| \(\lambda_4\lambda_5\lambda_6\) | \(-13863359/145945800\) | \(8738263/908107200\) |

For example, the balanced original source
\((-4,1,0,2,-1,0,1,1)\) gives

\[
\begin{aligned}
\text{insertion on }07:
&\quad \frac{1114142881}{170270100}\pi^3
-\frac{73690897}{111196800}\pi^5,\\
\text{insertion on }73:
&\quad \frac{646114016}{127702575}\pi^3
-\frac{399096487}{778377600}\pi^5.
\end{aligned}
\]

Their difference is the independently established bare kernel at
this source, since \(\lambda_7=1\). The archived polynomials retain
all balanced sources and do not use this evaluation to infer any
coefficient.
