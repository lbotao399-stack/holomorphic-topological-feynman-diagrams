# Uniform Laurent certificate for every integer K5 level

The [regular four-dimensional reduction](../four_dimensions.md) gives

$$
I_q(K_5;\alpha)\in\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)
$$

for every strictly convergent positive-integer input. This directory supplies the missing explicit finite-part argument and an independent FORM/FORCER replay. The proof uses the all-index three-loop reduction theorem with its **uniform master-depth bounds**, then derives every required master coefficient from gamma functions and the three glue-and-cut equations. It does not infer an all-level statement from a finite set of successful integrations.

The new direct integral, in the existing edge order, is

$$
I_6(K_5;1,1,2,2,5,5,5,5,5,5)
=-\frac{34395401}{3919104}
-\frac{60841}{2592}\zeta(3)
+\frac{4495}{126}\zeta(5).
$$

Its four-dimensional reduction reproduces the independently generated level-six table exactly. The earlier 34 full rational master vectors and all 66 level-ten table controls have also been replayed with the actual external dependencies.

## 1. The all-index hypothesis and the finite depth

Chetyrkin–Tkachov's theorem applies to massless three-loop two-point integrals with arbitrary integer propagator powers and a polynomial in scalar products in the numerator. Positive propagator powers and polynomial numerators are stated explicitly in §2, pp. 161–162, before equations (2.2)–(2.3); the terminating reductions are in §§4–6. Removing a zero-power line and keeping a negative power in the numerator stays within this class. [Original article](https://doi.org/10.1016/0550-3213(81)90199-1).

For the following calculation, use the master names of Baikov–Chetyrkin. Their Figure 1, p. 3, and equation (28), pp. 13–14, specify the maximal necessary Laurent coefficient for an **arbitrary** integral in this class. The paragraph following (28) explicitly states that the omitted coefficients cannot affect its finite part. Equivalently, the rational coefficient multiplying each master has the following pole bound at \(\epsilon=0\):

| Master | Maximal coefficient pole | Last master coefficient needed |
|---|---:|---:|
| \(N_0\) | 0 | \(\epsilon^0\) |
| \(L_1\) | 2 | \(\epsilon^2\) |
| \(P_1\) | 3 | \(\epsilon^3\) |
| \(P_2\) | 3 | \(\epsilon^3\) |
| \(P_3\) | 4 | \(\epsilon^4\) |
| \(P_4\) | 2 | \(\epsilon^2\) |

These bounds are an input from the published reduction theorem, not a pattern extracted from the present test cases. The certificate independently derives the master coefficients and verifies all possible finite-part combinations allowed by those bounds. [Baikov–Chetyrkin, arXiv:1004.1153v2](https://arxiv.org/pdf/1004.1153v2).

## 2. The complete required master coefficients

Set \(d=4-2\epsilon\), as in the existing reduction. In the normalized measure the one-loop integral is

$$
G(\alpha,\beta)=
\frac{\Gamma(\alpha+\beta-2+\epsilon)
\Gamma(2-\alpha-\epsilon)\Gamma(2-\beta-\epsilon)}
{\Gamma(\alpha)\Gamma(\beta)\Gamma(4-\alpha-\beta-2\epsilon)}.
$$

Use the common normalization \(G(1,1)=1/\epsilon\). It divides each loop by the analytic unit \(\epsilon G(1,1)\), whose value at zero is one. Since the complete original integral is regular, this common change of measure leaves its limiting value unchanged. Integer shifts of a gamma argument are evaluated by

$$
\frac{\Gamma(m+a\epsilon)}{\Gamma(1+a\epsilon)}=
\begin{cases}
\displaystyle\prod_{j=1}^{m-1}(j+a\epsilon),&m\ge1,\\[4pt]
\displaystyle\frac1{\prod_{j=m}^{0}(j+a\epsilon)},&m\le0.
\end{cases}
$$

The primitive masters are exactly

$$
P_1=\frac{G(2\epsilon,1)}{\epsilon^2},\qquad
P_2=\frac{G(\epsilon,1)}{\epsilon^2},\qquad
P_3=\frac{G(\epsilon,\epsilon)}{\epsilon^2},\qquad
P_4=\frac1{\epsilon^3}.
$$

After the rational gamma shifts, the coefficient of \(\zeta(n)\epsilon^n\) in the normalized logarithm is the following polynomial minus its value at \(a=b=0\), divided by \(n\):

$$
(-1)^n\big[(1+a+b)^n-a^n-b^n\big]
+(1+a)^n+(1+b)^n-(2+a+b)^n.
$$

At \(n=2\) it is zero. At \(n=3,4\) it equals, respectively,

$$
-2(a^2b+a^2+ab^2+3ab+2a+b^2+2b),\qquad
-3(a^2b+a^2+ab^2+3ab+2a+b^2+2b).
$$

The full weight-five polynomial is included in [symbolic_checks.json](symbolic_checks.json). The first product of two irrational logarithm terms has order six; the rational prefactors of the primitive masters have pole orders two, two and one. Consequently gamma coefficients through order five suffice for every entry below.

The coefficient of \(P_2\) in the second equation below includes \((3d-8)\). This factor is visible in the primary PDF; some text extractions omit it. Equations (25)–(27) give

$$
\begin{aligned}
L_0={}&\frac{3(3d-10)(d-3)}{(d-4)^2}L_1
+\frac{4(d-3)^2}{(d-4)^2}P_4
+\frac{32(2d-7)(d-3)^2}{(d-4)^3}P_1\\
&-\frac{12(3d-8)(3d-10)(d-3)}{(d-4)^3}P_2
+\frac{4(9d^2-65d+118)(3d-8)(2d-5)}{(d-4)^4}P_3,\\[2pt]
N_2={}&-\frac{16(2d-7)(d-3)^2}{(d-4)^3}P_1
+\frac{(3d-8)(3d-10)(d-3)}{(d-4)^3}P_2\\
&+\frac{10(3d-8)(3d-10)(2d-5)(2d-7)}{(d-4)^4}P_3,\\[2pt]
N_1={}&\frac{(3d-10)(d-3)}{(d-4)^2}L_1
+\frac{8(2d-7)(d-3)^2}{(d-4)^3}P_1\\
&-\frac{2(3d-8)(3d-10)(d-3)}{(d-4)^3}P_2
+\frac{4(3d-8)(2d-5)}{(d-4)^2}P_3.
\end{aligned}
$$

The glue-and-cut theorem states that these four finite cuts have the same value at \(\epsilon=0\). Substitution of the primitive gamma integrals into \(N_2\) first cancels every pole and gives \(N_2(0)=20\zeta(5)\). Thus \(N_0(0)=20\zeta(5)\). Solving the last equation for \(L_1\) determines its complete coefficients through order two: the inverse of its displayed coefficient has a zero of order two, so no positive-order coefficient of \(N_1\) is required. The first equation then independently reproduces \(L_0(0)=20\zeta(5)\), again with every pole cancelling. This is the derivation performed by the checker; the master coefficients are not read from a table.

Here are all the required nonzero coefficients. Every omitted coefficient within the depth in §1 is zero.

| Master | Power of \(\epsilon\) | Exact coefficient |
|---|---:|---|
| \(N_0\) | 0 | \(20\zeta(5)\) |
| \(L_1\) | −3, −2, −1 | \(1/3\) at each power |
| \(L_1\) | 0 | \(-7/3+14\zeta(3)/3\) |
| \(L_1\) | 1 | \(-67/3+14\zeta(3)/3+7\zeta(4)\) |
| \(L_1\) | 2 | \(-403/3+86\zeta(3)/3+7\zeta(4)+126\zeta(5)\) |
| \(P_1\) | −2 | \(-1/3\) |
| \(P_1\) | −1 | \(-4/3\) |
| \(P_1\) | 0 | \(-16/3\) |
| \(P_1\) | 1 | \(-64/3+16\zeta(3)/3\) |
| \(P_1\) | 2 | \(-256/3+64\zeta(3)/3+8\zeta(4)\) |
| \(P_1\) | 3 | \(-1024/3+256\zeta(3)/3+32\zeta(4)+64\zeta(5)\) |
| \(P_2\) | −2 | \(-1/4\) |
| \(P_2\) | −1 | \(-5/8\) |
| \(P_2\) | 0 | \(-27/16\) |
| \(P_2\) | 1 | \(-153/32+3\zeta(3)/2\) |
| \(P_2\) | 2 | \(-891/64+15\zeta(3)/4+9\zeta(4)/4\) |
| \(P_2\) | 3 | \(-5265/128+81\zeta(3)/8+45\zeta(4)/8+21\zeta(5)/2\) |
| \(P_3\) | −1 | \(1/36\) |
| \(P_3\) | 0 | \(35/216\) |
| \(P_3\) | 1 | \(991/1296\) |
| \(P_3\) | 2 | \(26207/7776-11\zeta(3)/18\) |
| \(P_3\) | 3 | \(670951/46656-385\zeta(3)/108-11\zeta(4)/12\) |
| \(P_3\) | 4 | \(16852031/279936-10901\zeta(3)/648-385\zeta(4)/72-13\zeta(5)/2\) |
| \(P_4\) | −3 | \(1\) |

## 3. Arbitrary coefficients and the two pole equations

Give each master an arbitrary rational-function coefficient satisfying its bound in §1. There are 31 independent rational Laurent coefficients that can reach the finite part. The checker leaves all 31 as independent symbols and verifies, identically,

$$
[\epsilon^{-1}\zeta(4)]=\frac32[\epsilon^{-2}\zeta(3)],
\qquad
[\epsilon^0\zeta(4)]=\frac32[\epsilon^{-1}\zeta(3)].
$$

Here brackets mean the coefficient of the indicated Laurent/zeta monomial in the full master combination. Its coefficients at powers −5, −4 and −3 are rational. At power −2 only a rational number and a rational multiple of \(\zeta(3)\) can occur. Finiteness and [Apéry's irrationality theorem](https://www.numdam.org/item/AST_1979__61__11_0/) force these two coefficients separately to vanish. The first displayed identity then removes \(\zeta(4)\) from the simple pole. That pole is again a rational number plus a rational multiple of \(\zeta(3)\); finiteness makes both zero. The second identity removes \(\zeta(4)\) from the finite part.

The coefficient table contains no other irrational monomials through the required depths. Therefore every finite combination in this uniformly bounded module has value in \(\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)\). Neither irrationality of \(\zeta(5)\) nor linear independence involving it is assumed. The two pole equations are necessary: a single-row statement about the simple pole would not by itself control an intermediate \(\zeta(3)/\epsilon^2\) term.

## 4. Why every K5 input lies in this module

For the fixed positive integer powers, strict convergence gives \(0<\alpha_e<q\). Keep \(\beta_e=q-\alpha_e\) fixed while continuing the dimension from \(2q\) to \(2q-2\epsilon\). The original position integral is analytic near zero. Each Gram shift has factor

$$
\frac8{(2h-1-2\epsilon)(2h-2-2\epsilon)(2h-3-2\epsilon)},
\qquad 2\le h\le q-1,
$$

which is regular at zero. The resulting Gram polynomial is finite for every integer \(q\). Every monomial is retained, including negative denominator powers as numerator factors.

For a monomial with all nine nonconstant distances present, the existing first-deletion identity divides by

$$
4-2\epsilon-2a-\sum_{j=1}^{3}b_j.
$$

Because \(a,b_j\ge1\), its value at zero is at most −1. Every branch reduces \(a+c_1+c_2+c_3\) by one and stops on its first zero. Its length is at most \(a+c_1+c_2+c_3-3\). The checker verifies the symbolic divergence identity, this strict divisor bound and every possible change of the terminating integer. Thus all coefficients before ordinary three-loop reduction are regular rational functions of \(\epsilon\). Multiplying the coefficients in §1 by these regular functions cannot worsen their pole bounds.

The first missing line identifies a planar three-loop two-point routing. Its complete polynomial numerator is allowed by the reduction theorem. The fixed unit line, all other denominator powers and all numerator terms are kept. The normalization \(\prod_e\Gamma(q-\alpha_e)/\Gamma(q)\) is rational. The original analytic integral is therefore a finite combination of precisely the kind established in §3, at every integer level.

The sharpness argument also remains uniform. The three existing level-four rows have coefficient determinant \(-1/3240\), recomputed here from their table entries. Multiplying a convergent integrand by \(U_{K_5}/U_{K_5}\) writes it as a sum of 125 convergent positive terms at the next level. Each term is bounded by the original integrand. Hence the spans are nested, and the span equals \(\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)\) for every integer \(q\ge4\). This is equality of rational spans, without asserting that the three real constants are linearly independent.

## 5. Exact external replay and scope

[verify.py](verify.py) uses SymPy exact rationals; it rejects floating-point coefficients. Its default run derives the six master coefficient lists, checks all three glue-and-cut equations, checks the arbitrary-coefficient identities and first-deletion algebra, and compares the result with [symbolic_checks.json](symbolic_checks.json).

With the two dependency paths supplied, the same program performs the original full 34-vector replay and a new direct level-six integral. It compares every Laurent result with the independent stored scalar table. [external_checks.json](external_checks.json) records the actual dependency version, exact FORCER revision, complete output and historical certificate hash. [verify.log](verify.log) records the combined run.

```sh
python3 explore/circuit-general/k5-boundary/uniform-certificate/verify.py
python3 explore/circuit-general/k5-boundary/uniform-certificate/verify.py \
  --form /path/to/form --forcer /path/to/forcer
```

The replay uses FORM 5.0.2 and [FORCER commit 68a30bfb2aec3672a2f674ca8666bfc970105e24](https://github.com/benruijl/forcer/tree/68a30bfb2aec3672a2f674ca8666bfc970105e24). Exact rational reduction runs before expansion; the existing expansion calls retain even zetas, so their disappearance is tested. The level-ten part remains an exact determinant/table calculation, not a claim that FORCER directly integrated all 66 level-ten inputs. [FORCER construction and three-loop reduction graph, §§2–5 and Figure 3](https://arxiv.org/pdf/1704.06650v1).

The result is for absolutely convergent positive-integer periods and the finite current combinations already reduced to them. It does not assert noninteger-pole closure or identify a finite subtraction prescription for divergent original periods. The all-index master reduction remains an explicitly cited mathematical input; the calculation here checks its complete required Laurent output and the K5 application, rather than claiming a formal verification of all FORCER source code.
