# Independent check of the fourth-order perpendicular swap

I verified the [right-angle calculation](../../explore/line-defects/4d-cs-crossing/fourth/k4/swap.md)
with an independent [script](2026-12-13-swap-fusion.py) and [receipt](2026-12-13-swap-fusion.json).
The only imported calculation data are the six integer polynomials in
[swap-field.json](../../explore/line-defects/4d-cs-crossing/fourth/k4/swap-field.json).
The result is
$$
J-\frac{32\pi^2}3A
 =\frac{5\pi^4}{48}+\frac{7\zeta(3)}{12}
   -\frac{23\pi^2}{72}-\frac{15}2,
\qquad
 u(1/2)=0 .
$$
All notation for edges, polynomials and integrals below follows the right-angle calculation.

## Normalization and signs

I enumerated the sixteen spanning trees of the complete graph on four vertices. Their complement sum gives $G$. Scaling the reciprocal conductances by the product $\Pi$ of all six resistances clears the original [paired Gaussian](../../explore/line-defects/4d-cs-crossing/fourth/paired.md). Its scaled determinant is $\Pi z(G-zZ)$, its full tree sum is $\Pi^2G$, and its two endpoint blocks on slots $(2,1)$ are
$$
\Pi^3\begin{pmatrix} Z&-a\\-a&Y\end{pmatrix},
\qquad
\Pi^3\begin{pmatrix} Z&-b\\-b&S\end{pmatrix}.
$$
The sign follows from taking the magnitude of the parallel-order chamber at the right angle. Its prefactor after the two gap moments is $3/(32\pi^2)$. Before rationalization, the two factors are $1/[\sqrt{Y}(\sqrt{YZ}+a)]$ and $1/[\sqrt{S}(\sqrt{SZ}+b)]$ in the resistance variables. I verified both rationalizations, the factor $v z^2(G-zZ)$ and the two permutations exchanging vertices $2,3$ and $1,3$. The $z$ integration by parts contributes the **positive** endpoint
$$
\frac13\sum_{j\ge1}\frac{1}{j(j+1)^2}
=\frac{2-\pi^2/6}3 .
$$
Both differentiated factors are increasing. Their split terms are separately integrable by the test below. The [adjacent path](../../explore/line-defects/4d-cs-crossing/fourth/path_right.md) has determinant $Y$, quadratic $Z$ at $Q=1$ and resistance sum $G/Y$. Integrating the two linear factors in the split interval $[0,y]$ gives $y[y^2/6+y(p'_1+p'_2)/(2Y)+p'_1p'_2/Y^2]$ before division by the cubed resistance sum. This recovers $F_J$ with the stated sign.

## A termwise projective proof of the boundary

Write $D=G^3 Q\sqrt{YZ}$ in this paragraph and $V_i=P_i/D$. The six components have 858 monomials. After multiplying the divergence equation by $2GQYZD$, the two sides agree on 2,101 nonzero monomials. I also checked convergence **after differentiation**, separately on
$$
 \frac{\partial_iP_i}{D},
 \qquad
 \frac{P_i\partial_i h}{hD}\quad (h=G,Q,Y,Z)
$$
whenever the numerator is nonzero. For a given such numerator $f$ and denominator $\prod h^{a_h}$, let $\nu_B$ be the minimum degree in the variables of $B$ over the monomials. The excess
$$
 |B|+\nu_B(f)-\sum_h a_h\nu_B(h)
$$
is at least $1/2$ for all 25 terms on all 62 nonempty proper subsets. The path and the two separated mixed numerators have minimum excesses $1/2,1/2,1$ with the denominator of the original integrals. In every one of the 720 increasing orders I checked that each denominator has a single monomial attaining all prefix minima simultaneously. In the chart with largest coordinate one, consecutive ratios run from zero to one. In logarithmic measure each monomial divided by the denominator is bounded by a constant times the product of these ratios raised to the associated excesses. This proves absolute convergence. Repeating on the three restricted faces gives minimum excesses $1,1/2,1/2$ in order $x,v,t$.

It follows that each homogeneous degree $-6$ term $\partial_iV_i$ may be integrated in its own projective chart with one coordinate **other than** $i$ fixed to one. At infinity with all the other coordinates fixed positive, $V_i$ decays at least as the inverse coordinate to the exponents
$$
 (1,\tfrac12,\tfrac32,1,1,1)
$$
in order $x,y,z,s,v,t$. These exponents follow from the top degrees in that coordinate. At zero the denominator is strictly positive. Fubini's theorem and the one-variable fundamental theorem therefore give precisely $-V_i|_{i=0}$ integrated on the restricted chart. There is no simultaneous-corner term. Only $x,t,v$ survive and their checked normal coefficients, including the factor $1/3$ from the divergence, give $2I_x+2(I_t+I_v)/9$.

## Summation by shifts and a second half-harmonic evaluation

The independent calculation checks the face changes of variables by computing the Jacobians directly. All radical factors are positive on the open domains. The $x$ face uses
$$
 (v,t,z,s)=\left(\frac a\mu,\frac{a\lambda}{\mu^2},
 \frac{a\lambda}{\mu^2}\Big(\frac{\lambda}b-1\Big),
 \frac{a(1-\mu-\lambda)}{\mu^2}\right)
$$
and then the odds substitution. Integrating the rational factor by partial fractions and using the product $a=\alpha w$ in the second moment yields the stated $Z_k$ formula. On the $t$ face the $x,\eta$ moments have denominators $(k-1)k$ and $k(k+1)$, and changing $v$ to $p$ leaves $(1-pu)^{-1}$ in both terms. On the $v$ face the two beta products are $1/[k^2(k+1)^2]$ and $2/[(k-1)k(k+1)^2]$.

I recovered the final summation directly from those moments. For the $H_k$ and $Z_k$ coefficients move the two shifted poles $k=\pm1$ to the origin by elementary partial fractions. Substitute the recurrences for $H_{k+1}$ and $Z_{k+1}$ in the resulting first differences, then move the shifted poles of the rational remainder in the same way. All extracted primitives decay at infinity. Starting at $k=1/2$ instead of $3/2$ and including the telescoping boundary gives
$$
-\pi^2-\frac{41}6+\sum_{k=1/2,3/2,\ldots}
\left(\frac{2H_k}{3k^2}+\frac{Z_k}{2k^2}+\frac5{4k^2}-\frac1{4k^3}\right).
$$
The triangular sum of $Z_k/k^2$ equals $5\pi^4/24$. Here is a check of the other sum requiring only real integrals. Insert $H_k=\int_0^1(1-x^k)/(1-x)\,dx$ and put $x=y^2$. Integrating by parts, using $\sum_{k>0}2y^{2k-1}/k=2\log((1+y)/(1-y))/y$ on the half-integer lattice, gives
$$
\sum_{k>0}\frac{H_k}{k^2}
 =2\int_0^1\frac{\log^2(1-y)-\log^2(1+y)}{y}\,dy .
$$
The upper boundary vanishes since the integrated series $\sum(1-y^{2k})/k^2$ is bounded there by a constant times $(1-y)(1+|\log(1-y)|)$. The minus-sign log square integrates to $2\zeta(3)$ by reflecting $y$ and expanding the denominator. Write $P$ for the plus-sign log square integral, $B$ for the corresponding product of the two logs. Squaring $\log(1-y^2)$ gives $P+2B=-\zeta(3)$. The absolutely convergent log products also give
$$
 B=\sum_{m,n\ge1}\frac{(-1)^m}{mn(m+n)}
  =\sum_{m\ge1}\frac{(-1)^m H_m}{m^2},
\qquad
 P=2\sum_{m\ge1}\frac{(-1)^m H_{m-1}}{m^2}
  =2B+\frac32\zeta(3).
$$
Their absolute majorant is the first log-square integral. Thus $P=\zeta(3)/4$ and $\sum H_k/k^2=7\zeta(3)/2$. Subtracting the positive mixed endpoint from the weighted face sum proves the claimed identity.

Finally, expansion of the comparison scalar through degree three and multiplication by the swap term gives $N^3/64+N/48-7/(24N)-1/(6N^3)$. Substitution into the [assembled matrix](../../explore/line-defects/4d-cs-crossing/fourth/assembly.md) proves equality in that channel at this angle. The check does not decide the separate identity channel or general angles.

Run from the repository root with python-flint and SymPy.

~~~sh
python3 -B notes/reviews/2026-12-13-swap-fusion.py | cmp - notes/reviews/2026-12-13-swap-fusion.json
~~~
