# The ten constant-form operators at fourth order

Use [the relative comparison](STRONG.md) at unit coupling. The integrated symbols in $S$ have at least two derivatives on vectors, at least one on field strengths and all ten equations $D_f=0$. At integrated weight 35 the following are **dimensions before applying $Q$**. The middle column counts the image of the ordered product of the ten $D_f$ on positive symbols of weight 25.

| Inputs $m$ | Product image | Quotient | $\dim S^m_{35}$ |
|---:|---:|---:|---:|
| 6 | 0 | 0 | 0 |
| 7 | 23 | 0 | 23 |
| 8 | 1,090 | 0 | 1,090 |
| 9 | 19,163 | 0 | 19,163 |
| 10 | 182,843 | 0 | 182,843 |
| 11 | 1,071,421 | 2 | 1,071,423 |
| 12 | 4,175,046 | 4 | 4,175,050 |
| 13 | 11,438,011 | 4 | 11,438,015 |
| 14 | 22,900,075 | 8 | 22,900,083 |

The quotient complex is exact at $m=11,12,13$. In particular every class of the [fourth-order residual](README.md) has a representative given by the ten operators on one positive twelve-input seed. The upper bound on the relative obstruction space is $4\,175\,046$. The [seven-input minor](SEVEN.md) and the [eight-input minor](eight/) give $H^{12}(E(5|10),\mathfrak{sl}_5)_{25}=H^{13}(E(5|10),\mathfrak{sl}_5)_{25}=0$.

## Fixed positive length

For each $m$ keep the terms preserving positive length in the ordinary relative differential. Use degree shifted by $-(m+5)$, and denote the polynomial, origin-supported and punctured complexes by $P_m,L_m,U_m$ respectively. The ten coordinates are the entries of the constant two-form $f$ in a volume frame. The [positive momentum calculation](../third-order/uniqueness/positive.md) gives only the five-translation row since $m\ge6$. It applies before taking invariants and in every positive cost. Filter by twice the auxiliary degree minus positive cost. The filtration increments for transport, the constant-form action and the quadratic contraction are zero, one and two. Its range at fixed auxiliary degree is bounded by translation count. The projection to the balanced quotient is linear over the coordinate ring of $f$ and remains a comparison after each localization, hence on the augmented Čech cone computing supports. This does not require flatness of the Laurent quotient. For the punctured calculation one can work with the bounded exterior degrees and fixed auxiliary degree as in [the orbit argument](STRONG.md#localization-below-the-diagonal).

* $P_m$ in degree $s\ge0$ uses coefficients of polynomial degree $s$ in $f$ and positive cost $35+s$. Its differential is $D_f$ up to a common sign, so $H^0(P_m)=S^m_{35}$ and negative degrees vanish.
* $L_m$ in degree $-b\le0$ uses all-negative powers of total degree $-10-b$ and positive cost $25-b$. Its Euler characteristic $\chi_m$, positive at zero, is $(-1)^{m+5}$ times the [coefficient by length](../third-order/uniqueness/weight25/rows.log). In particular $H^1(L_m)=0$.

All groups use special-linear invariants. The fixed-length complexes and the exact sequence of supports are equivariant, so taking invariants is exact in each character. The auxiliary grading plus the selected scaling character bounds the jet orders in every degree of the comparison.

Take $f_i$ to be the ten scalar coordinates in lexicographic order of the pairs of axes and $D_i$ the actions for the corresponding basis two-forms. The map $H^0(L_m)\to H^0(P_m)$ has image the tenfold product on the stated seeds. Indeed a balanced seed $C$ of cost 25 gives the endpoint
$$
 \frac{C}{f_1\cdots f_{10}}.
$$
In the augmented Čech complex, a lift on an intersection indexed by $I$ has numerator the product in increasing order of the $D_j$ for $j\notin I$ applied to $C$, and denominator $\prod_{i\in I}f_i$. With total differential $\delta_{\mathrm{Cech}}+(-1)^{|I|}D_f$ use the sign of sorting the concatenation of $I$ and its complement. Reversing the sign of the vertical differential multiplies each lift by $(-1)^{|I|}$. The [independent incidence check](endpoint.log) tests all $2\cdot10\cdot 2^9=10\,240$ signed omissions for the two choices. Multiplication by $f_i D_i$ for $i\in I$ removes that denominator and adds $D_i$ to the complementary list. Sorting gives the Čech omission sign up to a common sign depending only on size. For $i\notin I$ the product is zero, by the [balanced anticommutator](../third-order/uniqueness/brackets/#computing-before-conservation). This lifts to $D_1\cdots D_{10}C$ on the empty index set up to one overall sign. There is no factorial. The top row is a quotient of these endpoints, so this gives the full image.

## Computing the missing dimensions

By the support sequence $H^0(P_m)\to H^0(U_m)$ is onto. For $b\ge1$ one has $H^{-b}(L_m)=H^{-1-b}(U_m)$, and $H^{-1}(U_m)$ injects into $H^0(L_m)$ as the kernel of the product map. Hence
$$
 \dim\operatorname{im}(D_1\cdots D_{10})
 =\chi_m-\sum_{\substack{b\ge0\\\mathrm{punctured\ degrees}}}
                    (-1)^b\dim H^{-1-b}(U_m).
$$

To evaluate this alternating sum, keep the [cochain orbit calculation](STRONG.md#localization-below-the-diagonal), now allowing the whole range of negative shifted degrees. At shifted degree $-1-b$ the ordinary degree is $m+4-b$. With $n$ planar slots, $u$ shear letters, $c$ traceless normal letters and $2-j$ planar translations, let $a'$ be the shear cohomology degree, $a=6-a'$ and $r$ the planar Hamiltonian weight. The two equations give
$$
 m=n+u+c,\qquad r=5+b+c-2j,\qquad a=u+3c-15-3j+3b.
$$
For $j>0$ planar transport requires $n=r=0$ or $n=r=j=1$. Neither is possible for $b\ge0$. For $b=-1,-2$ the first condition would require $j=2$ and $c=0,1$ respectively, with $a<0$ for all $m$ in the table. More generally the first condition implies $c=2j-5-b$ and $a=m-25+j+b\le m-30+3j<0$. The second implies $c=-2-b$ and $a=m-23+b\le m-25<0$. The exclusions therefore apply even at adjacent degrees in the transport filtration. Thus $j=0$ for all needed degrees and $b\le7$ by $a\le6$. On the top translation component use shear duality in complementary degree and the [trace exact sequence](../third-order/uniqueness/weight25/#stabilizer-cohomology-by-trace-removal). The [replay](endpoint.py) checks these restrictions before counting the Levi multiplicities.

For $b=-1,-2$ the only nonzero contributions are
$$
 (u,c,a',r,n)=(0,7-b,0,12,m-7+b),\qquad 3\le n\le6 .
$$
These are two copies of the balanced planar invariants, since both degrees eight and nine have two independent traceless matrix invariants. With $M$ the traceless normal matrix they are
$$
 \big((\operatorname{tr}M^2)^4,\,
       (\operatorname{tr}M^2)(\operatorname{tr}M^3)^2\big),\qquad
 \big((\operatorname{tr}M^2)^3\operatorname{tr}M^3,\,
       (\operatorname{tr}M^3)^3\big).
$$
Higher sheaf differentials increase $a'$. None can enter shifted degree zero or leave it. Consequently all differentials within the negative degrees cancel from the displayed alternating sum, and the degree-zero count computes the quotient without any degeneration assumption in negative degrees. This proves the table.

## The induced differential on the quotient

At shifted degree zero there is only $a'=0$. Restrict to the orbit point, to positive planar Hamiltonians and to normal linear forms as in the [signed evaluation](STRONG.md#signed-elimination-of-the-last-row). This reads the degree-zero puncture image injectively because invariant sections are detected at that point. On ordinary polynomial representatives the evaluation intertwines the length-increasing term with the planar bracket. In particular the kernel of the restriction is a subcomplex of $S$ on these arrows, even though the full relative differential need not be linear over the constant-form polynomial ring.

In the planar relative complex at weight ten, take the two translations first. For at least two positive slots, the two-variable cubic ideals have full momentum depth. At zero or one slot the lower transport terms require weight zero or one, which cannot supply total weight ten. Only the top two translations survive, giving the balanced positive complex at weight twelve. Its differential is the planar bracket. By the [planar relative ranks](../../further-twist/coherence/planar.md#exterior-chains) this complex is exact. For lengths three through seven its dimensions and outgoing cochain ranks are
$$
 (1,2,2,4,3),\qquad (1,1,1,3,0).
$$
In particular the two independent normal spectators at degree eight give the quotient segment
$$
 2\xrightarrow{\ 2\ }4\xrightarrow{\ 2\ }4\xrightarrow{\ 2\ }8
$$
in lengths eleven through fourteen. A closed twelve-input symbol can be adjusted by the differential of a lift at length eleven so that its restriction vanishes. Conversely a primitive of a product representative already has zero restriction, by injectivity of the first arrow. Thus the positive product subcomplex computes the same cohomology at length twelve. Exactness of the quotient at lengths twelve and thirteen gives the same comparison at length thirteen by the cohomology sequence. This does not assert that the two remaining large ranks exhaust its middle dimension.

Run from this directory after the [weight twenty-five replay](../third-order/uniqueness/weight25/#bounds).

```sh
python3 -IB endpoint.py | cmp - endpoint.log
```
