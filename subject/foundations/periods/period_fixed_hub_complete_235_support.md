# Complete marked graph census over the primes 2, 3, and 5

This applies to the strict two-star graph and its canonical six-HPL motivic lifts \(G^{\mathfrak m}(x)\). Choose \(0<x\le 1/2\) modulo the graph's reflection \(x\leftrightarrow 1-x\). Nothing here implies numerical transcendence or algebraic independence.

## Completeness of the small arithmetic census

Write \(x=a/c\) in lowest terms and \(b=c-a\). The support of the motivic lift is precisely the primes dividing \(abc\), by the separately proved unit-cut ramification result (midpoint uses the mixed weight-three/log-two cut). Thus the marks whose support is *contained* in \(\{2,3,5\}\) are in bijection with primitive positive triples
\[
0<a\le b<c,\qquad a+b=c,\qquad \operatorname{rad}(abc)\mid 30 .
\]
Use the established classical S-unit enumeration rather than a new height-bound or Diophantine algorithm. The primary source is the [von Känel–Matschke S-unit catalog](https://bmatschke.github.io/solving-classical-diophantine-equations/), [its 17-triple data for 2,3,5](https://bmatschke.github.io/solving-classical-diophantine-equations/s-unit-equation/solutions_2_3_5.txt), and its [methods paper](https://arxiv.org/abs/1605.06079), §3. The same 17 associate classes are also independently stated in [the p-smooth partial fields paper](https://combinatorialpress.com/jcmcc-articles/volume-124/the-p-smooth-and-p-golden-partial-fields/), Theorem 3.1. The symmetry associates there reduce to a unique marked point in our interval: for any distinct positive primitive triple, the two points of its anharmonic orbit in \((0,1)\) are \(a/c,b/c\), and the doubled midpoint has one such point. Completeness is from the published classification, not a search up to an assumed height.

The catalog has twelve triples of radical 30. They give exactly the twelve marks certified in the preceding fixed-exact-support determinant. The five remaining marks have smaller support: \(1/2\), \(1/3\), \(1/4\), \(1/9\), \(1/5\). Consequently there are exactly twelve points with *equal* support \(\{2,3,5\}\) up to reflection, and all twelve are jointly algebraically independent as the stated motivic lifts.

## A strict gap between prime-only detection and motivic independence

In the following column order there are sixteen nonmidpoint marks:
\[
1/3,\ 1/4,\ 1/9,\ 1/5,\ 2/5,\ 1/6,\ 3/8,\ 4/9,\ 
1/10,\ 1/16,\ 1/25,\ 9/25,\ 2/27,\ 5/32,\ 1/81,\ 3/128.
\]
Use the same right-nested bracket convention as in the exact-support proof. The row words are
\[
00101,\ 01101,\ 10001,\ 00202,\ 00102,\ 00212,\ 00112,\ 01102,\
01112,\ 01202,\ 01212,\ 02202,\ 02212,\ 10002,\ 10012,\ 10101 ,
\]
where digits denote \(D_2,D_3,D_5\). Rational contraction through the nine-word symbol of \(C=-2G\) gives determinant
\[
-303537633911728201968336388648599552000000.
\]
These degree-five weight-one prime Lie derivations annihilate \(G^{\mathfrak m}(1/2)\), because \(D_2\) is the only available prime letter there, whose length-five self-brackets are all zero. Equivalently the formal unit symbol has \(U=0\). Thus the rank of *all* prime-only degree-five Lie evaluations on the complete 17 marks is exactly 16.

The separate exact midpoint proof gives \(D_2(G^{\mathfrak m}(1/2))=0\) and \(D_2^2D_{\zeta(3)}(G^{\mathfrak m}(1/2))=-56\) with its indicated weight-three quotient normalization. The commutator \([D_2,[D_2,D_{\zeta(3)}]]\) therefore acts by the nonzero constant \(-56\) on this column. Its values on the remaining columns need not be known: adding this row and the midpoint as first column gives a block-triangular 17-square derivation matrix. Inverting it and using the exact polynomial partial-derivative argument proves that **all seventeen** canonical motivic graph lifts are jointly algebraically independent. This is a strict example of the limitation of the weight-one-prime-only Lie method, not a dependence inferred from rank deficiency.

## Reproduction

The standalone **period_fixed_hub_complete_235_support.py** validates the primitive representatives and their supports, reconstructs the brackets and valuation rows, and performs exact rational elimination. An independent JS Bareiss calculation reproduced the displayed determinant. The proof of completeness of the input list is the cited arithmetic classification.
