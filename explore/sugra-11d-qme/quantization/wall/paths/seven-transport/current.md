# Six vectors with one current at determinant order eleven

At $(q,h)=(21,6)$ the [second-copy term](../higher/cycles.md) with a cycle has one closed two-form current and the [degree-nineteen coefficient](../nineteen.md)
$$
                 (\det E)^3\otimes\operatorname{Sym}^2(\Lambda^2 E).
$$
The translation generators carry only the linear vector action. The closed current has its full Lie derivative. After moving translations from the first factor to the other slots, the resulting point transport cohomology in degree six vanishes. Together with [six vectors without a current](../eleven-six/) this clears the entire position. At $(q,h)=(20,7)$ there are no extra currents. The [generator list](../eleven-cycle/#the-translation-generators-of-gauge-degree-twenty) there gives $6\le\lambda_5\le\lambda_1\le8$, so [degree seven](README.md) applies directly at each filtered generator.

Represent the current by the exterior derivative of a potential $\varepsilon e^{p(z)}$, where $\varepsilon$ is a covector modulo $p$. Use determinant exponent eight and the symmetric pair of exterior forms $D,D'$ as in the [two-current calculation](../eleven-two/). We use the [seven-slot contraction equations](README.md#relative-representatives-and-the-contraction-equations) with the current included among the remaining arguments. Relative representatives suffice. Indeed positive linear cohomology requires linear degree at least three and hence at most three remaining vector momenta. Together with the current momentum this leaves at most four strips, and the potential and exterior forms give at most three more fifth covectors.

## Three quadratic insertions

Use the [four-momentum calculation](README.md#three-insertions-at-four-momenta) with three vector rows and the potential as row four. To reach eight fifth covectors the three quadratics have charge five or six. In the first case both exterior forms and the potential supply a fifth label and the three vector polarizations are horizontal. In the second case the net number of fifth covectors from these five arguments is two. The fourfold tests with at least two squares still have zero restriction. After the strip common to the squares and the other three momentum strips, the two remaining quadratics, the exterior forms and the potential contribute at most $4+2+1=7$ fifth labels.

For $X=z^j z^k e_i$ use the [one-form action](../eleven-cycle/#five-independent-momenta). The potential transforms by inverse transpose, and the vector correction at slot four in formula (4) of the seven-slot proof is replaced by
$$
          \varepsilon(e_i)\left(
             R_{4k}\big|_{\varepsilon=e^j}
             +R_{4j}\big|_{\varepsilon=e^k}
                           \right).
$$
These two terms come from differentiating $X$ in the Lie derivative of the one-form. The vector rows may be permuted simultaneously with the frame by $S_3$. The array has the alternating sign since the determinant power is even. The [current mode](triples.cpp) has 5496 entries, and the same 1190 four-argument relations give rank at least 4799 at both [tested primes](current.log).

For the primitive take the cubic and quadratic coefficients $(z^5)^3 e_u,(z^5)^2e_v$, the three horizontal vector polarizations, the fifth component of the potential and one fifth component of each exterior form. The [polynomial extension](README.md#three-insertions-at-four-momenta) costs one additional inverse determinant from the potential. The eight factors cancel exactly. The potential component vanishes on gradients because the current momentum is the fourth row, and the fifth column of the inverse frame is killed by that row. Thus the primitive tests a closed current by the polynomial Koszul identity. The first five inverse columns give order at least five in every ordinary vector momentum.

In the signed orbit count on three labels the fourth horizontal label is fixed. The identity fixes $4^2\cdot10\cdot3^3=4320$ entries. For a transposition the fixed outputs give $2^2$, the unordered form labels give four possibilities, and the ordinary polarizations give $1\cdot3$ possibilities. A three-cycle fixes only the fourth output label and form label, leaving three choices of polarizations. Thus the alternating dimension is
$$
                    \frac{4320-3\cdot48+2\cdot3}{6}
                      =697=5496-4799 .
$$
The same test on $Y_a,Y_v,z^a z^5 e_u$ detects these entries injectively, since the Lie derivative on the current would retain all three quadratics in the primitive. Hence the triple contraction is removable.

## Two quadratic insertions

Order the frame as three vectors, the current, then a fourth vector. In the [ordered filtration](README.md#ordered-five-momentum-calculation) on row five the leading equations are unchanged. The potential correction differentiates row four. The matrix unit $R_{5j}$ for $j\ne5$ on the potential only increases its input fifth weight and is removed at fixed $d$. Here
$$
                     8-2-1\le d\le 8+3 .
$$
These are all among the tested double values. For the primitive with one quadratic the lower bound on ordinary orders is $8-2-1-2=3$, and for one cubic it is two. Both are polynomial on the potential quotient by the same gradient identity. Alternate on the four ordinary vectors only. The [two bracket identities](README.md#removing-the-double-contraction) apply with the current held as spectator in the contractions, so the entire double restriction can be removed.

## One quadratic insertion

Use five ordinary momenta and freeze the highest order of the current potential. The [single-insertion proof](README.md#removing-the-single-contraction) applies with $2\le d\le8+4$. At fixed degree the polynomial potential symbols annihilating gradients form a linear representation. Solve in its weight spaces, so every subtraction still annihilates gradients. The pole test uses the five ordinary momenta only. The Lie action on the potential lowers its degree by one. The descent ends at degree one since a constant two-form at the origin has zero quadratic action there. Equivalently a degree-zero potential symbol obeying the gradient identity is zero. Alternate the resulting primitive on the five vector arguments.

For its low-order test freeze one vector to the constant $e_s$. Use a frame of four remaining vectors and the potential as row five. Choose $i,l$ distinct among the four vector labels avoiding $s$, and use the triangular quadratic $z^i z^l e_l-\tfrac12(z^i)^2 e_i$. The weight $\mu_i$ is eight plus the number of vector labels $i$ minus the number of such labels in $D,D'$ and the potential. It is at least five. The triangular argument applies with this signed weight. In particular the potential correction replacing $e^l$ by $e^i$ lowers the weight, and the correction leaving $e^l$ unchanged uses $R_{5i}$ which also lowers it. For the square term $R_{5i}$ again lowers the weight. Thus the only diagonal is the [nonzero vector diagonal](../eleven-six/#a-quadratic-with-triangular-action). Vanishing on constants follows, and bracketing as in the single-insertion proof gives vanishing on the other low orders. This proves exactness.

Run the [current replay](current.sh) for the extra triple calculation and the [ordered replay](replay.sh) for the shared matrices.
