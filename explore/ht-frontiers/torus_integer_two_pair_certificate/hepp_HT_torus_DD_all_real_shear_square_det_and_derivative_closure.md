# Fully distinct two-pair shell: remove algebraicity of the real shear

## Statement

In the normalized paired scalar torus contrast at fixed real SPD Gram with precisely two shortest unoriented pairs, take independent primitive integer sources and a nonzero real covector. Suppose both pairs have distinct nonzero absolute source projections (D/D). At every real shear, either the full contrast vanishes identically by the exact equal-norm swapped-signature symmetry with odd covector, or the geometric action survives. For transcendental normalized shear the nonreflection class already survives by S3. For algebraic shear the previous isolated-pole or matched-signature theorem gives its original cap (≤52 for pole separation). In the full reflection null this does not assert a later action. The result concerns this scalar contrast, not a gauge anomaly or moving-geometry estimate.

References on PR #3: `explore/ht-frontiers/torus_integer_two_pair_certificate/hepp_HT_torus_compiled_unique_and_isolated_pole_tie_theorem.md`, `hepp_HT_torus_distinct_top_generator_pole_nonvanishing.md` in the same directory, and the equal-norm swapped-signature exact classification. The old pole proof requires algebraic normalized geometry but permits arbitrary real d through the determinant of two actual jet rows; this note removes that geometry hypothesis by exact low-order arithmetic. Once combined with the D/Z partial-fraction theorem and the previous resonant pair cases, the open two-pair shapes are all covered.

## Polynomial rows and the two independent coefficients

Orient the shortest pairs k,l and let their projection columns for a,b be (n,p),(j,q), so $n j p q\ne0$, $n\ne\pm j$, $p\ne\pm q$. Write $t=k\cdot l$ in their length-one normalization and $H=1-t^2$. In the k orthonormal frame use covector $(D,\sqrt H E)$. The two transverse source numerators in this frame are $(p-nt,q-jt)$ with divisor $\sqrt H$. In the l frame they are $(tp-n,tq-j)$ with the same divisor, and covector coordinates are $(tD+HE,\sqrt H(-D+tE))$. These signs are a fixed rotation convention; in particular the determinant $jp-nq$ has identical sign in the two S2 denominator formulas.

Set $x=n-j$, $y=p-q$, $\delta=jp-nq$. Multiplying each combined row by its explicit nonzero common factors makes it a polynomial row in t with rational coefficients for fixed labels. More precisely the two rows used in the replay are the coefficients of $27\delta x^2 y^2 H\,S_2$ and $108 x^4y^4 H^2\,S_3$ in $(D,E)$. Let $F(t)$ be their determinant. Their computed square determinant is

$$
F(0)=1536 x^2 y^2\delta^2(n^2+p^2-j^2-q^2)
(x^2+y^2)(3x^4-2x^2y^2+3y^4).
$$

Thus $F$ is not identically zero except possibly at equal Euclidean lengths of the integer projection columns. On that locus $x(n+j)+y(p+q)=0$, so write $(n+j,p+q)=(-uy,ux)$; independence gives $u\ne0$. There the exact first derivative is

$$
F'(0)=32u^3x^2y^2(x^2-y^2)(x^2+y^2)
\left(81x^8+186x^6y^2+314x^4y^4+186x^2y^6+81y^8\right).
$$

Every factor except $x^2-y^2$ is nonzero. If $x=y$, the label pair along l is $(-j,-n)$; if $x=-y$, it is $(j,n)$. These are precisely the equal-norm swapped signatures with an integral source-exchange reflection for every t. The exact reflected scalar contrast annihilates the odd covector and the even component survives by S3, as in the prior theorem.

Outside that reflection case $F$ is a nonzero rational polynomial, so simultaneous vanished S2/S3 rows against one nonzero d force algebraic t. Therefore all transcendental t are decided by the two low rows. Any remaining algebraic t falls under the existing pole or exact symmetry classification. An individually matched unequal-norm signature cannot occur here: it would force |n|=|p| and |j|=|q|; the shortest basis is unimodular and both sources primitive, hence all four magnitudes would be 1, contradicting D/D. For equal norms, unmatched off-axis signatures are already covered by pole isolation and genuinely matched signatures by the swapped theorem. The quarter-turn matched branch at square is included there.

## Self-contained exact determinant computation

The replay computes the signed symbolic square determinant and its derivative at the only relevant equal-norm locus. It substitutes the parameterization before differentiation assembly, avoiding a large interpolation. Both identities are admitted only as exact symbolic zeros. Cold runtime 3.14s wall, EXIT0.


[Standalone Python/SymPy replay](verify_distinct_pair_all_real_shear_square_determinant.py).
