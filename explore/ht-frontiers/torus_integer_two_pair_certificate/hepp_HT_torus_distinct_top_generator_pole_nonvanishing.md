# Pole isolation proves nonvanishing of the distinct-label top-phase generator

For any real independent orthonormal-frame sources a=(n,A), b=(j,B) and any real nonzero covector d, assume n,j are nonzero integer projections with n≠±j. The rational top-phase generator T(z) in hepp_HT_torus_distinct_algebraic_24jet_rational_generator_bound.md is **never identically zero**. This includes equal source norms. Thus for an algebraic Gram, primitive integer sources, and nonzero algebraic d, a uniquely shortest distinct-label pair retains its geometric action by jet 24, without the extra numerator-test hypothesis of that earlier sufficient theorem. The proof does not treat resonances, shortest-shell ties, or transcendental Gram/covector algebraic cancellations.

## Isolate a non-real-axis and non-imaginary-axis pole

Independence ensures one of A,B is nonzero; exchange their names if necessary and take A≠0. For sign ε=±1 set α=n+ε i A, β=j+ε i B, z₀=−i/α. In the notation w_c=−i e_x−zc and q_c=|w_c|² (complex bilinear norm), z₀ is a simple root of q_a with real part nonzero and imaginary part −n/|a|². It is isolated from all q_b,q_{−b} roots: if the source norms differ their complex moduli differ; if norms agree their imaginary parts differ because n≠±j. It is isolated from q_{−a} because n≠0. Every root of q_c+4 has zero real part (its equation is 3+2iz n_c+z²|c|²=0 with negative real discriminant), as does every edge difference denominator. The simple-circle term has only q_c+4 factors and is therefore holomorphic at z₀. Thus only terms with c=a contribute to the pole.

## Retain all three oriented contributions

Coefficientwise conjugation of the top rational generator negates all centers, since the covector and source I are real, H_I is even in its argument, and the two difference denominators each gain a minus sign. Therefore the two triangles (a,b,−b), (b,a,−a), together with their conjugate reflected triangles, give three c=a terms with numerators H_b,H_a,H_a and denominator pairs indexed respectively by (b,−b), (b,−a), (−b,−a). This is the complete real average; retaining only the original two terms would give an incorrect pole test.

At w=w_a define x_c=w·c and E_c=1+|w+zc|². These satisfy E_c=2iz(n_a−n_c−iz|c−a|²/2). At the pole q_a=0 all E_b,E_{−b},E_{−a} are nonzero by the difference-pole separation. Clearing them leaves, apart from common nonzero factors including d·w, the numerator
[
 x_b E_{-a}+x_a(E_b+E_{-b})
 =2[x_b(1+z²|a|²)+x_a(1+z²|b|²)].
]
Here E_{−a}=2(1+z²|a|²) using |w+za|²=−1, and E_b+E_{−b}=2(1+z²|b|²) because |w|²=0. At z=z₀ we have w=w_x(1,ε i) with w_x≠0 (A≠0), so d·w≠0 for any real nonzero d. Also x_a=w_x α, x_b=w_x β. Since z₀²=−1/α², multiply the bracket divided by w_x by α and get
[
 \alpha(\alpha+\beta)-\beta\overline{(\alpha+\beta)}.
]
Put U=α+β≠0 by independence. If αU=βŪ then taking moduli gives |α|=|β|. But at equal norms Ū=|α|² U/(αβ), and the expression becomes (α−ᾱ)U=2ε i A U≠0. This contradiction proves the numerator is nonzero, so T has a genuine simple pole. The same argument applies at both roots of q_a.

Consequently unequal norms are not required to prove the geometric shortest action in this distinct-label algebraic setting. This does not exclude exact mode invisibility in equal-projection channels: the pairwise separation of q_a and q_b is essential.

## Independent symbolic sign and pole-center replay

Run `python hepp_HT_torus_distinct_top_generator_pole_nonvanishing_replay.py` from this directory.
