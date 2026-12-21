# Explicit release bound for distinct-label algebraic unique-shortest geometries

Consider the same paired scalar torus contrast, independent primitive integer sources, nonzero rational covector, and an **algebraic SPD Gram** whose shortest reciprocal shell is a unique pair. Algebraicity of the Gram, not merely the source/covector entries, is a separate hypothesis used below. Normalize this shortest reciprocal length λ to one in the coefficient frame. Its nonzero integer projected labels n,j are required to satisfy n≠±j. Suppose the rational function T(z) defined below is not identically zero. Then the geometric action 2πλ survives at some relative jet **j≤24**. This is an explicit sufficient criterion; it is not a theorem for all rational source choices, resonant labels, or the algebraic locus T≡0.

## Finite generator and degree proof

Use the already exact local top-phase identity in hepp_HT_torus_distinct_node_top_phase_watson_generator.md, with K=2π treated as a formal marker after evaluating genuine integer endpoint exponentials. For c in the union of signed source vectors {a,b,−a,−b}, let n_c=c_x, q_c(z)=|−i e_x−zc|²=−1+2iz n_c+z²|c|² (bilinear squared norm).
For each of the two groups (a,b,−b), (b,a,−a), denoting its selected paired source by I=b or a, form the rational function
[
 T_I(z)=-2\operatorname{Re}_{\mathbb R(z)}\sum_{c\text{ in group}}
 \frac{H_I(-i e_x-zc)}{\prod_{s\ne c}(n_c-n_s-i z|s-c|²/2)},
 \qquad H_I(w)=-2(d·w)(I·w)/(|w|²(|w|²+4)).
]
The real part means the average of the rational function with its coefficientwise conjugate, not a nonanalytic pointwise operation. Add the simple mass-one term from the circle index m=2 (8z² H_2(z²,-i e_x)), where H2 is the finite-radius simple-residue multiplier as in the exact generator reference. Call the total T(z). The coefficients [z^j]T(z) are exactly the top (K^{j-2}) coefficients of the full jth relative jet.

An explicit common denominator is
[
 D(z)=\prod_{c\in\{\pm a,\pm b\}}q_c(z)(q_c(z)+4)
 \prod_{\{c,s\}\subset\{\pm a,\pm b\}}
 \left((n_c-n_s)^2+\frac{z²}{4}|c-s|^4\right).
]
The first product has degree 16 and the second degree 12, so degree D≤28, and D(0)≠0 by the distinct-label hypothesis. Each triple rational summand has quadratic numerator and denominator of degree 6 and divides D, including its conjugate; hence its numerator over D has degree at most 24. For the simple term, at w=−i e_x its source denominators are ((3+z²|a|²)^2+4z²n²) and its b counterpart, precisely ((q_a+4)(q_{-a}+4)) and its b analogue. Its remaining denominator factor is the nonzero constant |w|²+9=8. Thus its denominator degree is eight and divides D, while the prefactor z² times its original numerator has degree at most four. Its cleared numerator again has degree ≤24. These statements allow repetitions in D; they require no coprimality assumptions among the displayed factors.

If T≠0, the numerator D T is a nonzero polynomial of degree ≤24, so at least one coefficient [z^j]T with j≤24 is nonzero. All normalized frame entries are algebraic: choose an algebraic orthonormal matrix relative to algebraic G and normalize along the chosen integer reciprocal vector. Each finite full Watson jet is a Laurent polynomial in K with algebraic coefficients, since it uses finite rational pole differentiation, Gaussian moments (after common normalizing factor), and finite integer-endpoint simplex moments. A nonzero top coefficient makes that Laurent polynomial nonzero, and transcendence of π rules out its vanishing at K=2π. Therefore at least one actual real jet ≤24 is nonzero. The prescribed real-average subtraction and fixed strict Poisson gap then yield the claimed first action. There may be earlier nonzero jets than the top test detects; the theorem is only an upper bound.

## Scope and exact diagnostic

Testing T≠0 can be done by clearing the explicit degree-28 denominator and inspecting its degree-≤24 numerator in the exact algebraic field; it needs no large-order fitting. It is a real restriction: reflection-odd shapes can make the entire mode vanish, and a top generator that is identically zero need not decide the lower Laurent powers. A unique shortest pair alone cannot imply nonvanishing (cf. hepp_HT_torus_general_primitive_sources_exact_action_gap.md, which changes covector pairings). No claim of a classification of the common-zero locus is made. As a concrete nonempty witness of T≠0 with a uniquely shortest pair, use local a=(2,0), b=(1,1/4), d=(0,−4), realized by primitive lattice sources a=(2,1), b=(1,(D+1)/2), d=(1/D,−2/D) and triangular L with τ=1/(2D), at any odd D≥1. The exact j=4 top contributions returned by the following small rational replay are 394513/221184, −321601/82944, 0, with nonzero sum.

Run `python hepp_HT_torus_distinct_algebraic_24jet_rational_generator_bound_replay.py` from this directory.

The companion [pole isolation theorem](hepp_HT_torus_distinct_top_generator_pole_nonvanishing.md) proves the nonzero-generator hypothesis throughout the distinct, nonzero projection class stated here.
