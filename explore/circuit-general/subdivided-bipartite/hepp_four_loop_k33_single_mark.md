# Four-loop K3,3 signed source covariance for a single current mark

Take the original edge order in case 2 of the four-loop table. Split sources into a=(λ₀,λ₄,λ₅) and b=(λ₁,λ₂,λ₃), and orient a selected mark from its a vertex to its b vertex. Let x=mean(a), u=a−x, v=b+x; p=sum uᵢ², r=sum vᵢ²; write Aᵢ=uᵢ₊₁−uᵢ₊₂ and Bⱼ=vⱼ₊₁−vⱼ₊₂, with cyclic indices mod 3. The marked output is a homogeneous degree-five polynomial Mᵢⱼ. The unmarked output is identically zero: alternating separately in the two three-source classes requires minimum degree six. Kirchhoff current identities imply ∑ᵢ Mᵢⱼ=∑ⱼ Mᵢⱼ=0, both in each pi channel. An independent permutation of either source triple transports M with its parity; an exchange of triples has edge permutation parity minus, with an additional minus from reversing the oriented mark, so M is exchange-even.

In the (0,0) component, the pair transpositions fixing the marked endpoints imply divisibility by A₀B₀. The residual is even in each pair difference. The residual thus is a polynomial in x,u₀,v₀,p,r. Add the redundant cubic generators P=prod(u), R=prod(v) to reduce powers using uᵢ³=(p/2)uᵢ+P and vⱼ³=(r/2)vⱼ+R. Summing over i, the coefficients of uᵢ⁰ and uᵢ¹ vanish after multiplication by Aᵢ while that of uᵢ² multiplies the alternating discriminant. Hence the residual can be taken at most linear in uᵢ, and similarly at most linear in vⱼ. Exchange symmetry, x→−x, now leaves precisely five independent degree-five possibilities:

  * Aᵢ Bⱼ x(p−r);
  * Aᵢ Bⱼ (P+R);
  * Aᵢ Bⱼ x²(uᵢ+vⱼ);
  * Aᵢ Bⱼ (uᵢ p+vⱼ r);
  * Aᵢ Bⱼ (uᵢ r+vⱼ p).

The uᵢvⱼ term would have to multiply a degree-one exchange-even scalar, which does not exist. This is a scalar source assertion for ordinary current marks, not multi-real momenta. The exact coefficients and an independent held-out original-source replay are given below.


## Exact nonzero original first-current witness

At the balanced source (2,1,1,−1,0,−3) and original edge 01 oriented 0→1, exact original projective evaluation gives

    (26239/3150) π² − (101/120) π⁴.

This is strictly positive: dividing by π² and substituting the strict classical upper bound π<22/7 yields the rational lower bound 179/11025. The literal generic evaluator, with the fresh original grounded-inverse Wick numerator assertion, collected 1,419,950 nonzero monomials and 46,329 scalar orbits, and returned the two exact fractions with exit 0. Command: `hepp_four_loop_polynomial_evaluator.py 2 2,1,1,-1,0,-3 0`. Thus one ordinary current is both necessary and sufficient for a nonzero original K3,3 four-loop kernel at rational sources. The complete degree-five all-source coefficients are given below.


## Complete degree-five source polynomials

Five exactly independent source evaluations now determine both channels for every source and every single oriented link. In the five basis functions above, their coefficient rows (pi²,pi⁴) are

    ( 281/56700,  −31/60480)
    (−5783/56700, 157/15120)
    (     4/175,    −1/420)
    (−4187/113400, 227/60480)
    ( 3529/22680, −953/60480).

The interpolation determinant is −917504. hepp_four_loop_k33_single_mark_coefficients.py reproduces the coefficients from the five complete raw evaluations and gives exact separate held-out prediction −(37/21)π²+(5/28)π⁴ at source (0,1,1,−2,−1,1). The independent held-out original replay has exited 0 and produced exactly that pair after 1,315,628 nonzero Wick monomials and 46,098 scalar orbits, with a fresh original grounded-density check. For a marked link opposite to the chosen a→b orientation, multiply by −1. The unrestricted ordinary words remain independently exactly evaluable by the generic solver; the displayed closed source formula is specifically mark order one.

[Exact source-basis reconstruction](hepp_four_loop_k33_single_mark_coefficients.py) · [Direct original current evaluator](hepp_four_loop_polynomial_evaluator.py).
