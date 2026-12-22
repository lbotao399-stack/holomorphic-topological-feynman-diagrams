# Signed whole spectral tail for the physical K5 regular contrast

In the existing original physical J/4 and /120 convention, the regular contrast is R_E-R_A=-W/120, where W is in the E-A score direction. Keep the finite mode ledger (k=0,...,6) unchanged. In particular, keep the entire accepted k=1 true-side deletion once and make no local placement debit. The new result is the strict whole interval

    -0.123576 < R_E-R_A < 0.011987.

No sign follows from this interval.

## Mode-independent signed score and placement bounds

For the original reflected pair let E=cosh(3Y/2), A=cosh X cosh Y, L=P+Q+D, and M=(P+Q)/2+D. The one-sided finite-prefix proof in fact established the two pointwise inequalities below without using k:
    
    A-E <= (cosh X-1) cosh Y <= (4/32) L^2 exp(M),
    E-A <= cosh(3Y/2)-cosh Y <= (5/32) L^2 exp(M).

Indeed E>=cosh Y and |X|<=(P+Q)/2 give the first bound by the quadratic remainder of cosh. For the second, integrate sinh(t)<=t exp(3|Y|/2) from |Y| to 3|Y|/2, then use |Y|<=D<=L/2 and 3D/2<=M. The old absolute envelope used 9/32 in the same units. Every other factor in the exact mode integrand and the old Haar and radial bounds is nonnegative and is unchanged. Hence the signed replacements 4/9 and 5/9 hold for every integer k>=7 and for the far-k analytic remainder.

The actual placement estimate at each true shape has p=integral(W_x^3)=3/(512*pi) and q=integral(W_y^3)=integral(W_u^3). The exact star moment of sech^2(t) with respect to the normalized W_x^3 measure is 2/3. The pointwise ratio W_y^3/W_x^3=2^(-3/2)(sech^2 t)^(3/4), with Jensen, gives q/p<=2^(-3/2)(2/3)^(3/4). Thus the whole mixed-profile placement mass is bounded by p^(1/3)q^(2/3)<(817/1000)(p/2), compared with p/2 in the old tail. The placement cap is independent of beta, k, and the fixed shape. It multiplies the one-sided score improvement on the same original carrier; no spatial support is removed.

## Exact replacement of one existing tail allowance

The previous whole interval (-0.125159,0.013833) contains a single old allowance of [-C,C] where C is the old Haar cap(7), not the outward truncation 0.002899. The exact rational formula is reproduced in the verifier, including the separate k>=256 convex midpoint remainder. In particular C is about 0.0028987051688. To justify subtracting this allowance from an outward endpoint, start with the accepted additive finite-mode ledger: its lower bound minus C was greater than -0.125159, and its upper bound plus C was less than 0.013833. Thus its lower and upper bounds themselves are respectively greater than -0.125159+C and less than 0.013833-C. This step is about the proven decomposition, not subtraction of a bound on an unknown physical summand from an arbitrary total interval.

Replace only [-C,C] by [-(5/9)(817/1000)C, +(4/9)(817/1000)C]. The resulting outward diagnostics before final rounding are -0.12357598489948... and +0.01198684688582.... The finite-prefix one-sided score gains, finite-mode 817/1000 gains, and old k1 box deletion are neither repeated nor credited toward the new tail. The new tail covers all true widths, root placements, ideal sectors, and modes k>=7.

The verifier checks source hashes for the old cap and remainder, the existing signed score inequalities, the already proved mode-independent exact-star placement bound, and old endpoint bookkeeping. It replays arithmetic only; it does not rerun any graph cubature.

Run `python verify_signed_tail.py` for the standalone exact arithmetic. To additionally verify local copies of the seven earlier source artifacts, pass the directory containing those pinned artifacts as the single argument. Both the exact arithmetic and all seven predecessor input hashes were independently verified before release.
