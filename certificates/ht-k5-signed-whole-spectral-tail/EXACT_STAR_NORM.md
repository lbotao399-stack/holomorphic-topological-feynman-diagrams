# Exact star-moment improvement to the uniform mixed Haar factor

For the original centered carrier at a fixed true triangle shape, let p=integral(W_x^3) and q=integral(W_y^3)=integral(W_u^3). As in the existing placement theorem, the full Haar integral is at most p^(1/3)q^(2/3). Put C=sech^2(t) under the normalized p-star measure. At the same point the exact ratio W_y^3/W_x^3 is 2^(-3/2) C^(3/4), so the bound relative to p/2 is (E[C^(3/4)])^(2/3).

The exact three-ideal-point star formula gives
    E[C^n] = (4)_n (3/2)_n / (3)_n^2
for every nonnegative integer n, with rising factorials. Indeed C=4P0P3, so the numerator is obtained by shifting a=b=3 to 3+n and holding c=3. In the star formula the total Gamma argument (a+b+c-1)/2 grows from 4 by n, the pair argument (a+b-c)/2 grows from 3/2 by n, and the other pair arguments stay 3/2. The two affected denominator Gamma factors grow from 3 by n. The fixed anchor and propagator factors are exponential in n; their base after multiplication by 4^n is one (equivalently fix it from the previously verified n=1 comparison E[C]=2/3). No placement variable remains in this constant.

Expand C^(3/4) = 1 - sum_(ell>=1) c_ell (1-C)^ell where c_1=3/4 and c_(ell+1)=c_ell(ell-3/4)/(ell+1). All omitted terms are nonnegative before subtraction, also at the endpoint by the convergent binomial limit. Each E[(1-C)^ell] is evaluated by the finite binomial sum of the exact integer moments above. The degree-32 upper B is about 0.7226605452703357 and satisfies B^2 < (0.8053)^3 exactly. Thus 0.8053 replaces 0.817 as a universal upper factor relative to p/2, independent of k, actual orientation, and true widths.

## Ledger replacement

The current strict whole interval before this factor is (-0.123224,0.009101). Let rho=0.8053/0.817. Replace only original nonnegative upper-envelope suppliers obtained directly with the old scalar Haar cap: the accepted k1 supplier after its old true-side deletion and rim, the accepted k2 supplier, k3 through k6 after the exact score-shape revision, and the revised positive spectral tail. The k1 omitted support still contributes at most zero; its selected compact subtraction and original rim are both in the same old factor, so the *remaining nonnegative* supplier scales by rho. This is not a further deletion. The k0 term, all lower bounds supplied by different estimates, and all physical signed contributions themselves are not scaled.

For a conservative exact outward recomposition it suffices to lower bound the *numerical ledger supplier values*, not the physical signed integrals. The pinned existing cold output records the old positive numerical suppliers k1 and k2 before the k1 deletion; using a 10^-12 interval around each direct float display is ample for rounding these Fraction values (the floats are below 1 in magnitude, and are printed using round-trip repr). Subtract the verified outward upper 0.000016001 for the removed k1 positive cells, leaving ledger floors .0049006 and .0014197 for k1 and k2. The other floors are exact checked against the positive score-shape and angular-tail formulas: .002098545, .000649077, .000277895, .000143285, .000297027. The new upper is bounded by .009101 minus (1-rho) times the sum of these seven floors. For the lower use only the documented old nonnegative negative-tail magnitude supplier (floor .000963622); replacing its magnitude by rho times that supplier raises the old lower bound. No selected finite lower supplier is assumed to be Haar-controlled. Thus the strict new whole outward interval is
    (-0.123211, 0.008961).

The verifier replays exact star moments and the selected lower bounds on budget entries. It does not rerun the old cell archive or use an approximate physical quadrature.

Run `python verify_star_norm.py` with the pinned readback log and earlier verifier scripts present in this directory. The 32-moment proof, published numerical supplier receipts, and outward rounding were independently checked.
