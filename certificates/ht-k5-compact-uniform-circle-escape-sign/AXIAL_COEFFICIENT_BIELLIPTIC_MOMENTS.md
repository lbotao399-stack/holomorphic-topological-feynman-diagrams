# A fixed bielliptic moment reduction for the axial boundary coefficient

This is a symbolic design for the actual fixed-shape v^4 coefficient of THREE_SITE_KAK_BOUNDARY_POWERS.md, at the rational isosceles template used for the signed mode-one circle calculation. It applies with the original true opposite sides and the corresponding fixed half-edge beta coefficients. No sign, nonvanishing, or numerical evaluation of the leading coefficient is claimed.

## Actual marked rows and algebraic curve of the u integral

At a fixed internal angle set lambda_i=(1-a_i w)/(1+a_i w), A_i=Re lambda_i>0 and Q_i(u)=|2 lambda_i-i u|. The exact scaled axial coordinate in the common-shift frame is sigma_i=-log Q_i. Expanding each A-E into its four positive A and two negative E terms yields signed coefficients +1/4 and -1/2 with axial tilt exponents ell_i summing to zero. With a chosen mark m, a single row of the leading signed density, apart from its original coefficient and fixed f_k(D_m), is

    (1/sqrt(2)) product_i A_i^(alpha_i) Q_i^(-e_i),
    alpha_m=3, alpha_other=7/2;
    e_m=2+ell_m, e_other=5/2+ell_other.

This follows directly from the leading original symmetric profile, times sqrt(Q_m/(2A_m)) for restoration of the marked site, and times product Q_i^(-ell_i) for the axial tilt. Thus sum alpha_i=10 and sum e_i=7, with all e_i positive integers. These are rows of the actual original folded density, with the signed coefficients retained and no angular weight replacement. The common true phase is fixed at this shape and may multiply the final result.

Each Q_i^2 is a real positive quadratic with two conjugate simple roots. Distinct template points give distinct lambda_i; because their real parts are positive, the three quadratics have pairwise distinct upper roots and pairwise distinct lower roots, and no repeated root across the half-planes. The E rows have e_m=2 and the others 1,4 in either order. The A rows from exp(-X_m) have e_m=1 and the others 2,4. These rows have one odd exponent and are rationalizable by a real Euler substitution on their one square root, retaining rational other factors. The A rows from exp(+X_m) have e_m=3 and the others 1,3. Those have a genuine square root of the product of all three quadratics, a smooth degree-six genus-two curve before exploiting symmetry.

For the present initial template a_L=-conj(a_R), a_M=-3i/4. At internal angle w=i we have lambda_L=conj(lambda_R) and lambda_M positive real. Writing p=u/2 and rescaling harmless positive constants, the square-root curve is
    Y^2 = P(p^2),
    P(x)=(x+B^2)[(x+h^2+A^2)^2-4h^2 x],
where B=lambda_M, A=Re lambda_L, h=Im lambda_L. Its branches are distinct. Split any rational numerator R(p) into an even rational part R_e(p^2) and p times an even rational part R_o(p^2). The substitutions x=p^2 give the two elliptic differentials with square roots x P(x) and P(x), respectively:
    R_e(p^2) dp/Y -> R_e(x) dx/[2 sqrt(x P(x))],
    p R_o(p^2) dp/Y -> R_o(x) dx/[2 sqrt(P(x))].
For intervals crossing p=0, use the appropriate two branches. Thus this genus-two row curve is bielliptic, with rational/elliptic moments sufficient for the u integral at the symmetric internal orientation. Along the full real line an odd integrand cancels; equal-leg D_L=D_R pairs the two original outer marks under reflection. This symmetry alone does not equate the three finite signed mark sums or establish cancellation of their even parts.

## Transfer every internal angle to the same fixed row curve

Measure the relative internal rotation from the preceding w=i template, put t=tan(theta/2), and keep p=u/2 in the reference chart. The exact half-plane Möbius relations are
    lambda_i'=(lambda_i-i t)/(1-i t lambda_i),
    p'=(p-t)/(1+t p).
The point p=-1/t is the usual moving boundary cut, not a pole at a finite physical orientation. Put R_i(t)=|1-i t lambda_i|. Then
    Re lambda_i' = (1+t^2) A_i/R_i(t)^2,
    Q_i'(2p') = (1+t^2) Q_i(2p)/[R_i(t)|1+t p|],
    dp'=(1+t^2) dp/(1+t p)^2.
The transformed signed row measure, after the actual normalized relative-angle dtheta/(2 pi), can thus be written exactly as its fixed reference row times
    (1+t^2)^3 * product_i R_i(t)^(e_i-2alpha_i)
          * |1+t p|^5 dp dt/pi.
Here the powers 3 and 5 follow from the actual sums alpha=10, e=7, together with the Möbius and angular Jacobians. The fixed side f_k(D_m), original signed coefficient, and common physical normalizations multiply this unchanged. For the axial coefficient use the two identical axial peaks, original outer dphi/(2 pi), and u=2p exactly as in the boundary proof. There is no independent positive angular comparison inserted into this transformation.

For each t!=0, split the p integral at p_b=-1/t. The map p -> p' is increasing on each branch, taking (-infinity,p_b) to (1/t,+infinity) and (p_b,+infinity) to (-infinity,1/t), so both oriented intervals cover the physical line without reversing an orientation or adding a point mass. These positive real half-power factors are essential: the denominator relation for Q_i' contains |1+t p|, not 1+t p. Their product supplies |1+t p|^7, and the positive quadratic Jacobian reduces it to |1+t p|^5. It cannot be replaced by an odd-degree polynomial globally, which would assign the wrong sign to one half of a positive row. For the fixed positive row kernel K(p), its exact moving-endpoint integral is
    sign(t) * [integral_(p_b,+infinity) (1+t p)^5 K(p) dp
                   - integral_(-infinity,p_b) (1+t p)^5 K(p) dp].
Thus the complete p integral is a finite combination of moments up to degree five of the same fixed row kernel on these two intervals. It is rationalizable in the one-odd rows and elliptic as above in the three-odd rows, including incomplete moments at the moving cut. At t=0 there is no finite cut. Since each fixed row is O(|p|^-7) at infinity, all five-degree moments converge; in particular no arbitrary endpoint primitive is needed. The t integral is also absolutely convergent for each original positive row: R_i(t) is comparable to |t| at infinity, sum(e_i-2alpha_i)=-13, and the polynomial absolute factor grows at most like |t|^5 (1+|p|)^5. The overall t-power is at most |t|^(6-13+5)=|t|^-2. The pair of quadratics R_L^2,R_R^2 is exchanged by t->-t, while R_M^2 is even; this supplies reflected mark relations but not an automatic signed identity.

Thus the remaining coefficient has a rigorous plan: compute fixed rational/elliptic primitive moment tables and only one moving-endpoint t integral for each original signed row, then pair the actual true half-edge beta weights. The exact equal-leg symmetry helps pair outer terms and remove odd components, but the even terms have genuinely different powers, and no zero or strict sign is inferred. No numerical run or public work was done.
