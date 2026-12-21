# Six complete positive internal-width integrations in the signed fourteen-loop graph

In the strict fourteen-loop single-return graph, the actual signed moving-cutoff function is not in the ordinary algebraic-dlog class even after all **six** added internal Schwinger widths are integrated independently over their full positive axes. The crossing leaves and other exterior widths remain held. This is not an all-width integration or a statement about a numerical graph constant.

## Actual graph and full Schwinger measure

Take the identical ordered seventeen-edge core and fixed assignments in the [four-width example](n12_complete_four_internal_width_obstruction.md). Append the ordered edge pairs (0,k),(4,k) for k=10 through 15. The side-A set, active x,y,z,w edges and old held widths are unchanged. Each new crossing leaf (0,k) has unit width, and each new internal edge (4,k) is integrated over (0,∞). The crossing tree has rank 15 and the original cycle basis dimension is 14. The strictly physical fixed source uses the common two-side cut potential.

Write a_i=(1+t_i)^(-1), s=Σa_i and u_i=a_i/s. The exact signed relative factorization gives the Jacobian-weighted split measure s^8∏u_i^(1/2) ds du_1…du_5, multiplying the signed active kernel of s alone. Its domain is 0<s<6, all u_i positive, Σu_i=1 and su_i<1. For 0<s<1, the simplex is untruncated and the exact multiplier is s^8 Γ(3/2)^6/Γ(9)=π³s^8/2580480. For 1≤s<6, the bounded nonnegative multiplier is the corresponding **truncated** simplex integral; it is not replaced by the untruncated formula.

With c0=1/1000, b=c0/(1+c0 s) covers [1/1006,1/1000]. The old real cycle precision has uniform positive Gram bounds on this compact positive b range. The marked x,y,z,w columns are independent, and the complementary fixed columns span. The actual signed numerator degree in each of x,y,z is at most six while the precision power is 17/2, so the same absolute bound as in the four-width proof, proportional to the bounded split weight times ∏(1+x_i)^(-5/2), ensures physical convergence and Fubini including all six infinite axes. The uniform z tail and the common pinching contours similarly justify transporting the actual integral, not a separately continued proxy.

## Second-kind relative class and visible compact period

The recovered fourteen-mark numerator is formed with the old eight-mark block, the factored old-new b adjugate column and the new-new -b det A0 term, all as in the original signed Schur identity. Its degree in b is at most seven. After both original moving-cutoff variations the signed coefficient is R(w,b)/sqrt(q(w,b)). In the exact z-residue formula, R has denominator dividing L1^13 g^19 and is O(1) at infinity. For the latter, a term with x,y orders i,j and subsidiary index k has size O(b^(7+(j-k)+(i-k)+(6-i-j))) from the numerator and active forms; L1^(2k-15) gives O(b^-2) before the final g, which is O(b²). This bound is over a generic fixed w and controls the relative b infinity.

The untruncated-split piece after the b Jacobian is, up to a fixed nonzero constant, the relative differential
\[
 (1/b-1000)^8 R(w,b)\frac{db}{\sqrt{bq(w,b)}} .
\]
This is second kind on the same moving relative quartic as in the four-width example: finite poles are at branch points, and the infinities are regular. The rational b denominator divides b^8 L1^13 g^19 of degree 59. Clearing the Hermite correction and the two relative de Rham basis columns gives 61 unknowns, and the exact modular checks exceed the degree bound on regular b samples. The actual normalized quotient coordinates at w=1 are
\[
 (801255,270)\pmod{1000003},\qquad
 (358084,60900)\pmod{1000033}.
\]
They are nonzero at both good primes. The j derivative is nonzero at both, as in the very same underlying quartic. No third independent class in this elliptic space is asserted.

The common original and secondary contour arguments are the ones in the [four-width proof](n12_complete_four_internal_width_obstruction.md), now replayed on the full larger b interval. All 60 approach checks pass at depth zero. All s=0 endpoint events are separated from every moving raw tail divisor for 1≤s≤6, with strict exact gap greater than 4.98×10^-15. Thus neither of the two same-endpoint secondary single loops picks up a term from this entire tail. Their difference on the first piece is a nonzero compact cycle modulo 2, with a non-Liouvillian period by the signed second-kind class and nonconstant j. A finite algebraic-dlog description of the moving-cutoff function would make that variation Liouvillian; this is the contradiction.

## Replays

With Python, SymPy, and the repository code/ on PYTHONPATH, run the [whole-range contours](verify_n14_complete_width_contours.py) and [original signed split normalization](verify_n14_actual_width_split.py) without arguments. The latter works directly on the physical unreduced fourteen-loop incidence, checking exact determinant and signed Hafnian normalization at three positive splits at each of s=2/3 and s=5/2. Run the [relative-class certificate](verify_n14_complete_width_relative_class.py) at primes 1000003 and 1000033. A result for arbitrarily many **full** integrated widths is not inferred from these finite ranks.
