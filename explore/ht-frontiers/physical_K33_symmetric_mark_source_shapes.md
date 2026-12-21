# Symmetric original-current module and exact odd degree-five benchmark on physical K3,3

Conventions: pinned H=T=1 graph K3,3, ordered left-to-right lexicographic edges and root 5, original holomorphic edge currents. Marks are homogeneous polynomials invariant under independent row and column permutations and under transposing the edge matrix (as a polynomial operation, without a separate sign). Statement is about the normalized scalar graph kernel only, not a full signed theory amplitude.

## Complete finite source-shape basis

The source polynomial of a degree-m invariant mark is separately alternating by graph orientation, hence divisible by Δ_L Δ_R (each ordered Vandermonde has degree three). The remaining degree is d=m−2; for d<0 there is no output. Let a be the left mean source (right mean −a), x,y the centered left/right triples, p_j=Σ x_i^j, q_j=Σ y_i^j. The separately symmetric polynomial ring on the balanced source space is polynomial on a, S2=p2+q2, A2=p2−q2, S3=p3+q3, A3=p3−q3, of weights 1,2,2,3,3. Separate symmetric polynomials reduce by the elementary symmetric-polynomial theorem, and for a centered triple Newton's identities replace the quadratic/cubic elementary polynomials by p2,p3.

Part exchange sends a,A2,A3 to their negatives, fixes S2,S3, and acts on the mark output by (-1)^(m+1) (transpose is odd on nine edges and each of m currents changes sign from reversing the edges). Equivalently, after composing exchange with degree parity on source polynomials, the allowed quotient is odd. This twisted involution fixes a,S2,A3 and negates A2,S3. Thus a complete monomial basis of permitted shapes is the weighted degree-d monomials with odd total exponent of A2 and S3. Its series in d is
(1/2){1/[(1−t)(1−t²)^2(1−t³)^2]−1/[(1−t)(1−t⁴)(1−t⁶)]}.
For m=4 the basis is A2; m=5 gives aA2,S3; m=6 gives a²A2,S2A2,aS3. This is a priori an upper bound on the physical image.

For comparison the symmetric mark index basis consists of sums over orbits of 3×3 exponent matrices. Burnside gives its series by averaging reciprocal cycle factors. Cycle type counts in the 72 actions are 1^9:1; 1^3 2^3:12; 1 2^4:9; 3^3:8; 1 4^2:18; 3·6:24. For m=0,...,9 the counts are 1,1,3,7,16,32,68,126,238,422. These count original polynomial indices before Kirchhoff relations or period evaluation.

