# Algebraically independent marked graph lifts with fixed prime ramification

Use the strictly convergent four-dimensional, two-star marked graph and its six-HPL motivic lift from [the canonical six-HPL formula](period_rational_fixed_hub_six_HPL.md) and [its verified unit cuts](period_rational_fixed_hub_prime_ramification.md). Write (G^{\mathfrak m}(x)) for this lift, and (C=-2G). This is a statement about motivic periods; it is not a claim of numerical algebraic independence. The graph carries distinct fixed anchors (0,1,x); choose (0<x<1/2) to avoid the exact reflection duplicate (x\leftrightarrow1-x).

## Prime cuts on a common motivic algebra

For reduced (x=a/b), set (U=\log((b-a)/a)), (V=\log(b/a)). On the direct sum of these degree-one logarithmic classes, the normalized prime cut (D_p) has coordinates
$$
  D_p(U)=v_p(b-a)-v_p(a),\qquad D_p(V)=v_p(b)-v_p(a).
$$
This is a derivation on the common motivic algebra after passing to the common finite ramification set. The exact six-HPL expression uses only letters (0,1) at the rational arguments (x,1-x), with unit tangents. Thus the lift is unramified away from the primes dividing (ab(b-a)). To confirm that no indicated prime is removable for any of the examples below, use the universal commutator
$$
L(A,B)=[A,[A,[[A,B],B]]].
$$
When (B) is a pure (V) projection, (L(A,B)(C)=48D_A(U)^3 D_B(V)^2), where the notation means the respective two unit coordinates of (A,B). The integer 48 is the exact contraction with the nine-word weight-one cut table. All three integers (a,b,b-a) are pairwise coprime; a prime of (b) is pure (V), and a prime of (a(b-a)) has nonzero (U) coordinate. For a desired prime of (b), choose it for (B) and choose (A) from (a(b-a)); for a desired prime of (a(b-a)) choose it for (A), with (B) any prime of (b). The detectable projection is nonzero. All our examples have (a(b-a)>1), so this does not require the separate midpoint test.

## A common two-prime support

The three marks (1/3,1/4,1/9) are jointly algebraically independent at their motivic lifts, even though each has exact support \(\{2,3\}\). In addition to (L), use (M(A,B)=[[A,B],[A,[A,B]]]); direct word contraction on (C) gives
$$
  L(U,V)=48,quad L(V,U)=64,quad M(U,V)=16,quad M(V,U)=-32 .
$$
On columns (G^{\mathfrak m}(1/3),G^{\mathfrak m}(1/4),G^{\mathfrak m}(1/9)), the three rows (L(D_2,D_3), M(D_2,D_3), L(D_3,D_2)) give
$$
\begin{pmatrix}-24&-256&-2592\\-8&128&-864\\-32&-96&-2304\end{pmatrix},
$$
of determinant (-5898240).

## Twelve inequivalent marks sharing only three primes

Consider the marks, in this order,
$$
(2/5,\,1/6,\,3/8,\,4/9,\,1/10,\,1/16,\,1/25,\,9/25,\,2/27,\,5/32,\,1/81,\,3/128).
$$
Each exact ramification support is \(\{2,3,5\}\). These twelve lifts are jointly algebraically independent. For the explicit determinant certificate, let the digits 0,1,2 stand for (D_2,D_3,D_5). A five-digit word (a b c d e) denotes the actual right-nested Lie derivation ([D_a,[D_b,[D_c,[D_d,D_e]]]]), not the corresponding associative word. Use rows
$$
00101, 00202, 00112, 00102, 00212, 01101, 01102, 01112, 01202, 01212, 02202, 02212.
$$
Expand each bracket and contract against the fixed nine-word (C) symbol after replacing every (U,V) letter by the rational valuation coordinates above; multiply the result by (-1/2) for the physical (G). The determinant is exactly
$$
-23130169768423411734398643008962560.
$$
No period evaluation or numerical fit enters this determinant. The dependency-free replay `period_fixed_hub_shared_prime_support.py` checks every support and both determinants by rational elimination.

For both displayed matrices, take rational linear combinations of the row derivations to get derivations (delta_i) with (delta_i G_j^{\mathfrak m}=\delta_{ij}). These act as partial derivatives on any evaluated polynomial in the lifts, by Leibniz's rule. In a nonzero rational polynomial relation choose a monomial of maximal total degree and apply its multi-index of derivations. Every other monomial vanishes and one nonzero rational constant remains, a contradiction. Hence the conclusion is algebraic, not just linear, independence. This calculation does not assert that twelve is maximal for the shared support, nor that finite prime support alone implies independence.
