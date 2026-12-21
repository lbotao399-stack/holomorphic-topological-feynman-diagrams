# Rational differential rank bound for all odd two-time parallel worldline marks

Let m=n+J be odd, J≥1 tied edges at heat time t, n unit edges, and l=J−1. Mark one t-edge. The known Gaussian representation is A(t)=2^(1−m)E[F₁(Z)^l F_t(Z)^n], for standard Gaussian Z. The exact result below is a rational scalar order upper bound 1+Jn/2. No general minimality claim is made.

## Conditional Gaussian sign moments

Represent F_a(Z) as the conditional mean of sign(√a Z+ε), with independent unit-normal errors for each factor. For integers 0≤a≤l,0≤b≤n with a+b even, remove a of the unit-load sign factors and b of the √t-load factors by conditioning the corresponding observations to be zero. The latent Gaussian remains centered and has precision D=1+a+bt, by multiplication of independent Gaussian likelihoods. Let H_(a,b) be the conditional expectation of the product of remaining sign factors, with H_(l,n)=1, so A=2^(1−m)H_(0,0). This definition holds for real t>0 and its analytic identities continue off that interval.

The remaining standardized observation covariance has unit diagonal and three off-diagonal correlations:
ρ_UU=1/(D+1),  ρ_TT=t/(D+t),  ρ_UT=√t/√[(D+1)(D+t)].
When a remaining pair is further conditioned to zero, the same latent model acquires additional precision 2,2t,1+t respectively, exactly corresponding to H_(a+2,b), H_(a,b+2), H_(a+1,b+1).

Differentiate a centered standardized Gaussian expectation with respect to t using the Gaussian density equation ∂_t p=(1/2)Σ C'_(ij) ∂_i∂_j p, or equivalently its characteristic function. Integrating twice by parts against the sign product gives, for each unordered pair, 4 times the joint density of that pair at zero times its remaining conditional sign expectation; the diagonal derivative vanishes. The density factor is 1/[2π√(1−ρ²)]. These steps can be justified distributionally or by smooth sign approximations, since covariance is nonsingular (independent error noise). Thus
H'_(a,b)=(2/π)[binom(l−a,2) P_UU H_(a+2,b)+(l−a)(n−b)P_UT H_(a+1,b+1)+binom(n−b,2)P_TT H_(a,b+2)],
omitting out-of-range terms. Here P=ρ'/√(1−ρ²) and direct differentiation with D'=b gives
P_UU=−b/[(D+1)√(D(D+2))],
P_TT=(1+a)/[(D+t)√(D(D+2t))],
P_UT=√t [1/t−b/(D+1)−(b+1)/(D+t)]/[2√(D(D+1+t))].
This recursion decreases the number of remaining factors by two without ever introducing a third load type. The original integrands or conditional Gaussian formula verify the signs and coefficient normalizations without a graph recurrence assumption.

## Rational gauge and order count

Define ε_b=b mod 2 and G_(a,b)=√D t^(ε_b/2) H_(a,b), with roots positive for real t>0 initially. The diagonal derivative is [b/(2D)+ε_b/(2t)]G_(a,b). For a pair transition from D,b to D_new,b_new the factor √D/√D_new from the gauge combines with 1/√(D D_new) from P to yield 1/D_new. The same-type transitions keep ε_b, so they are rational. The mixed transition includes one √t, but ε_b flips, leaving the integer t power (1+ε_b−ε_(b+1))/2. Thus all entries in the resulting linear first-order system are rational functions of t (with constants including π). The terminal empty state is also in this closed system, with H=1 and only its gauge's rational logarithmic derivative.

For b=0 the coefficient of an AA transition is zero; there is no way to reach any non-initial state (a>0,b=0). Delete these states. The remaining count is
ceil[(l+1)(n+1)/2]−floor(l/2)=1+Jn/2,
using that l+n is even and J=l+1. For n=0 the initial state alone remains and the answer is constant, consistently. Since A=2^(1−m)G_(0,0), its derivatives lie in the span over C(t) of these states, yielding a homogeneous scalar operator of at most the stated order by linear dependence. This is an order upper bound, not proof that the states are independent or that the initial component is always cyclic.

The ceiling matches previously and independently proved exact minimal orders for J=1 (one outlier, n even), and for m=5,J=2 (the tied-pair mass). At m=7, J=1,...,7, the ceilings are 4,6,7,7,6,4,1. The formula is symmetric under exchanging heat-time groups, even though the chosen marked component changes. It applies only to the explicit odd parallel worldline Gaussian mass; there is no arithmetic conclusion or claim for general Feynman graphs.

## Exact order six at m=7,J=2 by graded residues
Take l=1,n=5. Write ab for the state with a unit and b t-load removals. The six reachable states, by depth, are 00; 02,11; 04,13; 15. Work with the ungauged H-system on a multiquadratic cover carrying all D square roots and √t. Every transition is from a depth to the preceding depth in the system matrix, and the diagonal is zero. Choose an ordinary base on this cover, and filter initial-value solution vectors by maximum nonzero depth. A loop difference (monodromy minus identity) strictly lowers this filtration. Its action from one depth to the preceding depth is the integral of the single matrix block, by the first term in path integration of the strictly triangular system; contributions with multiple matrices lower by at least two. For a based loop conjugate of a small puncture loop this block integral is 2πi times the local residue, as the access-path integrals cancel. These facts are independent of higher path-ordering terms.

The needed edge residues are all simple and nonzero, as follows from the displayed P coefficients (with positive pair multiplicities):
* 15→04 (mixed edge from state 04) has a pole at t=−1/5, from 1+5t=0. The edge 15→13 has no pole at this point. 15→13 (TT edge from state 13) has a pole at t=−1/2, from 2+4t=0.
* 04→02 (TT from state 02) has a pole at t=−1/3, from 1+3t=0. 13→11 (TT from state 11) has a pole at t=−1, from 2+2t=0. There is no edge 04→11. There is also the allowed mixed edge 13→02, but it need not be isolated.
* Both 02→00 (TT) and 11→00 (mixed) have poles at t=−1. Both residues are nonzero, and the corresponding row vectors at two lifts of −1 are independent: change the sign of √(1+2t) while leaving √t and √(2+t) fixed. The first edge changes sign, the second does not. This deck transformation exists because the square class of 1+2t is independent from t and 2+t (distinct simple zeros), and extends to the full multiquadratic cover. Additional D radicals do not occur in this row.

For the physical initial solution, the deepest value 15 is 1, while all other states tend to zero at t=0 because they still have a positive count of t-load signs; moving to an ordinary base only changes upper levels. Loop differences around −1/5 and −1/2 applied to this solution therefore generate two independent depth-2 classes, 04 and 13. Applying loops at −1/3 to a vector representing 04 and at −1 to one representing 13 generates the independent depth-1 classes 02 and 11, allowing possible 02 addition in the latter. A loop at −1 then generates top 00 using e02. Thus the vector continuation orbit spans all six solution dimensions.

The projection to scalar germs H_00 is injective. Its kernel is monodromy invariant. If a nonzero vector in it has maximum depth three, the −1/5 loop difference yields a vector in the kernel with a nonzero depth-2 class. At depth two, if its 13 coefficient is nonzero, use a −1 loop: the 13→11 nonzero block and absence of 04→11 guarantee a nonzero depth-1 class. If the 13 coefficient is zero, use the −1/3 loop and 04→02. At depth one, at least one of the two independent lift rows at −1 sends the class nontrivially to top. Hence any nonzero invariant kernel would contain the top line e00. But that line yields a nonzero constant scalar solution and is not in the kernel. This proves injectivity.

Consequently the scalar continuation space of A has dimension six, so minimal homogeneous scalar differential order is at least six. This works after any finite algebraic extension of C(t): on a common further cover, take positive powers of each based loop at the selected lifts, multiplying the adjacent blocks by nonzero integers. The rational order ceiling is six, proving equality. The claim here is exact for J=2,n=5 only; it does not establish cyclicity or minimality of the higher-valence general system.

Reciprocal consequence: for m=7 the J=5 branch also has exact order six. The two mark amplitudes are related by common scaling and the total mark sum: if A₂ is the J=2 mark, then A₅(t)=[2^(-6)−2A₂(1/t)]/5. The continuation differences of A₂ already generate the constant scalar germ via the filtration construction above. Hence the affine shift cannot lower the continuation dimension, and Möbius pullback preserves the solution-space dimension and rational order ceiling. The following section treats m=7,J=3 and 4 separately.

## Exact order seven at m=7,J=3 and reciprocal J=4
For l=2,n=4 the reachable depth filtration is 00; 02,11; 04,13,22; 24. The same ungauged system and first-block residue monodromy reduction as above apply. In the following, letters such as 24→04 mean an entry that sends initial depth 3 at state 24 to the preceding depth at state 04; the correlation coefficient is evaluated at the receiving state 04. Its effective residue on the cover is the ordinary local residue times any positive ramification index.

Bottom to depth two:
* At t=−1/2, 24→04 is AA with D=1+4t and denominator D+1; residue is nonzero because a=0,b=4 and D, Dnew=3+4t are both nonzero there. Also 24→13 is mixed with D=2+3t, denominator pole from D+t, and nonzero residue. There is no 24→22 pole here (its TT pole is at −1). The two corresponding column vectors at different lifts of −1/2 span the 04 and 13 directions: flip only √(1+4t), which changes the AA residue sign but not the mixed one, whose radical is √t/[√(2+3t)√(3+4t)]. The indicated transformation exists because these square roots have distinct finite simple-zero locations; any ramification at −1/2 from other radicals does not obstruct the sign change of the nonvanishing √(1+4t).
* At t=−1, 24→22 is TT with D=3+2t and simple denominator D+t; it has nonzero residue. This supplies the remaining 22 direction modulo the first two.

Depth two to depth one:
* 04→02 is TT at t=−1/3 from D+t=1+3t, just as in the J=2 calculation. No 04→11 edge exists.
* 13→11 is TT at t=−1 from D+t=2+2t, and provides a nonzero 11 direction even with a possible 02 addition.
* 22→11 is a mixed edge from D=2+t; its D+1 pole at t=−3 is simple with nonzero residue, and neither 04 nor 13 contributes to a depth-one pole there. The remaining 22→02 edge is AA and does not interfere with this −3 test.

At the highest row, t=−1 gives the two nonzero entries 02→00 (TT) and 11→00 (mixed). The same independent rows at two lifts follow from flipping √(1+2t) and retaining √t, √(2+t) as in the J=2 proof.

The physical continuation orbit spans all seven vector dimensions: its deepest component 24 is 1; the three bottom residue operations generate all depth-two classes modulo upper levels, the 04 and 13 operations above then supply two depth-one classes, and the 02 operation supplies 00. For scalar injectivity, suppose a nonzero monodromy-invariant vector kernel. A nonzero bottom component may be lowered to a nonzero depth-two class by a −1/2 loop. For a vector whose deepest nonzero class lies in depth two, choose −3 if its 22 component is nonzero, else −1 if 13 is nonzero, else −1/3 using 04. These operations lower the vector to a nonzero depth-one class, with possible higher components irrelevant to the associated filtration. Then the two independent −1 top rows force a nonzero contribution to 00 for one selected lift, contradicting the kernel property because the top is a nonzero constant scalar germ. Thus all seven vector dimensions survive scalar projection.

The rational order ceiling is seven, so minimal scalar order is exactly seven. Positive powers of the selected lifted loops preserve each nonzero block and its span, proving the same lower bound after any finite algebraic cover. For J=4, apply common scaling and the product-jump relation, A₄(t)=[2^(-6)−3A₃(1/t)]/4. Constants are already generated by the continuation differences, so this affine shift and Möbius pullback preserve the order. Together with the J=1 one-outlier theorem, reciprocal J=6, and J=7 constant, the exact orders for m=7,J=1,...,7 are 4,6,7,7,6,4,1. This finite classification does not assert exact minimality beyond m=7.

