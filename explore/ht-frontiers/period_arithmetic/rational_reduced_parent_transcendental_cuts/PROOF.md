# An actual HT graph with a rational reduced parent and transcendental complementary cuts

Use the pinned physical unequal-path fixture in explore/ht-frontiers/physical_unequal_parallel_paths_all_marks.md on the HT branch. It has H=2,T=1, m=2, path lengths (2,2,3), and a direct specification of midpoint sources. Edges are (01,15,02,25,03,34,45) grounded at vertex 5, with sources λ₁=(1,0), λ₂=(0,1), λ₃=(1,0), λ₄=(0,1), λ₀=0. Use the original oriented holomorphic/topological kernel without additional current marks, and the original projective gauge fixing the total of the third path to one. The previously exact signed result is K=+π/30. This is an integrated pinned source kernel, not a theory-specific Wick/color sum.

Dissect its original positive-width domain by T₁≥4T₂ and T₁<4T₂, where T_i is the sum of the two original widths on nonbase path i. Both are genuine projective domain cuts. The signed orientation and source determinants are constant and unchanged by indicators. The previously proved compact factorization gives a Dirichlet(3/2,3/2,1/2) vector of path conductance fractions, independent of the internal path fractions. The grouping x=g₁/(g₁+g₂) with g_i=1/T_i is Beta(3/2,3/2) and independent of their grouped total; this follows by replacing the first two fractions by sx,s(1−x) in the density. The cut corresponds to x≤1/5. Absolute convergence and positivity of the reduced measure allow the restriction directly before or after the simplex factorization.

Put θ=atan(1/2), so sin²θ=1/5, sin(2θ)=4/5 and cos(2θ)=3/5. The cut fraction is
  [∫₀^(1/5) √(x(1−x))dx]/B(3/2,3/2)
  = (2θ−sin(4θ)/2)/π = (2θ−12/25)/π,
by x=sin²φ and B(3/2,3/2)=π/8. Thus the two raw pinned pieces are (2θ−12/25)/30 and (π−2θ+12/25)/30. Both are strictly positive and sum to π/30.

Apply the same explicit Tate normalization π^(-1) to the whole graph and both pieces. The normalized parent is the rational number 1/30. Nevertheless its normalized cut
  β=(2θ−12/25)/(30π)
is transcendental: if β were algebraic, 2θ−30βπ=12/25 would be a nonzero algebraic linear form in logarithms of algebraic numbers, using log((3+4i)/5)=2iθ and log(−1)=iπ with these fixed branches. That contradicts Baker's theorem on nonvanishing forms (A. Baker, Linear forms in the logarithms of algebraic numbers III, Mathematika 14 (1967), 220–228). The normalized complement 1/30−β is therefore transcendental too. This is a numerical arithmetic counterexample in an explicitly reduced physical source normalization, not a motivic inference and not a claim that the raw parent π/30 is rational. In fact each raw piece is transcendental by Hermite–Lindemann, as 2θ and π−2θ are nonzero logarithms of algebraic numbers times −i, and their indicated rational translates remain transcendental.

The verified scalar ζ(3),ζ(5) rows are not used: no exact ζ-only expression for a nontrivial physically signed sourced graph coefficient is claimed by this example.

Independent check route: in the source packet the listed path order is
(01,15), (02,25), (03,34,45); hence T₁=t₀₁+t₁₅ and T₂=t₀₂+t₂₅.
The prior pinned htk.graph/htk.linalg chart replay uses old sample resistances
(1,1,1,1,1/3,1/3,1/3) with t₄₅ constrained by base total one, and checks
U=8 and oriented Pf∧Ψ=+1/16 prior to the U power. The instance has
det S=1 and E₀=1 so (−1)^(H E₀)=+1. Run python replay.py here for the
independent rational parent gamma prefactor and the sine term; invoking
the source packet is necessary for the graph Pfaffian and the Dirichlet
reduction, neither of which is replaced by this trig check.
