# A strictly positive-definite Gaussian width kernel on the simple rank-seven graph

**Physical parity correction.** In the even-block attached graph, the direct exterior chord `r0` is **D**, not N; both exterior ear legs are N. This supplies the shared-vertex switch sign and multiplies the two surviving singleton faces by the same sign. The magnitudes and the oriented Gram/tomography formulas are unchanged. The local detached one-block coarea calculations themselves do not use an exterior label.

Use the even articulated layout from [the exact even-family singleton calculation](SIMPLE_EVEN_ARTICULATED_K4_SINGLETONS.md) with two fixed-label K4 blocks and the passive outer triangle. Use local real hol sources (-1,1,0,0), quotient source 1, outer ear legs N and exterior chord r0 D, shared marker f_0=tent_δ with 0<δ<A, and g=tent_A. In block b place the same Gaussian exp(−(x/L_b)^2) at all three nonshared sites, with 0<L_b<∞. All six profiles are nonconstant. The orientation on all physical responses is fixed once so that the diagonal responses are positive. Every statement below is about the normalized joint cutoff-removed response at genuinely finite marker width.

There is a finite real signed measure ν on [0,∞) with ν({0})=0 and total mass K_ref of magnitude 1/6. Set B(s)=∫ e^(−sq)dν(q) for Re s>0. Then the actual rank-seven kernel is exactly
\[
\mathcal K_\delta(L,M)=\frac1{2A}\int_0^\delta
    (1-x/\delta)(1-x/A)B(x^2/L^2)B(x^2/M^2)\,dx .
\]
For every n and every n distinct finite positive widths L_1,...,L_n, the matrix with entries Kδ(L_i,L_j) is strictly positive definite. This holds at every δ in (0,A), not just sufficiently small ones. Individual off-diagonal entries are not asserted positive. For the general even family k=2m, putting widths in pairs (L_1,L_1,...,L_m,L_m) gives a strictly positive oriented amplitude with all 3k nonshared profiles nonconstant and possibly unequal between pairs.

## One-block signed projective measure

Take the positive articulation half-space of the original normalized absolutely integrable projective K4 block top form, sum the finite physical image class weights and multiply by 2, the extra real time-slot conversion of the conditional block. The signs are chosen in agreement with the conditional formula. In projective coordinates y0>0 and y_i at the other sites, push this real finite signed measure forward by q=Σ_{i=1}^3(y_i/y0)^2. Its total mass is K_ref because the absolute block integral exists, full spatial reflection equates the two halves and the physical named block coefficient has magnitude 1/6. It has no atom at zero since the locus y_i=0 for every i has projective Lebesgue measure zero and all raw chart densities are absolutely continuous. There is no need to show that ν itself is positive. At fixed x>0 the identity x_i=x y_i/y0 makes each block conditional scalar exactly B(x²/L_b²); at x<0 it is its odd reflection. Substitute these into the even singleton theorem; each weight factor above is positive throughout (0,δ). Holomorphy on Re s>0 follows by differentiating under the finite signed measure, since every fixed power of q times exp(−s q) is bounded on compact subsets. Dominated convergence gives B(0+)=K_ref and B(+∞)=0.

## Independence and strict positivity

Let F(t)=B(e^(2t)), t real. Differentiation gives F'(t)=−∫2qe^(2t)exp(−qe^(2t))dν(q), with absolute L1 bound ≤∥ν∥TV by Tonelli using ∫2qe^(2t)exp(−qe^(2t))dt=1 for q>0. Thus the Fourier transform of F' is continuous and its value at zero is −K_ref≠0. A finite linear dependence of x↦B(x²/L_j²) on any open x-interval extends to all x>0 by real analyticity. Set x=e^t and differentiate the resulting relation. Fourier transform factors out the nonzero continuous transform of F' near zero; the remaining exponential polynomial Σ c_j exp(−iξ log L_j) vanishes near zero. Its first n Taylor coefficients give a Vandermonde system in the distinct log L_j and force all c_j=0. The same proof applies to an almost-everywhere equality on (0,δ) by continuity. The Gram formula then proves strict PD. It also gives the repeated-pair even-family assertion directly: near zero each B is nonzero for its finite width and over the remainder a product of squares cannot contribute the opposite sign.

## Width-profile tomography

On the diagonal, written as measured function Kδ(L,L) of δ for fixed A,L,
\[
\frac{d^2}{d\delta^2}[2A\,\delta\,\mathcal K_\delta(L,L)]
   =(1-\delta/A)B(\delta^2/L^2)^2,\qquad 0<\delta<A .
\]
It is just two derivatives of a Volterra tent integral; the lower endpoint causes no issue because B has a finite continuous limit there. In exact noiseless data, this determines B² on an open interval and therefore on the positive axis by analyticity. B itself is unique up to its global sign: if two analytic real branches have the same square on a connected domain then their product difference factorization and the identity theorem force one consistent sign. The known nonzero K_ref fixes that sign. The finite signed ν is then uniquely determined by its Laplace transform: evaluate at positive integers, push by q↦exp(−q) to [0,1], and use density of polynomials, with the zero-order moment from s↓0. This is an identifiability theorem only, not stable numerical inversion or recovery from finitely many samples.

The [checker](check_even_gaussian_width_gram_tomography.py) exercises the translation/Gaussian-density and Volterra algebra against an intentionally signed synthetic transform. It is a standalone algebra/numerical sanity check, not a quadrature substitute for the graph proof above.

### Independent Gaussian widths recover the joint law

Give the three nonshared sites independent finite widths (L1,L2,L3), using the same triple in each K4 when taking the diagonal. Push the same signed half-projective measure forward by the vector q_i=(y_i/y0)^2, not merely its sum. The conditional scalar is now the joint Laplace transform B_3(x²/L1²,x²/L2²,x²/L3²); it is real analytic on the positive orthant and has total-mass limit K_ref at the origin. The same δ differentiation at any chosen 0<δ<A, with the widths held fixed during differentiation, returns the square at (δ²/L1²,δ²/L2²,δ²/L3²) times the known marker weight. Arbitrary positive widths sweep the full open orthant. The identity theorem on the connected orthant and the nonzero origin limit fix the global square-root sign. Under q_i↦exp(−q_i) the multivariable Laplace data determine all polynomial moments on [0,1]^3, including zero exponents by limits, hence determine the entire joint signed law by polynomial density. No exchangeability of the three sites, sign of the law, or inversion stability is needed.