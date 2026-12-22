# Exact axial-score balance and algebraic extension of the K5 sign owner

Use s_L=0, s_M=a, s_R=a+b with a,b>=0 after the common axial translation. For each ordered mark i, with the other sites j,l, define d_i=|s_j-s_l|, X_i=s_i-(s_j+s_l)/2, and U_i=cosh(3d_i/2)-cosh X_i cosh d_i. These are the original E-A marks before the common positive sqrt(2)/3 normalization; the regular A-E orbit has the opposite sign. Write P=sum_i max(U_i,0), N=sum_i max(-U_i,0).

## Exact finite polynomial proof of P >= 2N

The stronger inequality is P>=R N where R=2 cosh(min(a,b)/2). The middle mark is nonnegative, so if S is the subset of negative outer marks, P-RN is the sum with coefficient R on S and one elsewhere. It is enough to prove nonnegativity for all subsets of the two outer sites. The empty case is ordinary convexity: the two factors in the expansion cosh X_i cosh d_i = [cosh(X_i+d_i)+cosh(X_i-d_i)]/2 have arguments which are 2/3--1/3 combinations of two signed (3/2) pair differences. More explicitly, when s_l>=s_j,
    X_i+d_i = (2/3)(3/2)(s_i-s_j)+(1/3)(3/2)(s_l-s_j),
    X_i-d_i = (2/3)(3/2)(s_i-s_l)+(1/3)(3/2)(s_j-s_l).
Summing the resulting convexity bounds over the marks gives sum cosh X_i cosh d_i <= sum cosh(3d_i/2).

For the three nonempty subsets, reflect the axial order if necessary so a<=b. Put u=exp(a/2), v=exp(b/2)=u w; then u,w>=1 and R=u+u^(-1). The doubled exponential coordinates of the three sites are indexed by pairs e_i=(0,0),(1,0),(1,1) in (u,v) monomials. The integer Laurent polynomial for 4 U_i inserts coefficients +2 at exponents +/-3(e_l-e_j) and -1 at each exponent
    +/- (2 e_i-e_j-e_l) +/- 2(e_l-e_j),
with independent signs. This is simply the exponential expansion of the two cosh factors. Apply the coefficient u+u^(-1) at each index in S, substitute v=u w, and clear the denominator with u^7 w^3. Every resulting exponent is nonnegative. Expanding the integer polynomial at u=1+x,w=1+y gives only nonnegative coefficients for S={L}, {R}, {L,R}, with respectively 95, 91, 91 nonzero coefficients. The attached standalone verifier gives the explicit complete integer recurrence: a raw monomial c u^p w^q contributes c binom(p,i) binom(q,j) to x^i y^j for all 0<=i<=p,0<=j<=q. This is a finite coefficient proof, not tests at sampled shapes. It supplies every case needed for P>=RN>=2N, including ties by continuity or exact substitution. The coefficient replay repeats the earlier retained exact shape-weighted-ratio proof in a portable file.

## Margin replacing the opposite-sign outer-height condition

As in OPPOSITE_OUTER_HEIGHT_OWNER.md, use true A_i=cosh d_i-b_j b_l and G_i^2=A_i^2-(c_j c_l)^2 in the positive beta kernels K_i. For an outer mark i and the other outer site l define the exact margin

    Delta_i = A_M-A_i
            = cosh d_M-cosh d_i+(b_M-b_i)b_l.

A broader sufficient criterion for K_M>=K_i at all beta arguments is
    Delta_i>=0,
    (A_M+A_i) Delta_i >= (c_i^2-c_M^2)c_l^2.
Indeed the second inequality is exactly G_M^2-G_i^2>=0. It allows c_i>c_M, i.e. the middle height may have greater absolute value than both outer heights, provided the axial/height margin compensates. This condition for each outer mark has the same folded original sign proof. One can use the weaker sharp necessary-and-sufficient all-beta criterion A_M+G_M>=A_i+G_i and G_M>=G_i directly, since K_M^2-K_i^2 is affine in w^2 and these are exactly its endpoint tests up to a positive factor.

For a nondegenerate finite example take a=b=log 2, b_L=b_R=1/2 and b_M=3/4. Then A_M=17/8-1/4=15/8, A_i=5/4-3/8=7/8, Delta_i=1 and (c_i^2-c_M^2)c_l^2=15/64. Both inequalities are strict and persist on an open set that is entirely outside the previous opposite-outer-height ordering. For a shape-only sufficient condition that works with arbitrary transverse heights, it is enough that
    cosh(a+b)-cosh(max(a,b)) >= 3.
Then Delta_i>=1, A_M+A_i>=3, and the right-hand side is at most 1.

These comparisons concern the original modewise kernel before the shared positive boost and reflection factors. They imply no global sign, weighted mass estimate, or new numerical debit.
