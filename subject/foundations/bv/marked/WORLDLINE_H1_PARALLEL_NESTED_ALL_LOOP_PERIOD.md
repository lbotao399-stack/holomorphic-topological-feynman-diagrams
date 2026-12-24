# Parallel-nested family: all-k period algorithm and exact nonvanishing ζ(2) channel

Use the parallel-nested extension of the [nested four-loop graph](WORLDLINE_H1_NESTED_ARM_POLYNOMIAL_TRANSFORM_L4_TENSOR.md): diamond core (0,y hubs, x,w tips), cross-tip 2-edge path through b, with 2k−1 parallel short arms from x to b, k≥1; H=T=1, loop rank 2k+2. In the fixed orientation (blocks y,x,w,b,a_j, direct hub edge first, then core pairs, cross-tip pair, added short arms), the established harmonic telescope reduces the witness (Π centered z_(a_j)) z_(b−x) z_y² to
     
    P_k = [(-1)^k π^(4k)/(2k)] C_k,
     
where C_k is the direct-first diamond canonical Ward contact on z_y² with angular factor (u_q/|q|)^(2k), q=x−w. The constant spherical-mean subtraction in the telescope kills the bare diamond y² witness. Below is a finite exact all-k reduction for C_k and its primitive ζ(2) coefficient. Each added arm has edges x→a_j→b, and its centered coordinate is z_(a_j)−(z_x+z_b)/2. The result is **no higher primitive channel, and ζ(2) is present for every k≥1**.

## Rational series at all k

Use the Gaussian mixtures of the core y² moment, with the same notation α,β,D=1+2t(α+β), κ=δ/D, σ=(α+β)/D, c=2tαβ/D, A_q=α/D, B_q=−β/D. For the weighted sphere measure |z_y|⁴ at unit y, put
     
    m_l = E[u_y^(2l)|z_y|⁴]/E|z_y|⁴ = 15/[(2l+1)(2l+3)(2l+5)] .
     
Wick for U_q=u_q, conditionally Gaussian mean κu_y and variance σ, is
     
    E[ℓ(x)ℓ(w) U_q^(2k)]
       = (bar z_y²/4)[ c E U_q^(2k) + A_qB_q (2k)(2k−1) E U_q^(2k−2)] .
     
This follows directly from the two Gaussian derivatives; no mixed holomorphic coordinate is hidden in U_q. Laplace representation of |q|^(−2k) supplies t^(k−1)/Γ(k). Reuse the symmetric-core time variables and the same arcsine ν,v integration as in the earlier k=1,2 masters. After the common s₀ ds₀ scale integral and z=1−s², each occupation l of the q mean gives a coefficient times an elementary square integral. Precisely write C_k=−i(4π^(9/2)/15)J_k and W=r²s². Then
     
    J_k/(4π) =
      Σ_(l=0)^k U_l ∫₀¹∫₀¹ (1−r)² r^(2l) s^(2l+2) (1−s²)^k /(1−W)^(l+2) ds dr
      −Σ_(l=0)^(k−1) V_l ∫₀¹∫₀¹ (1−r)² r^(2l) s^(2l+4) (1−s²)^(k−1)/(1−W)^(l+2) ds dr,
     
    U_l = 2^(1−2k+2l) (l+1)! (2k)! m_l /[(k−1)!(2l)!(k−l)!],
    V_l = 2(k−l) U_l .
     
For checking the scale arithmetic: in the c term choose Gaussian variance order j=k−l. The common s₀ integral supplies Γ(l+2), the t/D powers become z^j (1−z)^(l−1) and the angular numerator enters as [r²(1−s²)/(1−W)]^l. The variance contributes 2^-j, c contributes 2, and the conditional coefficient is binom(2k,2j)(2j−1)!! m_l. In the A_q B_q term j=k−1−l instead, the s exponent becomes 2l+4, the sign is negative, and the conditional coefficient is (2k)(2k−1)binom(2k−2,2j)(2j−1)!!m_l. These give the U,V just displayed. At l=0 the apparent (1−z)^−1 power is canceled to the displayed s² by the radial Jacobian; the compact square integrals are ordinary integrable. The determinant shell estimates of the earlier core calculations justify the original Gaussian interchanges for this no-tip-polynomial test; all compact sums can then be done termwise, with nonnegative series in each summand and finite original moments.

Expand (1−W)^(-l−2) and use N=n+l, x=2N+1. The r moment is 2/[x(x+1)(x+2)], the s Beta factors of the first and second terms have ratio (x+2)/(2k), and their common factor is 2^k k! / Π_(j=1)^(k+1)(x+2j). Thus
     
    J_k/(4π)=Σ_(N≥0) R_k(2N+1),
     
    R_k(x)= [2^k k! / {x(x+2) Π_(j=1)^(k+1)(x+2j)}]
       × Σ_(l=0)^k U_l [ binom((x+1)/2,l+1) /((x+1)/2) ]
                     [1−(k−l)(x+2)/k] .
     
Extending to all N≥0 adds no initial terms because the binomial polynomial vanishes if N<l. For exact evaluation, partial fraction this explicit rational function; it decays at infinity, all poles are at 0,−2,−4,...,−2(k+1), and only x=−2 can be double. The simple residues sum to zero (the polynomial degree yields at least O(x^-2)); their odd-stream sums reduce to finite rational harmonic corrections. The double pole gives D_k[π²/8−1] exactly. Thus J_k/(4π) lies in Q+Qζ(2), with no logarithm or higher primitive periods needed.

## Closed double-pole residue and channel classification

At x=−2 the last bracket is 1 and the remaining denominator equals −2·2^k k!, so the double residue is −1/2 times the sum
     
    Σ_l U_l (-1)^l (3/2)_l/(l+1)! .
     
Using (3/2)_l=(2l+1)!/(4^l l!), the summands reduce to
     
    [2^(1−2k)(2k)!/((k−1)!k!)] (-1)^l binom(k,l)
          · 15/[(2l+3)(2l+5)] .
     
The alternating binomial sum without 15 is (1/4)B(3/2,k+2), by the beta integral of r²(1−r²)^(k+1). Half-integer gamma factorials now give the exact residue
     
    D_k = −15 k(k+1)/[(2k+1)(2k+3)(2k+5)] .
     
Therefore the coefficient of ζ(2) in J_k/(4π) is 3D_k/4, strictly negative for every k≥1; no accidental disappearance of this normalized channel is possible. The raw exterior phase has its separate (−1)^k orientation factor already displayed. Equivalently
     
    P_k = (−1)^(k+1)i [8π^(4k+11/2)/(15k)] · [rational + (3D_k/4)ζ(2)] .
     
The next section evaluates the rational part exactly. At k=1 it reproduces the signed core J₁/(4π)=5/21−π²/28 (the double-tip witness introduces its own two-arm phase). At k=2 it is 16/63−π²/28, as previously audited. An exact replay of both and further pole checks is supplied at the end. None of these claims apply to arbitrary weighted diagram sums or imply anything about odd zeta irrationality.
## Complete all-k period and generating function by three surviving poles

The rational part also collapses in closed form. Indeed all poles x=−2j with j≥3 vanish, not just all higher-order poles there. At x=−2j put a_j=1/2−j. Using the displayed U_l and m_l, the binomial term simplifies exactly to

    U_l · binom(a_j,l+1)/a_j
       = C_k^* (−1)^l binom(k,l) (j+1/2)_l/(7/2)_l,
    C_k^*=2^(1−2k)(2k)!/[(k−1)! k!].

The bracket 1−(k−l)(x+2)/k at this pole belongs to the same two finite binomial sums, replacing k by k−1 in the second. Their values together are

    C_k^* [(3−j)_k/(7/2)_k +2(j−1)(3−j)_(k−1)/(7/2)_(k−1)].

The finite identity Σ_l (−1)^l binom(k,l)(a)_l/(b)_l=(b−a)_k/(b)_k follows by a beta integral for 0<a<b and hence by polynomial identity in a for fixed b; it therefore also applies at all the displayed j. For 3≤j≤k+1 both rising factorials vanish. Thus the only simple poles left are x=0,−2,−4, with the single double pole at −2.

In addition to the earlier double residue D_k, at x=0 the simple residue R₀ satisfies R₀/D_k=(k+3)/[4(k+1)] by the same j=0 binomial sum. The rational function decays as O(x^−3): the numerator has degree at most k and denominator degree k+3. Writing the simple residues R₀,R₁,R₂, this gives R₀+R₁+R₂=0 and D_k−2R₁−4R₂=0. Therefore the sum along x=2N+1 has rational part −R₁−4R₂/3−D_k=−D_k(3k+2)/[3(k+1)]. The complete result is

    J_k/(4π) = D_k [π²/8 −1 +1/(3(k+1))],
    P_k = i (−1)^k π^(4k+11/2) b_k,
    b_k = [ (k+1)(π²−8) + 8/3 ] / [(2k+1)(2k+3)(2k+5)]  (k≥1).

In particular b_k>0 (π²>8), both its rational and π² coefficients are nonzero, and there is no odd-zeta term. The closed rational part recovers the audited four- and six-loop periods and gives the exact large-k asymptotic b_k∼(π²−8)/(8k²).

For the generating function define H(t)=atanh(√t)/√t and

    a₀=π²/16−1/6, a₁=π²/8−5/3, a₂=−3π²/16+11/6.

The labels a_j here are scalar coefficients, not graph vertices. Then

    Σ_(k≥1) b_k t^k = a₀ H(t) + a₁[H(t)−1]/t
           + a₂[H(t)−1−t/3]/t² − (π²−16/3)/15.

The apparent origin poles are removable, the exact Taylor radius is 1, and the first nonanalytic term at t=1 has coefficient (π²−8)/8 multiplying (1−t)log(1−t). The raw oriented series is iπ^(11/2) times this expression at t=−π⁴s and has radius π^−4. This is for labeled witness periods, with no Feynman symmetry factors inserted.

## Exact algebra replay

Run the following with Python and SymPy. The replay verifies the rational-function step for k=1,…,8; the beta and binomial identities above establish the all-k claim.

```python
import sympy as S
x=S.symbols('x')
for k in range(1,9):
 U=[S.Rational(2)**(1-2*k+2*l)*S.factorial(l+1)*S.factorial(2*k)*S.Rational(15,(2*l+1)*(2*l+3)*(2*l+5))/(S.factorial(k-1)*S.factorial(2*l)*S.factorial(k-l)) for l in range(k+1)]
 r=S.cancel(2**k*S.factorial(k)/(x*(x+2)*S.prod(x+2*j for j in range(1,k+2)))*
   sum(U[l]*S.prod((x+1)/2-j for j in range(1,l+1))/S.factorial(l+1)*(1-S.Rational(k-l,k)*(x+2)) for l in range(k+1)))
 d=S.limit((x+2)**2*r,x,-2)
 assert d==S.Rational(-15*k*(k+1),(2*k+1)*(2*k+3)*(2*k+5))
 s={j:S.residue(r,x,-2*j) for j in range(k+2)}
 assert S.cancel(r-d/(x+2)**2-sum(s[j]/(x+2*j) for j in s))==0
 assert sum(s.values())==0
 assert all(s[j]==0 for j in s if j>=3)
 assert s[0]/d==S.Rational(k+3,4*(k+1))
 val=sum(-res*sum(S.Rational(1,2*i+1) for i in range(j)) for j,res in s.items())+d*(S.pi**2/8-1)
 assert S.expand(val-d*(S.pi**2/8-1+S.Rational(1,3*(k+1))))==0
 if k==1: assert val==S.Rational(5,21)-S.pi**2/28
 if k==2: assert val==S.Rational(16,63)-S.pi**2/28
 print(k,d,val)

```
