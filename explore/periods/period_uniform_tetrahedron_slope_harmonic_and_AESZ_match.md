# Uniform tetrahedron: exact all-order harmonic slope and scope of the AESZ match

For a tetrahedron with all six Schwinger indices m+1 and q=2m+2, write its exact scalar polynomial as a_m+b_m x, x=ζ3 formally. Its ζ3 slope has the following **unconditional exact formula**:
 b_m = [12(m!)^4/(4m+2)!] S_m,
 S_m = (−1)^m (m!)² Σ_(j,t=0)^m
   [(2m+j−t)!(2m+t−j)! / (j!(m−j)!t!(m−t)!)³]
   · [1+(j−t){H_(2m+j−t)−H_(2m+t−j)−3H_j+3H_(m−j)}].
This reduces the denominator-expanding wheel computation to a finite double factorial/harmonic sum. It is not termwise positive.

## Proof via the ordinary radial residue

The all-equal tetrahedron wheel has all triple nodes t=0,…,m, with the remaining nodes m+1,…,2m padded as missing. In the general finite-defect lemma set n=2m and N=3(m+1). Let T(z)=∏_(j=0)^m(z−j), J(z)=∏_(j=m+1)^(2m)(z−j), and N_t(z)=∏_(i=1)^(2m−t)(z+i) ∏_(i=1)^t(z−2m−i). The triple Laurent coefficient is
 A_t=(−1)^(m−t)/[t!³(m−t)!³].
Indeed the missing-node numerator J(t)² cancels the corresponding full-node factorials. The Lagrange resolvent for the G_t kernel has denominator D=TJ and numerator N_t. The rational argument of the finite-part pairing is R_t=(z−t)J²/T. Only its polynomial part contributes to [z^−1](R_t N_t/D), because the removed proper fraction times the resolvent is O(z^−2). Reduce the expression to
  [z^−1] (z−t) J(z) N_t(z)/T(z)^2.
Its only finite poles are the double poles at j=0,…,m. The residue at j is
  [J(j)N_t(j)/T'(j)^2]·[1+(j−t){H_(2m+j−t)−H_(2m+t−j)−3H_j+3H_(m−j)}].
This follows by differentiating the numerator and the product over T's remaining roots. The first bracket is (−1)^(m+t)(2m+j−t)!(2m+t−j)!/[j!³(m−j)!³]. The normalized residue's prefactor is 12(−1)^(N+1)/(4m+2)!; the actual wheel factorial prefactor is (m!)^6. Multiplying by A_t and the residue signs, and taking out the displayed [12(m!)^4/(4m+2)!], gives the stated formula.

## Primary-source connection, finite match only, and conditional implications

Erik Panzer's MAMP 2025 primary slides, pp. 32–34 and Mellin transform backups, identify the Martin sequence of the completed tetrahedron with the AESZ #28 binomial sequence
 A_m=Σ_(i,j=0)^m binom(m,i)^2 binom(m,j)^2 binom(i+j,m)^2.
Source: https://indico.mitp.uni-mainz.de/event/413/contributions/5723/attachments/4051/5363/MAMP2025_Panzer.pdf . The diagonal graph/Mellin recurrence comparison appears as a claim in those slides. Exact checking of S_m against both the wheel and A_m at m=0,…,10 gives the identical initial series 1,6,126,3948,149310,6300756,…; this is not an all-order equality proof. The match therefore merits a separate telescoping or hypergeometric identity but is not a priority claim and not an unconditional asymptotic of b_m.

Independently, the positive binomial sum has exact exponential rate A_m^(1/m)→64. Its log entropy rate is 2[h(s)+h(t)+(s+t)h(1/(s+t))], s=i/m,t=j/m, s+t≥1, h the binary entropy. Strict concavity and symmetry place the maximum at s=t=3/4, yielding log64; elementary Stirling bounds bound every term and the nearest lattice point gives the lower limit. A local Stirling/Laplace refinement gives A_m∼[4/(π²√6)]64^m m^(-2): the negative Hessian has determinant 512/3 and the local binomial product amplitude is 256/[3(2πm)^3]. Consequently **if S_m=A_m for all orders (or asymptotically)**, b_m∼√(3/π)4^(−m)m^(−5/2), in contrast to the independently proved actual scalar saddle 256^(−m)m^(−5/2). This would force a_m<0 eventually, but the assertion remains conditional and does not infer any numerical arithmetic independence.

Separate checked finite axis result for the strict three-terminal graph: the first two-Hamilton full cycle of the q4 B,C,D packet (add one to every source index, q=6) yields a row matrix with determinant −1/93329542656000000 and all-positive inverse transpose. Primitive axis weights (13,50,27), (10083,38875,21087), (15640306,60450625,32937894) yield 1/2799360, x/4320, 3x²/10, respectively. All source and factor margins are 2. This finite positive possibility does not address eventual cones or the uniform central slope conjecture.

Exact local formula checker (~1.1s) on the eleven displayed orders, with repository wheel.py on PYTHONPATH:
```python

from fractions import Fraction as F
from math import factorial as f,comb
from functools import lru_cache
from wheel import integrate
@lru_cache(None)
def H(n):return sum((F(1,j) for j in range(1,n+1)),F(0))
def S(m):
 out=0
 for j in range(m+1):
  for t in range(m+1):
   d=j-t
   out+=F(f(2*m+d)*f(2*m-d),(f(j)*f(m-j)*f(t)*f(m-t))**3)*(1+d*(H(2*m+d)-H(2*m-d)-3*H(j)+3*H(m-j)))
 return (-1)**m*f(m)**2*out
def A(m):
 return sum(comb(m,i)**2*comb(m,j)**2*comb(i+j,m)**2 for i in range(m+1) for j in range(m+1) if i+j>=m)
for m in range(11):
 b=integrate((m+1,)*3,(m+1,)*3,2*m+2)[3]
 assert b==F(12*f(m)**4,f(4*m+2))*S(m)
 print(m,S(m),A(m))
 assert S(m)==A(m)

```
