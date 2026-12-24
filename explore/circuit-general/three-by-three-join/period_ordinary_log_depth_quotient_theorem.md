# Exact log-degree quotient for fixed-letter ordinary masters

Use fixed transforms I(X,Y)=(-X,Y-X), T(X,Y)=(Y,X), and S=I∘T=(-Y,X-Y). They generate the six symmetries of the punctures; S has order three and I S I=S^{-1}. Write A_n[P]=∫ F^n P(X,Y)d²z/(π|z|²), and M_n[P] using the mixed kernel 1/[z(b−1)] instead. Here n≥1 and the polynomial is homogeneous in log degree. All such cells converge. Conjugation gives A_n=0 for odd n and sends the conjugate mixed cell to (−1)^n M_n. Reflection gives M_n[P∘T]=M_n[P].

The integration-by-parts identity for any polynomial H comes from ∂_z(F^(n+1)H/b):
```
A_n[Y H] = (−1)^n M_n[X H]
          + ( A_{n+1}[∂_X H] + (−1)^(n+1) M_{n+1}[∂_Y H] )/(n+1).
```
The boundary terms vanish by the known first-order times logarithm decay of F at 0,1,∞. In particular, for odd n every mixed monomial with positive log degree d can be reduced to even-F degree n+1 and log degree d−2. Monomials divisible by X use the formula immediately, and reflection sends the only remaining monomial Y^d to X^d. The case d=1 gives zero; bare odd mixed constants with d=0 are not eliminated.

For even n, the symmetric part of the mixed kernel is (A0+A1−C)/2, with A0=1/|z|², A1=1/|z−1|², C=1/(|z|²|z−1|²). Reflection sends A1 to A0, and inversion sends C to A1. Hence
```
M_n[P] = A_n[P + P∘T − P∘S]/2.
```
Let V_d be the degree-d rational homogeneous log polynomials, and Π=(1+I*)/2 the projection to V_d^I; A_n[P]=A_n[ΠP]. Modulo lower logarithmic degree at the same ordinary weight, the integration-by-parts relation on H∈V_{d−1} is therefore
```
A_n[(2Y−X)H − Y H∘T − Y H∘S] = 0.
```
The actual lower-degree terms are constructive, given by the derivative-H expression above. If n is even, they have odd F degree n+1 and log degree d−2; except for bare odd mixed d=2 they either vanish (d=1 or 3) or reduce once more to even F degree n+2 and log degree d−4.

Projecting the polynomial relation by Π depends only on U=ΠH, because 2Y−X is I-invariant and H∘T+H∘S=2U∘S. Using U∘I=U and I S I=S², the exact projected relation operator is
```
L(U)=(2Y−X)U − Y(U∘S) − (Y−X)(U∘S²).
```
Its kernel on V_{d−1}^I is exactly V_{d−1}^{S3}. The inclusion is immediate. Conversely, set v1=U∘S−U and v2=U∘S²−U. The identities L(U)=0 and L(U)∘S=0 imply
```
Y v1 + (Y−X) v2=0,
(2X−Y) v1 + (Y−X) v2=0.
```
Their difference forces v1=0 in the polynomial domain, and the first then forces v2=0. This proves the kernel claim without enumerating any periods.

The invariant ring of I has one degree-one coordinate and one squared degree-one coordinate, giving dim V_d^I=floor(d/2)+1. The S3 invariant ring is Q[I2,I3] (the degree-2 and degree-3 elementary invariants on the sum-zero three-coordinate plane). Thus the exact dimension of the quotient by these IBP and inversion relations is
```
q_d = 1_{d even} + #{(a,b)≥0 : 2a+3b=d−1}.
```
It starts 1,1,1,1,2,1,2,2,2,2,3,2 for d=0,...,11; equivalently q_d=floor(d/2)+1−floor((d+1)/3). This is an unconditional explicit **upper bound** on the number of new ordinary masters at a given log degree modulo lower log degrees; it is an exact dimension of the polynomial relation quotient, not a claimed exact numerical period dimension. Standard rational row reduction gives representatives and supplies the lower-log correction expressions. No diagonal universal moments are included.

## Closed rational representatives, not just a rank formula

Set u=X, v=Y−X/2 and w=v+i√3 u/2 formally. Then I conjugates w, and S sends w to ω²w for ω=e^{2πi/3}. The invariant quadratic is I2=w w̄. Define rational harmonic polynomials h_k=(w^k+w̄^k)/2, so h_0=1; equivalently h_k=Σ_j binom(k,2j)(−3/4)^j u^{2j}v^{k−2j}. The inversion-invariant degree-d basis is I2^((d−k)/2) h_k for k=d,d−2,…≥0.

The relation operator acts on a source harmonic mode I2^b h_k as follows:
```
k ≡ 0 mod 3:  L = 0
k ≡ 1 mod 3:  L = I2^b(2 h_{k+1} + I2 h_{k−1})
k ≡ 2 mod 3:  L = I2^b(h_{k+1} + 2 I2 h_{k−1}).
```
To verify, write Y=cw+c̄w̄ and Y−X=c̄w+cw̄ with c=(1−i/√3)/2. On a monomial w^a w̄^b with k=a−b, S has eigenvalue λ=ω^(−k). The coefficients of multiplying by w and by w̄ in L are 1−cλ−c̄λ² and 1−c̄λ−cλ², respectively. For λ=1 both vanish; for λ=ω² they are (2,1); for λ=ω they are (1,2). Averaging with the reversed exponents gives the stated real formula (also valid for k=1).

Thus the quotient has one representative per connected group of adjacent output harmonic indices, with a missing edge at every source index divisible by three. Explicitly choose
```
d even: k=0, and k=4,10,16,... ≤d;
d odd:  k=1,7,13,... ≤d.
```
The representative at each index is I2^((d−k)/2) h_k. Every other mode in its group reduces by one or two two-term relations, recording the exact lower-log derivative correction. This produces a closed finite reduction with no dense linear algebra, and gives the same q_d formula. As above, independence is in the stated polynomial quotient, not necessarily in numerical periods.


[Exact quotient-and-basis replay in degrees 0 through 12](period_ordinary_log_quotient_replay.py). The degree-uniform assertion follows from the invariant-polynomial proof, not from the finite replay.
