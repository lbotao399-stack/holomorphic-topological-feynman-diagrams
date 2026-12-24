# Exact load identifiability from early period coefficients and the first branch

Let N≥1 and l≥0 with N+l even be known, m=N+l+1, and positive loads a₁,...,a_N. For the marked Gaussian period
M_a(t)=2^(1−m) E[F₁(Z)^l ∏ F_(a_i t)(Z)]
with standard normal Z, the first finite branch is at t*=−1/Σa_i by the earlier exact tail calculation. We prove that the branch location, the geometric mean, and the normalized small-t coefficients of relative orders 2,...,N−1 determine the unordered load multiset. The leading coefficient may replace independent knowledge of the geometric mean. For N=1 the branch alone gives the load; for N=2 just the sum and product suffice.

## Triangular extraction and a nonvanishing lemma
Define h(z)=∫₀¹ exp(zv²)dv=Σ_{j≥0} h_j z^j, h_j=1/[j!(2j+1)]. The exact parameter formula gives
M_a(t)/t^(N/2)=C (∏a_i)^(1/2) Σ_{k≥0} G_k P_k t^k,
C=2^(1−m)(2/π)^(N/2), G_k=E[F₁(Z)^l Z^(N+2k)],
P_k=[z^k]∏_{i=1}^N h(−a_i z/2).
Gaussian domination justifies the coefficient expansion near zero. Every G_k is finite, known from N,l alone, and strictly positive by N+l even. P₀=1, so the original leading coefficient determines (∏a_i)^(1/2) exactly if not otherwise specified. If one knows the series only divided by its leading coefficient, the geometric-mean scale can simply be taken as given. Dividing relative coefficient k by G_k/G₀ yields P_k. Taking the formal logarithm thus yields
[z^k] log Σ P_r z^r = c_k (−1/2)^k p_k,
where c_k=[z^k] log h(z) and p_k=Σa_i^k. This is triangular in the Taylor data, once c_k is known nonzero.

In fact for every k≥1 the 3-adic valuation of the rational c_k is exactly −k−v₃(k), so none vanish. Expand log h by the ordinary finite coefficient formula. A term indexed by multiplicities m_j≥0 of positive parts j with Σj m_j=k and r=Σm_j contributes
(−1)^(r−1) (r−1)!/[∏m_j!] × ∏ h_j^(m_j).
For the unique all-singleton partition, this is (−1)^(k−1)/(k 3^k), of valuation −k−v₃(k). For j≥2 the coefficient has v₃(h_j)≥−j+1, since v₃(j!)+v₃(2j+1)≤j−1. The latter inequality is direct for j=2,3,4,5; for j≥6 use v₃(j!)≤(j−1)/2 and 2j+1≤3^((j−1)/2) (at j=6 and then by increasing ratio). Now if s=Σ_(j≥2)m_j≥1, the ratio (r−1)!/m₁! is an integer, and valuations of the other factorial denominators satisfy Σ_(j≥2)v₃(m_j!)≤(s−1)/2. Thus that entire term has valuation at least −k+s−Σv₃(m_j!)>−k. The all-singleton term has unique strictly lowest valuation. This proves the valuation and nonvanishing claims by the elementary non-Archimedean valuation rule; no numerical coefficient fits or cancellation assumptions are used.

## Recovery and sharp generic obstruction to a shorter truncation
From the exact first branch get p₁=−1/t*. Equivalently set P₁=−p₁/6 when reconstructing the power series, so the first normalized Taylor coefficient need not be measured independently. Relative coefficients 2 through N−1 and the nonzero c_k then give p₂,...,p_(N−1). Newton identities determine elementary symmetric polynomials e₁,...,e_(N−1), while e_N=∏a_i is supplied by the geometric mean or the leading amplitude. The polynomial X^N−e₁X^(N−1)+...+(−1)^N e_N has exactly the a_i as its roots with multiplicities, proving uniqueness up to permutation. The argument is exact and does not assume the a_i are distinct for recovery. It is not a well-conditioning guarantee for approximate coefficients or nearly repeated roots.

For sharpness of these data, if N≥3 and only power sums through r≤N−2 (r≥1 includes the threshold p₁) and the product are known, the data are generically insufficient. At distinct positive a_i, the Jacobian rows of (log∏a_i,p₁,...,p_r), after multiplying column i by a_i and dividing each p_j row by j, are (1,a_i,...,a_i^r); this is truncated Vandermonde of rank r+1. The implicit function theorem produces local fibers of dimension N−r−1>0 within the open distinct-positive region. Restrict to strict ordering to quotient out the finite permutation group. These fibers give genuinely different load multisets with identical product, branch location, and all Taylor data through relative order r. The first branch coefficient itself supplies no extra information in this truncation, since its explicit formula depends only on the product and p₁ (and known N,l). No claim concerns recovery from a different selection of sparse high-order moments, approximate/noisy identifiability, or arithmetic of period values.

## Small exact coefficient check

The all-order argument above proves the result. This independent Fraction code checks the logarithmic coefficients to order 32 via `h′=h(log h)′`.

```python
from fractions import Fraction as F
from math import factorial

def h(n):
    return F(1, factorial(n)*(2*n+1))

def val3_integer(n):
    assert n
    j=0
    while n%3==0:
        n//=3
        j+=1
    return j

def val3(x):
    return val3_integer(x.numerator)-val3_integer(x.denominator)

log=[F(0)]
for n in range(1,33):
    log.append(h(n)-sum((k*log[k]*h(n-k) for k in range(1,n)), F(0))/n)
    assert val3(log[-1]) == -n-val3_integer(n)
print("exact logarithmic coefficients through order 32 pass the valuation check")
```
