# Certified k=2 finite-fit fixture with positive widths

This is a small exact-interval worked test of the constrained projective fit and box pruning, not a numerical fit presented as a theorem. It demonstrates an accepted true signed balanced tuple, a rejected false location box with unknown signs and weights, and a local weight enclosure in the accepted box. It does NOT claim these three diagnostic widths alone globally certify the full annular class. They can be appended to a separately certified width grid without invalidating either check.

## True profile, observation rays and accuracy

Use x∈[1,3], minimum location gap at least 1/2, minimum absolute weight at least 1/10, TV=1 and first sign positive. The true profile is (1/2)δ_1−(1/2)δ_2. Take s=L² in {1/256,1/144,1/100}, i.e. the positive widths 1/16,1/12,1/10. Represent the observed projective lines by rays (1,q_j), with the exact rational slopes
  q=(2293912,4077168,5869858)/10^9.
They have absolute ratio error <10^−9, proved below, so angular tolerance ε=10^−8 is valid. Work with scaled atom amplitudes (N,D)/(C_N L); rescaling the vector by this common positive width factor does not affect the ray. Their norm is <1.1 in this x,s range, and ||(1,q_j)||<1.001. Use the conservative raw residual budget 2ε=2·10^−8 for these unnormalized rays. The unit-ray algorithm would only slightly reduce residuals.

## Rigorous Watson enclosure at these FIXED positive widths

Use normalized N_− and H_− coefficients divided by N_−(0). Their coefficient magnitudes are each ≤4 at all orders. For n<8 this follows by the finite Beta coefficient extraction in the exact replay note. For n≥8 use the archived closed polynomials: B(2n+3/2,4)/B(3/2,4)≤4/n^4; |P_N(n)|≤24000 n^6, |P_H(n)|≤1500 n^6; the products of shifted denominator factors are at least (3n)^4 and (3n)^3, respectively, and the H extra factor 32(4n+3)/[(4n+11)(4n+13)]≤10/n. With the common denominator factor 720 these imply absolute coefficient bounds ≤4/n². These are deliberately loose bounds.

Put u=x²/s≥100. The Laplace density on v∈(0,1) is C_N/√π times v^−1/2 N_−(v)/N_−(0) for NN, and v^1/2 H_−(v)/N_−(0) for DD. Integrate the normalized analytic Taylor series through j=7 on v≤3/4. The local remainders are bounded respectively by 16 v^8 and 16 v^8 before their v^∓1/2 factors, by the coefficient bound. Thus the local scaled amplitude errors are at most 16(1/2)_8 u^−8/x and 16(1/2)_9 u^−9/x. Extending the retained monomials from v≤3/4 to infinity costs at most 10e^(−3u/8) in either scaled component: split the exponential in half, use the retained Gamma integrals with argument u/2, coefficient bound 4, and geometric ratio ≤0.15 for these eight terms at u≥100. The genuine tail is at most 2 sqrt(u)e^(−3u/4)/x since each full kernel mass /C_N is <2. Using e^−37.5<2^−53 (ln 2<0.7 suffices) and u≥100 gives rigorous error <2·10^−11 in each scaled atom component from the following rational polynomials:
  Nhat(x,s)=x^−1 Σ_(j=0)^7 a_j (s/x²)^j,
  Dhat(x,s)=s x^−3 Σ_(j=0)^7 d_j (s/x²)^j.
Exact coefficient arrays in order j=0,…,7 are
  a = [1, 3/22, −555/9724, −20685/369512, −1865997/16997552, −129591/405536, −31057299/25143232, −583942905/97926272],
  d = [48/143, 120/2431, 2520/46189, 6804/62491, 68607/215441, 968877/785726, 4557735/765049, 94221225/2727566].
All follow by finite Beta coefficients and Gamma ratios as in the portable replay. The norm bound <1.1 above follows immediately from these coefficients, s≤1/100 and the error enclosure.

## Finite-fit arithmetic and a nontrivial certified prune

At the true tuple (1,2), v=1/2, compute half the component differences and take their ratio. The rational polynomial ratios for the three widths lie respectively in
  (0.00229391183,0.00229391184),
  (0.00407716833,0.00407716834),
  (0.00586985830,0.00586985831).
In each case the exact scaled NN of the true measure exceeds .249; combining these rational brackets with component errors yields ratio distance below 10^−9 from the stated q_j. Hence the true weight is feasible under the budget at the true locations. Any branch-and-bound box containing the true tuple survives certified lower-bound pruning, and a box represented by that exact tuple has an explicit feasible LP point.

Consider instead a false box centered at (x1,x2)=(3/2,3), with coordinate radii 10^−7 and trimmed to the admissible annulus. At the center, for sign pattern (+,−), set g_i= Dscaled(x_i,s)−q_j Nscaled(x_i,s) and write residual as (g1+g2)(v−v_j), v_j=g2/(g1+g2). Exact polynomial arithmetic plus the ±2·10^−11 kernel enclosures gives for first and third widths
  |g1+g2| > .00185 and .00475 respectively,
  v_first∈(.3855990,.3855995),  v_third∈(.3855643,.3855647).
Thus for ANY real v the max of those two raw residuals is at least the separation of the two v intervals divided by 1/.00185+1/.00475, strictly >4.5·10^−8. For sign pattern (+,+), both g_i at the first sampled width are below −.0007; any normalized positive weights give residual >.0007. No other first-oriented sign pattern exists for two atoms.

The movement from the center to any point of the false box costs <1.25·10^−8 in the raw residual. To verify this derivative budget, differentiate the exact Laplace amplitude with respect to x. On v≤1/2 the magnitude of each normalized analytic density factor is ≤5 by the coefficient bound. Integration against the resulting Gamma factor gives |Nscaled_x|≤5/x², |Dscaled_x|≤(15/2)s/x⁴ before tails. For v≥1/2 use v e^−uv ≤(2/u)e^−uv/2, giving a tail bound ≤8 sqrt(u)e^−u/4/x², below 3·10^−9 at u≥100. Thus |(Dscaled−q_j Nscaled)_x|<.076+.006·5.001<1/8 over the whole model range, and TV=1 yields the box movement bound. Both sign patterns therefore fail the 2·10^−8 budget throughout the false location box. This is a certified branch-and-bound prune with arbitrary admissible weights, not merely checking one false weight.

As a simple end-to-end surviving-box error check, on the radius-10^−7 box about the true tuple the third-width NN/DD wedge again excludes (+,+) (both center g_i<−.002). For (+,−) the center slope |g1+g2| exceeds .005 and the balanced v=1/2 has center residual below 3·10^−10. Combining 2·10^−8 budget with 1.25·10^−8 movement puts any admissible fit in that box within |v−1/2|<7·10^−6. Thus the true box survives with a computable uncertainty and the demonstrated false box is rejected. Global uniqueness of these three particular rays is not claimed; a certified larger width grid, if desired, can use extra rational observations generated by the same uniform Watson enclosure over this positive width interval.

## Portable exact arithmetic checks for the fixture

The following uses the analytically established uniform component error E=2·10^−11; it checks the numerical inequalities as rational comparisons. It does not approximate any Gaussian integral other than by the certified polynomial enclosure above.

```python
from fractions import Fraction as F
A = list(map(F, ['1','3/22','-555/9724','-20685/369512','-1865997/16997552','-129591/405536','-31057299/25143232','-583942905/97926272']))
D = list(map(F, ['48/143','120/2431','2520/46189','6804/62491','68607/215441','968877/785726','4557735/765049','94221225/2727566']))
S = list(map(F, ['1/256','1/144','1/100']))
Q = [F(q,10**9) for q in [2293912,4077168,5869858]]
E = F(2,10**11)
def K(x,s):
    t=s/x**2
    return sum(c*t**j for j,c in enumerate(A))/x, s*sum(c*t**j for j,c in enumerate(D))/x**3
def G(x,s,q):
    n,d=K(x,s)
    return d-q*n
def roots_interval(g2, slope, eg):
    a=[v/w for v in (g2-eg,g2+eg) for w in (slope-2*eg,slope+2*eg)]
    return min(a),max(a)
for s,q in zip(S,Q):
    n1,d1=K(F(1),s); n2,d2=K(F(2),s)
    n,d=(n1-n2)/2,(d1-d2)/2
    assert n-E>F('.249')
    assert abs(d-q*n)+E*(1+q)<(n-E)*F('1e-9')
    assert abs(d-q*n)+E*(1+q)<F('3e-10')
roots=[]
mins=list(map(F,['.00185','.00475']))
for j, lo, hi, m in zip((0,2),map(F,['.3855990','.3855643']),map(F,['.3855995','.3855647']),mins):
    s,q=S[j],Q[j]; eg=E*(1+q)
    g1,g2=G(F(3,2),s,q),G(F(3),s,q)
    slope=g1+g2
    assert slope+2*eg < -m
    l,h=roots_interval(g2,slope,eg)
    assert lo<l<=h<hi
    roots.append((l,h))
assert (roots[0][0]-roots[1][1])/sum(1/x for x in mins)>F('4.5e-8')
assert F('4.5e-8')-F(1,8)*F('1e-7')>F('2e-8')
assert max(G(F(3,2),S[0],Q[0]),G(F(3),S[0],Q[0]))+E*(1+Q[0])<F('-.0007')
s,q=S[2],Q[2]
g1,g2=G(F(1),s,q),G(F(2),s,q)
assert max(g1,g2)+E*(1+q)<F('-.002')
assert g1+g2+2*E*(1+q)<F('-.005')
assert (F('2e-8')+F(1,8)*F('1e-7')+F('3e-10'))/F('.005')<F('7e-6')
```
